//! Flat byte buffers for the Python side: which split is in which tree, what
//! each edge is worth, and which taxa each split names.
//!
//! Every builder here shares one column order — ascending packed leaf set,
//! stable across calls on the same tree set — so their buffers can be
//! indexed against each other and against `leaf_names`.

use super::clades::cmp_packed;
use super::{InternSnap, Snapshots};
use crate::par::*;
impl Snapshots {
    /// The one column order every builder here shares, in both directions.
    ///
    /// Returns `(id_to_col, col_to_bip_id)`: `id_to_col[split_id]` is that
    /// split's column, and `col_to_bip_id[col]` is the split ID in that column.
    /// Columns ascend by packed leaf set, which is what makes the order stable across
    /// calls on the same tree set — and therefore safe to hand to Python as a
    /// column index.
    fn column_order(&self) -> (Vec<usize>, Vec<usize>) {
        let n = self.clade_refs.len();
        let mut col_to_bip_id: Vec<usize> = (0..n).collect();
        let leaves: Vec<Vec<u32>> = col_to_bip_id
            .par_iter()
            .map(|&id| self.clade_refs.leaves_of(id))
            .collect();
        col_to_bip_id.sort_unstable_by(|&a, &b| cmp_packed(&leaves[a], &leaves[b]));
        let mut id_to_col = vec![0usize; n];
        for (col, &orig_id) in col_to_bip_id.iter().enumerate() {
            id_to_col[orig_id] = col;
        }
        (id_to_col, col_to_bip_id)
    }

    /// Build a flat row-major presence matrix `(n_trees × n_bip)` as `Vec<u8>`,
    /// together with a column-order index into the clade table.
    ///
    /// Returns `(presence_bytes, col_to_bip_id)`:
    /// - `presence_bytes`: flat `uint8` buffer, row-major, shape `(n_trees, n_bip)`
    /// - `col_to_bip_id`: `col_to_bip_id[col]` is the split ID
    ///   for that column, in ascending packed-leaf-set order
    ///
    /// Columns are in ascending packed-leaf-set order, stable across calls on the
    /// same tree set.
    /// Each byte is `1` if the split is present in that tree, `0` otherwise.
    pub fn build_presence_matrix(&self) -> (Vec<u8>, Vec<usize>) {
        let (id_to_col, col_to_bip_id) = self.column_order();
        let n_trees = self.snapshots.len();
        let n_bip = self.clade_refs.len();
        let mut presence = vec![0u8; n_trees * n_bip];

        if n_bip == 0 {
            return (presence, col_to_bip_id);
        }

        // Safely divide the mutable slice into row-sized chunks across threads
        presence
            .par_chunks_mut(n_bip)
            .zip(&self.snapshots) // Pair each chunk with its corresponding snapshot
            .for_each(|(row, snap)| {
                for split_id in snap.ids() {
                    // Write directly into the final memory location
                    row[id_to_col[split_id as usize]] = 1;
                }
            });

        (presence, col_to_bip_id)
    }

    /// Build the presence matrix in compressed sparse-row (CSR) form: `(row_offsets, column_indices, col_to_bip_id)`.
    ///
    /// `row_offsets` is `n_trees + 1` native-endian `u64`s and `column_indices` one native-endian `u32` per entry, ascending within each tree. Columns follow [`Snapshots::build_presence_matrix`], so setting each tree's listed columns to `1` reproduces the dense matrix.
    pub fn build_sparse_presence_matrix(&self) -> (Vec<u8>, Vec<u8>, Vec<usize>) {
        let (row_offsets, column_indices, _, col_to_bip_id) = self.build_csr(false);
        (row_offsets, column_indices, col_to_bip_id)
    }

    /// Build the branch-length matrix in compressed sparse-row (CSR) form: `(row_offsets, column_indices, lengths, col_to_bip_id)`.
    ///
    /// The first two are as in [`Snapshots::build_sparse_presence_matrix`]; `lengths` holds one native-endian `f64` per entry, in the order of `column_indices`. Writing each tree's lengths at its listed columns into a zeroed row reproduces [`Snapshots::build_branch_length_matrix`].
    pub fn build_sparse_branch_length_matrix(&self) -> (Vec<u8>, Vec<u8>, Vec<u8>, Vec<usize>) {
        self.build_csr(true)
    }

    /// Shared CSR builder; `lengths` is empty unless `with_lengths` is set.
    pub(crate) fn build_csr(&self, with_lengths: bool) -> (Vec<u8>, Vec<u8>, Vec<u8>, Vec<usize>) {
        let (id_to_col, col_to_bip_id) = self.column_order();
        // Without a clade table (`Retain::bipartitions` off) there are no columns, as in the dense builders.
        if col_to_bip_id.is_empty() {
            let row_offsets = vec![0u8; (self.snapshots.len() + 1) * size_of::<u64>()];
            return (row_offsets, Vec::new(), Vec::new(), col_to_bip_id);
        }
        let row_lens: Vec<usize> = self.snapshots.iter().map(InternSnap::n_splits).collect();
        let n_entries: usize = row_lens.iter().sum();
        // Without lengths every tree gets an empty slice, so `snap.lengths` is never read.
        let length_width = if with_lengths { size_of::<f64>() } else { 0 };
        let mut column_indices = vec![0u8; n_entries * size_of::<u32>()];
        let mut lengths = vec![0u8; n_entries * length_width];

        self.snapshots
            .par_iter()
            .zip(split_rows(&mut column_indices, &row_lens, size_of::<u32>()))
            .zip(split_rows(&mut lengths, &row_lens, length_width))
            .for_each(|((snap, columns), values)| {
                let entries = sorted_row(snap, &id_to_col);
                write_ne(columns, entries.iter().map(|&(col, _)| col.to_ne_bytes()));
                write_ne(
                    values,
                    entries
                        .iter()
                        .map(|&(_, pos)| snap.lengths[pos as usize].to_ne_bytes()),
                );
            });

        let row_offsets = std::iter::once(0)
            .chain(row_lens.iter().scan(0u64, |end, &n| {
                *end += n as u64;
                Some(*end)
            }))
            .flat_map(u64::to_ne_bytes)
            .collect();
        (row_offsets, column_indices, lengths, col_to_bip_id)
    }

    /// Build the presence/branch-length CSR directly in interned split-ID order,
    /// skipping the O(C log C) bit-packed column sort.
    ///
    /// Tips occupy columns `0..leaf_names.len()` in alphabetical leaf order;
    /// internal splits occupy `leaf_names.len()..n_distinct_splits()` in
    /// deterministic input-only shard order. Column indices are strictly
    /// ascending within each tree, and `lengths` is empty unless `with_lengths`
    /// is set.
    pub fn build_csr_interned(&self, with_lengths: bool) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        if self.clade_refs.is_empty() {
            let row_offsets = vec![0u8; (self.snapshots.len() + 1) * size_of::<u64>()];
            return (row_offsets, Vec::new(), Vec::new());
        }
        let row_lens: Vec<usize> = self.snapshots.iter().map(InternSnap::n_splits).collect();
        let n_entries: usize = row_lens.iter().sum();
        let length_width = if with_lengths { size_of::<f64>() } else { 0 };
        let mut column_indices = vec![0u8; n_entries * size_of::<u32>()];
        let mut lengths = vec![0u8; n_entries * length_width];

        self.snapshots
            .par_iter()
            .zip(split_rows(&mut column_indices, &row_lens, size_of::<u32>()))
            .zip(split_rows(&mut lengths, &row_lens, length_width))
            .for_each(|((snap, columns), values)| {
                let p = snap.pendants as usize;
                let (tip_cols, int_cols) = columns.split_at_mut(p * size_of::<u32>());
                write_ne(tip_cols, (0..snap.pendants).map(u32::to_ne_bytes));

                let mut internal: Vec<(u32, u32)> = snap
                    .split_ids
                    .iter()
                    .enumerate()
                    .map(|(slot, &id)| (id, (p + slot) as u32))
                    .collect();
                internal.sort_unstable();
                write_ne(int_cols, internal.iter().map(|&(id, _)| id.to_ne_bytes()));

                if with_lengths {
                    let (tip_vals, int_vals) = values.split_at_mut(p * size_of::<f64>());
                    write_ne(tip_vals, snap.lengths[..p].iter().map(|v| v.to_ne_bytes()));
                    write_ne(
                        int_vals,
                        internal
                            .iter()
                            .map(|&(_, pos)| snap.lengths[pos as usize].to_ne_bytes()),
                    );
                }
            });

        let row_offsets = std::iter::once(0)
            .chain(row_lens.iter().scan(0u64, |end, &n| {
                *end += n as u64;
                Some(*end)
            }))
            .flat_map(u64::to_ne_bytes)
            .collect();
        (row_offsets, column_indices, lengths)
    }

    /// Export the compact clade reference table as flat native-endian `u32` byte
    /// buffers, matching the column order of [`Snapshots::build_csr_interned`].
    ///
    /// Returns `(n_trees, n_leaves, leaf_orders, clade_tree, clade_start, clade_size)`:
    /// - `leaf_orders`: `u32[n_trees, n_leaves]` row-major pre-order leaf indices
    /// - `clade_tree`, `clade_start`, `clade_size`: `u32[n_clades - n_leaves]`
    ///   for internal columns `n_leaves..n_clades` (columns `0..n_leaves` are
    ///   tips matching `leaf_names`). Bit 31 of `clade_tree` is set when the
    ///   canonical unrooted side is the complement of
    ///   `leaf_orders[tree][clade_start..clade_start + clade_size]`.
    pub fn build_clade_ref_bytes(&self) -> (usize, usize, Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>) {
        (
            self.clade_refs.n_trees(),
            self.clade_refs.n_leaves(),
            u32s_to_ne_bytes(&self.clade_refs.leaf_orders),
            u32s_to_ne_bytes(&self.clade_refs.clade_tree),
            u32s_to_ne_bytes(&self.clade_refs.clade_start),
            u32s_to_ne_bytes(&self.clade_refs.clade_size),
        )
    }

    /// Build a flat row-major branch-length matrix `(n_trees × n_bip)` as native-endian
    /// `float64` bytes, together with a column-order index into `self.bipartitions`.
    ///
    /// Returns `(branch_length_bytes, col_to_bip_id)`:
    /// - `branch_length_bytes`: flat `float64` buffer, row-major, shape `(n_trees, n_bip)`
    /// - `col_to_bip_id`: `col_to_bip_id[col]` is the split ID
    ///   for that column, in ascending packed-leaf-set order
    ///
    /// `branch_length_bytes[i, j]` is the branch length of edge `j` in tree `i`, or `0.0`
    /// if that edge is absent from tree `i`. Pendant (leaf) edges are always present in
    /// every tree and therefore always have a non-zero value.
    ///
    /// Column order matches [`Snapshots::build_presence_matrix`], and is stable
    /// across calls on the same tree set.
    ///
    /// Decode on the Python side:
    /// ```python
    /// bl = np.frombuffer(branch_length_bytes, dtype=np.float64).reshape(n_trees, n_bip)
    /// # Fréchet ESS traces without materialising the n×n distance matrix:
    /// wrf_trace = np.sum(np.abs(bl[ref_idx, :] - bl), axis=1)
    /// kf_trace  = np.sqrt(np.sum((bl[ref_idx, :] - bl) ** 2, axis=1))
    /// ```
    pub fn build_branch_length_matrix(&self) -> (Vec<u8>, Vec<usize>) {
        let (id_to_col, col_to_bip_id) = self.column_order();
        let n_trees = self.snapshots.len();
        let n_bip = self.clade_refs.len();

        if n_bip == 0 {
            return (Vec::new(), col_to_bip_id);
        }

        // Write bytes straight out rather than building an `f64` matrix and
        // copying it: one allocation instead of two. Absent edges stay 0.0,
        // whose native-endian encoding is the zero bytes we start from.
        let mut bytes = vec![0u8; n_trees * n_bip * 8];
        bytes
            .par_chunks_mut(n_bip * 8)
            .zip(&self.snapshots)
            .for_each(|(row, snap)| {
                for (split_id, &length) in snap.ids().zip(&snap.lengths) {
                    let col = id_to_col[split_id as usize];
                    row[col * 8..(col + 1) * 8].copy_from_slice(&length.to_ne_bytes());
                }
            });

        (bytes, col_to_bip_id)
    }

    /// Export canonical bipartition bitmasks as a flat byte buffer.
    ///
    /// Shape: `(n_bip, ceil(n_leaves / 8))` bytes, row-major, in the same column
    /// order as [`Snapshots::build_presence_matrix`].
    ///
    /// Bit `i` of row `j`, using **little-endian bit order within each byte**, is `1`
    /// if `leaf_names[i]` is on the canonical side of bipartition `j`.
    ///
    /// Decode on the Python side:
    /// ```python
    /// bytes_per_bip = math.ceil(len(leaf_names) / 8)
    /// bip_arr  = np.frombuffer(bip_bytes, dtype=np.uint8).reshape(n_bip, bytes_per_bip)
    /// bip_bool = np.unpackbits(bip_arr, axis=1, bitorder='little')[:, :len(leaf_names)]
    /// # bip_bool[j, i] == 1  →  leaf_names[i] is on the canonical side of bipartition j
    /// ```
    pub fn build_bipartition_bytes(&self, col_to_bip_id: &[usize]) -> Vec<u8> {
        let bytes_per_bip = self.leaf_names.len().div_ceil(8);
        let mut out = vec![0u8; col_to_bip_id.len() * bytes_per_bip];
        // Bit packing happens here and nowhere else — the reference table itself
        // holds leaf-order spans, and this is the only place the v1 wire format
        // needs bits.
        for (col, &id) in col_to_bip_id.iter().enumerate() {
            let row = &mut out[col * bytes_per_bip..][..bytes_per_bip];
            self.clade_refs.for_each_leaf(id, |leaf| {
                row[leaf as usize / 8] |= 1u8 << (leaf % 8);
            });
        }
        out
    }
}

/// Serialise a `u32` slice to native-endian bytes in a single pre-sized allocation.
fn u32s_to_ne_bytes(values: &[u32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(size_of_val(values));
    for &v in values {
        out.extend_from_slice(&v.to_ne_bytes());
    }
    out
}

/// One tree's splits as `(column, position)` pairs in ascending column order, where `position` indexes [`InternSnap::ids`] and so also `lengths`.
fn sorted_row(snap: &InternSnap, id_to_col: &[usize]) -> Vec<(u32, u32)> {
    let mut row: Vec<(u32, u32)> = snap
        .ids()
        .zip(0..)
        .map(|(id, pos)| (id_to_col[id as usize] as u32, pos))
        .collect();
    row.sort_unstable();
    row
}

/// Carves `buf` into consecutive rows of `lens[i] * width` bytes, one per tree, so the rows can be filled in parallel.
fn split_rows<'a>(mut buf: &'a mut [u8], lens: &[usize], width: usize) -> Vec<&'a mut [u8]> {
    lens.iter()
        .map(|&n| {
            let (row, rest) = std::mem::take(&mut buf).split_at_mut(n * width);
            buf = rest;
            row
        })
        .collect()
}

/// Writes `values` into the consecutive `N`-byte cells of `dst`, stopping at whichever runs out first.
#[inline]
fn write_ne<const N: usize>(dst: &mut [u8], values: impl Iterator<Item = [u8; N]>) {
    for (cell, bytes) in dst.as_chunks_mut::<N>().0.iter_mut().zip(values) {
        *cell = bytes;
    }
}

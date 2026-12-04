//! Which taxa each split names, stored by reference into per-tree pre-order
//! leaf arrays rather than copying each clade's leaf list.
//!
//! Each unique internal split keeps three `u32` values — `(tree, start, size)`
//! plus a 1-bit complement flag in bit 31 of `clade_tree` — pointing to one
//! contiguous slice `leaf_orders[tree][start..start + size]` in the first tree
//! that produced it. Tips `0..n_leaves` need no reference entries at all:
//! split `k` is always `{k}`.

use std::cmp::Ordering;

/// High bit of a `clade_tree` entry: set when the canonical side of an unrooted
/// split is the complement of `leaf_orders[tree][start..start + size]`.
pub(crate) const INVERTED_BIT: u32 = 1 << 31;
const TREE_MASK: u32 = !INVERTED_BIT;
/// Maximum number of trees addressable when bit 31 carries the complement flag.
pub(crate) const MAX_REF_TREES: usize = INVERTED_BIT as usize;

/// Compact clade reference table: one `(tree, start, size)` span per unique
/// internal split, backed by flat row-major `(n_trees, n_leaves)` pre-order
/// leaf arrays.
#[derive(Debug, Default)]
pub(crate) struct CladeRefTable {
    n_trees: usize,
    n_leaves: usize,
    /// Flat row-major `(n_trees, n_leaves)` pre-order leaf indices.
    pub(crate) leaf_orders: Vec<u32>,
    /// One entry per internal split (IDs `n_leaves..n_leaves + n_internal`).
    /// Bit 31 is set when the canonical side is the complement of the span.
    pub(crate) clade_tree: Vec<u32>,
    pub(crate) clade_start: Vec<u32>,
    pub(crate) clade_size: Vec<u32>,
}

impl CladeRefTable {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    pub(crate) fn from_parts(
        n_trees: usize,
        n_leaves: usize,
        leaf_orders: Vec<u32>,
        clade_tree: Vec<u32>,
        clade_start: Vec<u32>,
        clade_size: Vec<u32>,
    ) -> Self {
        debug_assert_eq!(leaf_orders.len(), n_trees * n_leaves);
        debug_assert_eq!(clade_tree.len(), clade_start.len());
        debug_assert_eq!(clade_tree.len(), clade_size.len());
        Self {
            n_trees,
            n_leaves,
            leaf_orders,
            clade_tree,
            clade_start,
            clade_size,
        }
    }

    #[inline]
    pub(crate) fn n_trees(&self) -> usize {
        self.n_trees
    }

    #[inline]
    pub(crate) fn n_leaves(&self) -> usize {
        self.n_leaves
    }

    /// Number of distinct splits represented (tips + internal splits), or `0`
    /// when bipartitions were not retained or the collection is empty.
    #[inline]
    pub(crate) fn len(&self) -> usize {
        if self.n_leaves == 0 {
            0
        } else {
            self.n_leaves + self.clade_tree.len()
        }
    }

    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Visit every canonical leaf index of split `id` (in arbitrary order)
    /// without allocating.
    #[inline]
    pub(crate) fn for_each_leaf(&self, id: usize, mut f: impl FnMut(u32)) {
        if id < self.n_leaves {
            f(id as u32);
            return;
        }
        let idx = id - self.n_leaves;
        let raw = self.clade_tree[idx];
        let tree = (raw & TREE_MASK) as usize;
        let inverted = (raw & INVERTED_BIT) != 0;
        let lo = self.clade_start[idx] as usize;
        let hi = lo + self.clade_size[idx] as usize;
        let row = &self.leaf_orders[tree * self.n_leaves..(tree + 1) * self.n_leaves];
        if inverted {
            for &leaf in row[..lo].iter().chain(&row[hi..]) {
                f(leaf);
            }
        } else {
            for &leaf in &row[lo..hi] {
                f(leaf);
            }
        }
    }

    /// Materialise split `id`'s canonical leaf indices in ascending order.
    ///
    /// Used only by legacy bit-packed column sorting and tests.
    pub(crate) fn leaves_of(&self, id: usize) -> Vec<u32> {
        if id < self.n_leaves {
            return vec![id as u32];
        }
        let idx = id - self.n_leaves;
        let raw = self.clade_tree[idx];
        let tree = (raw & TREE_MASK) as usize;
        let inverted = (raw & INVERTED_BIT) != 0;
        let lo = self.clade_start[idx] as usize;
        let hi = lo + self.clade_size[idx] as usize;
        let row = &self.leaf_orders[tree * self.n_leaves..(tree + 1) * self.n_leaves];
        let mut leaves = if inverted {
            let mut out = Vec::with_capacity(self.n_leaves - (hi - lo));
            out.extend_from_slice(&row[..lo]);
            out.extend_from_slice(&row[hi..]);
            out
        } else {
            row[lo..hi].to_vec()
        };
        leaves.sort_unstable();
        leaves
    }
}

/// Order two ascending leaf-index runs exactly as their bit-packed forms would.
///
/// Packed comparison runs over `u64` words low-to-high and compares each word by
/// value, so the **lowest differing word** decides and, inside it, the **highest
/// differing bit**. Note those pull in opposite directions — leaf 63 outranks
/// leaf 64, because 64 lives in a later word that a lower word's difference
/// never reaches.
///
/// This defines export column order, which callers index against, so it must
/// match the packed form exactly rather than merely being deterministic.
pub(crate) fn cmp_packed(a: &[u32], b: &[u32]) -> Ordering {
    let Some(first_diff) = lowest_difference(a, b) else {
        return Ordering::Equal;
    };

    // Everything below `first_diff` matches, so every word below this one does.
    let word = first_diff >> 6;
    let (lo, hi) = (word << 6, (word + 1) << 6);
    let (wa, wb) = (slice_in(a, lo, hi), slice_in(b, lo, hi));

    // Within the word, the highest bit only one side has decides — which is
    // what comparing the two runs from the top down gives.
    wa.iter().rev().cmp(wb.iter().rev())
}

/// The smallest leaf index present in exactly one of two ascending runs.
fn lowest_difference(a: &[u32], b: &[u32]) -> Option<u32> {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            Ordering::Equal => {
                i += 1;
                j += 1;
            }
            Ordering::Less => return Some(a[i]),
            Ordering::Greater => return Some(b[j]),
        }
    }
    a.get(i).or(b.get(j)).copied()
}

/// The stretch of an ascending run lying in `lo..hi`.
fn slice_in(s: &[u32], lo: u32, hi: u32) -> &[u32] {
    let start = s.partition_point(|&x| x < lo);
    let end = s.partition_point(|&x| x < hi);
    &s[start..end]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clade_ref_table_resolves_direct_and_inverted_spans() {
        // Tree 0 pre-order: [0, 1, 2, 3]. Internal clade 4 = [0..2] inverted -> {2, 3}.
        // Internal clade 5 = [1..3] direct -> {1, 2}.
        let table = CladeRefTable::from_parts(
            1,
            4,
            vec![0, 1, 2, 3],
            vec![INVERTED_BIT, 0],
            vec![0, 1],
            vec![2, 2],
        );
        assert_eq!(table.len(), 6);
        assert_eq!(table.leaves_of(0), [0]);
        assert_eq!(table.leaves_of(3), [3]);
        assert_eq!(table.leaves_of(4), [2, 3]);
        assert_eq!(table.leaves_of(5), [1, 2]);
    }

    #[test]
    fn empty_clade_ref_table_has_zero_len() {
        assert_eq!(CladeRefTable::new().len(), 0);
        assert!(CladeRefTable::default().is_empty());
    }

    /// Within one word, the highest bit only one side holds decides — so `{2}`
    /// outranks `{0,1}` even though it has fewer, smaller-looking members.
    #[test]
    fn highest_differing_bit_decides_within_a_word() {
        assert_eq!(cmp_packed(&[1], &[0, 1]), Ordering::Less);
        assert_eq!(cmp_packed(&[2], &[0, 1]), Ordering::Greater);
        assert_eq!(cmp_packed(&[0], &[1]), Ordering::Less);
        assert_eq!(cmp_packed(&[3], &[3]), Ordering::Equal);
    }

    /// The word boundary is where a "highest index wins" shortcut would break:
    /// leaf 63 sits in word 0 and leaf 64 in word 1, and word 0 is compared
    /// first, so `{63}` must outrank `{64}`.
    #[test]
    fn lower_word_outranks_higher_bit() {
        assert_eq!(cmp_packed(&[63], &[64]), Ordering::Greater);
        assert_eq!(cmp_packed(&[0, 64], &[1]), Ordering::Less);
        assert_eq!(cmp_packed(&[64], &[65]), Ordering::Less);
    }

    /// Cross-check against actually packing the bits, over every pair of subsets
    /// of a 3-word universe. This ordering pins export column order, so
    /// equivalence to the packed form has to be exhaustively true, not plausible.
    #[test]
    fn matches_bit_packed_ordering_exhaustively() {
        const N: u32 = 130;
        let interesting: Vec<u32> = vec![0, 1, 63, 64, 65, 127, 128];

        let pack = |s: &[u32]| -> Vec<u64> {
            let mut w = vec![0u64; N.div_ceil(64) as usize];
            for &i in s {
                w[(i >> 6) as usize] |= 1u64 << (i & 63);
            }
            w
        };

        // All subsets of the interesting indices, compared both ways.
        let subsets: Vec<Vec<u32>> = (0..1u32 << interesting.len())
            .map(|mask| {
                interesting
                    .iter()
                    .enumerate()
                    .filter(|(b, _)| mask >> b & 1 == 1)
                    .map(|(_, &i)| i)
                    .collect()
            })
            .collect();

        for a in &subsets {
            for b in &subsets {
                assert_eq!(
                    cmp_packed(a, b),
                    pack(a).cmp(&pack(b)),
                    "disagreed on {a:?} vs {b:?}"
                );
            }
        }
    }
}

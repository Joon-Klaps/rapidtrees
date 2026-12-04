//! Which taxa each split names, by reference instead of by copy.
//!
//! [`super::clades::CladeTable`] copies one leaf set per distinct split, which
//! a run of very many taxa cannot afford. A split's leaves already sit in one
//! contiguous run of its tree's `leaf_order`, so this keeps every tree's
//! `leaf_order` and three `u32`s per distinct internal split. Tips need no
//! entry at all: split `k < n_leaves` is `{k}`.

/// High bit of a span's tree: set when the canonical side of an unrooted split,
/// the one without leaf 0, is the complement of the span.
pub(crate) const INVERTED_BIT: u32 = 1 << 31;

/// One span per distinct internal split, into the leaf order of the first tree
/// that held it. Empty, with `n_leaves == 0`, unless the run asked for it.
#[derive(Debug, Default)]
pub(crate) struct CladeRefs {
    /// Taxa per tree: the row width of `leaf_orders`.
    pub(crate) n_leaves: usize,
    /// Row-major `(n_trees, n_leaves)`: each tree's leaf indices in the order
    /// they were read.
    pub(crate) leaf_orders: Vec<u32>,
    /// `[tree, start, size]` of split `n_leaves + i`: its leaves are
    /// `leaf_orders[tree][start..start + size]`, or everything else in that
    /// row when `tree` carries [`INVERTED_BIT`].
    pub(crate) spans: Vec<[u32; 3]>,
}

impl CladeRefs {
    /// Split `id`'s canonical leaf indices, ascending.
    #[cfg(test)]
    pub(crate) fn leaves_of(&self, id: usize) -> Vec<u32> {
        if id < self.n_leaves {
            return vec![id as u32];
        }
        let [tree, start, size] = self.spans[id - self.n_leaves];
        let row = (tree & !INVERTED_BIT) as usize * self.n_leaves;
        let row = &self.leaf_orders[row..row + self.n_leaves];
        let (lo, hi) = (start as usize, (start + size) as usize);
        let mut leaves = if tree & INVERTED_BIT != 0 {
            [&row[..lo], &row[hi..]].concat()
        } else {
            row[lo..hi].to_vec()
        };
        leaves.sort_unstable();
        leaves
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Retain, Snapshots};
    use super::INVERTED_BIT;
    use std::collections::HashMap;

    /// Trees over eight taxa with leaf 0 (`A`) at the front, in the middle and
    /// at the back of the text, a multifurcation, and a split only one holds.
    const TREES: [&str; 5] = [
        "(((A:1,B:2):3,(C:4,D:5):6):7,((E:8,F:9):10,(G:11,H:12):13):14);",
        "(((H:1,G:2):3,(F:4,E:5):6):7,((D:8,C:9):10,(B:11,A:12):13):14);",
        "((C:1,D:2):3,((E:4,(A:5,B:6):7):8,F:9):10,(G:11,H:12):13);",
        "((B:1,(C:2,(D:3,(E:4,(F:5,(G:6,H:7):8):9):10):11):12):13,A:14);",
        "((E:1,F:2):3,(G:4,H:5):6,(A:7,B:8,C:9,D:10):11);",
    ];

    fn with_refs(rooted: bool, retain: Retain) -> Snapshots {
        let translate = HashMap::new();
        let entries = TREES.iter().map(|newick| (*newick, &translate));
        Snapshots::from_newick_iter_clade_refs(entries, rooted, retain)
            .expect("the test trees parse")
    }

    fn decode<const N: usize, T>(bytes: &[u8], from: fn([u8; N]) -> T) -> Vec<T> {
        let chunks = bytes.chunks_exact(N);
        chunks
            .map(|chunk| from(chunk.try_into().expect("exact chunk")))
            .collect()
    }

    /// The leaf-set table copies each split's leaves out of its tree; a
    /// reference has to name the same ones, for every split ID, either way
    /// the trees are read.
    #[test]
    fn every_reference_names_the_leaf_set_the_table_copied() {
        for rooted in [false, true] {
            let snaps = with_refs(rooted, Retain::everything());
            let refs = &snaps.clade_refs;
            assert_eq!(refs.n_leaves, 8);
            assert_eq!(refs.leaf_orders.len(), TREES.len() * 8);
            assert_eq!(snaps.clades.len(), 8 + refs.spans.len());
            assert!(refs.spans.len() > 8, "more splits than one tree holds");
            for id in 0..snaps.clades.len() {
                assert_eq!(refs.leaves_of(id), snaps.clades.get(id), "split {id}");
            }
            let inverted = refs.spans.iter().filter(|span| span[0] & INVERTED_BIT != 0);
            assert_eq!(inverted.count() > 0, !rooted);
        }
    }

    /// The references do not need the table: built without it, they and the
    /// split IDs are the same ones.
    #[test]
    fn references_are_the_same_without_the_leaf_set_table() {
        for rooted in [false, true] {
            let both = with_refs(rooted, Retain::everything());
            let alone = with_refs(rooted, Retain::for_distances(false));
            assert_eq!(alone.clades.len(), 0);
            assert_eq!(alone.clade_refs.spans, both.clade_refs.spans);
            assert_eq!(alone.clade_refs.leaf_orders, both.clade_refs.leaf_orders);
            assert_eq!(
                alone.build_csr_interned(false),
                both.build_csr_interned(false)
            );
            assert!(alone.build_csr(false).3.is_empty());
        }
    }

    /// The interned CSR and the reference bytes describe each tree exactly as
    /// the packed export does: the same leaf sets with the same lengths.
    #[test]
    fn interned_csr_matches_the_packed_export() {
        for rooted in [false, true] {
            let snaps = with_refs(rooted, Retain::everything());
            let (offsets, columns, lengths, col_to_id) = snaps.build_csr(true);
            let (offsets_i, columns_i, lengths_i) = snaps.build_csr_interned(true);
            assert_eq!(offsets, offsets_i);
            let offsets = decode(&offsets, u64::from_ne_bytes);
            let (columns, columns_i) = (
                decode(&columns, u32::from_ne_bytes),
                decode(&columns_i, u32::from_ne_bytes),
            );
            let (lengths, lengths_i) = (
                decode(&lengths, f64::from_ne_bytes),
                decode(&lengths_i, f64::from_ne_bytes),
            );
            for row in offsets.windows(2) {
                let row = row[0] as usize..row[1] as usize;
                assert!(columns_i[row.clone()].windows(2).all(|w| w[0] < w[1]));
                let mut packed: Vec<(u32, f64)> = (columns[row.clone()].iter())
                    .map(|&col| col_to_id[col as usize] as u32)
                    .zip(lengths[row.clone()].iter().copied())
                    .collect();
                packed.sort_by_key(|&(id, _)| id);
                let interned: Vec<(u32, f64)> = (columns_i[row.clone()].iter().copied())
                    .zip(lengths_i[row].iter().copied())
                    .collect();
                assert_eq!(interned, packed);
            }

            let table = snaps.build_clade_ref_bytes();
            assert_eq!((table.n_trees, table.n_leaves), (TREES.len(), 8));
            let refs = &snaps.clade_refs;
            assert_eq!(
                decode(&table.leaf_orders, u32::from_ne_bytes),
                refs.leaf_orders
            );
            let column = |bytes: &[u8]| decode(bytes, u32::from_ne_bytes);
            let spans: Vec<[u32; 3]> = (column(&table.clade_tree).into_iter())
                .zip(column(&table.clade_start))
                .zip(column(&table.clade_size))
                .map(|((tree, start), size)| [tree, start, size])
                .collect();
            assert_eq!(spans, refs.spans);
        }
    }

    /// Asked for lengths the collection did not keep, the interned CSR hands
    /// back its columns and no lengths.
    #[test]
    fn interned_csr_without_lengths_leaves_them_empty() {
        let snaps = with_refs(false, Retain::for_distances(false));
        let (offsets, columns, lengths) = snaps.build_csr_interned(true);
        assert_eq!(decode(&offsets, u64::from_ne_bytes).len(), TREES.len() + 1);
        assert!(!columns.is_empty() && lengths.is_empty());
    }

    /// A collection built the ordinary way has no references to export.
    #[test]
    fn a_collection_built_without_references_exports_none() {
        let translate = HashMap::new();
        let entries = TREES.iter().map(|newick| (*newick, &translate));
        let snaps = Snapshots::from_newick_iter_opts(entries, false, Retain::everything())
            .expect("the test trees parse");
        let table = snaps.build_clade_ref_bytes();
        assert_eq!((table.n_trees, table.n_leaves), (0, 0));
        assert!(table.leaf_orders.is_empty() && table.clade_tree.is_empty());
        assert!(table.clade_start.is_empty() && table.clade_size.is_empty());
        let (offsets, columns, lengths) = snaps.build_csr_interned(true);
        assert_eq!(offsets, vec![0u8; (TREES.len() + 1) * 8]);
        assert!(columns.is_empty() && lengths.is_empty());
    }
}

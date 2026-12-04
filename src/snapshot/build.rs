//! What one tree becomes on its way into a [`Snapshots`](super::Snapshots) collection.
//!
//! [`super::newick`] builds these straight from the text.
//!
//! XOR is what makes canonicalisation free: a set and its complement satisfy
//! `label(A′) = total ^ label(A)`, so a bipartition's canonical form is
//! `min(h, h ^ total)`, computed without touching either leaf set. Leaves are
//! numbered in traversal order, which keeps every subtree a contiguous run of
//! `leaf_order` — that run is what a split's clade reference points at: the
//! interner keeps the tree's `leaf_order` and records `(tree, first, size)`
//! once per *distinct* split, so no leaf set is ever copied out; see
//! [`super::clades`].

use super::fingerprint::Fingerprint;

/// One edge of a tree, identified by a fingerprint instead of a leaf set.
///
/// `first`/`size` locate the subtree's leaves as a contiguous run of
/// [`Snapshot::leaf_order`], which is what lets the canonical leaf set be
/// recovered later — once per *unique* split — with the tree already dropped.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Part {
    /// Canonical fingerprint: `min(h, h ^ total)` for an internal bipartition,
    /// so both of its sides give the same value without either leaf set being
    /// touched. Pendant edges and rooted clades keep the raw subtree
    /// fingerprint.
    pub(super) key: Fingerprint,
    /// Where this subtree's leaves start in [`Snapshot::leaf_order`].
    pub(super) first: u32,
    /// Leaves in the subtree, before canonicalisation. Load-bearing: the
    /// pendant and near-full filters test it, so they stay integer comparisons
    /// rather than counting a leaf set.
    pub(super) size: u32,
    /// Length of the edge above the node.
    pub(super) length: f64,
}

/// One tree's bipartitions, on the way into a [`Snapshots`](super::Snapshots) collection.
///
/// Short-lived: built per tree, handed straight to the interner, dropped. That
/// is what keeps construction peak memory near the deduplicated footprint.
/// Taxon names live once on [`Snapshots`](super::Snapshots), not per tree.
///
/// # Canonicalization
/// Each internal bipartition has two complementary sides. The fingerprint
/// canonicalises them for free by taking `min(h, h ^ total)`; the leaf set the
/// interner records is still the side without leaf 0, so the exported
/// bipartition table is unchanged. Pendant edges are stored as-is.
#[derive(Debug, Clone)]
pub(crate) struct Snapshot {
    /// All edges (internal bipartitions + pendant edges), filtered,
    /// canonicalised and free of duplicates. The reader emits them in
    /// post-order; nothing downstream depends on the order.
    pub(crate) parts: Vec<Part>,

    /// Leaf bit indices in traversal order. Every subtree occupies a
    /// contiguous run, so `leaf_order[first..first + size]` is a part's leaves.
    pub(crate) leaf_order: Vec<u32>,

    /// Position of taxon `0` inside `leaf_order`, allowing O(1) canonical-side
    /// checks (`first <= leaf0_pos && leaf0_pos < first + size`).
    pub(crate) leaf0_pos: u32,

    /// `u64` words needed to bit-pack one leaf set, for the export format.
    pub(crate) words: usize,
}

impl Snapshot {
    /// Whether `part`'s canonical leaf set is the complement of its contiguous
    /// run in `leaf_order` (unrooted internal splits whose run contains leaf 0).
    #[inline]
    pub(super) fn is_inverted(&self, part: &Part, rooted_mode: bool) -> bool {
        !rooted_mode
            && part.size > 1
            && part.first <= self.leaf0_pos
            && self.leaf0_pos < part.first + part.size
    }

    /// Materialise one part's canonical leaf set in ascending order.
    ///
    /// The tests' oracle for [`Snapshot::is_inverted`] and the clade references
    /// built from it, so it must not share their shortcut: it finds leaf 0 by
    /// scanning the run instead of trusting `leaf0_pos`.
    #[cfg(test)]
    pub(super) fn canonical_leaves(&self, part: &Part, rooted_mode: bool) -> Vec<u32> {
        let (lo, hi) = (
            part.first as usize,
            part.first as usize + part.size as usize,
        );
        let holds_leaf0 = self.leaf_order[lo..hi].contains(&0);
        let mut leaves = if !rooted_mode && part.size > 1 && holds_leaf0 {
            let mut out = Vec::with_capacity(self.leaf_order.len() - (hi - lo));
            out.extend_from_slice(&self.leaf_order[..lo]);
            out.extend_from_slice(&self.leaf_order[hi..]);
            out
        } else {
            self.leaf_order[lo..hi].to_vec()
        };
        leaves.sort_unstable();
        leaves
    }
}

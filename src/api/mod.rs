//! Python binding layer for tree distance calculations.
//!
//! All computation lives in [`crate::distances`] and `crate::snapshot`; this module
//! contains only the PyO3-specific glue: iterating Python iterators, wrapping
//! byte buffers into `PyBytes`, and registering functions in the Python module.
//!
//! - `input`: argument validation and pulling snapshots out of a Python iterator.
//! - `rf`: the Robinson–Foulds entry points.
//! - `weighted`: the weighted RF and Kuhner–Felsenstein entry points.
//! - `progress`: `ProgressCounter`, the live progress handle Python polls.

mod input;
mod progress;
mod rf;
mod weighted;

#[cfg(test)]
mod py_tests;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};

use crate::snapshot::{Retain, Snapshots};
use progress::ProgressCounter;

/// Number of upper-triangle pairs for `n` trees — what a [`ProgressCounter`]
/// counts up to as "100% done".
#[inline]
pub(super) fn n_pairs(n: usize) -> usize {
    n.saturating_mul(n.saturating_sub(1)) / 2
}

pub(super) type PyRfSnapshotResult = (
    Vec<String>,
    Py<PyAny>,
    Vec<String>,
    usize,
    Py<PyAny>,
    Py<PyAny>,
);

/// How a snapshot entry point hands out which taxa each split names: its
/// `clade_format` argument.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum CladeFormat {
    /// `"packed"`, format version 1: one bit-packed leaf set per split, columns
    /// in ascending packed order.
    Packed,
    /// `"clade_refs"`, format version 2: the clade reference table, columns in
    /// split-ID order.
    CladeRefs,
}

impl CladeFormat {
    /// The format `clade_format` names, or a `ValueError` naming the choices.
    pub(super) fn parse(value: &str) -> PyResult<Self> {
        match value {
            "packed" => Ok(Self::Packed),
            "clade_refs" => Ok(Self::CladeRefs),
            other => Err(PyValueError::new_err(format!(
                "Invalid clade_format {other:?}: expected \"packed\" or \"clade_refs\""
            ))),
        }
    }

    /// What a collection has to keep to be exported this way, and whether it
    /// names its splits by reference: only one of the two clade stores is built.
    pub(super) fn retain(self, lengths: bool) -> (Retain, bool) {
        let refs = self == Self::CladeRefs;
        let retain = Retain {
            lengths,
            bipartitions: !refs,
        };
        (retain, refs)
    }
}

/// The `(sparse, clades)` pair a snapshot entry point returns fifth and sixth.
/// `lengths` is a key of `sparse` only when `with_lengths` is set.
pub(super) fn export_snapshot(
    py: Python<'_>,
    snaps: &Snapshots,
    with_lengths: bool,
    format: CladeFormat,
) -> PyResult<(Py<PyAny>, Py<PyAny>)> {
    let sparse = PyDict::new(py);
    sparse.set_item("encoding", "csr")?;
    let (row_offsets, column_indices, lengths, clades) = match format {
        CladeFormat::Packed => {
            sparse.set_item("format_version", 1)?;
            let (offsets, columns, lengths, col_to_bip_id) = snaps.build_csr(with_lengths);
            let clades = PyBytes::new(py, &snaps.build_bipartition_bytes(&col_to_bip_id));
            (offsets, columns, lengths, clades.into_any())
        }
        CladeFormat::CladeRefs => {
            sparse.set_item("format_version", 2)?;
            let (offsets, columns, lengths) = snaps.build_csr_interned(with_lengths);
            let table = snaps.build_clade_ref_bytes();
            let refs = PyDict::new(py);
            refs.set_item("encoding", "clade_refs")?;
            refs.set_item("n_trees", table.n_trees)?;
            refs.set_item("n_leaves", table.n_leaves)?;
            refs.set_item("leaf_orders", PyBytes::new(py, &table.leaf_orders))?;
            refs.set_item("clade_tree", PyBytes::new(py, &table.clade_tree))?;
            refs.set_item("clade_start", PyBytes::new(py, &table.clade_start))?;
            refs.set_item("clade_size", PyBytes::new(py, &table.clade_size))?;
            (offsets, columns, lengths, refs.into_any())
        }
    };
    sparse.set_item("n_entries", column_indices.len() / size_of::<u32>())?;
    sparse.set_item("row_offsets", PyBytes::new(py, &row_offsets))?;
    sparse.set_item("column_indices", PyBytes::new(py, &column_indices))?;
    if with_lengths {
        sparse.set_item("lengths", PyBytes::new(py, &lengths))?;
    }
    Ok((sparse.into_any().unbind(), clades.unbind()))
}

/// Python module definition
#[pymodule]
fn rapidtrees(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(rf::pairwise_rf_from_newick_iter, m)?)?;
    m.add_function(wrap_pyfunction!(
        rf::pairwise_rf_with_snapshots_from_newick_iter,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(
        weighted::pairwise_wrf_with_snapshots_from_newick_iter,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(
        weighted::pairwise_kf_with_snapshots_from_newick_iter,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(
        weighted::pairwise_wrf_from_newick_iter,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(weighted::pairwise_kf_from_newick_iter, m)?)?;
    m.add_class::<ProgressCounter>()?;
    Ok(())
}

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

use crate::snapshot::Snapshots;
use progress::ProgressCounter;

/// Wire format for the clade catalog returned by snapshot-exporting endpoints.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum CladeFormat {
    /// Format version 1: dense `(n_clades, ceil(n_leaves / 8))` bit-packed bytes
    /// in ascending bitset column order.
    Packed,
    /// Format version 2: compact clade reference table (`leaf_orders` + per-clade
    /// `(clade_tree, clade_start, clade_size)`) in interned split-ID order.
    CladeRefs,
}

pub(super) fn parse_clade_format(value: &str) -> PyResult<CladeFormat> {
    match value {
        "packed" => Ok(CladeFormat::Packed),
        "clade_refs" => Ok(CladeFormat::CladeRefs),
        other => Err(PyValueError::new_err(format!(
            "Invalid clade_format {other:?}: expected \"packed\" or \"clade_refs\""
        ))),
    }
}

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

/// Build the `(sparse, clades)` pair returned as elements 5 and 6 of every
/// snapshot-exporting Python entry point.
pub(super) fn export_snapshot(
    py: Python<'_>,
    snaps: &Snapshots,
    with_lengths: bool,
    clade_format: CladeFormat,
) -> PyResult<(Py<PyAny>, Py<PyAny>)> {
    match clade_format {
        CladeFormat::Packed => {
            let (row_offsets, column_indices, lengths, col_to_bip_id) =
                snaps.build_csr(with_lengths);
            let sparse = build_csr_pydict(
                py,
                1,
                &row_offsets,
                &column_indices,
                with_lengths.then_some(&lengths),
            )?;
            let clade_bytes = snaps.build_bipartition_bytes(&col_to_bip_id);
            Ok((sparse, PyBytes::new(py, &clade_bytes).into()))
        }
        CladeFormat::CladeRefs => {
            let (row_offsets, column_indices, lengths) = snaps.build_csr_interned(with_lengths);
            let sparse = build_csr_pydict(
                py,
                2,
                &row_offsets,
                &column_indices,
                with_lengths.then_some(&lengths),
            )?;
            let (n_trees, n_leaves, leaf_orders, clade_tree, clade_start, clade_size) =
                snaps.build_clade_ref_bytes();
            let refs = PyDict::new(py);
            refs.set_item("encoding", "clade_refs")?;
            refs.set_item("n_trees", n_trees)?;
            refs.set_item("n_leaves", n_leaves)?;
            refs.set_item("leaf_orders", PyBytes::new(py, &leaf_orders))?;
            refs.set_item("clade_tree", PyBytes::new(py, &clade_tree))?;
            refs.set_item("clade_start", PyBytes::new(py, &clade_start))?;
            refs.set_item("clade_size", PyBytes::new(py, &clade_size))?;
            Ok((sparse, refs.into_any().unbind()))
        }
    }
}

fn build_csr_pydict(
    py: Python<'_>,
    format_version: u8,
    row_offsets: &[u8],
    column_indices: &[u8],
    lengths: Option<&Vec<u8>>,
) -> PyResult<Py<PyAny>> {
    let sparse = PyDict::new(py);
    sparse.set_item("format_version", format_version)?;
    sparse.set_item("encoding", "csr")?;
    sparse.set_item("n_entries", column_indices.len() / size_of::<u32>())?;
    sparse.set_item("row_offsets", PyBytes::new(py, row_offsets))?;
    sparse.set_item("column_indices", PyBytes::new(py, column_indices))?;
    if let Some(len_bytes) = lengths {
        sparse.set_item("lengths", PyBytes::new(py, len_bytes))?;
    }
    Ok(sparse.into_any().unbind())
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

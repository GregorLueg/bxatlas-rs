//! Python bindings behind `bxatlas`.

use bixverse_sc_data::h5::h5ad::parse_raw_slot;
use bixverse_sc_data::prelude::DataLayerReturn;
use bxatlas::errors::BxAtlasError;
use bxatlas::ingest::RNA;
use bxatlas::remote;
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use std::path::PathBuf;

/// Raise a bxatlas error in Python.
///
/// ### Params
///
/// * `e` - The error
///
/// ### Returns
///
/// `ValueError` for bad arguments and indices, `RuntimeError` otherwise.
fn to_py(e: BxAtlasError) -> PyErr {
    match e {
        BxAtlasError::InvalidArgument(_) | BxAtlasError::CellOutOfRange { .. } => {
            PyValueError::new_err(e.to_string())
        }
        e => PyRuntimeError::new_err(e.to_string()),
    }
}

/// CSR parts handed to Python: data, indices, indptr and shape.
type CsrParts<'py> = (
    Bound<'py, PyArray1<u32>>,
    Bound<'py, PyArray1<u32>>,
    Bound<'py, PyArray1<u32>>,
    (usize, usize),
);

/// An experiment opened for reading.
#[pyclass(frozen, module = "bxatlas._bxatlas")]
struct Experiment {
    /// The Rust reader.
    inner: remote::Experiment,
}

#[pymethods]
impl Experiment {
    /// Open an experiment by URL: fetches the manifest only.
    ///
    /// ### Params
    ///
    /// * `url` - `s3://bucket/prefix` or a local directory
    ///
    /// ### Returns
    ///
    /// The experiment.
    #[new]
    fn new(py: Python<'_>, url: &str) -> PyResult<Self> {
        let inner = py.detach(|| remote::Experiment::open(url)).map_err(to_py)?;
        Ok(Self { inner })
    }

    /// Cells in the experiment.
    #[getter]
    fn n_cells(&self) -> usize {
        self.inner.manifest().n_cells
    }

    /// Genes in the `rna` measurement.
    #[getter]
    fn n_genes(&self) -> PyResult<usize> {
        Ok(self
            .inner
            .manifest()
            .measurement(RNA)
            .map_err(to_py)?
            .n_genes)
    }

    /// The manifest as JSON.
    ///
    /// ### Returns
    ///
    /// The JSON string.
    fn manifest_json(&self) -> PyResult<String> {
        let bytes = self.inner.manifest().to_json().map_err(to_py)?;
        Ok(String::from_utf8(bytes).expect("serde_json writes UTF-8"))
    }

    /// Requests made and bytes received since the experiment was opened.
    ///
    /// ### Returns
    ///
    /// `(requests, bytes)`, the manifest fetch included.
    fn io_stats(&self) -> (u64, u64) {
        let s = self.inner.io_stats();
        (s.requests, s.bytes)
    }

    /// Read raw counts of cells as CSR parts.
    ///
    /// ### Params
    ///
    /// * `cells` - Cell indices, in output row order
    ///
    /// ### Returns
    ///
    /// `(data, indices, indptr, shape)`.
    fn read_cells<'py>(
        &self,
        py: Python<'py>,
        cells: PyReadonlyArray1<'py, i64>,
    ) -> PyResult<CsrParts<'py>> {
        let cells: Vec<usize> = cells
            .as_array()
            .iter()
            .map(|&c| usize::try_from(c))
            .collect::<Result<_, _>>()
            .map_err(|_| PyValueError::new_err("cell indices must be non-negative"))?;
        let csr = py
            .detach(|| self.inner.read_cells::<u32>(&cells, &DataLayerReturn::Raw))
            .map_err(to_py)?;
        Ok((
            csr.data.into_pyarray(py),
            csr.indices.into_pyarray(py),
            csr.indptr.into_pyarray(py),
            csr.shape,
        ))
    }
}

/// Ingest the raw counts of an h5ad file into an experiment directory.
///
/// ### Params
///
/// * `h5ad` - The h5ad file
/// * `out_dir` - Experiment directory
/// * `cells_per_shard` - Cells per shard
/// * `raw_slot` - `"X"`, `"raw"` or `"layers.counts"`
///
/// ### Returns
///
/// The manifest as JSON.
#[pyfunction]
fn ingest_h5ad(
    py: Python<'_>,
    h5ad: PathBuf,
    out_dir: PathBuf,
    cells_per_shard: usize,
    raw_slot: &str,
) -> PyResult<String> {
    let slot = parse_raw_slot(raw_slot)
        .ok_or_else(|| PyValueError::new_err(format!("unknown raw slot '{raw_slot}'")))?;
    let m = py
        .detach(|| bxatlas::ingest::ingest_h5ad(&h5ad, &out_dir, cells_per_shard, slot))
        .map_err(to_py)?;
    Ok(String::from_utf8(m.to_json().map_err(to_py)?).expect("serde_json writes UTF-8"))
}

/// The `_bxatlas` extension module.
#[pymodule]
fn _bxatlas(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<Experiment>()?;
    m.add_function(wrap_pyfunction!(ingest_h5ad, m)?)?;
    Ok(())
}

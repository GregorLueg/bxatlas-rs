//! Python bindings behind `bxatlas`.

use pyo3::prelude::*;

/// The `_bxatlas` extension module.
#[pymodule]
fn _bxatlas(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}

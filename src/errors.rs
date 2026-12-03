//! Crate-level error type.

use bixverse_sc_data::errors::ScDataErrors;
use thiserror::Error;

/// Every error bxatlas returns.
#[derive(Debug, Error)]
pub enum BxAtlasError {
    /// Failure reading or writing a local file.
    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),

    /// Error from the bixverse store layer (codec, v5 container, h5ad).
    #[error(transparent)]
    ScData(#[from] ScDataErrors),

    /// Error from the object store (missing object, network, credentials).
    #[error("Object store error: {0}")]
    ObjectStore(#[from] object_store::Error),

    /// The manifest is not valid JSON or does not match the schema.
    #[error("Manifest error: {0}")]
    ManifestJson(#[from] serde_json::Error),

    /// The manifest parses but describes an unusable experiment.
    #[error("Invalid manifest: {0}")]
    ManifestInvalid(String),

    /// A cell index past the end of the experiment.
    #[error("Cell {cell} out of range for {n_cells} cells")]
    CellOutOfRange {
        /// Requested cell.
        cell: usize,
        /// Cells in the experiment.
        n_cells: usize,
    },

    /// An object whose size or xxh3 differs from its manifest entry.
    #[error("Object {0} does not match its manifest entry")]
    ObjectMismatch(String),

    /// Error from the bixverse single cell methods (HVG, PCA).
    #[cfg(feature = "order")]
    #[error(transparent)]
    Sc(#[from] bixverse_sc::errors::ScErrors),

    /// k-means failed.
    #[cfg(feature = "order")]
    #[error("Clustering error: {0}")]
    Clustering(String),

    /// An argument that is invalid before any I/O happens.
    #[error("Invalid argument: {0}")]
    InvalidArgument(String),
}

//! Crate-level error type.

use thiserror::Error;

/// Every error bxatlas returns.
#[derive(Debug, Error)]
pub enum BxAtlasError {
    /// Failure reading or writing a local file.
    #[error("IO error: {0}")]
    Io(#[from] std::io::Error),
}

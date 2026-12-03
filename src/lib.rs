//! Atlas-scale, cloud-first storage for single cell counts.
//!
//! An experiment is a directory (local or object storage) holding a
//! `manifest.json`, obs and var as parquet, and the counts as fragmented
//! binary objects built from the bixverse v5 chunk codec. See
//! `dev/design-proposal.md` for the layout under discussion.

pub mod atlas;
pub mod errors;
pub mod ingest;
pub mod manifest;
#[cfg(feature = "order")]
pub mod order;
pub mod remote;

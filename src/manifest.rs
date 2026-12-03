//! The experiment manifest: the one object a reader fetches to know what
//! exists. Every other object is found through it, never through a bucket
//! listing.
//!
//! Draft schema, PoC only. Each measurement's counts are shards: plain v5 cell
//! stores of `cells_per_shard` cells (the last one may be shorter), so global
//! cell `i` lives in shard `i / cells_per_shard`. From version 2 a measurement
//! may also carry a gene-major copy of all its cells in one v5 gene store.
//! From version 3 the experiment may list `obs.parquet` and each measurement
//! its `var.parquet`; local gene `j` is row `j` of var, sorted by gene id.
//!
//! Builds refuse manifests newer than they know; this build reads 1 to 3.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

use crate::errors::BxAtlasError;

/// Manifest schema version this build writes. It reads every version from 1
/// up to this one.
pub const MANIFEST_VERSION: u32 = 3;

/// File name of the manifest inside an experiment.
pub const MANIFEST_FILE: &str = "manifest.json";

/// Cell metadata, relative to the experiment root. Row `i` is cell `i`.
pub const OBS_FILE: &str = "obs.parquet";

/// Gene metadata, relative to a measurement directory. Row `j` is local gene
/// `j`.
pub const VAR_FILE: &str = "var.parquet";

/// Top level of `manifest.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Manifest {
    /// Schema version, see [`MANIFEST_VERSION`].
    pub format_version: u32,
    /// Cells in the experiment.
    pub n_cells: usize,
    /// One entry per modality, keyed by name (`rna`, `adt`, ...).
    pub measurements: BTreeMap<String, Measurement>,
    /// Cell metadata, absent before version 3.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub obs: Option<Table>,
}

/// One modality of an experiment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Measurement {
    /// Features in the measurement.
    pub n_genes: usize,
    /// Cells per shard; every shard but the last holds exactly this many.
    pub cells_per_shard: usize,
    /// Log-CPM target size of the shards, `0.0` when unknown.
    pub target_size: f32,
    /// The cell-major shards, in cell order.
    pub shards: Vec<Shard>,
    /// The gene-major copy of all cells, absent before version 2.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub genes: Option<GeneStore>,
    /// Gene metadata, absent before version 3.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub var: Option<Table>,
}

/// A metadata table (parquet), read whole.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Table {
    /// Object path relative to the experiment root.
    pub path: String,
    /// Size of the object in bytes.
    pub size: u64,
    /// xxh3-64 of the whole object, lower-case hex.
    pub xxh3: String,
}

/// One v5 cell store holding a contiguous run of cells.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Shard {
    /// Object path relative to the experiment root.
    pub path: String,
    /// Cells in the shard.
    pub n_cells: usize,
    /// Size of the object in bytes.
    pub size: u64,
    /// xxh3-64 of the whole object, lower-case hex.
    pub xxh3: String,
    /// Byte offset of the v5 tail (sections and directory). A reader fetches
    /// the header and `tail_start..size` in one request and has the chunk
    /// offsets.
    pub tail_start: u64,
}

/// One v5 gene store holding every cell of a measurement, gene by gene.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GeneStore {
    /// Object path relative to the experiment root.
    pub path: String,
    /// Size of the object in bytes.
    pub size: u64,
    /// xxh3-64 of the whole object, lower-case hex.
    pub xxh3: String,
    /// Byte offset of the v5 tail, as for [`Shard::tail_start`].
    pub tail_start: u64,
}

impl Manifest {
    /// Parse and validate a manifest.
    ///
    /// ### Params
    ///
    /// * `bytes` - The JSON
    ///
    /// ### Returns
    ///
    /// The manifest, or [`BxAtlasError::ManifestInvalid`] when a version,
    /// cell count or shard layout does not add up.
    pub fn from_json(bytes: &[u8]) -> Result<Self, BxAtlasError> {
        let m: Self = serde_json::from_slice(bytes)?;
        let bad = |why: String| Err(BxAtlasError::ManifestInvalid(why));
        if !(1..=MANIFEST_VERSION).contains(&m.format_version) {
            return bad(format!(
                "format version {}, this build reads 1 to {MANIFEST_VERSION}",
                m.format_version
            ));
        }
        for (name, ms) in &m.measurements {
            if ms.cells_per_shard == 0 {
                return bad(format!("{name}: zero cells per shard"));
            }
            let n_shards = ms.shards.len();
            let last_ok =
                |i: usize, n: usize| i + 1 == n_shards && (1..=ms.cells_per_shard).contains(&n);
            for (i, s) in ms.shards.iter().enumerate() {
                if s.n_cells != ms.cells_per_shard && !last_ok(i, s.n_cells) {
                    return bad(format!("{name}: shard {i} holds {} cells", s.n_cells));
                }
                if s.tail_start > s.size {
                    return bad(format!("{name}: shard {i} tail past its end"));
                }
            }
            if ms.genes.as_ref().is_some_and(|g| g.tail_start > g.size) {
                return bad(format!("{name}: gene store tail past its end"));
            }
            let total: usize = ms.shards.iter().map(|s| s.n_cells).sum();
            if total != m.n_cells {
                return bad(format!(
                    "{name}: shards hold {total} of {} cells",
                    m.n_cells
                ));
            }
        }
        Ok(m)
    }

    /// Serialise to pretty JSON.
    ///
    /// ### Returns
    ///
    /// The bytes.
    pub fn to_json(&self) -> Result<Vec<u8>, BxAtlasError> {
        Ok(serde_json::to_vec_pretty(self)?)
    }

    /// A measurement by name.
    ///
    /// ### Params
    ///
    /// * `name` - Measurement name
    ///
    /// ### Returns
    ///
    /// The measurement, or [`BxAtlasError::ManifestInvalid`] if absent.
    pub fn measurement(&self, name: &str) -> Result<&Measurement, BxAtlasError> {
        self.measurements
            .get(name)
            .ok_or_else(|| BxAtlasError::ManifestInvalid(format!("no measurement '{name}'")))
    }
}

///////////
// Tests //
///////////

#[cfg(test)]
mod tests {
    use super::*;

    /// A one-shard manifest at a given version, without a gene store.
    ///
    /// ### Params
    ///
    /// * `version` - `format_version`
    ///
    /// ### Returns
    ///
    /// The JSON.
    fn json(version: u32) -> String {
        format!(
            r#"{{"format_version": {version}, "n_cells": 3, "measurements": {{"rna": {{
                "n_genes": 4, "cells_per_shard": 3, "target_size": 0.0,
                "shards": [{{"path": "ms/rna/cells/000000.bx", "n_cells": 3,
                             "size": 100, "xxh3": "00", "tail_start": 90}}]}}}}}}"#
        )
    }

    #[test]
    fn test_manifest_reads_version_1_without_genes() {
        let m = Manifest::from_json(json(1).as_bytes()).unwrap();
        assert_eq!(m.format_version, 1);
        assert!(m.measurement("rna").unwrap().genes.is_none());
        // a manifest without a gene store writes no `genes` key
        let back = String::from_utf8(m.to_json().unwrap()).unwrap();
        assert!(!back.contains("\"genes\""));
    }

    #[test]
    fn test_manifest_rejects_future_version_and_bad_gene_tail() {
        let err = Manifest::from_json(json(MANIFEST_VERSION + 1).as_bytes());
        assert!(matches!(err, Err(BxAtlasError::ManifestInvalid(_))));

        let mut m = Manifest::from_json(json(2).as_bytes()).unwrap();
        m.measurements.get_mut("rna").unwrap().genes = Some(GeneStore {
            path: "ms/rna/genes.bx".into(),
            size: 10,
            xxh3: "00".into(),
            tail_start: 11,
        });
        let err = Manifest::from_json(&m.to_json().unwrap());
        assert!(matches!(err, Err(BxAtlasError::ManifestInvalid(_))));
    }

    #[test]
    fn test_manifest_v3_tables_round_trip() {
        let mut m = Manifest::from_json(json(3).as_bytes()).unwrap();
        assert!(m.obs.is_none() && m.measurement("rna").unwrap().var.is_none());
        let table = |path: &str| Table {
            path: path.into(),
            size: 7,
            xxh3: "0123456789abcdef".into(),
        };
        m.obs = Some(table(OBS_FILE));
        m.measurements.get_mut("rna").unwrap().var = Some(table("ms/rna/var.parquet"));
        let back = Manifest::from_json(&m.to_json().unwrap()).unwrap();
        assert_eq!(back, m);
    }
}

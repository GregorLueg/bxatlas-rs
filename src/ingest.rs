//! Ingest: a local v5 cell store or an h5ad file in, an experiment directory
//! out (`manifest.json`, `ms/rna/cells/<shard>.bx` and the gene-major
//! `ms/rna/genes.bx`).
//!
//! PoC: one measurement (`rna`), no obs / var, no bucket sort. Shards are
//! re-encoded from decoded cells rather than copied as compressed chunks.

use bixverse_sc_data::prelude::*;
use bixverse_sc_data::store::gene_file::{GENE_FILE_BYTES_PER_NNZ, write_gene_file};
use bixverse_sc_data::store::v5::v5_tail_start;
use bixverse_sc_data::store::writer::{CellGeneSparseWriter, write_cell_chunks_parallel};
use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::Path;

use crate::atlas::DEFAULT_GENE_FILE_MEM_BYTES;
use crate::errors::BxAtlasError;
use crate::manifest::{GeneStore, MANIFEST_FILE, MANIFEST_VERSION, Manifest, Measurement, Shard};

/// The only measurement the PoC writes.
pub const RNA: &str = "rna";

/// Read buffer for hashing a finished shard.
const HASH_BUF_BYTES: usize = 1 << 20;

/// Split a local v5 cell store into shards of an experiment, and write its
/// gene-major copy.
///
/// Shards are written one after the other; reading and encoding within a
/// shard run in parallel. Memory holds one decoded shard at a time. The gene
/// store is built from `src` with [`DEFAULT_GENE_FILE_MEM_BYTES`] of phase
/// buffers.
///
/// ### Params
///
/// * `src` - A cell-based v5 store
/// * `out_dir` - Experiment directory, created if missing
/// * `cells_per_shard` - Cells per shard; the last shard may hold fewer
///
/// ### Returns
///
/// The manifest, also written to `out_dir/manifest.json`.
pub fn ingest_store(
    src: &str,
    out_dir: &Path,
    cells_per_shard: usize,
) -> Result<Manifest, BxAtlasError> {
    if cells_per_shard == 0 {
        return Err(BxAtlasError::InvalidArgument(
            "cells_per_shard must be positive".into(),
        ));
    }
    let reader = ParallelSparseReader::new(src)?;
    let dims = reader.dims();
    if !dims.cell_based {
        return Err(BxAtlasError::InvalidArgument(format!(
            "{src} is not a cell-based store"
        )));
    }
    let target_size = reader.target_size().unwrap_or(0.0);
    fs::create_dir_all(out_dir.join("ms").join(RNA).join("cells"))?;

    let mut shards = Vec::new();
    for (i, start) in (0..dims.total_cells).step_by(cells_per_shard).enumerate() {
        let end = (start + cells_per_shard).min(dims.total_cells);
        let idx: Vec<usize> = (start..end).collect();
        let mut cells = reader.read_cells_parallel(&idx)?;
        // shards are stores of their own: chunk c holds local cell c
        for (local, cell) in cells.iter_mut().enumerate() {
            cell.original_index = local;
        }

        let rel = format!("ms/{RNA}/cells/{i:06}.bx");
        let path = out_dir.join(&rel);
        let path_str = path.to_string_lossy();
        let mut writer =
            CellGeneSparseWriter::new(&path, true, cells.len(), dims.total_genes, target_size)?;
        write_cell_chunks_parallel(&cells, &mut writer)?;
        writer.finalise()?;

        shards.push(Shard {
            path: rel,
            n_cells: cells.len(),
            size: fs::metadata(&path)?.len(),
            xxh3: format!("{:016x}", file_xxh3(&path)?),
            tail_start: v5_tail_start(&path_str)?,
        });
    }

    let genes_rel = format!("ms/{RNA}/genes.bx");
    let genes_path = out_dir.join(&genes_rel);
    write_gene_file(
        src,
        &genes_path.to_string_lossy(),
        Some(DEFAULT_GENE_FILE_MEM_BYTES / GENE_FILE_BYTES_PER_NNZ),
        false,
    )?;
    let genes = GeneStore {
        path: genes_rel,
        size: fs::metadata(&genes_path)?.len(),
        xxh3: format!("{:016x}", file_xxh3(&genes_path)?),
        tail_start: v5_tail_start(&genes_path.to_string_lossy())?,
    };

    let manifest = Manifest {
        format_version: MANIFEST_VERSION,
        n_cells: dims.total_cells,
        measurements: BTreeMap::from([(
            RNA.to_string(),
            Measurement {
                n_genes: dims.total_genes,
                cells_per_shard,
                target_size,
                shards,
                genes: Some(genes),
            },
        )]),
    };
    fs::write(out_dir.join(MANIFEST_FILE), manifest.to_json()?)?;
    Ok(manifest)
}

/// xxh3-64 of a whole file, streamed.
///
/// ### Params
///
/// * `path` - The file
///
/// ### Returns
///
/// The hash.
fn file_xxh3(path: &Path) -> Result<u64, BxAtlasError> {
    let mut f = fs::File::open(path)?;
    let mut h = xxhash_rust::xxh3::Xxh3::new();
    let mut buf = vec![0u8; HASH_BUF_BYTES];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            return Ok(h.digest());
        }
        h.update(&buf[..n]);
    }
}

/// Ingest the raw counts of an h5ad file into an experiment.
///
/// Every cell and gene is kept (QC thresholds of zero). Goes through a
/// temporary v5 store in `out_dir`, written by the bixverse h5ad readers, then
/// [`ingest_store`]. CSR and CSC `X` are supported, dense is not. The layout
/// (CSR or CSC) is read from `X` even when `raw_slot` points elsewhere.
///
/// ### Params
///
/// * `h5ad` - The h5ad file
/// * `out_dir` - Experiment directory, created if missing
/// * `cells_per_shard` - Cells per shard
/// * `raw_slot` - Where the raw counts live
///
/// ### Returns
///
/// The manifest.
#[cfg(feature = "h5")]
pub fn ingest_h5ad(
    h5ad: &Path,
    out_dir: &Path,
    cells_per_shard: usize,
    raw_slot: bixverse_sc_data::h5::h5ad::RawDataSlot,
) -> Result<Manifest, BxAtlasError> {
    use bixverse_sc_data::h5::h5ad::{
        H5ADFormat, parse_h5_csc_quality, parse_h5_csr_quality, write_h5_csc_to_csr_streaming,
        write_h5_csr_streaming,
    };
    use bixverse_sc_data::h5::scan::get_h5ad_dimensions;

    let dims = get_h5ad_dimensions(h5ad)?;
    let shape = (dims.n_obs, dims.n_var);
    let qc = MinCellQuality {
        min_unique_genes: 0,
        min_lib_size: 0,
        min_cells: 0,
        target_size: INGEST_TARGET_SIZE,
    };
    fs::create_dir_all(out_dir)?;
    let tmp = out_dir.join(".ingest.bx");
    match dims.format {
        H5ADFormat::Csr => {
            let q = parse_h5_csr_quality(h5ad, shape, &raw_slot, &qc, false)?;
            write_h5_csr_streaming(h5ad, &tmp, &q, qc, &raw_slot, false)?;
        }
        H5ADFormat::Csc => {
            let q = parse_h5_csc_quality(h5ad, shape, &raw_slot, &qc, false)?;
            write_h5_csc_to_csr_streaming(h5ad, &tmp, &q, &raw_slot, qc.target_size, None, false)?;
        }
        f => {
            return Err(BxAtlasError::InvalidArgument(format!(
                "X stored as {}, only CSR and CSC are supported",
                f.as_str()
            )));
        }
    }
    let manifest = ingest_store(&tmp.to_string_lossy(), out_dir, cells_per_shard);
    fs::remove_file(&tmp)?;
    manifest
}

/// Log-CPM target the h5ad ingest records. Raw count reads ignore it.
#[cfg(feature = "h5")]
const INGEST_TARGET_SIZE: f32 = 1e4;

///////////
// Tests //
///////////

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Write a small v5 cell store with a deterministic pattern.
    ///
    /// ### Params
    ///
    /// * `path` - Where to write it
    /// * `n_cells` - Cells
    /// * `n_genes` - Genes
    pub(crate) fn write_source(path: &Path, n_cells: usize, n_genes: usize) {
        let mut w = CellGeneSparseWriter::new(path, true, n_cells, n_genes, 1e4).unwrap();
        for c in 0..n_cells {
            let genes: Vec<u32> = (0..n_genes as u32)
                .filter(|g| (c as u32 + g).is_multiple_of(3))
                .collect();
            let counts: Vec<u32> = genes.iter().map(|g| 1 + (c as u32 * 7 + g) % 11).collect();
            w.write_cell_chunk(CsrCellChunk::from_data(&counts, &genes, c, 1e4, true))
                .unwrap();
        }
        w.finalise().unwrap();
    }

    #[test]
    fn test_ingest_store_shard_layout() {
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("src.bx");
        write_source(&src, 25, 9);
        let out = dir.path().join("exp");
        let m = ingest_store(&src.to_string_lossy(), &out, 10).unwrap();

        let ms = m.measurement(RNA).unwrap();
        let sizes: Vec<usize> = ms.shards.iter().map(|s| s.n_cells).collect();
        assert_eq!(sizes, [10, 10, 5]);
        let back = Manifest::from_json(&fs::read(out.join(MANIFEST_FILE)).unwrap()).unwrap();
        assert_eq!(back, m);
        for s in &ms.shards {
            let p = out.join(&s.path);
            assert_eq!(fs::metadata(&p).unwrap().len(), s.size);
            assert_eq!(format!("{:016x}", file_xxh3(&p).unwrap()), s.xxh3);
        }

        // the gene store is the transpose of the source
        let g = ms.genes.as_ref().unwrap();
        let gp = out.join(&g.path);
        assert_eq!(fs::metadata(&gp).unwrap().len(), g.size);
        assert_eq!(format!("{:016x}", file_xxh3(&gp).unwrap()), g.xxh3);
        assert_eq!(v5_tail_start(&gp.to_string_lossy()).unwrap(), g.tail_start);
        let cells = ParallelSparseReader::new(&src.to_string_lossy())
            .unwrap()
            .read_cells_sparse::<u32>(&(0..25).collect::<Vec<_>>(), &DataLayerReturn::Raw)
            .unwrap();
        let genes = ParallelSparseReader::new(&gp.to_string_lossy())
            .unwrap()
            .read_genes_sparse::<u32>(&(0..9).collect::<Vec<_>>(), None, &DataLayerReturn::Raw)
            .unwrap();
        assert_eq!(genes.data.len(), cells.data.len());
        for gene in 0..9 {
            for k in genes.indptr[gene] as usize..genes.indptr[gene + 1] as usize {
                let c = genes.indices[k] as usize;
                let row = cells.indptr[c] as usize..cells.indptr[c + 1] as usize;
                let pos = cells.indices[row.clone()]
                    .binary_search(&(gene as u32))
                    .unwrap();
                assert_eq!(cells.data[row.start + pos], genes.data[k]);
            }
        }
    }

    #[test]
    fn test_ingest_store_rejects_zero_shard_size() {
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("src.bx");
        write_source(&src, 3, 4);
        let err = ingest_store(&src.to_string_lossy(), &dir.path().join("exp"), 0);
        assert!(matches!(err, Err(BxAtlasError::InvalidArgument(_))));
    }
}

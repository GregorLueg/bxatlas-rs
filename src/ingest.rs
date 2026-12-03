//! Ingest: a local v5 cell store or an h5ad file in, an experiment directory
//! out (`manifest.json`, `ms/rna/cells/<shard>.bx` and the gene-major
//! `ms/rna/genes.bx`).
//!
//! PoC: one measurement (`rna`). Cells can be put in any order at ingest, see
//! [`ingest_store`]. Shards are re-encoded from decoded cells rather than
//! copied as compressed chunks. The caller writes
//! `obs.parquet` and `ms/rna/var.parquet` before ingest; the manifest, written
//! last, records whichever exist.

use bixverse_sc_data::prelude::*;
use bixverse_sc_data::store::gene_file::{GENE_FILE_BYTES_PER_NNZ, write_gene_file};
use bixverse_sc_data::store::v5::v5_tail_start;
use bixverse_sc_data::store::writer::{CellGeneSparseWriter, write_cell_chunks_parallel};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::Path;

use crate::atlas::DEFAULT_GENE_FILE_MEM_BYTES;
use crate::errors::BxAtlasError;
use crate::manifest::{
    GeneStore, MANIFEST_FILE, MANIFEST_VERSION, Manifest, Measurement, OBS_FILE, Shard, Table,
    VAR_FILE,
};

/// The only measurement the PoC writes.
pub const RNA: &str = "rna";

/// Read buffer for hashing a finished shard.
const HASH_BUF_BYTES: usize = 1 << 20;

/// Cells decoded per batch when reordering cells or genes.
const PERMUTE_BATCH: usize = 10_000;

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
/// * `cell_order` - Source cell of every experiment cell, a permutation of the
///   source cells, or `None` to keep the source order
/// * `gene_order` - Source gene of every experiment gene, a permutation of
///   the source genes, or `None` to keep the source order
///
/// Either order costs one more decode and encode of every cell, through a
/// temporary store in `out_dir`; both together cost the same single pass.
///
/// ### Returns
///
/// The manifest, also written to `out_dir/manifest.json`.
pub fn ingest_store(
    src: &str,
    out_dir: &Path,
    cells_per_shard: usize,
    cell_order: Option<&[usize]>,
    gene_order: Option<&[usize]>,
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

    if cell_order.is_some() || gene_order.is_some() {
        let tmp = out_dir.join(".permuted.bx");
        permute_store(&reader, &tmp, cell_order, gene_order, target_size)?;
        let manifest = ingest_store(&tmp.to_string_lossy(), out_dir, cells_per_shard, None, None);
        fs::remove_file(&tmp)?;
        return manifest;
    }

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
                var: table(out_dir, &format!("ms/{RNA}/{VAR_FILE}"))?,
            },
        )]),
        obs: table(out_dir, OBS_FILE)?,
    };
    fs::write(out_dir.join(MANIFEST_FILE), manifest.to_json()?)?;
    Ok(manifest)
}

/// Write a store with its cells and genes reordered.
///
/// ### Params
///
/// * `reader` - The source store
/// * `dst` - Store to write
/// * `cell_order` - Source cell of every output cell, `None` for the source
///   order
/// * `gene_order` - Source gene of every output gene, `None` for the source
///   order
/// * `target_size` - Log-CPM target of the source
///
/// ### Returns
///
/// `Ok(())`, or [`BxAtlasError::InvalidArgument`] when an order is not a
/// permutation.
fn permute_store(
    reader: &ParallelSparseReader,
    dst: &Path,
    cell_order: Option<&[usize]>,
    gene_order: Option<&[usize]>,
    target_size: f32,
) -> Result<(), BxAtlasError> {
    let dims = reader.dims();
    if let Some(order) = cell_order {
        inverse_permutation(order, dims.total_cells, "cell")?;
    }
    let new_of_old = gene_order
        .map(|order| inverse_permutation(order, dims.total_genes, "gene"))
        .transpose()?;

    let mut writer =
        CellGeneSparseWriter::new(dst, true, dims.total_cells, dims.total_genes, target_size)?;
    for start in (0..dims.total_cells).step_by(PERMUTE_BATCH) {
        let out: Vec<usize> = (start..(start + PERMUTE_BATCH).min(dims.total_cells)).collect();
        let src: Vec<usize> = match cell_order {
            Some(order) => out.iter().map(|&c| order[c]).collect(),
            None => out.clone(),
        };
        let mut chunks = reader.read_cells_parallel(&src)?;
        match &new_of_old {
            Some(new_of_old) => {
                chunks = chunks
                    .into_par_iter()
                    .zip(&out)
                    .map(|(cell, &c)| {
                        let mut row: Vec<(u32, u32)> = cell
                            .indices
                            .iter()
                            .map(|&g| new_of_old[g as usize])
                            .zip(cell.data_raw.iter())
                            .collect();
                        row.sort_unstable_by_key(|&(g, _)| g);
                        let (genes, counts): (Vec<u32>, Vec<u32>) = row.into_iter().unzip();
                        CsrCellChunk::from_data(&counts, &genes, c, target_size, true)
                    })
                    .collect();
            }
            None => {
                for (cell, &c) in chunks.iter_mut().zip(&out) {
                    cell.original_index = c;
                }
            }
        }
        write_cell_chunks_parallel(&chunks, &mut writer)?;
    }
    writer.finalise()?;
    Ok(())
}

/// Check that `order` permutes `0..n` and invert it.
///
/// ### Params
///
/// * `order` - Source position of every output position
/// * `n` - Number of positions
/// * `what` - Name for the error message
///
/// ### Returns
///
/// Output position of every source position, or
/// [`BxAtlasError::InvalidArgument`].
fn inverse_permutation(order: &[usize], n: usize, what: &str) -> Result<Vec<u32>, BxAtlasError> {
    let not_perm = || {
        BxAtlasError::InvalidArgument(format!("{what} order is not a permutation of {n} {what}s"))
    };
    if order.len() != n {
        return Err(not_perm());
    }
    let mut inv = vec![u32::MAX; n];
    for (new, &old) in order.iter().enumerate() {
        if old >= n || inv[old] != u32::MAX {
            return Err(not_perm());
        }
        inv[old] = new as u32;
    }
    Ok(inv)
}

/// The manifest entry of a metadata table, if the caller wrote one.
///
/// ### Params
///
/// * `out_dir` - Experiment directory
/// * `rel` - Path of the table relative to it
///
/// ### Returns
///
/// The entry, or `None` when the file does not exist.
fn table(out_dir: &Path, rel: &str) -> Result<Option<Table>, BxAtlasError> {
    let path = out_dir.join(rel);
    if !path.exists() {
        return Ok(None);
    }
    Ok(Some(Table {
        path: rel.to_string(),
        size: fs::metadata(&path)?.len(),
        xxh3: format!("{:016x}", file_xxh3(&path)?),
    }))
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
/// [`h5ad_to_store`] into a temporary store in `out_dir`, then
/// [`ingest_store`].
///
/// ### Params
///
/// * `h5ad` - The h5ad file
/// * `out_dir` - Experiment directory, created if missing
/// * `cells_per_shard` - Cells per shard
/// * `raw_slot` - Where the raw counts live
/// * `cell_order` - See [`ingest_store`]
/// * `gene_order` - See [`ingest_store`]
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
    cell_order: Option<&[usize]>,
    gene_order: Option<&[usize]>,
) -> Result<Manifest, BxAtlasError> {
    fs::create_dir_all(out_dir)?;
    let tmp = out_dir.join(".ingest.bx");
    h5ad_to_store(h5ad, &tmp, raw_slot)?;
    let manifest = ingest_store(
        &tmp.to_string_lossy(),
        out_dir,
        cells_per_shard,
        cell_order,
        gene_order,
    );
    fs::remove_file(&tmp)?;
    manifest
}

/// Write the raw counts of an h5ad file as a local v5 cell store.
///
/// Every cell and gene is kept (QC thresholds of zero), in h5ad order. CSR
/// and CSC `X` are supported, dense is not. The layout (CSR or CSC) is read
/// from `X` even when `raw_slot` points elsewhere.
///
/// ### Params
///
/// * `h5ad` - The h5ad file
/// * `dst` - Store to write
/// * `raw_slot` - Where the raw counts live
///
/// ### Returns
///
/// `Ok(())`, or [`BxAtlasError::InvalidArgument`] for a dense `X`.
#[cfg(feature = "h5")]
pub fn h5ad_to_store(
    h5ad: &Path,
    dst: &Path,
    raw_slot: bixverse_sc_data::h5::h5ad::RawDataSlot,
) -> Result<(), BxAtlasError> {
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
    match dims.format {
        H5ADFormat::Csr => {
            let q = parse_h5_csr_quality(h5ad, shape, &raw_slot, &qc, false)?;
            write_h5_csr_streaming(h5ad, dst, &q, qc, &raw_slot, false)?;
        }
        H5ADFormat::Csc => {
            let q = parse_h5_csc_quality(h5ad, shape, &raw_slot, &qc, false)?;
            write_h5_csc_to_csr_streaming(h5ad, dst, &q, &raw_slot, qc.target_size, None, false)?;
        }
        f => {
            return Err(BxAtlasError::InvalidArgument(format!(
                "X stored as {}, only CSR and CSC are supported",
                f.as_str()
            )));
        }
    }
    Ok(())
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
        let m = ingest_store(&src.to_string_lossy(), &out, 10, None, None).unwrap();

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
        let err = ingest_store(
            &src.to_string_lossy(),
            &dir.path().join("exp"),
            0,
            None,
            None,
        );
        assert!(matches!(err, Err(BxAtlasError::InvalidArgument(_))));
    }

    #[test]
    fn test_ingest_store_cell_gene_order_and_tables() {
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("src.bx");
        write_source(&src, 25, 9);
        let out = dir.path().join("exp");
        fs::create_dir_all(out.join("ms").join(RNA)).unwrap();
        fs::write(out.join(OBS_FILE), b"obs").unwrap();
        fs::write(out.join(format!("ms/{RNA}/{VAR_FILE}")), b"var").unwrap();
        let order = [4, 0, 8, 2, 7, 1, 3, 6, 5];
        let cell_order: Vec<usize> = (0..25).map(|c| (c * 7) % 25).collect();
        let m = ingest_store(
            &src.to_string_lossy(),
            &out,
            10,
            Some(&cell_order),
            Some(&order),
        )
        .unwrap();
        assert!(!out.join(".permuted.bx").exists());

        let obs = m.obs.as_ref().unwrap();
        assert_eq!((obs.path.as_str(), obs.size), (OBS_FILE, 3));
        let obs_hash = file_xxh3(&out.join(OBS_FILE)).unwrap();
        assert_eq!(obs.xxh3, format!("{obs_hash:016x}"));
        assert_eq!(m.measurement(RNA).unwrap().var.as_ref().unwrap().size, 3);

        // experiment cell c is source cell cell_order[c] and experiment gene j
        // is source gene order[j], in the shards and in the gene store
        let all: Vec<usize> = (0..25).collect();
        let want = ParallelSparseReader::new(&src.to_string_lossy())
            .unwrap()
            .read_cells_sparse::<u32>(&all, &DataLayerReturn::Raw)
            .unwrap();
        let exp = crate::remote::Experiment::open(&out.to_string_lossy()).unwrap();
        let got = exp.read_cells::<u32>(&all, &DataLayerReturn::Raw).unwrap();
        let genes_bx = out.join(format!("ms/{RNA}/genes.bx"));
        let csc = ParallelSparseReader::new(&genes_bx.to_string_lossy())
            .unwrap()
            .read_genes_sparse::<u32>(&(0..9).collect::<Vec<_>>(), None, &DataLayerReturn::Raw)
            .unwrap();
        for (c, &s) in cell_order.iter().enumerate() {
            let span = want.indptr[s] as usize..want.indptr[s + 1] as usize;
            let src_row: Vec<(usize, u32)> = want.indices[span.clone()]
                .iter()
                .map(|&g| g as usize)
                .zip(want.data[span].iter().copied())
                .collect();
            let span = got.indptr[c] as usize..got.indptr[c + 1] as usize;
            let mut row: Vec<(usize, u32)> = got.indices[span.clone()]
                .iter()
                .map(|&g| order[g as usize])
                .zip(got.data[span].iter().copied())
                .collect();
            row.sort_unstable();
            assert_eq!(row, src_row, "cell {c}");
        }
        for j in 0..9 {
            let span = csc.indptr[j] as usize..csc.indptr[j + 1] as usize;
            for k in span {
                let c = csc.indices[k] as usize;
                let row = got.indptr[c] as usize..got.indptr[c + 1] as usize;
                let pos = got.indices[row.clone()].binary_search(&(j as u32)).unwrap();
                assert_eq!(got.data[row.start + pos], csc.data[k]);
            }
        }
        assert_eq!(csc.data.len(), got.data.len());

        let bad = ingest_store(
            &src.to_string_lossy(),
            &dir.path().join("bad"),
            10,
            None,
            Some(&[0, 0, 1, 2, 3, 4, 5, 6, 7]),
        );
        assert!(matches!(bad, Err(BxAtlasError::InvalidArgument(_))));
        let bad = ingest_store(
            &src.to_string_lossy(),
            &dir.path().join("bad"),
            10,
            Some(&[0; 25]),
            None,
        );
        assert!(matches!(bad, Err(BxAtlasError::InvalidArgument(_))));
    }
}

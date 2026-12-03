//! Many experiments read as one, in the union gene space, and materialised
//! into a local bixverse store.
//!
//! The catalogue lives outside Rust: the caller hands over each experiment's
//! url, cell count and local to universe gene map. Cells get a dense index
//! valid for this `Atlas` only: experiment `e` owns
//! `offsets[e]..offsets[e + 1]`.

use bixverse_sc_data::prelude::*;
use bixverse_sc_data::store::gene_file::{GENE_FILE_BYTES_PER_NNZ, write_gene_file};
use bixverse_sc_data::store::reader::StoreDims;
use bixverse_sc_data::store::writer::{CellGeneSparseWriter, write_cell_chunks_parallel};
use indexmap::IndexSet;
use num_traits::FromPrimitive;
use rayon::prelude::*;
use std::fs;
use std::path::Path;
use std::sync::OnceLock;

use crate::errors::BxAtlasError;
use crate::ingest::RNA;
use crate::remote::{Experiment, csr_to_chunks, gather_rows, next_block, to_sc};

/// Cells read and written per batch when materialising. Read memory scales
/// with it; larger batches were no faster.
const MATERIALISE_BATCH: usize = 1_000;

/// Default phase buffer budget of the gene file build in [`materialise`],
/// 2 GB.
pub const DEFAULT_GENE_FILE_MEM_BYTES: usize = 2_000_000_000;

/// File names of a local bixverse store, as the R package expects them.
pub const CELLS_FILE: &str = "counts_cells.bin";
/// See [`CELLS_FILE`].
pub const GENES_FILE: &str = "counts_genes.bin";

/// One experiment as the catalogue describes it.
#[derive(Clone, Debug)]
pub struct ExperimentRef {
    /// Experiment root, see [`Experiment::open`].
    pub url: String,
    /// Cells in the experiment; checked against the manifest on open.
    pub n_cells: usize,
    /// Universe gene id of every local gene, strictly increasing.
    pub gene_map: Vec<u32>,
}

/// An experiment, opened on first use.
struct Entry {
    /// What the catalogue says.
    meta: ExperimentRef,
    /// The reader, once opened.
    exp: OnceLock<Experiment>,
}

/// Several experiments behind one dense cell index and one gene universe.
pub struct Atlas {
    /// Experiments in index order.
    entries: Vec<Entry>,
    /// Prefix sum of cell counts, `entries.len() + 1` long.
    offsets: Vec<usize>,
    /// Genes in the universe.
    n_genes: usize,
    /// Log-CPM target of the normalised layer the atlas hands out.
    target_size: f32,
}

impl Atlas {
    /// Build an atlas. Opens nothing.
    ///
    /// ### Params
    ///
    /// * `experiments` - Experiments, in the order of the dense cell index
    /// * `n_genes` - Genes in the universe
    /// * `target_size` - Log-CPM target for the normalised layer, applied to
    ///   every experiment alike
    ///
    /// ### Returns
    ///
    /// The atlas, or [`BxAtlasError::InvalidArgument`] for a gene map that is
    /// not strictly increasing or points past the universe. The monotone map
    /// keeps remapped rows sorted without a sort per cell.
    pub fn new(
        experiments: Vec<ExperimentRef>,
        n_genes: usize,
        target_size: f32,
    ) -> Result<Self, BxAtlasError> {
        for e in &experiments {
            let increasing = e.gene_map.windows(2).all(|w| w[0] < w[1]);
            let in_range = e.gene_map.last().is_none_or(|&g| (g as usize) < n_genes);
            if !increasing || !in_range {
                return Err(BxAtlasError::InvalidArgument(format!(
                    "{}: gene map must be strictly increasing and below {n_genes}",
                    e.url
                )));
            }
        }
        let mut offsets = vec![0];
        for e in &experiments {
            offsets.push(offsets.last().unwrap() + e.n_cells);
        }
        Ok(Self {
            entries: experiments
                .into_iter()
                .map(|meta| Entry {
                    meta,
                    exp: OnceLock::new(),
                })
                .collect(),
            offsets,
            n_genes,
            target_size,
        })
    }

    /// Cells across all experiments.
    ///
    /// ### Returns
    ///
    /// The count.
    pub fn n_cells(&self) -> usize {
        *self.offsets.last().unwrap()
    }

    /// Genes in the universe.
    ///
    /// ### Returns
    ///
    /// The count.
    pub fn n_genes(&self) -> usize {
        self.n_genes
    }

    /// Read cells into one CSR matrix over the universe genes.
    ///
    /// Experiments are read in parallel; within one, shards are fetched as in
    /// [`Experiment::read_cells`].
    ///
    /// ### Params
    ///
    /// * `cells` - Dense cell indices, in output row order; repeats allowed
    /// * `data_layer` - Which layer(s) to materialise
    ///
    /// ### Returns
    ///
    /// CSR of shape `(cells.len(), n_genes)`, or an error for an index out of
    /// range, an experiment that does not match its [`ExperimentRef`], or a
    /// failed read.
    pub fn read_cells<T>(
        &self,
        cells: &[usize],
        data_layer: &DataLayerReturn,
    ) -> Result<CompressedSparseData2<T, f32>, BxAtlasError>
    where
        T: BixverseNumeric + FromPrimitive,
    {
        let n_cells = self.n_cells();
        if let Some(&cell) = cells.iter().find(|&&c| c >= n_cells) {
            return Err(BxAtlasError::CellOutOfRange { cell, n_cells });
        }

        // per experiment: local cells, and the output row each one fills
        let mut locals: Vec<Vec<usize>> = vec![Vec::new(); self.entries.len()];
        let mut targets: Vec<Vec<usize>> = vec![Vec::new(); self.entries.len()];
        for (row, &c) in cells.iter().enumerate() {
            // last experiment starting at or before c; skips empty ones
            let e = self.offsets.partition_point(|&o| o <= c) - 1;
            locals[e].push(c - self.offsets[e]);
            targets[e].push(row);
        }
        let touched: Vec<usize> = (0..self.entries.len())
            .filter(|&e| !locals[e].is_empty())
            .collect();

        let parts = touched
            .par_iter()
            .map(|&e| {
                let mut part = self
                    .experiment(e)?
                    .read_cells::<T>(&locals[e], data_layer)?;
                let map = &self.entries[e].meta.gene_map;
                for g in &mut part.indices {
                    *g = map[*g as usize];
                }
                Ok(part)
            })
            .collect::<Result<Vec<_>, BxAtlasError>>()?;

        let mut rows = vec![(0, 0); cells.len()];
        for (part, &e) in touched.iter().enumerate() {
            for (j, &row) in targets[e].iter().enumerate() {
                rows[row] = (part, j);
            }
        }
        Ok(gather_rows(&rows, &parts, self.n_genes))
    }

    /// Read universe genes from the experiments' gene-major copies into one
    /// CSC matrix.
    ///
    /// A gene an experiment did not measure has no entries for that
    /// experiment's cells; its gene map tells "not measured" from zero.
    /// Rows within a column ascend.
    ///
    /// ### Params
    ///
    /// * `genes` - Universe gene ids, in output column order
    /// * `cells_to_keep` - Dense cell indices to keep, in output row order, or
    ///   `None` for all cells
    /// * `data_layer` - Which layer(s) to materialise
    ///
    /// ### Returns
    ///
    /// CSC of shape `(cells, genes.len())`, or an error for an index out of
    /// range, an experiment without a gene store, or a failed read.
    pub fn read_genes<T>(
        &self,
        genes: &[usize],
        cells_to_keep: Option<&IndexSet<u32>>,
        data_layer: &DataLayerReturn,
    ) -> Result<CompressedSparseData2<T, f32>, BxAtlasError>
    where
        T: BixverseNumeric + FromPrimitive,
    {
        self.check_genes(genes)?;
        let n_cells = self.n_cells();
        let n_exp = self.entries.len();

        // per experiment: local cells to keep, and the output row of each
        let mut keeps: Vec<IndexSet<u32>> = vec![IndexSet::new(); n_exp];
        let mut rows: Vec<Vec<u32>> = vec![Vec::new(); n_exp];
        if let Some(keep) = cells_to_keep {
            for (row, &c) in keep.iter().enumerate() {
                let c = c as usize;
                if c >= n_cells {
                    return Err(BxAtlasError::CellOutOfRange { cell: c, n_cells });
                }
                let e = self.offsets.partition_point(|&o| o <= c) - 1;
                keeps[e].insert((c - self.offsets[e]) as u32);
                rows[e].push(row as u32);
            }
        }
        let touched: Vec<usize> = (0..n_exp)
            .filter(|&e| match cells_to_keep {
                Some(_) => !keeps[e].is_empty(),
                None => self.entries[e].meta.n_cells > 0,
            })
            .collect();

        // per touched experiment: output column of each local gene read
        let parts = touched
            .par_iter()
            .map(|&e| {
                let (cols, local) = self.local_genes(e, genes);
                let keep = cells_to_keep.map(|_| &keeps[e]);
                let part = self
                    .experiment(e)?
                    .read_genes::<T>(&local, keep, data_layer)?;
                Ok((cols, part))
            })
            .collect::<Result<Vec<_>, BxAtlasError>>()?;

        // (part, column within part) per output column
        let mut sources: Vec<Vec<(usize, usize)>> = vec![Vec::new(); genes.len()];
        for (p, (cols, _)) in parts.iter().enumerate() {
            for (k, &j) in cols.iter().enumerate() {
                sources[j].push((p, k));
            }
        }
        let has_raw = parts.iter().any(|(_, p)| !p.data.is_empty());
        let has_norm = parts.iter().any(|(_, p)| p.data_2.is_some());
        let merged: Vec<(Vec<u32>, Vec<T>, Vec<f32>)> =
            sources
                .par_iter()
                .map(|src| {
                    let (mut idx, mut raw, mut norm) = (Vec::new(), Vec::new(), Vec::new());
                    for &(p, k) in src {
                        let e = touched[p];
                        let part = &parts[p].1;
                        let span = part.indptr[k] as usize..part.indptr[k + 1] as usize;
                        idx.extend(part.indices[span.clone()].iter().map(
                            |&l| match cells_to_keep {
                                Some(_) => rows[e][l as usize],
                                None => (self.offsets[e] + l as usize) as u32,
                            },
                        ));
                        if has_raw {
                            raw.extend_from_slice(&part.data[span.clone()]);
                        }
                        if let Some(n) = part.data_2.as_ref() {
                            norm.extend_from_slice(&n[span]);
                        }
                    }
                    // each part's rows ascend and parts come in experiment order,
                    // so only a cell subset can interleave them
                    if !idx.is_sorted() {
                        let mut order: Vec<usize> = (0..idx.len()).collect();
                        order.sort_unstable_by_key(|&i| idx[i]);
                        idx = order.iter().map(|&i| idx[i]).collect();
                        if has_raw {
                            raw = order.iter().map(|&i| raw[i]).collect();
                        }
                        if has_norm {
                            norm = order.iter().map(|&i| norm[i]).collect();
                        }
                    }
                    (idx, raw, norm)
                })
                .collect();
        let nnz = merged.iter().map(|(idx, _, _)| idx.len()).sum();
        let mut indices = Vec::with_capacity(nnz);
        let mut data = Vec::with_capacity(if has_raw { nnz } else { 0 });
        let mut data_2 = has_norm.then(|| Vec::with_capacity(nnz));
        let mut indptr = Vec::with_capacity(genes.len() + 1);
        indptr.push(0u32);
        for (idx, raw, norm) in merged {
            indices.extend_from_slice(&idx);
            data.extend_from_slice(&raw);
            if let Some(out) = data_2.as_mut() {
                out.extend_from_slice(&norm);
            }
            indptr.push(indices.len() as u32);
        }
        Ok(CompressedSparseData2 {
            data,
            indices,
            indptr,
            cs_type: CompressedSparseFormat::Csc,
            data_2,
            shape: (cells_to_keep.map_or(n_cells, IndexSet::len), genes.len()),
        })
    }

    /// Check universe gene ids.
    ///
    /// ### Params
    ///
    /// * `genes` - Universe gene ids
    ///
    /// ### Returns
    ///
    /// `Ok(())`, or [`BxAtlasError::InvalidArgument`] for one out of range.
    fn check_genes(&self, genes: &[usize]) -> Result<(), BxAtlasError> {
        match genes.iter().find(|&&g| g >= self.n_genes) {
            Some(&g) => Err(BxAtlasError::InvalidArgument(format!(
                "gene {g} out of range for {} genes",
                self.n_genes
            ))),
            None => Ok(()),
        }
    }

    /// The universe genes an experiment measured.
    ///
    /// ### Params
    ///
    /// * `e` - Experiment position
    /// * `genes` - Universe gene ids
    ///
    /// ### Returns
    ///
    /// Position in `genes` and local gene id of each measured gene.
    fn local_genes(&self, e: usize, genes: &[usize]) -> (Vec<usize>, Vec<usize>) {
        let map = &self.entries[e].meta.gene_map;
        genes
            .iter()
            .enumerate()
            .filter_map(|(j, &g)| map.binary_search(&(g as u32)).ok().map(|l| (j, l)))
            .unzip()
    }

    /// The reader of an experiment, opened and checked on first use.
    ///
    /// ### Params
    ///
    /// * `e` - Experiment position
    ///
    /// ### Returns
    ///
    /// The reader, or [`BxAtlasError::ManifestInvalid`] when the manifest
    /// disagrees with the catalogue on cells or genes, or with the atlas on
    /// the target size (the stored normalised layer would differ from the
    /// one the atlas derives).
    fn experiment(&self, e: usize) -> Result<&Experiment, BxAtlasError> {
        let entry = &self.entries[e];
        if let Some(exp) = entry.exp.get() {
            return Ok(exp);
        }
        let exp = Experiment::open(&entry.meta.url)?;
        let m = exp.manifest();
        let ms = m.measurement(RNA)?;
        let n_genes = ms.n_genes;
        if m.n_cells != entry.meta.n_cells || n_genes != entry.meta.gene_map.len() {
            return Err(BxAtlasError::ManifestInvalid(format!(
                "{}: manifest has {} cells and {n_genes} genes, catalogue {} and {}",
                entry.meta.url,
                m.n_cells,
                entry.meta.n_cells,
                entry.meta.gene_map.len()
            )));
        }
        if ms.target_size != self.target_size {
            return Err(BxAtlasError::ManifestInvalid(format!(
                "{}: target size {}, atlas {}",
                entry.meta.url, ms.target_size, self.target_size
            )));
        }
        // a concurrent open may have won; keep whichever landed first
        let _ = entry.exp.set(exp);
        Ok(entry.exp.get().expect("set above"))
    }
}

/// Write cells of an atlas into a local bixverse store: `counts_cells.bin`
/// and its gene-major twin `counts_genes.bin`, over the union of the genes
/// measured by the experiments the cells come from.
///
/// Cells are re-encoded, since experiments differ in their local gene space.
/// The normalised layer is recomputed from the raw counts as log-CPM against
/// the atlas target size, with library sizes over each experiment's native
/// genes.
///
/// ### Params
///
/// * `atlas` - The atlas
/// * `cells` - Dense cell indices; output cell `i` is `cells[i]`
/// * `out_dir` - Store directory, created if missing
/// * `gene_file_mem_bytes` - Budget for the phase buffers of the gene file
///   build, `None` for [`DEFAULT_GENE_FILE_MEM_BYTES`]. Tighter budgets mean
///   more phases, each decoding the cell file again. `usize::MAX` builds it in
///   one phase.
///
/// ### Returns
///
/// The universe gene id of every store gene, ascending, once both files are
/// written. The caller writes the presence table from it.
pub fn materialise(
    atlas: &Atlas,
    cells: &[usize],
    out_dir: &Path,
    gene_file_mem_bytes: Option<usize>,
) -> Result<Vec<u32>, BxAtlasError> {
    let n_cells = atlas.n_cells();
    if let Some(&cell) = cells.iter().find(|&&c| c >= n_cells) {
        return Err(BxAtlasError::CellOutOfRange { cell, n_cells });
    }
    let mut touched = vec![false; atlas.entries.len()];
    for &c in cells {
        touched[atlas.offsets.partition_point(|&o| o <= c) - 1] = true;
    }
    let mut measured = vec![false; atlas.n_genes];
    for (e, _) in touched.iter().enumerate().filter(|(_, t)| **t) {
        for &g in &atlas.entries[e].meta.gene_map {
            measured[g as usize] = true;
        }
    }
    let genes: Vec<u32> = (0..atlas.n_genes as u32)
        .filter(|&g| measured[g as usize])
        .collect();
    // monotone, so remapped rows stay sorted
    let mut store_gene = vec![u32::MAX; atlas.n_genes];
    for (j, &g) in genes.iter().enumerate() {
        store_gene[g as usize] = j as u32;
    }

    let budget = gene_file_mem_bytes.unwrap_or(DEFAULT_GENE_FILE_MEM_BYTES);
    let max_nnz = (budget / GENE_FILE_BYTES_PER_NNZ).max(1);
    fs::create_dir_all(out_dir)?;
    let cell_path = out_dir.join(CELLS_FILE);
    let mut writer = CellGeneSparseWriter::new(
        &cell_path,
        true,
        cells.len(),
        genes.len(),
        atlas.target_size,
    )?;
    for (b, batch) in cells.chunks(MATERIALISE_BATCH).enumerate() {
        let mut chunks = atlas.read_cells_parallel(batch)?;
        // the local store numbers its cells 0..cells.len()
        for (row, chunk) in chunks.iter_mut().enumerate() {
            chunk.original_index = b * MATERIALISE_BATCH + row;
            chunk
                .indices
                .iter_mut()
                .for_each(|g| *g = store_gene[*g as usize]);
        }
        write_cell_chunks_parallel(&chunks, &mut writer)?;
    }
    writer.finalise()?;
    write_gene_file(
        &cell_path.to_string_lossy(),
        &out_dir.join(GENES_FILE).to_string_lossy(),
        Some(max_nnz),
        false,
    )?;
    Ok(genes)
}

impl SingleCellReading for Atlas {
    /// Read cells as chunks over the universe genes; the normalised layer is
    /// derived with the atlas target size.
    fn read_cells_parallel(&self, indices: &[usize]) -> Result<Vec<CsrCellChunk>, ScDataErrors> {
        let csr = self
            .read_cells::<u32>(indices, &DataLayerReturn::Raw)
            .map_err(to_sc)?;
        Ok(csr_to_chunks(&csr, indices, self.target_size))
    }

    /// Read universe genes as chunks over all cells. Each experiment's chunks
    /// move into the output; only genes measured by several are copied. A
    /// contiguous block starts the readahead of the next one, see
    /// [`Experiment::read_gene_chunks`].
    fn read_gene_parallel(&self, indices: &[usize]) -> Result<Vec<CscGeneChunk>, ScDataErrors> {
        self.check_genes(indices).map_err(to_sc)?;
        let next = next_block(indices, self.n_genes);
        let read = (0..self.entries.len())
            .filter(|&e| self.entries[e].meta.n_cells > 0)
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|e| {
                let (cols, local) = self.local_genes(e, indices);
                let (_, local_next) = self.local_genes(e, &next);
                let chunks = self.experiment(e)?.read_gene_chunks(&local, &local_next)?;
                Ok((e, cols, chunks))
            })
            .collect::<Result<Vec<_>, BxAtlasError>>()
            .map_err(to_sc)?;

        // in experiment order, so rows ascend within every output gene
        let mut sources: Vec<Vec<(usize, CscGeneChunk)>> =
            (0..indices.len()).map(|_| Vec::new()).collect();
        for (e, cols, chunks) in read {
            for (j, chunk) in cols.into_iter().zip(chunks) {
                sources[j].push((e, chunk));
            }
        }
        Ok(sources
            .into_par_iter()
            .zip(indices)
            .map(|(mut src, &gene)| {
                let chunk = if src.len() == 1 {
                    let (e, mut c) = src.pop().expect("one source");
                    let off = self.offsets[e] as u32;
                    c.indices.iter_mut().for_each(|i| *i += off);
                    c
                } else {
                    let nnz = src.iter().map(|(_, c)| c.nnz).sum();
                    let mut indices = Vec::with_capacity(nnz);
                    let mut raw = Vec::with_capacity(nnz);
                    let mut norm = Vec::with_capacity(nnz);
                    for (e, c) in &src {
                        let off = self.offsets[*e] as u32;
                        indices.extend(c.indices.iter().map(|&i| i + off));
                        raw.extend(c.data_raw.iter());
                        norm.extend_from_slice(&c.data_norm);
                    }
                    CscGeneChunk {
                        // U16 only when every count fits, as a local gene file has it
                        data_raw: RawCounts::from_u32_auto(&raw),
                        data_norm: norm,
                        nnz,
                        indices,
                        original_index: gene,
                        to_keep: true,
                    }
                };
                CscGeneChunk {
                    original_index: gene,
                    ..chunk
                }
            })
            .collect())
    }

    fn read_cells_sparse<T>(
        &self,
        indices: &[usize],
        data_layer: &DataLayerReturn,
    ) -> Result<CompressedSparseData2<T, f32>, ScDataErrors>
    where
        T: BixverseNumeric + FromPrimitive,
    {
        self.read_cells(indices, data_layer).map_err(to_sc)
    }

    fn read_genes_sparse<T>(
        &self,
        indices: &[usize],
        cells_to_keep: Option<&IndexSet<u32>>,
        data_layer: &DataLayerReturn,
    ) -> Result<CompressedSparseData2<T, f32>, ScDataErrors>
    where
        T: BixverseNumeric + FromPrimitive,
    {
        self.read_genes(indices, cells_to_keep, data_layer)
            .map_err(to_sc)
    }

    fn dims(&self) -> StoreDims {
        StoreDims {
            total_cells: self.n_cells(),
            total_genes: self.n_genes,
            cell_based: true,
        }
    }

    fn is_cell_based(&self) -> bool {
        true
    }

    fn target_size(&self) -> Option<f32> {
        Some(self.target_size)
    }
}

///////////
// Tests //
///////////

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ingest::ingest_store;
    use crate::ingest::tests::write_source;
    use std::path::PathBuf;

    /// Two experiments over a 20-gene universe: 23 cells on genes 0..13 and
    /// 17 cells on the even genes.
    ///
    /// ### Returns
    ///
    /// The temp dir guard, the source stores and the atlas.
    fn setup() -> (tempfile::TempDir, Vec<String>, Atlas) {
        let dir = tempfile::tempdir().unwrap();
        let specs: [(usize, Vec<u32>); 2] =
            [(23, (0..13).collect()), (17, (0..20).step_by(2).collect())];
        let mut srcs = Vec::new();
        let mut refs = Vec::new();
        for (i, (n_cells, gene_map)) in specs.into_iter().enumerate() {
            let src = dir.path().join(format!("src{i}.bx"));
            write_source(&src, n_cells, gene_map.len());
            let out: PathBuf = dir.path().join(format!("exp{i}"));
            ingest_store(&src.to_string_lossy(), &out, 5, None, None).unwrap();
            srcs.push(src.to_string_lossy().into_owned());
            refs.push(ExperimentRef {
                url: out.to_string_lossy().into_owned(),
                n_cells,
                gene_map,
            });
        }
        (dir, srcs, Atlas::new(refs, 20, 1e4).unwrap())
    }

    /// The expected universe-space row of a dense cell, from the sources.
    ///
    /// ### Params
    ///
    /// * `atlas` - The atlas
    /// * `srcs` - Source stores
    /// * `cell` - Dense cell index
    ///
    /// ### Returns
    ///
    /// `(universe gene ids, raw counts)`.
    fn expected_row(atlas: &Atlas, srcs: &[String], cell: usize) -> (Vec<u32>, Vec<u32>) {
        let e = atlas.offsets.partition_point(|&o| o <= cell) - 1;
        let reader = ParallelSparseReader::new(&srcs[e]).unwrap();
        let csr = reader
            .read_cells_sparse::<u32>(&[cell - atlas.offsets[e]], &DataLayerReturn::Raw)
            .unwrap();
        let map = &atlas.entries[e].meta.gene_map;
        (
            csr.indices.iter().map(|&g| map[g as usize]).collect(),
            csr.data,
        )
    }

    #[test]
    fn test_atlas_read_across_experiments_unsorted_with_repeats() {
        let (_dir, srcs, atlas) = setup();
        let cells = [39, 0, 22, 23, 7, 39, 30, 22];
        let got = atlas
            .read_cells::<u32>(&cells, &DataLayerReturn::Raw)
            .unwrap();
        assert_eq!(got.shape, (cells.len(), 20));
        for (row, &c) in cells.iter().enumerate() {
            let span = got.indptr[row] as usize..got.indptr[row + 1] as usize;
            let (genes, counts) = expected_row(&atlas, &srcs, c);
            assert_eq!(got.indices[span.clone()], genes[..], "cell {c}");
            assert_eq!(got.data[span], counts[..], "cell {c}");
        }
    }

    #[test]
    fn test_atlas_trait_dims_and_chunks() {
        let (_dir, srcs, atlas) = setup();
        let dims = atlas.dims();
        assert_eq!((dims.total_cells, dims.total_genes), (40, 20));
        assert!(dims.cell_based && atlas.is_cell_based());
        assert_eq!(SingleCellReading::target_size(&atlas), Some(1e4));

        let cells = [24, 3, 39];
        let chunks = atlas.read_cells_parallel(&cells).unwrap();
        for (chunk, &c) in chunks.iter().zip(&cells) {
            let (genes, counts) = expected_row(&atlas, &srcs, c);
            let want = CsrCellChunk::from_data(&counts, &genes, c, 1e4, true);
            assert_eq!(chunk.indices, want.indices, "cell {c}");
            assert_eq!(chunk.data_norm, want.data_norm, "cell {c}");
            assert_eq!(chunk.library_size, want.library_size, "cell {c}");
            assert_eq!(chunk.original_index, c);
        }
    }

    #[test]
    fn test_atlas_rejects_bad_gene_map_and_range() {
        let bad = |gene_map: Vec<u32>| {
            Atlas::new(
                vec![ExperimentRef {
                    url: String::new(),
                    n_cells: 1,
                    gene_map,
                }],
                5,
                1e4,
            )
        };
        assert!(matches!(
            bad(vec![0, 2, 2]),
            Err(BxAtlasError::InvalidArgument(_))
        ));
        assert!(matches!(
            bad(vec![0, 5]),
            Err(BxAtlasError::InvalidArgument(_))
        ));

        let (_dir, _, atlas) = setup();
        let err = atlas.read_cells::<u32>(&[40], &DataLayerReturn::Raw);
        assert!(matches!(
            err,
            Err(BxAtlasError::CellOutOfRange { cell: 40, .. })
        ));
    }

    #[test]
    fn test_atlas_catalogue_mismatch() {
        let (_dir, _, atlas) = setup();
        let mut refs: Vec<ExperimentRef> = atlas.entries.iter().map(|e| e.meta.clone()).collect();
        refs[1].n_cells = 16;
        let atlas = Atlas::new(refs, 20, 1e4).unwrap();
        let err = atlas.read_cells::<u32>(&[30], &DataLayerReturn::Raw);
        assert!(matches!(err, Err(BxAtlasError::ManifestInvalid(_))));
    }

    /// Check universe gene chunks from the atlas against a materialised gene
    /// file. Genes outside the store must come back empty.
    ///
    /// ### Params
    ///
    /// * `atlas` - The atlas
    /// * `local` - Reader of the materialised gene file
    /// * `store_genes` - Universe id of every store gene, from [`materialise`]
    /// * `genes` - Universe gene ids to read
    fn check_gene_chunks(
        atlas: &Atlas,
        local: &ParallelSparseReader,
        store_genes: &[u32],
        genes: &[usize],
    ) {
        let got = atlas.read_gene_parallel(genes).unwrap();
        for (g, &u) in got.iter().zip(genes) {
            assert_eq!(g.original_index, u);
            let Ok(j) = store_genes.binary_search(&(u as u32)) else {
                assert_eq!(g.nnz, 0, "gene {u}");
                continue;
            };
            let w = &local.read_gene_parallel(&[j]).unwrap()[0];
            assert_eq!(g.nnz, w.nnz, "gene {u}");
            assert_eq!(g.indices, w.indices, "gene {u}");
            assert_eq!(g.data_raw.elem_size(), w.data_raw.elem_size());
            assert!(g.data_raw.iter().eq(w.data_raw.iter()));
            assert_eq!(g.data_norm, w.data_norm, "gene {u}");
        }
    }

    #[test]
    fn test_atlas_genes_match_materialised_gene_file() {
        let (dir, _, atlas) = setup();
        for cells in [(0..40).collect::<Vec<usize>>(), vec![35, 2, 24, 11, 0, 39]] {
            let out = dir.path().join(format!("local{}", cells.len()));
            let store_genes = materialise(&atlas, &cells, &out, None).unwrap();
            // no experiment measured genes 15, 17, 19
            let mut want_genes: Vec<u32> = (0..13).collect();
            want_genes.extend([14, 16, 18]);
            assert_eq!(store_genes, want_genes);

            let local = ParallelSparseReader::new(&out.join(GENES_FILE).to_string_lossy()).unwrap();
            let genes: Vec<usize> = store_genes.iter().rev().map(|&g| g as usize).collect();
            let local_genes: Vec<usize> = (0..store_genes.len()).rev().collect();
            let keep: IndexSet<u32> = cells.iter().map(|&c| c as u32).collect();
            for layer in [DataLayerReturn::Raw, DataLayerReturn::BothLayers] {
                let got = atlas
                    .read_genes::<u32>(&genes, Some(&keep), &layer)
                    .unwrap();
                let want = local
                    .read_genes_sparse::<u32>(&local_genes, None, &layer)
                    .unwrap();
                assert_eq!(got.shape, want.shape);
                assert_eq!(got.indptr, want.indptr);
                assert_eq!(got.indices, want.indices);
                assert_eq!(got.data, want.data);
                assert_eq!(got.data_2, want.data_2);
            }
        }
        let none = atlas
            .read_genes::<u32>(&[15, 17, 19], None, &DataLayerReturn::Raw)
            .unwrap();
        assert_eq!(none.shape, (40, 3));
        assert!(none.indices.is_empty());

        let out = dir.path().join("local40");
        let local = ParallelSparseReader::new(&out.join(GENES_FILE).to_string_lossy()).unwrap();
        let mut store_genes: Vec<u32> = (0..13).collect();
        store_genes.extend([14, 16, 18]);
        check_gene_chunks(
            &atlas,
            &local,
            &store_genes,
            &(0..20).rev().collect::<Vec<_>>(),
        );

        // consecutive blocks take the readahead, a jump drops it, the last
        // block is clipped
        for block in [0..6, 6..12, 2..8, 14..20] {
            let genes: Vec<usize> = block.collect();
            check_gene_chunks(&atlas, &local, &store_genes, &genes);
        }
    }

    #[test]
    fn test_materialise_round_trip() {
        let (dir, srcs, atlas) = setup();
        let cells: Vec<usize> = vec![35, 2, 24, 11, 0, 39];
        let out = dir.path().join("local");
        let store_genes = materialise(&atlas, &cells, &out, None).unwrap();
        let n_store = store_genes.len();

        // a budget of a few nnz forces many phases and must not change the bytes
        let tight = dir.path().join("tight");
        materialise(&atlas, &cells, &tight, Some(64)).unwrap();
        for f in [CELLS_FILE, GENES_FILE] {
            assert_eq!(
                fs::read(out.join(f)).unwrap(),
                fs::read(tight.join(f)).unwrap()
            );
        }

        let csr_reader =
            ParallelSparseReader::new(&out.join(CELLS_FILE).to_string_lossy()).unwrap();
        let got = csr_reader
            .read_cells_sparse::<u32>(&(0..cells.len()).collect::<Vec<_>>(), &DataLayerReturn::Raw)
            .unwrap();
        for (row, &c) in cells.iter().enumerate() {
            let span = got.indptr[row] as usize..got.indptr[row + 1] as usize;
            let (genes, counts) = expected_row(&atlas, &srcs, c);
            let universe: Vec<u32> = got.indices[span.clone()]
                .iter()
                .map(|&j| store_genes[j as usize])
                .collect();
            assert_eq!(universe, genes, "cell {c}");
            assert_eq!(got.data[span], counts[..], "cell {c}");
        }

        // the gene file is the transpose of the cell file
        let csc_reader =
            ParallelSparseReader::new(&out.join(GENES_FILE).to_string_lossy()).unwrap();
        let genes: Vec<usize> = (0..n_store).collect();
        let csc = csc_reader
            .read_genes_sparse::<u32>(&genes, None, &DataLayerReturn::Raw)
            .unwrap();
        assert_eq!(csc.shape, (cells.len(), n_store));
        assert_eq!(csc.data.len(), got.data.len());
        for g in 0..n_store as u32 {
            let span = csc.indptr[g as usize] as usize..csc.indptr[g as usize + 1] as usize;
            for (k, &cell) in csc.indices[span.clone()].iter().enumerate() {
                let r = cell as usize;
                let row = got.indptr[r] as usize..got.indptr[r + 1] as usize;
                let pos = got.indices[row.clone()].binary_search(&g).unwrap();
                assert_eq!(got.data[row.start + pos], csc.data[span.start + k]);
            }
        }
    }

    #[test]
    fn test_materialise_one_experiment_keeps_its_genes() {
        let (dir, srcs, atlas) = setup();
        let cells = [30, 23, 39];
        let out = dir.path().join("exp1_only");
        let store_genes = materialise(&atlas, &cells, &out, None).unwrap();
        assert_eq!(store_genes, (0..20).step_by(2).collect::<Vec<u32>>());

        let reader = ParallelSparseReader::new(&out.join(CELLS_FILE).to_string_lossy()).unwrap();
        let got = reader
            .read_cells_sparse::<u32>(&[0, 1, 2], &DataLayerReturn::Raw)
            .unwrap();
        assert_eq!(got.shape, (3, 10));
        for (row, &c) in cells.iter().enumerate() {
            let span = got.indptr[row] as usize..got.indptr[row + 1] as usize;
            let (genes, counts) = expected_row(&atlas, &srcs, c);
            let universe: Vec<u32> = got.indices[span.clone()]
                .iter()
                .map(|&j| store_genes[j as usize])
                .collect();
            assert_eq!(universe, genes, "cell {c}");
            assert_eq!(got.data[span], counts[..], "cell {c}");
        }

        let err = materialise(&atlas, &[3, 40], &dir.path().join("bad"), None);
        assert!(matches!(
            err,
            Err(BxAtlasError::CellOutOfRange { cell: 40, .. })
        ));
    }
}

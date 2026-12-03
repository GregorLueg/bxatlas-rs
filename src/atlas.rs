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
use crate::remote::{Experiment, csr_to_chunks, gather_rows, no_genes, to_sc};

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

    /// The reader of an experiment, opened and checked on first use.
    ///
    /// ### Params
    ///
    /// * `e` - Experiment position
    ///
    /// ### Returns
    ///
    /// The reader, or [`BxAtlasError::ManifestInvalid`] when the manifest
    /// disagrees with the catalogue on cells or genes.
    fn experiment(&self, e: usize) -> Result<&Experiment, BxAtlasError> {
        let entry = &self.entries[e];
        if let Some(exp) = entry.exp.get() {
            return Ok(exp);
        }
        let exp = Experiment::open(&entry.meta.url)?;
        let m = exp.manifest();
        let n_genes = m.measurement(RNA)?.n_genes;
        if m.n_cells != entry.meta.n_cells || n_genes != entry.meta.gene_map.len() {
            return Err(BxAtlasError::ManifestInvalid(format!(
                "{}: manifest has {} cells and {n_genes} genes, catalogue {} and {}",
                entry.meta.url,
                m.n_cells,
                entry.meta.n_cells,
                entry.meta.gene_map.len()
            )));
        }
        // a concurrent open may have won; keep whichever landed first
        let _ = entry.exp.set(exp);
        Ok(entry.exp.get().expect("set above"))
    }
}

/// Write cells of an atlas into a local bixverse store: `counts_cells.bin`
/// and its gene-major twin `counts_genes.bin`, over the universe genes.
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
/// `Ok(())` once both files are written.
pub fn materialise(
    atlas: &Atlas,
    cells: &[usize],
    out_dir: &Path,
    gene_file_mem_bytes: Option<usize>,
) -> Result<(), BxAtlasError> {
    let budget = gene_file_mem_bytes.unwrap_or(DEFAULT_GENE_FILE_MEM_BYTES);
    let max_nnz = (budget / GENE_FILE_BYTES_PER_NNZ).max(1);
    fs::create_dir_all(out_dir)?;
    let cell_path = out_dir.join(CELLS_FILE);
    let mut writer = CellGeneSparseWriter::new(
        &cell_path,
        true,
        cells.len(),
        atlas.n_genes,
        atlas.target_size,
    )?;
    for (b, batch) in cells.chunks(MATERIALISE_BATCH).enumerate() {
        let mut chunks = atlas.read_cells_parallel(batch)?;
        // the local store numbers its cells 0..cells.len()
        for (row, chunk) in chunks.iter_mut().enumerate() {
            chunk.original_index = b * MATERIALISE_BATCH + row;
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
    Ok(())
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

    fn read_gene_parallel(&self, _: &[usize]) -> Result<Vec<CscGeneChunk>, ScDataErrors> {
        no_genes()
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
        _: &[usize],
        _: Option<&IndexSet<u32>>,
        _: &DataLayerReturn,
    ) -> Result<CompressedSparseData2<T, f32>, ScDataErrors>
    where
        T: BixverseNumeric + FromPrimitive,
    {
        no_genes()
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
            ingest_store(&src.to_string_lossy(), &out, 5).unwrap();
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
        assert!(matches!(
            atlas.read_gene_parallel(&[0]),
            Err(ScDataErrors::ReaderModeMismatch { .. })
        ));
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

    #[test]
    fn test_materialise_round_trip() {
        let (dir, srcs, atlas) = setup();
        let cells: Vec<usize> = vec![35, 2, 24, 11, 0, 39];
        let out = dir.path().join("local");
        materialise(&atlas, &cells, &out, None).unwrap();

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
            assert_eq!(got.indices[span.clone()], genes[..], "cell {c}");
            assert_eq!(got.data[span], counts[..], "cell {c}");
        }

        // the gene file is the transpose of the cell file
        let csc_reader =
            ParallelSparseReader::new(&out.join(GENES_FILE).to_string_lossy()).unwrap();
        let genes: Vec<usize> = (0..20).collect();
        let csc = csc_reader
            .read_genes_sparse::<u32>(&genes, None, &DataLayerReturn::Raw)
            .unwrap();
        assert_eq!(csc.shape, (cells.len(), 20));
        assert_eq!(csc.data.len(), got.data.len());
        for g in 0..20u32 {
            let span = csc.indptr[g as usize] as usize..csc.indptr[g as usize + 1] as usize;
            for (k, &cell) in csc.indices[span.clone()].iter().enumerate() {
                let r = cell as usize;
                let row = got.indptr[r] as usize..got.indptr[r + 1] as usize;
                let pos = got.indices[row.clone()].binary_search(&g).unwrap();
                assert_eq!(got.data[row.start + pos], csc.data[span.start + k]);
            }
        }
    }
}

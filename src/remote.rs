//! Read cells of an experiment from object storage (or a local directory)
//! through range requests.
//!
//! Opening fetches `manifest.json` and nothing else. The first read that
//! touches a shard fetches its header and tail (two ranged GETs) and keeps the
//! chunk offsets. A read then fetches the chunks it needs, coalesced the way
//! `object_store` does by default (ranges less than 1 MiB apart become one
//! request, gap included), and decodes them with the bixverse codec. Every
//! request and the bytes it returned are counted, see [`IoStats`]. The API is
//! synchronous; a private tokio runtime drives the requests.

use bixverse_sc_data::prelude::*;
use bixverse_sc_data::store::chunk_index::CellChunkIndex;
use bixverse_sc_data::store::reader::StoreDims;
use bixverse_sc_data::store::v5::V5_HEADER_LEN;
use bytes::Bytes;
use futures::{StreamExt, TryStreamExt, stream};
use indexmap::IndexSet;
use num_traits::FromPrimitive;
use object_store::path::Path as ObjectPath;
use object_store::{OBJECT_STORE_COALESCE_DEFAULT, ObjectStore, ObjectStoreExt, coalesce_ranges};
use std::ops::Range;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};

use crate::errors::BxAtlasError;
use crate::ingest::RNA;
use crate::manifest::{MANIFEST_FILE, Manifest};

/// Shards fetched at the same time. Each shard request is itself split into
/// up to ten parallel range requests by `object_store`. Not tuned.
const SHARD_CONCURRENCY: usize = 16;

/// Requests made and bytes received by one [`Experiment`] since it was opened.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IoStats {
    /// Successful GET requests, the manifest included.
    pub requests: u64,
    /// Body bytes those requests returned, coalescing gaps included.
    pub bytes: u64,
}

/// An experiment opened for reading.
pub struct Experiment {
    /// Where the objects live.
    store: Arc<dyn ObjectStore>,
    /// Experiment root inside `store`.
    root: String,
    /// The parsed manifest.
    manifest: Manifest,
    /// Chunk offsets per shard of the `rna` measurement, filled on first use.
    shards: Vec<OnceLock<CellChunkIndex>>,
    /// Drives the requests behind the synchronous API.
    rt: tokio::runtime::Runtime,
    /// Successful GET requests so far.
    requests: AtomicU64,
    /// Body bytes received so far.
    bytes: AtomicU64,
}

impl Experiment {
    /// Open an experiment: fetch and validate its manifest.
    ///
    /// ### Params
    ///
    /// * `url` - `s3://bucket/prefix` (needs the `cloud` feature; credentials,
    ///   region and endpoint come from the usual `AWS_*` variables), or a local
    ///   directory, optionally as `file://`
    ///
    /// ### Returns
    ///
    /// The experiment, or an error for a missing or invalid manifest.
    pub fn open(url: &str) -> Result<Self, BxAtlasError> {
        let rt = tokio::runtime::Builder::new_multi_thread()
            .enable_all()
            .build()?;
        let (store, root) = store_for(url)?;
        let path = object_path(&root, MANIFEST_FILE)?;
        let bytes = rt.block_on(async { store.get(&path).await?.bytes().await })?;
        let manifest = Manifest::from_json(&bytes)?;
        let n_shards = manifest.measurement(RNA)?.shards.len();
        Ok(Self {
            store,
            root,
            manifest,
            shards: (0..n_shards).map(|_| OnceLock::new()).collect(),
            rt,
            requests: AtomicU64::new(1),
            bytes: AtomicU64::new(bytes.len() as u64),
        })
    }

    /// Requests and bytes so far.
    ///
    /// ### Returns
    ///
    /// The counts since [`Self::open`], the manifest fetch included.
    pub fn io_stats(&self) -> IoStats {
        IoStats {
            requests: self.requests.load(Ordering::Relaxed),
            bytes: self.bytes.load(Ordering::Relaxed),
        }
    }

    /// The manifest.
    ///
    /// ### Returns
    ///
    /// The manifest as fetched at open.
    pub fn manifest(&self) -> &Manifest {
        &self.manifest
    }

    /// Read cells into one CSR matrix.
    ///
    /// ### Params
    ///
    /// * `cells` - Global cell indices, in output row order; repeats allowed
    /// * `data_layer` - Which layer(s) to materialise
    ///
    /// ### Returns
    ///
    /// CSR of shape `(cells.len(), n_genes)`, raw counts in `data` (empty when
    /// not requested) and normalised counts in `data_2`. Errors on an index
    /// out of range, a missing shard, or a chunk that fails its checks.
    pub fn read_cells<T>(
        &self,
        cells: &[usize],
        data_layer: &DataLayerReturn,
    ) -> Result<CompressedSparseData2<T, f32>, BxAtlasError>
    where
        T: BixverseNumeric + FromPrimitive,
    {
        let ms = self.manifest.measurement(RNA)?;
        let cps = ms.cells_per_shard;
        if let Some(&cell) = cells.iter().find(|&&c| c >= self.manifest.n_cells) {
            return Err(BxAtlasError::CellOutOfRange {
                cell,
                n_cells: self.manifest.n_cells,
            });
        }

        // (shard, sorted unique local cells) for every shard touched
        let mut wanted: Vec<usize> = cells.to_vec();
        wanted.sort_unstable();
        wanted.dedup();
        let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
        for c in wanted {
            match groups.last_mut() {
                Some((s, locals)) if *s == c / cps => locals.push(c % cps),
                _ => groups.push((c / cps, vec![c % cps])),
            }
        }

        self.load_indices(groups.iter().map(|(s, _)| *s))?;
        let fetched: Vec<Vec<Bytes>> = self.rt.block_on(
            stream::iter(
                groups
                    .iter()
                    .map(|(s, locals)| self.fetch_chunks(*s, locals)),
            )
            .buffered(SHARD_CONCURRENCY)
            .try_collect(),
        )?;

        let parts = groups
            .iter()
            .zip(&fetched)
            .map(|((s, locals), bytes)| {
                let slices: Vec<&[u8]> = bytes.iter().map(Bytes::as_ref).collect();
                self.index(*s)
                    .decode_cells::<T>(locals, &slices, data_layer)
            })
            .collect::<Result<Vec<_>, _>>()?;

        Ok(gather_rows(cells, cps, &groups, &parts, ms.n_genes))
    }

    /// Fetch and parse the header and tail of every listed shard not yet
    /// loaded.
    ///
    /// ### Params
    ///
    /// * `shards` - Shard ids
    ///
    /// ### Returns
    ///
    /// `Ok(())` once all are loaded.
    fn load_indices(&self, shards: impl Iterator<Item = usize>) -> Result<(), BxAtlasError> {
        let missing: Vec<usize> = shards.filter(|&s| self.shards[s].get().is_none()).collect();
        let loaded: Vec<(usize, CellChunkIndex)> = self.rt.block_on(
            stream::iter(missing.into_iter().map(|s| self.fetch_index(s)))
                .buffer_unordered(SHARD_CONCURRENCY)
                .try_collect(),
        )?;
        for (s, index) in loaded {
            // a concurrent read may have won the race with the same index
            let _ = self.shards[s].set(index);
        }
        Ok(())
    }

    /// Fetch a shard's header and tail.
    ///
    /// Two requests rather than one `get_ranges`: that would coalesce the two
    /// ranges into the whole shard when the chunks between them are small.
    ///
    /// ### Params
    ///
    /// * `s` - Shard id
    ///
    /// ### Returns
    ///
    /// The shard id and its chunk index.
    async fn fetch_index(&self, s: usize) -> Result<(usize, CellChunkIndex), BxAtlasError> {
        let shard = &self.manifest.measurement(RNA)?.shards[s];
        let path = object_path(&self.root, &shard.path)?;
        let (head, tail) = futures::try_join!(
            self.counted_get_range(&path, 0..V5_HEADER_LEN as u64),
            self.counted_get_range(&path, shard.tail_start..shard.size),
        )?;
        Ok((
            s,
            CellChunkIndex::from_header_tail(&head, &tail, shard.tail_start)?,
        ))
    }

    /// Fetch the chunks of some cells of a loaded shard.
    ///
    /// ### Params
    ///
    /// * `s` - Shard id
    /// * `locals` - Cells within the shard
    ///
    /// ### Returns
    ///
    /// One buffer per cell, in the order of `locals`.
    async fn fetch_chunks(&self, s: usize, locals: &[usize]) -> Result<Vec<Bytes>, BxAtlasError> {
        let index = self.index(s);
        let ranges = locals
            .iter()
            .map(|&c| index.chunk_range(c))
            .collect::<Result<Vec<_>, _>>()?;
        let path = object_path(&self.root, &self.manifest.measurement(RNA)?.shards[s].path)?;
        Ok(coalesce_ranges(
            &ranges,
            |r| self.counted_get_range(&path, r),
            OBJECT_STORE_COALESCE_DEFAULT,
        )
        .await?)
    }

    /// Fetch one byte range and count it in [`Self::io_stats`].
    ///
    /// ### Params
    ///
    /// * `path` - Object
    /// * `range` - Byte range
    ///
    /// ### Returns
    ///
    /// The bytes.
    async fn counted_get_range(
        &self,
        path: &ObjectPath,
        range: Range<u64>,
    ) -> object_store::Result<Bytes> {
        let b = self.store.get_range(path, range).await?;
        self.requests.fetch_add(1, Ordering::Relaxed);
        self.bytes.fetch_add(b.len() as u64, Ordering::Relaxed);
        Ok(b)
    }

    /// The chunk index of a loaded shard.
    ///
    /// ### Params
    ///
    /// * `s` - Shard id, loaded by [`Self::load_indices`]
    ///
    /// ### Returns
    ///
    /// The index.
    fn index(&self, s: usize) -> &CellChunkIndex {
        self.shards[s].get().expect("shard index loaded before use")
    }
}

/// Copy decoded shard parts into one CSR matrix in the requested row order.
///
/// ### Params
///
/// * `cells` - Global cell indices, in output order
/// * `cps` - Cells per shard
/// * `groups` - `(shard, sorted local cells)` that `parts` were decoded from
/// * `parts` - One CSR per group, rows in the order of its local cells
/// * `n_genes` - Columns
///
/// ### Returns
///
/// The CSR.
fn gather_rows<T>(
    cells: &[usize],
    cps: usize,
    groups: &[(usize, Vec<usize>)],
    parts: &[CompressedSparseData2<T, f32>],
    n_genes: usize,
) -> CompressedSparseData2<T, f32>
where
    T: BixverseNumeric,
{
    let has_norm = parts.first().is_some_and(|p| p.data_2.is_some());
    let mut data = Vec::new();
    let mut data_2 = has_norm.then(Vec::new);
    let mut indices = Vec::new();
    let mut indptr = Vec::with_capacity(cells.len() + 1);
    indptr.push(0u32);
    for &c in cells {
        let g = groups
            .binary_search_by_key(&(c / cps), |(s, _)| *s)
            .expect("every requested shard has a group");
        let row = groups[g]
            .1
            .binary_search(&(c % cps))
            .expect("every requested cell has a row");
        let p = &parts[g];
        let span = p.indptr[row] as usize..p.indptr[row + 1] as usize;
        if !p.data.is_empty() {
            data.extend_from_slice(&p.data[span.clone()]);
        }
        if let (Some(out), Some(src)) = (data_2.as_mut(), p.data_2.as_ref()) {
            out.extend_from_slice(&src[span.clone()]);
        }
        indices.extend_from_slice(&p.indices[span]);
        indptr.push(indices.len() as u32);
    }
    CompressedSparseData2 {
        data,
        indices,
        indptr,
        cs_type: CompressedSparseFormat::Csr,
        data_2,
        shape: (cells.len(), n_genes),
    }
}

/// The object store and root for an experiment URL.
///
/// ### Params
///
/// * `url` - See [`Experiment::open`]
///
/// ### Returns
///
/// The store and the root path inside it.
fn store_for(url: &str) -> Result<(Arc<dyn ObjectStore>, String), BxAtlasError> {
    if let Some(rest) = url.strip_prefix("s3://") {
        let (bucket, prefix) = rest.split_once('/').unwrap_or((rest, ""));
        #[cfg(feature = "cloud")]
        {
            let store = object_store::aws::AmazonS3Builder::from_env()
                .with_bucket_name(bucket)
                .build()?;
            return Ok((Arc::new(store), prefix.trim_matches('/').to_string()));
        }
        #[cfg(not(feature = "cloud"))]
        {
            let _ = (bucket, prefix);
            return Err(BxAtlasError::InvalidArgument(
                "s3:// needs bxatlas built with the `cloud` feature".into(),
            ));
        }
    }
    let dir = url.strip_prefix("file://").unwrap_or(url);
    let store = object_store::local::LocalFileSystem::new_with_prefix(dir)?;
    Ok((Arc::new(store), String::new()))
}

/// Object path of a file below the experiment root.
///
/// ### Params
///
/// * `root` - Experiment root, empty for the store root
/// * `rel` - Path relative to the root
///
/// ### Returns
///
/// The path.
fn object_path(root: &str, rel: &str) -> Result<ObjectPath, BxAtlasError> {
    let full = if root.is_empty() {
        rel.to_string()
    } else {
        format!("{root}/{rel}")
    };
    ObjectPath::parse(full).map_err(|e| BxAtlasError::ObjectStore(e.into()))
}

////////////////////////////
// SingleCellReading impl //
////////////////////////////

/// Map a bxatlas error into the upstream error type at the trait boundary.
///
/// ### Params
///
/// * `e` - The error
///
/// ### Returns
///
/// The upstream error, unchanged when it was one.
fn to_sc(e: BxAtlasError) -> ScDataErrors {
    match e {
        BxAtlasError::ScData(e) => e,
        e => ScDataErrors::BinaryIo(std::io::Error::other(e)),
    }
}

/// The gene-major reads this cell-major backend cannot serve.
///
/// ### Returns
///
/// [`ScDataErrors::ReaderModeMismatch`].
fn no_genes<T>() -> Result<T, ScDataErrors> {
    Err(ScDataErrors::ReaderModeMismatch {
        actual: "cell-based",
        requested: "gene-based",
    })
}

impl SingleCellReading for Experiment {
    /// Read cells as chunks; the normalised layer is derived with the store's
    /// target size.
    fn read_cells_parallel(&self, indices: &[usize]) -> Result<Vec<CsrCellChunk>, ScDataErrors> {
        let csr = self
            .read_cells::<u32>(indices, &DataLayerReturn::Raw)
            .map_err(to_sc)?;
        let target = self.target_size().unwrap_or(0.0);
        Ok(indices
            .iter()
            .enumerate()
            .map(|(row, &cell)| {
                let span = csr.indptr[row] as usize..csr.indptr[row + 1] as usize;
                CsrCellChunk::from_data(
                    &csr.data[span.clone()],
                    &csr.indices[span],
                    cell,
                    target,
                    true,
                )
            })
            .collect())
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
            total_cells: self.manifest.n_cells,
            total_genes: self.manifest.measurement(RNA).map_or(0, |ms| ms.n_genes),
            cell_based: true,
        }
    }

    fn is_cell_based(&self) -> bool {
        true
    }

    fn target_size(&self) -> Option<f32> {
        self.manifest
            .measurement(RNA)
            .ok()
            .map(|ms| ms.target_size)
            .filter(|&t| t != 0.0)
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
    use std::fs;
    use std::path::Path;

    /// Build a source store and an experiment from it.
    ///
    /// ### Params
    ///
    /// * `n_cells` - Cells
    /// * `cps` - Cells per shard
    ///
    /// ### Returns
    ///
    /// The temp dir guard, the source path and the experiment directory.
    fn setup(n_cells: usize, cps: usize) -> (tempfile::TempDir, String, std::path::PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("src.bx");
        write_source(&src, n_cells, 13);
        let out = dir.path().join("exp");
        ingest_store(&src.to_string_lossy(), &out, cps).unwrap();
        (dir, src.to_string_lossy().into_owned(), out)
    }

    /// Assert a remote read equals the same read of the source store.
    ///
    /// ### Params
    ///
    /// * `src` - Source store
    /// * `exp` - Experiment directory
    /// * `cells` - Cells to read
    fn assert_same(src: &str, exp: &Path, cells: &[usize]) {
        let reader = ParallelSparseReader::new(src).unwrap();
        let e = Experiment::open(&exp.to_string_lossy()).unwrap();
        for layer in [DataLayerReturn::Raw, DataLayerReturn::BothLayers] {
            let want = reader.read_cells_sparse::<u32>(cells, &layer).unwrap();
            let got = e.read_cells::<u32>(cells, &layer).unwrap();
            assert_eq!(got.indptr, want.indptr);
            assert_eq!(got.indices, want.indices);
            assert_eq!(got.data, want.data);
            assert_eq!(got.data_2, want.data_2);
            assert_eq!(got.shape, want.shape);
        }
    }

    #[test]
    fn test_remote_round_trip_every_cell() {
        let (_d, src, exp) = setup(47, 10);
        assert_same(&src, &exp, &(0..47).collect::<Vec<_>>());
    }

    #[test]
    fn test_remote_subset_across_shards_unsorted_with_repeats() {
        let (_d, src, exp) = setup(47, 10);
        assert_same(&src, &exp, &[46, 9, 10, 0, 45, 10, 31, 9]);
    }

    #[test]
    fn test_remote_single_shard() {
        let (_d, src, exp) = setup(7, 100);
        assert_same(&src, &exp, &[6, 0, 3]);
    }

    #[test]
    fn test_remote_trait_dims_and_chunks() {
        let (_d, src, exp) = setup(23, 5);
        let e = Experiment::open(&exp.to_string_lossy()).unwrap();
        let reader = ParallelSparseReader::new(&src).unwrap();
        assert_eq!(SingleCellReading::dims(&e), reader.dims());
        let got = e.read_cells_parallel(&[22, 4]).unwrap();
        let want = reader.read_cells_parallel(&[22, 4]).unwrap();
        for (g, w) in got.iter().zip(&want) {
            assert_eq!(g.indices, w.indices);
            assert_eq!(
                g.data_raw.iter().collect::<Vec<_>>(),
                w.data_raw.iter().collect::<Vec<_>>()
            );
            assert_eq!(g.original_index, w.original_index);
        }
        assert!(matches!(
            e.read_gene_parallel(&[0]),
            Err(ScDataErrors::ReaderModeMismatch { .. })
        ));
    }

    #[test]
    fn test_remote_io_stats_count_every_request() {
        let (_d, _, exp) = setup(12, 5);
        let manifest_len = fs::metadata(exp.join(MANIFEST_FILE)).unwrap().len();
        let e = Experiment::open(&exp.to_string_lossy()).unwrap();
        assert_eq!(
            e.io_stats(),
            IoStats {
                requests: 1,
                bytes: manifest_len
            }
        );
        e.read_cells::<u32>(&[0], &DataLayerReturn::Raw).unwrap();
        let shard = &e.manifest().measurement(RNA).unwrap().shards[0];
        let chunk = e.index(0).chunk_range(0).unwrap();
        assert_eq!(
            e.io_stats(),
            IoStats {
                requests: 4,
                bytes: manifest_len
                    + V5_HEADER_LEN as u64
                    + (shard.size - shard.tail_start)
                    + (chunk.end - chunk.start)
            }
        );
    }

    #[test]
    fn test_remote_out_of_range() {
        let (_d, _, exp) = setup(12, 5);
        let e = Experiment::open(&exp.to_string_lossy()).unwrap();
        let err = e.read_cells::<u32>(&[12], &DataLayerReturn::Raw);
        assert!(matches!(
            err,
            Err(BxAtlasError::CellOutOfRange { cell: 12, .. })
        ));
    }

    #[test]
    fn test_remote_missing_shard() {
        let (_d, _, exp) = setup(12, 5);
        fs::remove_file(exp.join("ms/rna/cells/000001.bx")).unwrap();
        let e = Experiment::open(&exp.to_string_lossy()).unwrap();
        assert!(e.read_cells::<u32>(&[0], &DataLayerReturn::Raw).is_ok());
        let err = e.read_cells::<u32>(&[7], &DataLayerReturn::Raw);
        assert!(matches!(err, Err(BxAtlasError::ObjectStore(_))));
    }

    #[test]
    fn test_remote_corrupt_chunk() {
        let (_d, _, exp) = setup(12, 5);
        let path = exp.join("ms/rna/cells/000000.bx");
        let mut bytes = fs::read(&path).unwrap();
        // last byte of the first chunk's payload, inside the chunk region
        bytes[V5_HEADER_LEN + 20] ^= 0xff;
        fs::write(&path, bytes).unwrap();
        let e = Experiment::open(&exp.to_string_lossy()).unwrap();
        let err = e.read_cells::<u32>(&[0], &DataLayerReturn::Raw);
        assert!(matches!(err, Err(BxAtlasError::ScData(_))));
    }

    #[test]
    fn test_remote_truncated_tail() {
        let (_d, _, exp) = setup(12, 5);
        let path = exp.join("ms/rna/cells/000000.bx");
        let bytes = fs::read(&path).unwrap();
        fs::write(&path, &bytes[..bytes.len() - 1]).unwrap();
        let e = Experiment::open(&exp.to_string_lossy()).unwrap();
        assert!(e.read_cells::<u32>(&[0], &DataLayerReturn::Raw).is_err());
    }
}

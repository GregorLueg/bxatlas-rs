//! Data-driven cell order for ingest: cells of similar expression end up
//! next to each other, so a selection by cell type touches fewer shards.
//!
//! HVG and PCA are fitted on an evenly spaced subset, every cell is projected
//! and clustered with k-means, the centroids are chained into a 1D order and
//! cells are sorted by the rank of their centroid.

use bixverse_core::ml::clustering::k_means::k_means_clusters;
use bixverse_sc::errors::ScErrors;
use bixverse_sc::sc_processing::hvg::get_hvg_vst;
use bixverse_sc::sc_processing::pca::{SingleCellPcaParams, pca_on_sc_sparse_stats};
use bixverse_sc::sc_processing::utils_doublets::project_cell_chunks_with_stats;
use bixverse_sc_data::prelude::*;
use bixverse_sc_data::store::in_memory::{InMemoryCounts, read_cell_subset};
use faer::{Mat, MatRef};
use rayon::prelude::*;

use crate::errors::BxAtlasError;

/// Cells the HVG and PCA fit runs on.
const N_FIT_CELLS: usize = 50_000;

/// Highly variable genes the PCA runs on.
const N_HVG: usize = 2_000;

/// Principal components the cells are clustered on.
const N_PCS: usize = 30;

/// Principal components when the matrix has rank below [`N_PCS`].
const N_PCS_FALLBACK: usize = 10;

/// Default k-means centroids. Small k keeps the source order within each
/// cluster in long runs, so a sample-ordered source stays nearly sample-local
/// while cell types still gather (dejong 300k: `benchmarks/layout.py`).
const N_CLUSTERS: usize = 32;

/// Loess span of the VST trend, the bixverse default.
const LOESS_SPAN: f32 = 0.3;

/// Cells projected per batch.
const PROJECT_BATCH: usize = 10_000;

/// Order the cells of a store by expression.
///
/// ### Params
///
/// * `src` - A cell-based v5 store
/// * `n_clusters` - k-means centroids, `None` for [`N_CLUSTERS`] (at most
///   `n_cells`)
/// * `seed` - Seed for the PCA and k-means
///
/// ### Returns
///
/// Source cell of every output cell, a permutation of `0..n_cells`. Within a
/// cluster cells keep their source order.
pub fn auto_cell_order(
    src: &str,
    n_clusters: Option<usize>,
    seed: usize,
) -> Result<Vec<usize>, BxAtlasError> {
    let reader = ParallelSparseReader::new(src)?;
    let dims = reader.dims();
    let n = dims.total_cells;
    if !dims.cell_based || n == 0 {
        return Err(BxAtlasError::InvalidArgument(format!(
            "{src} is not a non-empty cell-based store"
        )));
    }
    let k = n_clusters.unwrap_or(N_CLUSTERS.min(n));
    if k == 0 || k > n {
        return Err(BxAtlasError::InvalidArgument(format!(
            "n_clusters must be in 1..={n}"
        )));
    }

    // evenly spaced, so every sample of a sample-ordered source is in the fit
    let n_fit = n.min(N_FIT_CELLS);
    let fit: Vec<usize> = (0..n_fit).map(|i| i * n / n_fit).collect();
    let subset = read_cell_subset(&reader, &fit)?;
    let counts = InMemoryCounts::from_sparse(&subset, reader.target_size())?;
    let local: Vec<usize> = (0..n_fit).collect();

    let hvg = get_hvg_vst(&counts.genes(), &local, LOESS_SPAN, None, 0)?;
    let mut genes: Vec<usize> = (0..dims.total_genes).collect();
    // NaN (genes without counts in the fit) rank last
    let key = |g: usize| -> f64 {
        let v = hvg.var_std[g];
        if v.is_nan() { f64::NEG_INFINITY } else { v }
    };
    genes.sort_by(|&a, &b| key(b).total_cmp(&key(a)));
    genes.truncate(N_HVG.min(genes.len()));
    genes.sort_unstable();

    let params = SingleCellPcaParams::default();
    let n_pcs = N_PCS.min(genes.len() - 1).min(n_fit - 1).max(1);
    let pca = |n_pcs| {
        pca_on_sc_sparse_stats(
            &counts.genes(),
            &local,
            &genes,
            n_pcs,
            &params,
            None,
            seed,
            0,
        )
    };
    // small or low-rank experiments: retry with fewer PCs
    let (_, loadings, _, means, sds) = match pca(n_pcs) {
        Err(ScErrors::PcaTooFewComponents { found, .. }) if n_pcs > N_PCS_FALLBACK => {
            pca(N_PCS_FALLBACK.min(found).max(1))?
        }
        res => res?,
    };

    let scores = project_all(&reader, &genes, &means, &sds, loadings.as_ref(), &params)?;
    let (centroids, assignment) =
        k_means_clusters(scores.as_ref(), "euclidean", k, None, seed, false)
            .map_err(|e| BxAtlasError::Clustering(e.to_string()))?;

    let rank = chain_centroids(centroids.as_ref());
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&c| rank[assignment[c]]);
    Ok(order)
}

/// Project every cell of a store onto the PCs of the fit.
///
/// ### Params
///
/// * `reader` - The store
/// * `genes` - The genes of the fit, ascending
/// * `means` - Gene means of the fit, one per entry of `genes`
/// * `sds` - Gene standard deviations of the fit, one per entry of `genes`
/// * `loadings` - Loadings, `genes.len()` x PCs
/// * `params` - The PCA parameters of the fit
///
/// ### Returns
///
/// Scores, cells x PCs.
fn project_all(
    reader: &ParallelSparseReader,
    genes: &[usize],
    means: &[f32],
    sds: &[f32],
    loadings: MatRef<'_, f32>,
    params: &SingleCellPcaParams,
) -> Result<Mat<f32>, BxAtlasError> {
    let n = reader.dims().total_cells;
    let mut pos = vec![u32::MAX; reader.dims().total_genes];
    for (p, &g) in genes.iter().enumerate() {
        pos[g] = p as u32;
    }

    let mut scores = Mat::<f32>::zeros(n, loadings.ncols());
    for start in (0..n).step_by(PROJECT_BATCH) {
        let idx: Vec<usize> = (start..(start + PROJECT_BATCH).min(n)).collect();
        // keep the fit genes only, renumbered to loadings rows; data_norm keeps
        // the full-cell library size the fit was normalised with
        let chunks: Vec<CsrCellChunk> = reader
            .read_cells_parallel(&idx)?
            .into_par_iter()
            .map(|mut cell| {
                let mut indices = Vec::new();
                let mut norm = Vec::new();
                let mut raw = Vec::new();
                for ((&g, &v), r) in cell
                    .indices
                    .iter()
                    .zip(&cell.data_norm)
                    .zip(cell.data_raw.iter())
                {
                    let p = pos[g as usize];
                    if p != u32::MAX {
                        indices.push(p);
                        norm.push(v);
                        raw.push(r);
                    }
                }
                cell.indices = indices;
                cell.data_norm = norm;
                cell.data_raw = RawCounts::U32(raw);
                cell
            })
            .collect();
        let batch = project_cell_chunks_with_stats(
            &chunks,
            means,
            sds,
            loadings,
            params.mean_center,
            params.normalise_variance,
        );
        scores
            .as_mut()
            .subrows_mut(start, idx.len())
            .copy_from(batch.as_ref());
    }
    Ok(scores)
}

/// Rank centroids along a greedy nearest-neighbour chain.
///
/// Starts at the centroid furthest from the centroid mean and steps to the
/// nearest unvisited one, so neighbouring ranks are similar clusters.
///
/// ### Params
///
/// * `centroids` - Centroids x dimensions
///
/// ### Returns
///
/// The rank of every centroid.
fn chain_centroids(centroids: MatRef<'_, f32>) -> Vec<usize> {
    let (k, d) = (centroids.nrows(), centroids.ncols());
    let dist = |a: usize, b: usize| -> f32 {
        (0..d)
            .map(|j| (centroids[(a, j)] - centroids[(b, j)]).powi(2))
            .sum()
    };
    let mean: Vec<f32> = (0..d)
        .map(|j| (0..k).map(|i| centroids[(i, j)]).sum::<f32>() / k as f32)
        .collect();
    let from_mean =
        |a: usize| -> f32 { (0..d).map(|j| (centroids[(a, j)] - mean[j]).powi(2)).sum() };

    let mut rank = vec![usize::MAX; k];
    let mut cur = (0..k)
        .max_by(|&a, &b| from_mean(a).total_cmp(&from_mean(b)))
        .expect("k > 0");
    for r in 0..k {
        rank[cur] = r;
        if let Some(next) = (0..k)
            .filter(|&c| rank[c] == usize::MAX)
            .min_by(|&a, &b| dist(cur, a).total_cmp(&dist(cur, b)))
        {
            cur = next;
        }
    }
    rank
}

///////////
// Tests //
///////////

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    /// Write 200 cells over 100 genes: even cells express genes 0..50, odd
    /// cells genes 50..100.
    ///
    /// ### Params
    ///
    /// * `path` - Where to write the store
    /// * `count` - Count of gene `g` in cell `c`
    fn write_two_populations(path: &Path, count: impl Fn(usize, u32) -> u32) {
        use bixverse_sc_data::store::writer::CellGeneSparseWriter;

        let mut w = CellGeneSparseWriter::new(path, true, 200, 100, 1e4).unwrap();
        for c in 0..200 {
            let base = if c % 2 == 0 { 0 } else { 50 };
            let genes: Vec<u32> = (base..base + 50).collect();
            let counts: Vec<u32> = genes.iter().map(|&g| count(c, g)).collect();
            w.write_cell_chunk(CsrCellChunk::from_data(&counts, &genes, c, 1e4, true))
                .unwrap();
        }
        w.finalise().unwrap();
    }

    /// Assert that `order` permutes 200 cells into the two populations, each
    /// in source order.
    ///
    /// ### Params
    ///
    /// * `order` - The cell order
    fn assert_grouped(order: &[usize]) {
        let mut sorted = order.to_vec();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..200).collect::<Vec<_>>());
        let parity: Vec<usize> = order.iter().map(|c| c % 2).collect();
        assert!(parity[..100].iter().all(|&p| p == parity[0]));
        assert!(parity[100..].iter().all(|&p| p != parity[0]));
        assert!(order[..100].is_sorted() && order[100..].is_sorted());
    }

    #[test]
    fn test_auto_cell_order_groups_populations() {
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("src.bx");
        write_two_populations(&src, |c, g| {
            1 + (xxhash_rust::xxh3::xxh3_64(&[c as u8, g as u8]) % 13) as u32
        });
        assert_grouped(&auto_cell_order(&src.to_string_lossy(), Some(2), 42).unwrap());
    }

    #[test]
    fn test_auto_cell_order_low_rank_falls_back() {
        // rank 26, below the 30 PCs asked for first
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("src.bx");
        write_two_populations(&src, |c, g| {
            1 + (c as u32 * 31 + g * 17 + c as u32 * g) % 13
        });
        assert_grouped(&auto_cell_order(&src.to_string_lossy(), Some(2), 42).unwrap());
    }

    #[test]
    fn test_chain_centroids_walks_a_line() {
        let xs = [0.0_f32, 5.0, 1.0, 4.0, 2.0];
        let c = Mat::from_fn(5, 1, |i, _| xs[i]);
        let rank = chain_centroids(c.as_ref());
        // furthest from the mean (2.4) is 5.0, then 4, 2, 1, 0
        assert_eq!(rank, [4, 0, 3, 1, 2]);
    }
}

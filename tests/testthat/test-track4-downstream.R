# =============================================================================
# tests/testthat/test-track4-downstream.R
# Pure-R tests for Track 4 Full-Atlas Downstream (C2, C4, C5, U2)
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "thresholds.R"))
  source(file.path(root, "tools", "pkg_skeleton", "R", "capability_registry.R"))
  source(file.path(root, "tools", "pkg_skeleton", "R", "sc_bpcells.R"))
})

test_that("C4 run_bpcells_markers computes exact markers on BPCells IterableMatrix", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("Seurat")
  set.seed(42)
  # 30 genes x 60 cells across 2 clear groups; genes 1-3 upregulated in grpB
  m <- matrix(rpois(30 * 60, lambda = 1), nrow = 30, ncol = 60)
  m[1:3, 31:60] <- m[1:3, 31:60] + 20L
  rownames(m) <- paste0("G", seq_len(30))
  colnames(m) <- paste0("C", seq_len(60))

  bp_dir <- tempfile("bp_c4_")
  on.exit(unlink(bp_dir, recursive = TRUE), add = TRUE)
  BPCells::write_matrix_dir(methods::as(m, "dgCMatrix"), dir = bp_dir, overwrite = TRUE)
  disk_m <- BPCells::open_matrix_dir(bp_dir)
  obj <- SeuratObject::CreateSeuratObject(counts = disk_m)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj$test_grp <- c(rep("grpA", 30), rep("grpB", 30))

  mk <- run_bpcells_markers(obj, group_by = "test_grp", layer = "data", min_log2fc = 0.5, max_padj = 0.05)
  expect_true(is.data.frame(mk))
  expect_true(nrow(mk) >= 3L)
  expect_true(all(c("G1", "G2", "G3") %in% mk$feature))
})

test_that("C5 sc_bpcells_pseudobulk aggregates counts directly from BPCells disk store", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("Seurat")
  m <- matrix(1L, nrow = 10, ncol = 12,
              dimnames = list(paste0("G", 1:10), paste0("C", 1:12)))
  bp_dir <- tempfile("bp_c5_")
  on.exit(unlink(bp_dir, recursive = TRUE), add = TRUE)
  BPCells::write_matrix_dir(methods::as(m, "dgCMatrix"), dir = bp_dir, overwrite = TRUE)
  obj <- SeuratObject::CreateSeuratObject(counts = BPCells::open_matrix_dir(bp_dir))
  obj$sample <- rep(c("S1", "S2"), each = 6)
  obj$cluster <- rep(c("T", "B"), times = 6)

  pb <- sc_bpcells_pseudobulk(obj, sample_col = "sample", cluster_col = "cluster")
  expect_equal(pb$n_groups, 4L)
  expect_equal(pb$n_cells, 12L)
  expect_equal(dim(pb$counts_mat), c(10L, 4L))
  expect_true(all(pb$counts_mat == 3))
  expect_equal(sum(pb$col_data$n_cells), 12L)
})

test_that("C2 run_fast_hnsw_leiden recovers separated clusters on PCA matrix", {
  skip_if_not_installed("RcppHNSW")
  skip_if_not_installed("igraph")
  set.seed(123)
  pca <- rbind(
    matrix(rnorm(40 * 10, mean = 0, sd = 0.3), nrow = 40, ncol = 10),
    matrix(rnorm(40 * 10, mean = 6, sd = 0.3), nrow = 40, ncol = 10)
  )
  rownames(pca) <- paste0("cell_", seq_len(80))
  res <- run_fast_hnsw_leiden(pca, k = 10L, resolution = 0.5)
  expect_equal(res$method, "hnsw_leiden")
  expect_equal(res$n_clusters, 2L)
  expect_equal(length(unique(res$clusters[1:40])), 1L)
  expect_equal(length(unique(res$clusters[41:80])), 1L)
  expect_false(identical(res$clusters[1], res$clusters[41]))
})

test_that("U2 ts_recommend_sc_backend routes small, large CPU, GPU, and sketch cleanly", {
  r_small <- ts_recommend_sc_backend(10000, available_ram_mb = 16000, has_bpcells = TRUE)
  expect_equal(r_small$backend, "in_memory")

  r_cpu <- ts_recommend_sc_backend(500000, available_ram_mb = 16000, has_bpcells = TRUE, has_gpu_worker = FALSE)
  expect_equal(r_cpu$backend, "bpcells_cpu")

  r_gpu <- ts_recommend_sc_backend(1000000, available_ram_mb = 16000, has_bpcells = TRUE, has_gpu_worker = TRUE)
  expect_equal(r_gpu$backend, "gpu_worker")

  r_sk <- ts_recommend_sc_backend(500000, available_ram_mb = 16000, has_bpcells = FALSE, has_gpu_worker = FALSE)
  expect_equal(r_sk$backend, "sketch")
})

test_that("C3 run_fast_cpu_umap computes multi-threaded fast_sgd UMAP embedding", {
  skip_if_not_installed("uwot")
  set.seed(123)
  pca_mat <- matrix(rnorm(40 * 10), nrow = 40, ncol = 10,
                    dimnames = list(paste0("Cell", 1:40), paste0("PC_", 1:10)))
  res <- run_fast_cpu_umap(pca_mat, n_neighbors = 10L, n_components = 2L,
                           n_threads = 2L, fast_sgd = TRUE, approx_pow = TRUE)
  expect_true(is.matrix(res$embedding))
  expect_equal(dim(res$embedding), c(40L, 2L))
  expect_equal(colnames(res$embedding), c("UMAP_1", "UMAP_2"))
  expect_equal(rownames(res$embedding), rownames(pca_mat))
  expect_equal(res$method, "uwot_fast_cpu")
})

test_that("U3 ts_sc_run_with_checkpoints supports resume and cooperative cancellation", {
  job_dir <- tempfile("u3_ckpt_")
  on.exit(unlink(job_dir, recursive = TRUE), add = TRUE)

  calls <- integer(0)
  fns <- list(
    pca = function(prev) {
      calls <<- c(calls, 1L)
      list(pcs = 1:3)
    },
    knn = function(prev) {
      calls <<- c(calls, 2L)
      ts_sc_checkpoint_cancel(job_dir)
      list(k = 15L)
    },
    umap = function(prev) {
      calls <<- c(calls, 3L)
      list(done = TRUE)
    }
  )

  run1 <- ts_sc_run_with_checkpoints(job_dir, fns, resume = TRUE)
  expect_equal(run1$status, "cancelled")
  expect_equal(run1$completed_stages, c("pca", "knn"))
  expect_equal(calls, c(1L, 2L))

  # Resume should skip pca & knn from .rds and only execute umap
  run2 <- ts_sc_run_with_checkpoints(job_dir, fns, resume = TRUE)
  expect_equal(run2$status, "completed")
  expect_equal(run2$completed_stages, c("pca", "knn", "umap"))
  expect_equal(calls, c(1L, 2L, 3L))
  expect_equal(ts_sc_checkpoint_status(job_dir)$status, "completed")
})

test_that("ts_import_h5ad_obsm imports obsm embeddings and aliases umap", {
  skip_if_not_installed("hdf5r")
  skip_if_not_installed("Seurat")
  h5_path <- tempfile(fileext = ".h5ad")
  on.exit(unlink(h5_path), add = TRUE)

  m <- methods::as(matrix(rpois(10 * 12, 2), nrow = 10, ncol = 12,
              dimnames = list(paste0("G", 1:10), paste0("C", 1:12))), "dgCMatrix")
  seu <- SeuratObject::CreateSeuratObject(counts = m)

  h <- hdf5r::H5File$new(h5_path, mode = "w")
  obsm <- h$create_group("obsm")
  obsm[["X_umap_after_harmony_RNA"]] <- matrix(rnorm(2 * 12), nrow = 2, ncol = 12)
  h$close_all()

  seu2 <- ts_import_h5ad_obsm(seu, h5_path)
  expect_true("umap_after_harmony_rna" %in% SeuratObject::Reductions(seu2))
  expect_true("umap" %in% SeuratObject::Reductions(seu2))
  expect_equal(dim(SeuratObject::Embeddings(seu2, "umap")), c(12L, 2L))
})

test_that("bpcells_fetch_gene_vector falls back to counts when data layer is empty", {
  skip_if_not_installed("Seurat")
  m <- methods::as(matrix(c(3, 0, 5, 1, 2, 0, 0, 4), nrow = 2, ncol = 4,
              dimnames = list(c("G1", "G2"), paste0("C", 1:4))), "dgCMatrix")
  seu <- SeuratObject::CreateSeuratObject(counts = m)
  vec <- suppressWarnings(bpcells_fetch_gene_vector(seu, "G1", layer = "data"))
  expect_length(vec, 4L)
  expect_equal(unname(vec), c(3, 5, 2, 0))
  expect_equal(names(vec), paste0("C", 1:4))
})

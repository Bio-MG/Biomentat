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

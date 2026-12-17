# =============================================================================
# test-sc-duckdb-query.R — F-07 DuckDB 2.0.1 & Lazy anndataR 1.4.0 Tests
# =============================================================================

if (!exists("ts_project_root", mode = "function")) {
  .h <- if (file.exists("tests/testthat/helper-source.R")) "tests/testthat/helper-source.R" else "helper-source.R"
  source(.h, local = FALSE)
}
if (!exists("ts_export_s3_store", mode = "function")) {
  source_project_file("tools/pkg_skeleton/R/io_helpers.R")
  source_project_file("tools/pkg_skeleton/R/sc_zarr_anndata_store.R")
}
if (!exists("ts_duckdb_available", mode = "function")) {
  source_project_file("tools/pkg_skeleton/R/sc_duckdb_query.R")
}

.f07_make_test_seurat <- function(n_cells = 18L, n_genes = 10L) {
  skip_if_not_installed("SeuratObject")
  set.seed(42L)
  counts <- matrix(
    stats::rpois(n_cells * n_genes, lambda = 5),
    nrow = n_genes, ncol = n_cells,
    dimnames = list(paste0("G", seq_len(n_genes)), paste0("C", seq_len(n_cells)))
  )
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu$seurat_clusters <- factor(rep(c("0", "1", "2"), length.out = n_cells))
  seu$condition <- rep(c("ctrl", "stim"), length.out = n_cells)
  seu
}

test_that("ts_duckdb_available() reports TRUE with duckdb 2.0.1 + DBI", {
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  expect_true(ts_duckdb_available())
})

test_that("ts_duckdb_query_parquet() supports column pruning, WHERE, GROUP BY, LIMIT, and guards", {
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  skip_if_not_installed("arrow")

  pq <- tempfile(fileext = ".parquet")
  on.exit(unlink(pq), add = TRUE)
  df <- data.frame(
    cell_id = paste0("cell_", seq_len(12L)),
    cluster = rep(c("A", "B", "C"), each = 4L),
    nCount_RNA = seq_len(12L) * 100,
    stringsAsFactors = FALSE
  )
  arrow::write_parquet(df, pq)

  # Column pruning + LIMIT
  sub_df <- ts_duckdb_query_parquet(pq, columns = c("cell_id", "cluster"), limit = 5L)
  expect_s3_class(sub_df, "data.frame")
  expect_identical(colnames(sub_df), c("cell_id", "cluster"))
  expect_equal(nrow(sub_df), 5L)

  # WHERE filter
  flt_df <- ts_duckdb_query_parquet(pq, columns = c("cell_id", "nCount_RNA"),
                                    where_col = "cluster", where_values = c("B", "C"))
  expect_equal(nrow(flt_df), 8L)

  # GROUP BY SQL pushdown
  grp_df <- ts_duckdb_query_parquet(pq, group_by = "cluster")
  expect_identical(colnames(grp_df), c("cluster", "n_cells"))
  expect_equal(sum(grp_df$n_cells), 12L)

  # Invalid column rejected before SQL execution
  expect_error(ts_duckdb_query_parquet(pq, columns = c("nonexistent_col")), "introuvable")
  expect_error(ts_duckdb_query_parquet(pq, where_col = "bad; DROP TABLE", where_values = "x"), "introuvable")
})

test_that("F-07 DuckDB summarize, S3 slice pushdown, and lazy anndataR work end-to-end", {
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  skip_if_not_installed("arrow")
  skip_if_not_installed("anndataR")

  seu <- .f07_make_test_seurat()
  out_dir <- tempfile("biomentat_f07_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  exp_res <- ts_export_s3_store(seu, out_dir = out_dir, format = "both", include_parquet = TRUE)
  expect_true(isTRUE(exp_res$ok))

  # Summarize obs on disk via DuckDB
  sum_res <- ts_duckdb_summarize_obs(out_dir, group_col = "seurat_clusters")
  expect_true(isTRUE(sum_res$ok))
  expect_identical(sum_res$backend, "duckdb")
  expect_equal(sum_res$n_cells, 18L)
  expect_true("seurat_clusters" %in% sum_res$columns)
  expect_true(is.data.frame(sum_res$group_counts))
  expect_equal(sum(sum_res$group_counts$n_cells), 18L)

  # Column-pruned ts_read_s3_slice()
  obs_slice <- ts_read_s3_slice(out_dir, what = "obs", columns = c("condition", "seurat_clusters"), limit = 6L)
  expect_equal(nrow(obs_slice), 6L)
  expect_true(all(c("condition", "seurat_clusters") %in% colnames(obs_slice)))

  # Lazy anndataR open on .h5ad and .zarr
  lz_h5 <- ts_anndata_open_lazy(exp_res$h5ad_path)
  expect_true(isTRUE(lz_h5$ok))
  expect_identical(lz_h5$format, "h5ad")
  expect_equal(lz_h5$n_obs, 18L)
  expect_equal(lz_h5$n_vars, 10L)

  lz_zr <- ts_anndata_open_lazy(exp_res$zarr_path)
  expect_true(isTRUE(lz_zr$ok))
  expect_identical(lz_zr$format, "zarr")
  expect_equal(lz_zr$n_obs, 18L)
  expect_equal(lz_zr$n_vars, 10L)

  # High-level ts_duckdb_query_s3_obs()
  q_res <- ts_duckdb_query_s3_obs(out_dir, columns = c("cell_id", "condition"),
                                  filter_col = "condition", filter_values = "stim", limit = 50L)
  expect_true(isTRUE(q_res$ok))
  expect_identical(q_res$backend, "duckdb")
  expect_equal(q_res$n_rows, 9L)
})

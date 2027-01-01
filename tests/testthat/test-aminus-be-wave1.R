# =============================================================================
# tests/testthat/test-aminus-be-wave1.R — AM-BE-02, AM-BE-08, AM-BE-14
# =============================================================================

local({
  root <- file.path(testthat::test_path(), "..", "..")
  for (f in c("sc_duckdb_query.R", "bulk_pca_glimma.R")) {
    src_file <- file.path(root, "tools", "pkg_skeleton", "R", f)
    if (file.exists(src_file)) source(src_file, local = FALSE)
  }
})

# =============================================================================
# AM-BE-02 — ts_anndata_info()
# =============================================================================

test_that("AM-BE-02 ts_anndata_info inspects list bundles, detects mismatches, and handles RDS", {
  req_fields <- c("format", "n_obs", "n_vars", "obs_cols", "var_cols",
                  "layers", "obsm_keys", "size_bytes", "estimated_ram_mb", "warnings")

  bundle <- list(
    X = matrix(0, nrow = 20L, ncol = 8L),
    obs = data.frame(cell_type = rep(c("T", "B"), 10L), donor = rep("D1", 20L)),
    var = data.frame(gene = paste0("G", seq_len(8L)), highly_variable = TRUE),
    obsm = list(X_pca = matrix(0, nrow = 20L, ncol = 4L), X_umap = matrix(0, nrow = 20L, ncol = 2L)),
    layers = list(counts = matrix(1, nrow = 20L, ncol = 8L), log1p = matrix(0.5, nrow = 20L, ncol = 8L)),
    uns = list(note = "mock")
  )

  info <- ts_anndata_info(bundle)
  expect_true(all(req_fields %in% names(info)))
  expect_true(isTRUE(info$ok))
  expect_equal(info$format, "list_bundle")
  expect_equal(info$n_obs, 20L)
  expect_equal(info$n_vars, 8L)
  expect_equal(info$obs_cols, c("cell_type", "donor"))
  expect_equal(info$var_cols, c("gene", "highly_variable"))
  expect_equal(sort(info$layers), c("counts", "log1p"))
  expect_equal(sort(info$obsm_keys), c("X_pca", "X_umap"))
  expect_true(is.finite(info$size_bytes) && info$size_bytes > 0)
  expect_true(is.finite(info$estimated_ram_mb) && info$estimated_ram_mb >= 0)
  expect_equal(length(info$warnings), 0L)

  # Dimension mismatch yields warning cleanly
  bad_bundle <- bundle
  bad_bundle$obs <- bad_bundle$obs[1:5, , drop = FALSE]
  bad_info <- ts_anndata_info(bad_bundle)
  expect_true(any(grepl("Dimension mismatch", bad_info$warnings)))

  # RDS file round-trip
  tmp_rds <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp_rds), add = TRUE)
  saveRDS(bundle, tmp_rds)
  rds_info <- ts_anndata_info(tmp_rds)
  expect_true(isTRUE(rds_info$ok))
  expect_equal(rds_info$format, "rds")
  expect_equal(rds_info$n_obs, 20L)
  expect_equal(rds_info$n_vars, 8L)
  expect_true(rds_info$size_bytes > 0)

  # Corrupt RDS fails gracefully without crashing
  tmp_bad_rds <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp_bad_rds), add = TRUE)
  writeLines("not an rds file", tmp_bad_rds)
  corrupt_info <- ts_anndata_info(tmp_bad_rds)
  expect_false(isTRUE(corrupt_info$ok))
  expect_equal(corrupt_info$format, "rds")
  expect_true(length(corrupt_info$warnings) >= 1L)
})

test_that("AM-BE-02 ts_anndata_info inspects mock Zarr dirs, Parquet, H5AD, and bad paths safely", {
  # Mock Zarr v2 directory
  zdir <- tempfile(pattern = "mock_store_", fileext = ".zarr")
  on.exit(unlink(zdir, recursive = TRUE), add = TRUE)
  dir.create(file.path(zdir, "X"), recursive = TRUE)
  dir.create(file.path(zdir, "obs", "cluster"), recursive = TRUE)
  dir.create(file.path(zdir, "var", "symbol"), recursive = TRUE)
  dir.create(file.path(zdir, "layers", "raw_counts"), recursive = TRUE)
  dir.create(file.path(zdir, "obsm", "X_umap"), recursive = TRUE)
  writeLines('{"zarr_format": 2}', file.path(zdir, ".zgroup"))
  writeLines('{"shape": [50, 12], "dtype": "<f8"}', file.path(zdir, "X", ".zarray"))
  writeLines('{"column-order": ["cluster", "donor"]}', file.path(zdir, "obs", ".zattrs"))
  writeLines('{"column-order": ["symbol"]}', file.path(zdir, "var", ".zattrs"))

  zinfo <- ts_anndata_info(zdir)
  expect_true(isTRUE(zinfo$ok))
  expect_equal(zinfo$format, "zarr")
  expect_equal(zinfo$layers, "raw_counts")
  expect_equal(zinfo$obsm_keys, "X_umap")
  expect_true(zinfo$size_bytes > 0)
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    expect_equal(zinfo$n_obs, 50L)
    expect_equal(zinfo$n_vars, 12L)
    expect_equal(zinfo$obs_cols, c("cluster", "donor"))
    expect_equal(zinfo$var_cols, "symbol")
  }

  # Missing path, invalid input, unsupported extension, truncated h5ad
  miss <- ts_anndata_info(file.path(tempdir(), "does_not_exist_12345.h5ad"))
  expect_false(isTRUE(miss$ok))
  expect_equal(miss$format, "missing")
  expect_true(length(miss$warnings) >= 1L)

  inv <- ts_anndata_info(12345)
  expect_false(isTRUE(inv$ok))
  expect_equal(inv$format, "invalid")

  tmp_txt <- tempfile(fileext = ".txt")
  on.exit(unlink(tmp_txt), add = TRUE)
  writeLines("hello", tmp_txt)
  unsup <- ts_anndata_info(tmp_txt)
  expect_equal(unsup$format, "txt")
  expect_true(length(unsup$warnings) >= 1L)

  tmp_h5 <- tempfile(fileext = ".h5ad")
  on.exit(unlink(tmp_h5), add = TRUE)
  writeLines("not hdf5", tmp_h5)
  h5info <- ts_anndata_info(tmp_h5)
  expect_equal(h5info$format, "h5ad")
  expect_true(h5info$size_bytes > 0)
  expect_true(length(h5info$warnings) >= 1L)

  # Optional Parquet metadata check when arrow is installed
  if (requireNamespace("arrow", quietly = TRUE)) {
    tmp_pq <- tempfile(fileext = ".parquet")
    on.exit(unlink(tmp_pq), add = TRUE)
    arrow::write_parquet(data.frame(cell_id = paste0("C", 1:15), cluster = rep(c("A", "B", "C"), 5)), tmp_pq)
    pinfo <- ts_anndata_info(tmp_pq)
    expect_true(isTRUE(pinfo$ok))
    expect_equal(pinfo$format, "parquet")
    expect_equal(pinfo$n_obs, 15L)
    expect_equal(pinfo$obs_cols, c("cell_id", "cluster"))
  }
})

# =============================================================================
# AM-BE-08 — ts_bulk_pca2go() & ts_plot_bulk_pca2go()
# =============================================================================

test_that("AM-BE-08 ts_bulk_pca2go identifies enriched positive and negative PC pole terms", {
  genes <- paste0("G", seq_len(100L))
  set.seed(12L)
  loadings <- stats::rnorm(100L, mean = 0, sd = 0.05)
  names(loadings) <- genes
  # Strong positive pole: G1..G10
  loadings[1:10] <- seq(0.45, 0.27, length.out = 10L)
  # Strong negative pole: G11..G20
  loadings[11:20] <- seq(-0.45, -0.27, length.out = 10L)

  gene_sets <- list(
    PosPath = paste0("G", 1:10),
    NegPath = paste0("G", 11:20),
    MixedNoise = paste0("G", seq(21L, 40L, by = 2L))
  )

  res <- ts_bulk_pca2go(loadings, gene_sets = gene_sets, pc = 1L, top_n = 12L, min_overlap = 2L)
  expect_s3_class(res, "ts_bulk_pca2go")
  expect_equal(res$pc, 1L)
  expect_equal(length(res$pos_genes), 12L)
  expect_equal(length(res$neg_genes), 12L)
  expect_equal(res$pos_enrichment$term[1L], "PosPath")
  expect_equal(res$pos_enrichment$overlap[1L], 10L)
  expect_true(res$pos_enrichment$padj[1L] < 1e-6)
  expect_equal(res$neg_enrichment$term[1L], "NegPath")
  expect_equal(res$neg_enrichment$overlap[1L], 10L)
  expect_true(res$neg_enrichment$padj[1L] < 1e-6)

  # Exact hypergeometric p-value check
  expected_p <- stats::phyper(q = 10L - 1L, m = 10L, n = 90L, k = 12L, lower.tail = FALSE)
  expect_equal(res$pos_enrichment$p_value[1L], expected_p, tolerance = 1e-12)

  # Accepts prcomp and matrix inputs cleanly
  mat <- matrix(stats::rnorm(100L * 6L), nrow = 100L, ncol = 6L, dimnames = list(genes, paste0("S", 1:6)))
  pca_obj <- stats::prcomp(t(mat), center = TRUE, scale. = FALSE)
  res_prcomp <- ts_bulk_pca2go(pca_obj, gene_sets = gene_sets, pc = 2L, top_n = 20L, min_overlap = 2L)
  expect_equal(res_prcomp$pc, 2L)

  res_mat <- ts_bulk_pca2go(pca_obj$rotation, gene_sets = gene_sets, pc = 2L, top_n = 20L, min_overlap = 2L)
  expect_identical(res_prcomp$pos_enrichment, res_mat$pos_enrichment)

  # Plot returns ggplot for both populated and empty enrichment results
  skip_if_not_installed("ggplot2")
  p <- ts_plot_bulk_pca2go(res, top_terms = 5L)
  expect_s3_class(p, "ggplot")

  empty_res <- ts_bulk_pca2go(loadings, gene_sets = list(Tiny = c("G99")), top_n = 5L, min_overlap = 3L)
  p_empty <- ts_plot_bulk_pca2go(empty_res)
  expect_s3_class(p_empty, "ggplot")

  # Validation errors
  expect_error(ts_bulk_pca2go(pca_obj, gene_sets, pc = 99L), class = "bulk_pca_glimma_error")
  expect_error(ts_bulk_pca2go(loadings, list(c("G1", "G2"))), class = "bulk_pca_glimma_error")
  expect_error(ts_bulk_pca2go(unname(loadings), gene_sets), class = "bulk_pca_glimma_error")
})

# =============================================================================
# AM-BE-14 — ts_bulk_snp_swap_matrix() & ts_plot_bulk_snp_heatmap()
# =============================================================================

test_that("AM-BE-14 ts_bulk_snp_swap_matrix flags unexpected duplicates and mismatched expected pairs", {
  set.seed(55L)
  n_snps <- 60L
  s1 <- stats::runif(n_snps, 0, 1)
  s2 <- stats::runif(n_snps, 0, 1)
  s3 <- stats::runif(n_snps, 0, 1)
  s1_dup <- pmin(1, pmax(0, s1 + stats::rnorm(n_snps, 0, 0.03))) # matches s1 (unexpected swap!)
  s2_rep <- pmin(1, pmax(0, s2 + stats::rnorm(n_snps, 0, 0.03))) # expected replicate of s2
  s3_bad <- stats::runif(n_snps, 0, 1)                           # expected match to s3, actually swapped!

  beta_mat <- cbind(S1 = s1, S1_SWP = s1_dup, S2 = s2, S2_REP = s2_rep, S3 = s3, S3_BAD = s3_bad)
  beta_mat[1, 1] <- NA_real_
  beta_mat[2, 3] <- NA_real_

  exp_df <- data.frame(a = c("S2", "S3"), b = c("S2_REP", "S3_BAD"), stringsAsFactors = FALSE)
  res <- ts_bulk_snp_swap_matrix(beta_mat, pair_thresh = 0.85, expected_pairs = exp_df)

  expect_s3_class(res, "ts_bulk_snp_swap")
  expect_equal(dim(res$cor_mat), c(6L, 6L))
  expect_equal(unname(diag(res$cor_mat)), rep(1, 6L))
  expect_equal(res$n_flagged, 2L)
  expect_true("unexpected_high_cor" %in% res$flagged_pairs$reason)
  expect_true("expected_pair_mismatch" %in% res$flagged_pairs$reason)

  # S2/S2_REP matched as expected, so must NOT be flagged
  pair_strs <- paste(res$flagged_pairs$sample_a, res$flagged_pairs$sample_b, sep = ":")
  expect_false("S2:S2_REP" %in% pair_strs)
  expect_true("S1:S1_SWP" %in% pair_strs)
  expect_true("S3:S3_BAD" %in% pair_strs)

  # List form of expected_pairs produces identical result
  res_ls <- ts_bulk_snp_swap_matrix(
    beta_mat,
    pair_thresh = 0.85,
    expected_pairs = list(c("S2_REP", "S2"), c("S3", "S3_BAD"))
  )
  expect_equal(res_ls$n_flagged, res$n_flagged)

  # Heatmap plot with and without flagged pairs
  skip_if_not_installed("ggplot2")
  p <- ts_plot_bulk_snp_heatmap(res, title = "Cohort SNP QC")
  expect_s3_class(p, "ggplot")

  clean_mat <- cbind(A = s1, B = s2, C = s3)
  res_clean <- ts_bulk_snp_swap_matrix(clean_mat, pair_thresh = 0.85)
  expect_equal(res_clean$n_flagged, 0L)
  p_clean <- ts_plot_bulk_snp_heatmap(res_clean)
  expect_s3_class(p_clean, "ggplot")

  # Validation errors
  expect_error(ts_bulk_snp_swap_matrix(beta_mat, pair_thresh = 1.5), class = "bulk_pca_glimma_error")
  expect_error(ts_bulk_snp_swap_matrix(matrix(1:4, nrow = 4, ncol = 1)), class = "bulk_pca_glimma_error")
  expect_error(ts_bulk_snp_swap_matrix(beta_mat, expected_pairs = list(c("only_one"))), class = "bulk_pca_glimma_error")
})

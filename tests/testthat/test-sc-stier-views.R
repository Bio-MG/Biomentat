# =============================================================================
# tests/testthat/test-sc-stier-views.R — Wave 1 SC-01,03,04,06,08
# =============================================================================

local({
  src_file <- file.path(testthat::test_path(), "..", "..", "tools", "pkg_skeleton", "R", "sc_stier_views.R")
  if (file.exists(src_file)) source(src_file, local = FALSE)
})

make_sc_fixture <- function(seed = 99L) {
  set.seed(seed)
  n_genes <- 60L
  n_cells <- 40L
  counts <- matrix(stats::rpois(n_genes * n_cells, lambda = 2), nrow = n_genes, ncol = n_cells)
  rownames(counts) <- paste0("Gene", seq_len(n_genes))
  colnames(counts) <- paste0("Cell", seq_len(n_cells))
  # Make two dominant genes and two co-expressed markers.
  counts[1L, ] <- counts[1L, ] + 40L
  counts[2L, ] <- counts[2L, ] + 25L
  counts[3L, 1:20] <- counts[3L, 1:20] + 18L
  counts[4L, 10:30] <- counts[4L, 10:30] + 16L

  coords <- data.frame(
    x = stats::rnorm(n_cells),
    y = stats::rnorm(n_cells),
    stringsAsFactors = FALSE
  )
  da <- data.frame(
    logFC = c(stats::rnorm(15, 1.8, 0.4), stats::rnorm(15, -1.5, 0.4), stats::rnorm(15, 0.1, 0.3)),
    SpatialFDR = c(rep(0.02, 10), rep(0.4, 5), rep(0.03, 10), rep(0.5, 5), rep(0.6, 15)),
    cell_type = rep(c("CD8_T", "Macrophage", "Bcell"), each = 15L),
    stringsAsFactors = FALSE
  )
  list(counts = counts, coords = coords, da = da)
}

testthat::test_that("SC-01 ts_sc_blend_plot builds blend scatter, 2D legend and co-expr stats", {
  fx <- make_sc_fixture()
  res <- ts_sc_blend_plot(fx$coords, fx$counts, gene_a = "Gene3", gene_b = "Gene4", grid_n = 7L)
  testthat::expect_s3_class(res$blend_plot, "ggplot")
  testthat::expect_s3_class(res$legend_plot, "ggplot")
  testthat::expect_true(all(c("pearson_r", "pct_double_pos", "pct_double_neg") %in% names(res$stats)))
  testthat::expect_true(res$stats$pct_double_pos > 0)
})

testthat::test_that("SC-03 ts_sc_highest_expr_genes identifies dominant genes", {
  fx <- make_sc_fixture()
  he <- ts_sc_highest_expr_genes(fx$counts, n_top = 10L)
  testthat::expect_equal(nrow(he$summary), 10L)
  testthat::expect_equal(he$summary$gene[1L], "Gene1")
  testthat::expect_equal(he$summary$gene[2L], "Gene2")
  p <- ts_plot_sc_highest_expr_genes(he)
  testthat::expect_s3_class(p, "ggplot")
})

testthat::test_that("SC-04 ts_sc_variable_features flags top HVGs and plots diagnostic", {
  fx <- make_sc_fixture()
  vf <- ts_sc_variable_features(fx$counts, n_features = 12L)
  testthat::expect_equal(nrow(vf), nrow(fx$counts))
  testthat::expect_equal(sum(vf$is_hvg), 12L)
  p <- ts_plot_sc_variable_features(vf, label_top = 5L)
  testthat::expect_s3_class(p, "ggplot")
})

testthat::test_that("SC-06 ts_plot_sc_elbow works with prcomp and numeric sdev vector", {
  fx <- make_sc_fixture()
  pca <- stats::prcomp(t(fx$counts), center = TRUE, scale. = FALSE)
  p1 <- ts_plot_sc_elbow(pca, ndims = 15L, active_pcs = 6L, metric = "sdev")
  p2 <- ts_plot_sc_elbow(pca$sdev, ndims = 12L, active_pcs = 5L, metric = "var_pct")
  testthat::expect_s3_class(p1, "ggplot")
  testthat::expect_s3_class(p2, "ggplot")
})

testthat::test_that("SC-08 ts_plot_sc_milo_beeswarm renders enriched, depleted and NS groups", {
  fx <- make_sc_fixture()
  p <- ts_plot_sc_milo_beeswarm(fx$da, group_col = "cell_type", alpha = 0.1)
  testthat::expect_s3_class(p, "ggplot")
  testthat::expect_error(ts_plot_sc_milo_beeswarm(data.frame()), class = "sc_stier_views_error")
})

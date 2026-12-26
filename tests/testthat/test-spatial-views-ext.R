# =============================================================================
# tests/testthat/test-spatial-views-ext.R — Wave 1 AM-SP-06,08,10,13,14,16
# =============================================================================

local({
  src_file <- file.path(testthat::test_path(), "..", "..", "tools", "pkg_skeleton", "R", "spatial_views_ext.R")
  if (file.exists(src_file)) source(src_file, local = FALSE)
})

make_spatial_fixture <- function(seed = 123L) {
  set.seed(seed)
  n <- 36L
  coords <- data.frame(
    x = stats::runif(n, 0, 100),
    y = stats::runif(n, 0, 100),
    cell_type = factor(rep(c("Tumor", "Tcell", "Stromal"), each = 12L)),
    sample_id = factor(rep(c("SliceA", "SliceB"), times = 18L)),
    stringsAsFactors = FALSE
  )
  # Cluster Tumor spots together to create real proximity enrichment.
  coords$x[coords$cell_type == "Tumor"] <- stats::rnorm(12L, 25, 6)
  coords$y[coords$cell_type == "Tumor"] <- stats::rnorm(12L, 25, 6)
  coords$x[coords$cell_type == "Tcell"] <- stats::rnorm(12L, 75, 8)
  coords$y[coords$cell_type == "Tcell"] <- stats::rnorm(12L, 75, 8)

  expr <- matrix(stats::rpois(10L * n, lambda = 4), nrow = 10L, ncol = n)
  rownames(expr) <- paste0("Gene", seq_len(10L))
  colnames(expr) <- paste0("Spot", seq_len(n))
  expr[1:3, coords$cell_type == "Tumor"] <- expr[1:3, coords$cell_type == "Tumor"] + 15
  list(coords = coords, expr = expr)
}

testthat::test_that("AM-SP-06 ts_plot_spatial_voronoi renders discrete and continuous views", {
  fx <- make_spatial_fixture()
  p1 <- ts_plot_spatial_voronoi(fx$coords, fill_col = "cell_type", grid_res = 35L)
  testthat::expect_s3_class(p1, "ggplot")
  fx$coords$score <- as.numeric(fx$expr[1L, ])
  p2 <- ts_plot_spatial_voronoi(fx$coords, fill_col = "score", grid_res = 35L, show_points = FALSE)
  testthat::expect_s3_class(p2, "ggplot")
})

testthat::test_that("AM-SP-08 ts_spatial_proximity_enrichment detects clustered Tumor pairs", {
  fx <- make_spatial_fixture()
  prox <- ts_spatial_proximity_enrichment(fx$coords, label_col = "cell_type", k = 4L, n_perm = 60L, seed = 7L)
  testthat::expect_true(all(c("pair", "obs", "exp", "enrich_log2", "z_score", "fdr") %in% names(prox)))
  tt <- prox[prox$pair == "Tumor--Tumor", , drop = FALSE]
  testthat::expect_equal(nrow(tt), 1L)
  testthat::expect_true(tt$enrich_log2 > 0)
  p <- ts_plot_spatial_proximity(prox, top_n = 10L)
  testthat::expect_s3_class(p, "ggplot")
})

testthat::test_that("AM-SP-10 ts_plot_spatial_hexbin renders with optional facet", {
  fx <- make_spatial_fixture()
  p1 <- ts_plot_spatial_hexbin(fx$coords, bins = 12L)
  p2 <- ts_plot_spatial_hexbin(fx$coords, bins = 12L, facet_col = "sample_id")
  testthat::expect_s3_class(p1, "ggplot")
  testthat::expect_s3_class(p2, "ggplot")
})

testthat::test_that("AM-SP-13 ts_plot_spatial_multi_grid handles discrete and numeric values", {
  fx <- make_spatial_fixture()
  fx$coords$g1 <- as.numeric(fx$expr[1L, ])
  p1 <- ts_plot_spatial_multi_grid(fx$coords, value_col = "cell_type", sample_col = "sample_id")
  p2 <- ts_plot_spatial_multi_grid(fx$coords, value_col = "g1", sample_col = "sample_id", ncol = 2L)
  testthat::expect_s3_class(p1, "ggplot")
  testthat::expect_s3_class(p2, "ggplot")
})

testthat::test_that("AM-SP-14 ts_spatial_composite_score supports z_score, pca, sparsity, mean", {
  fx <- make_spatial_fixture()
  genes <- c("Gene1", "Gene2", "Gene3", "MissingGene")
  for (m in c("z_score", "pca", "sparsity", "mean")) {
    sc <- ts_spatial_composite_score(fx$expr, genes = genes, method = m)
    testthat::expect_equal(length(sc$scores), ncol(fx$expr))
    testthat::expect_equal(sc$genes_missing, "MissingGene")
    testthat::expect_true(all(is.finite(sc$scores)))
    p <- ts_plot_spatial_composite_score(fx$coords, sc)
    testthat::expect_s3_class(p, "ggplot")
  }
})

testthat::test_that("AM-SP-16 ts_spatial_check_spe validates good and bad inputs", {
  fx <- make_spatial_fixture()
  ok_res <- ts_spatial_check_spe(fx$coords, expr_mat = fx$expr, col_data = fx$coords)
  testthat::expect_true(ok_res$valid)
  testthat::expect_equal(ok_res$n_errors, 0L)

  bad_res <- ts_spatial_check_spe(fx$coords, expr_mat = fx$expr[, 1:5])
  testthat::expect_false(bad_res$valid)
  testthat::expect_true(bad_res$n_errors >= 1L)
})

# =============================================================================
# tests/testthat/test-sc-stier-ext.R — SC-02, SC-05, SC-07, SC-15
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "sc_stier_ext.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "sc_stier_ext.R")
  )
  src_file <- candidates[file.exists(candidates)][1L]
  if (!is.na(src_file) && nzchar(src_file)) source(src_file, local = FALSE)
})

make_sc_ext_fixture <- function(seed = 42L) {
  set.seed(seed)
  n_genes <- 30L
  n_cells <- 60L
  expr <- matrix(stats::rpois(n_genes * n_cells, lambda = 4) + 0.0, nrow = n_genes, ncol = n_cells)
  rownames(expr) <- paste0("Gene", seq_len(n_genes))
  colnames(expr) <- paste0("Cell", seq_len(n_cells))

  clusters <- rep(c("Tcell", "Bcell", "Mono"), each = 20L)
  expr[1L, clusters == "Tcell"] <- expr[1L, clusters == "Tcell"] + 15
  expr[2L, clusters == "Bcell"] <- expr[2L, clusters == "Bcell"] + 12

  loadings <- matrix(stats::rnorm(n_genes * 4L), nrow = n_genes, ncol = 4L)
  rownames(loadings) <- rownames(expr)
  colnames(loadings) <- paste0("PC", seq_len(4L))
  loadings[1L, 1L] <- 3.5
  loadings[2L, 1L] <- -3.2

  coords <- data.frame(
    x = c(stats::rnorm(20L, 0, 0.5), stats::rnorm(20L, 5, 0.5), stats::rnorm(20L, -5, 0.5)),
    y = c(stats::rnorm(20L, 0, 0.5), stats::rnorm(20L, 4, 0.5), stats::rnorm(20L, -4, 0.5)),
    cluster = clusters,
    stringsAsFactors = FALSE
  )
  list(expr = expr, clusters = clusters, loadings = loadings, coords = coords)
}

testthat::test_that("SC-02 ts_plot_sc_tracks builds faceted area strips and respects max_cells", {
  fx <- make_sc_ext_fixture()
  p <- ts_plot_sc_tracks(fx$expr, genes = c("Gene1", "Gene2", "Gene3"), clusters = fx$clusters, max_cells = 30L)
  testthat::expect_s3_class(p, "ggplot")
  testthat::expect_equal(length(unique(p$data$cell_idx)), 30L)
  testthat::expect_equal(levels(p$data$gene), c("Gene1", "Gene2", "Gene3"))

  testthat::expect_error(
    ts_plot_sc_tracks(fx$expr, genes = c("MissingGene"), clusters = fx$clusters),
    class = "sc_stier_ext_error"
  )
  testthat::expect_error(
    ts_plot_sc_tracks(fx$expr, genes = c("Gene1"), clusters = fx$clusters[-1L]),
    class = "sc_stier_ext_error"
  )
})

testthat::test_that("SC-05 ts_plot_sc_dim_heatmap selects top pos/neg driver genes per PC", {
  fx <- make_sc_ext_fixture()
  p <- ts_plot_sc_dim_heatmap(fx$loadings, dims = 1:2, n_genes = 5L)
  testthat::expect_s3_class(p, "ggplot")
  testthat::expect_true(all(c("Gene1", "Gene2") %in% as.character(p$data$gene)))
  testthat::expect_equal(levels(p$data$dim), c("PC1", "PC2"))

  p_chr <- ts_plot_sc_dim_heatmap(fx$loadings, dims = c("PC1", "PC3"), n_genes = 4L)
  testthat::expect_s3_class(p_chr, "ggplot")
  testthat::expect_equal(levels(p_chr$data$dim), c("PC1", "PC3"))

  testthat::expect_error(
    ts_plot_sc_dim_heatmap(fx$loadings, dims = 99L),
    class = "sc_stier_ext_error"
  )
})

testthat::test_that("SC-07 ts_plot_sc_cell_scatter computes Pearson r and supports log_transform", {
  fx <- make_sc_ext_fixture()
  p_raw <- ts_plot_sc_cell_scatter(fx$expr, id_a = "Cell1", id_b = "Cell2", log_transform = FALSE)
  testthat::expect_s3_class(p_raw, "ggplot")
  testthat::expect_match(p_raw$labels$subtitle, "Pearson r =")

  p_log <- ts_plot_sc_cell_scatter(fx$expr, id_a = "Cell1", id_b = "Cell2", log_transform = TRUE)
  testthat::expect_s3_class(p_log, "ggplot")
  testthat::expect_match(p_log$labels$subtitle, "log1p")

  p_self <- ts_plot_sc_cell_scatter(fx$expr, id_a = "Cell1", id_b = "Cell1")
  testthat::expect_match(p_self$labels$subtitle, "1.000")

  testthat::expect_error(
    ts_plot_sc_cell_scatter(fx$expr, id_a = "Nope", id_b = "Cell2"),
    class = "sc_stier_ext_error"
  )
})

testthat::test_that("SC-15 ts_theme_dark returns a dark ggplot theme", {
  th <- ts_theme_dark(base_size = 12)
  testthat::expect_s3_class(th, "theme")
  testthat::expect_equal(th$plot.background$fill, "#0F172A")
  testthat::expect_equal(th$panel.background$fill, "#0F172A")
  testthat::expect_error(ts_theme_dark(base_size = -1), class = "sc_stier_ext_error")
})

testthat::test_that("SC-15 ts_sc_label_centroids computes median centroids per group", {
  fx <- make_sc_ext_fixture()
  cents <- ts_sc_label_centroids(fx$coords, group_col = "cluster", x_col = "x", y_col = "y")
  testthat::expect_s3_class(cents, "data.frame")
  testthat::expect_equal(names(cents), c("cluster", "x", "y", "n"))
  testthat::expect_equal(nrow(cents), 3L)
  testthat::expect_equal(cents$n, c(20L, 20L, 20L))

  exp_med_x <- stats::median(fx$coords$x[fx$coords$cluster == "Bcell"])
  testthat::expect_equal(cents$x[cents$cluster == "Bcell"], exp_med_x)

  testthat::expect_error(
    ts_sc_label_centroids(fx$coords, group_col = "missing_col"),
    class = "sc_stier_ext_error"
  )
})

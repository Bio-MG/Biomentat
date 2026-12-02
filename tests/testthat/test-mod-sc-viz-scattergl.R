# =============================================================================
# test-mod-sc-viz-scattergl.R -- W6 (I1) : direct Plotly scattergl helper for
# large interactive SC embeddings (> 2000 cells) in modules/sc/mod_sc_viz.R
# =============================================================================

.SG_FILE <- "modules/sc/mod_sc_viz.R"

.sg_src <- function() {
  paste(readLines(file.path(ts_project_root(), .SG_FILE), warn = FALSE, encoding = "UTF-8"),
        collapse = "\n")
}

# Extract top-level helper into an isolated environment (never pollutes globalenv()).
.sg_load_helper <- function() {
  env <- new.env(parent = baseenv())
  env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
  exprs <- parse(file = file.path(ts_project_root(), .SG_FILE), encoding = "UTF-8")
  for (e in exprs) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        identical(as.character(e[[2]]), ".sc_viz_plotly_scattergl")) {
      return(eval(e[[3]], envir = env))
    }
  }
  NULL
}

test_that("mod_sc_viz.R wires .sc_viz_plotly_scattergl for > 2000 cells while keeping ggplot2 export", {
  src <- .sg_src()
  expect_match(src, ".sc_viz_plotly_scattergl <- function(", fixed = TRUE)
  expect_match(src, 'type = "scattergl"', fixed = TRUE)
  expect_match(src, 'mode = "markers"', fixed = TRUE)
  expect_match(src, 'ncol(obj) > 2000L && type %in% c("dim", "feature")', fixed = TRUE)
  # Existing ggplot2 static export path remains intact
  expect_match(src, "output$export_plot <- downloadHandler(", fixed = TRUE)
  expect_match(src, "build_sc_viz_plot(global_data$sc_obj", fixed = TRUE)
})

test_that(".sc_viz_plotly_scattergl builds a scattergl plotly object for categorical coloring", {
  skip_if_not_installed("plotly")
  fn <- .sg_load_helper()
  expect_true(is.function(fn))

  set.seed(42L)
  n <- 60L
  x <- stats::rnorm(n)
  y <- stats::rnorm(n)
  groups <- rep(c("ClusterA", "ClusterB", "ClusterC"), length.out = n)
  cells <- paste0("cell_", seq_len(n))

  p <- fn(
    x = x, y = y, color_vals = groups,
    is_continuous = FALSE, color_label = "seurat_clusters",
    palette = "manual",
    manual_colors = c(ClusterA = "#E41A1C", ClusterB = "#377EB8", ClusterC = "#4DAF4A"),
    pt_size = 0.8, title = "UMAP — seurat_clusters",
    xlab = "UMAP_1", ylab = "UMAP_2", cell_ids = cells
  )

  expect_s3_class(p, "plotly")
  built <- suppressWarnings(plotly::plotly_build(p))
  traces <- built$x$data
  expect_true(length(traces) >= 3L)
  expect_true(all(vapply(traces, function(tr) identical(tr$type, "scattergl"), logical(1))))
  expect_true(all(vapply(traces, function(tr) identical(tr$mode, "markers"), logical(1))))
  expect_true(all(vapply(traces, function(tr) length(tr$hoverinfo) > 0L && all(tr$hoverinfo == "text"), logical(1))))
  expect_true(all(vapply(traces, function(tr) length(tr$text) > 0L, logical(1))))
  expect_true(isTRUE(built$x$layout$showlegend))
  title_val <- if (is.list(built$x$layout$title)) built$x$layout$title$text else built$x$layout$title
  expect_match(title_val, "UMAP")
})

test_that(".sc_viz_plotly_scattergl handles single-group and NA categorical values", {
  skip_if_not_installed("plotly")
  fn <- .sg_load_helper()

  p_one <- fn(
    x = c(1, 2, 3), y = c(4, 5, 6),
    color_vals = c("OnlyCluster", "OnlyCluster", "OnlyCluster"),
    is_continuous = FALSE, color_label = "grp", title = "Single"
  )
  expect_s3_class(p_one, "plotly")
  b_one <- suppressWarnings(plotly::plotly_build(p_one))
  expect_true(all(vapply(b_one$x$data, function(tr) identical(tr$type, "scattergl"), logical(1))))

  p_na <- fn(
    x = c(1, 2, 3), y = c(4, 5, 6),
    color_vals = c("A", NA_character_, "B"),
    is_continuous = FALSE, color_label = "grp", title = "WithNA"
  )
  expect_s3_class(p_na, "plotly")
  b_na <- suppressWarnings(plotly::plotly_build(p_na))
  expect_true(all(vapply(b_na$x$data, function(tr) identical(tr$type, "scattergl"), logical(1))))
})

test_that(".sc_viz_plotly_scattergl builds a scattergl plotly object for continuous coloring", {
  skip_if_not_installed("plotly")
  fn <- .sg_load_helper()
  expect_true(is.function(fn))

  set.seed(123L)
  n <- 50L
  x <- stats::rnorm(n)
  y <- stats::rnorm(n)
  expr <- stats::runif(n, 0, 5)

  p <- fn(
    x = x, y = y, color_vals = expr,
    is_continuous = TRUE, color_label = "CD3D",
    palette = "viridis", pt_size = 0.6, title = "CD3D",
    xlab = "UMAP_1", ylab = "UMAP_2", cell_ids = paste0("c", seq_len(n))
  )

  expect_s3_class(p, "plotly")
  built <- suppressWarnings(plotly::plotly_build(p))
  traces <- built$x$data
  expect_length(traces, 1L)
  expect_identical(traces[[1]]$type, "scattergl")
  expect_identical(traces[[1]]$mode, "markers")
  expect_true(length(traces[[1]]$hoverinfo) > 0L && all(traces[[1]]$hoverinfo == "text"))
  expect_length(traces[[1]]$text, n)
  expect_true(isTRUE(traces[[1]]$marker$showscale))
  expect_false(isTRUE(built$x$layout$showlegend))
  title_val <- if (is.list(built$x$layout$title)) built$x$layout$title$text else built$x$layout$title
  expect_identical(title_val, "CD3D")

  # Manual continuous gradient
  p_man <- fn(
    x = x, y = y, color_vals = expr,
    is_continuous = TRUE, color_label = "CD3D",
    palette = "manual",
    manual_gradient = list(low = "#2166AC", high = "#B2182B"),
    title = "CD3D manual"
  )
  expect_s3_class(p_man, "plotly")
  b_man <- suppressWarnings(plotly::plotly_build(p_man))
  expect_identical(b_man$x$data[[1]]$type, "scattergl")
  expect_true(is.list(b_man$x$data[[1]]$marker$colorscale))
})

test_that(".sc_viz_plotly_scattergl handles empty input and does not pollute globalenv()", {
  skip_if_not_installed("plotly")
  before <- sort(ls(globalenv(), all.names = TRUE))

  fn <- .sg_load_helper()
  p_empty <- fn(numeric(0), numeric(0), character(0))
  expect_s3_class(p_empty, "plotly")

  p_cat <- fn(c(0, 1), c(1, 0), c("A", "B"), is_continuous = FALSE, title = "Cat")
  p_con <- fn(c(0, 1), c(1, 0), c(0.1, 2.5), is_continuous = TRUE, title = "Con")
  suppressWarnings(plotly::plotly_build(p_cat))
  suppressWarnings(plotly::plotly_build(p_con))

  after <- sort(ls(globalenv(), all.names = TRUE))
  expect_identical(after, before)
})

test_that("no new i18n keys (.tr / i18n$t) in .sc_viz_plotly_scattergl", {
  src <- .sg_src()
  blk <- regmatches(
    src,
    regexpr("(?s)\\.sc_viz_plotly_scattergl <- function.*?\\r?\\n\\}\\r?\\n", src, perl = TRUE)
  )
  expect_length(blk, 1L)
  expect_false(grepl("\\.tr\\(|i18n\\$t\\(", blk))
})

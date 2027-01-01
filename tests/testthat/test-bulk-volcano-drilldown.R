# =============================================================================
# tests/testthat/test-bulk-volcano-drilldown.R — F-02 Volcano Replicate Drilldown
# =============================================================================

.vd_root <- ts_project_root()
suppressPackageStartupMessages(library(ggplot2))
source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/defaults.R")
source_project_file("tools/pkg_skeleton/R/palettes.R")
source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/bulk_helpers.R")

.vd_make_fixture <- function() {
  set.seed(123)
  samples <- paste0("S", seq_len(9))
  vst <- matrix(rnorm(5 * 9, mean = 8, sd = 0.6), nrow = 5, ncol = 9,
                dimnames = list(c("TP53", "EGFR", "MYC", "CD3D", "GAPDH"), samples))
  vst["TP53", 1:3] <- vst["TP53", 1:3] + 2.5
  vst["TP53", 4:6] <- vst["TP53", 4:6] - 1.5
  meta <- data.frame(
    sample    = samples,
    condition = rep(c("Tumor", "Normal", "Treated"), each = 3),
    batch     = rep(c("B1", "B2", "B3"), times = 3),
    stringsAsFactors = FALSE
  )
  rownames(meta) <- samples
  de <- data.frame(
    gene           = c("TP53", "EGFR", "MYC", "CD3D", "GAPDH"),
    log2FoldChange = c(2.4, -1.8, 0.9, 0.2, -0.1),
    padj           = c(1e-8, 2e-4, 0.03, 0.45, 0.88),
    baseMean       = c(512.3, 301.1, 180.5, 95.0, 1200.4),
    stringsAsFactors = FALSE
  )
  list(vst = vst, meta = meta, de = de)
}

test_that("summarize_volcano_replicate_stats computes per-group summary for valid gene", {
  fx <- .vd_make_fixture()
  res <- summarize_volcano_replicate_stats(fx$vst, fx$meta, "TP53", group_col = "condition")
  expect_type(res, "list")
  expect_identical(res$gene, "TP53")
  expect_identical(res$group_col, "condition")
  expect_equal(nrow(res$samples_df), 9L)
  expect_equal(nrow(res$summary_df), 3L)
  expect_true(all(c("Tumor", "Normal", "Treated") %in% res$summary_df$group))
  expect_true(all(res$summary_df$n == 3L))
})

test_that("summarize_volcano_replicate_stats resolves sample column and returns NULL on missing gene", {
  fx <- .vd_make_fixture()
  meta_no_rn <- fx$meta
  rownames(meta_no_rn) <- NULL
  res <- summarize_volcano_replicate_stats(fx$vst, meta_no_rn, "EGFR", group_col = NULL)
  expect_type(res, "list")
  expect_identical(res$group_col, "condition")
  expect_equal(nrow(res$samples_df), 9L)

  expect_null(summarize_volcano_replicate_stats(fx$vst, fx$meta, "NOT_A_GENE"))
  expect_null(summarize_volcano_replicate_stats(NULL, fx$meta, "TP53"))
  expect_null(summarize_volcano_replicate_stats(fx$vst, fx$meta, ""))
})

test_that("plot_volcano_replicate_drilldown builds ggplot with subtitle and handles missing gene", {
  fx <- .vd_make_fixture()
  p <- plot_volcano_replicate_drilldown(
    fx$vst, fx$meta, "TP53",
    group_col = "condition",
    de_row = fx$de[1L, , drop = FALSE],
    theme_choice = "bw"
  )
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$title, "TP53")
  expect_match(p$labels$subtitle, "log2FC = 2.40")
  expect_match(p$labels$subtitle, "padj = 1.00e-08")

  p_miss <- plot_volcano_replicate_drilldown(fx$vst, fx$meta, "MISSING_GENE")
  expect_s3_class(p_miss, "ggplot")
})

test_that("plot_volcano_bulk exposes neg_log10_padj for nearPoints click drilldown", {
  fx <- .vd_make_fixture()
  p <- plot_volcano_bulk(fx$de, lfc_thresh = 1, padj_thresh = 0.05)
  expect_s3_class(p, "ggplot")
  expect_true("neg_log10_padj" %in% names(p$data))
  expect_true(all(is.finite(p$data$neg_log10_padj)))
})

test_that("F-02 UI and server wiring are present in mod_bulk_de_ui.R and mod_bulk_de_viz.R", {
  ui_txt <- paste(readLines(file.path(.vd_root, "modules/bulk_de/mod_bulk_de_ui.R"), warn = FALSE), collapse = "\n")
  vz_txt <- paste(readLines(file.path(.vd_root, "modules/bulk_de/mod_bulk_de_viz.R"), warn = FALSE), collapse = "\n")

  expect_match(ui_txt, "volcano_drilldown_gene")
  expect_match(ui_txt, "volcano_drilldown_card")
  expect_match(vz_txt, "volcano_click")
  expect_match(vz_txt, "plot_volcano_drilldown")
  expect_match(vz_txt, "volcano_drilldown_pin")
  expect_match(vz_txt, "summarize_volcano_replicate_stats")
  expect_match(vz_txt, "volcano_drilldown_style")
  expect_match(vz_txt, "dl_volcano_drilldown_png")
  expect_match(vz_txt, "dl_volcano_drilldown_csv")
})

test_that("A-PM-01 tracks n_missing, handles n < 2 honestly, and supports style = 'bar'", {
  fx <- .vd_make_fixture()
  vst_na <- fx$vst
  vst_na["TP53", 4:5] <- NA_real_  # Normal has n=1, n_missing=2
  vst_na["TP53", 7:9] <- NA_real_  # Treated has n=0, n_missing=3

  st <- summarize_volcano_replicate_stats(vst_na, fx$meta, "TP53", group_col = "condition")
  expect_true("n_missing" %in% names(st$summary_df))
  expect_equal(st$summary_df$n_missing[st$summary_df$group == "Tumor"], 0L)
  expect_equal(st$summary_df$n_missing[st$summary_df$group == "Normal"], 2L)
  expect_equal(st$summary_df$n[st$summary_df$group == "Normal"], 1L)
  expect_true(is.na(st$summary_df$sd[st$summary_df$group == "Normal"]))
  expect_equal(st$summary_df$n[st$summary_df$group == "Treated"], 0L)
  expect_equal(st$summary_df$n_missing[st$summary_df$group == "Treated"], 3L)
  expect_true(is.na(st$summary_df$mean[st$summary_df$group == "Treated"]))

  p_bar <- plot_volcano_replicate_drilldown(
    vst_na, fx$meta, "TP53",
    group_col = "condition",
    de_row = fx$de[1L, , drop = FALSE],
    style = "bar",
    y_label = "Log2 Intensity"
  )
  expect_s3_class(p_bar, "ggplot")
  layer_classes <- vapply(p_bar$layers, function(l) class(l$geom)[1L], character(1))
  expect_true("GeomCol" %in% layer_classes)
  expect_true("GeomErrorbar" %in% layer_classes)
  expect_identical(p_bar$labels$y, "Log2 Intensity")
  expect_match(p_bar$labels$caption, "5 NA")
  expect_match(p_bar$labels$caption, "n < 2")
})

test_that("A-BE-06 supports style = 'box' and deterministic style = 'beeswarm' with median crossbars", {
  fx <- .vd_make_fixture()
  p_box <- plot_volcano_replicate_drilldown(
    fx$vst, fx$meta, "TP53", group_col = "condition", style = "box"
  )
  expect_s3_class(p_box, "ggplot")
  box_layers <- vapply(p_box$layers, function(l) class(l$geom)[1L], character(1))
  expect_true("GeomBoxplot" %in% box_layers)
  expect_false("GeomViolin" %in% box_layers)

  p_bee1 <- plot_volcano_replicate_drilldown(
    fx$vst, fx$meta, "TP53", group_col = "condition", style = "beeswarm"
  )
  p_bee2 <- plot_volcano_replicate_drilldown(
    fx$vst, fx$meta, "TP53", group_col = "condition", style = "beeswarm"
  )
  expect_s3_class(p_bee1, "ggplot")
  bee_layers <- vapply(p_bee1$layers, function(l) class(l$geom)[1L], character(1))
  expect_true("GeomSegment" %in% bee_layers)
  expect_true("GeomPoint" %in% bee_layers)
  expect_identical(p_bee1$data$x_num, p_bee2$data$x_num)
})

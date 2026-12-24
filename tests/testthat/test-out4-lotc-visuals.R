# ==============================================================================
# test-out4-lotc-visuals.R — OUT-4 Lot C (#7, #8, #17)
# Pure ASCII guard file (CONVENTIONS C7).
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/raincloud_ridgeline.R")
source_project_file("tools/pkg_skeleton/R/cross_omics_flow_chord.R")
source_project_file("tools/pkg_skeleton/R/effect_size_narrated.R")

test_that("OUT-4 Lot C #7: ts_raincloud_plot builds single & faceted ggplot and renders PNG", {
  set.seed(1L)
  df_single <- data.frame(
    value = c(rnorm(25, 0, 1), rnorm(25, 2, 0.8), rnorm(25, -1, 1.2)),
    group = rep(c("Ctrl", "Treated", "KO"), each = 25),
    stringsAsFactors = FALSE
  )
  p1 <- ts_raincloud_plot(df_single, value_col = "value", group_col = "group",
                          title = "Single Raincloud")
  expect_s3_class(p1, "ggplot")

  out_png1 <- tempfile(fileext = ".png")
  on.exit(unlink(out_png1), add = TRUE)
  ggplot2::ggsave(out_png1, plot = p1, width = 6, height = 4, dpi = 100)
  expect_true(file.exists(out_png1))
  expect_gt(file.info(out_png1)$size, 1000)

  df_multi <- rbind(
    transform(df_single, gene = "GENE1"),
    transform(df_single, value = value * 1.5 + 0.5, gene = "GENE2")
  )
  p2 <- ts_raincloud_plot(df_multi, value_col = "value", group_col = "group",
                          feature_col = "gene", title = "Faceted Raincloud")
  expect_s3_class(p2, "ggplot")
  expect_s3_class(p2$facet, "FacetWrap")

  out_png2 <- tempfile(fileext = ".png")
  on.exit(unlink(out_png2), add = TRUE)
  ggplot2::ggsave(out_png2, plot = p2, width = 7, height = 4, dpi = 100)
  expect_gt(file.info(out_png2)$size, 1000)

  expect_error(ts_raincloud_plot(df_single, value_col = "missing_col"))
})

test_that("OUT-4 Lot C #7: ts_ridgeline_plot builds ggplot and renders PNG", {
  skip_if_not_installed("ggridges")
  set.seed(2L)
  df <- data.frame(
    value = c(rnorm(30, 0, 1), rnorm(30, 1.5, 0.7), rnorm(30, -0.8, 1.1)),
    group = rep(c("A", "B", "C"), each = 30),
    stringsAsFactors = FALSE
  )
  p <- ts_ridgeline_plot(df, value_col = "value", group_col = "group",
                         title = "Ridgeline Test", quantile_lines = TRUE)
  expect_s3_class(p, "ggplot")

  out_png <- tempfile(fileext = ".png")
  on.exit(unlink(out_png), add = TRUE)
  ggplot2::ggsave(out_png, plot = p, width = 6, height = 4, dpi = 100)
  expect_true(file.exists(out_png))
  expect_gt(file.info(out_png)$size, 1000)
})

test_that("OUT-4 Lot C #8: ts_cross_omics_pathway_alluvial supports 2-axis and 3-axis", {
  skip_if_not_installed("ggalluvial")
  flow_df <- data.frame(
    source = c("Bulk", "Bulk", "SC", "SC", "Spatial"),
    pathway = c("Inflammation", "Cell Cycle", "Inflammation", "Metabolism", "Metabolism"),
    regulator = c("STAT1", "E2F1", "STAT1", "PPARA", "PPARA"),
    weight = c(10, 6, 8, 5, 7),
    stringsAsFactors = FALSE
  )

  p2 <- ts_cross_omics_pathway_alluvial(
    flow_df, axis1 = "source", axis2 = "pathway", weight_col = "weight",
    title = "2-Axis Alluvial"
  )
  expect_s3_class(p2, "ggplot")

  p3 <- ts_cross_omics_pathway_alluvial(
    flow_df, axis1 = "source", axis2 = "pathway", axis3 = "regulator",
    weight_col = "weight", title = "3-Axis Alluvial"
  )
  expect_s3_class(p3, "ggplot")

  out_png <- tempfile(fileext = ".png")
  on.exit(unlink(out_png), add = TRUE)
  ggplot2::ggsave(out_png, plot = p3, width = 7, height = 4.5, dpi = 100)
  expect_true(file.exists(out_png))
  expect_gt(file.info(out_png)$size, 1000)
})

test_that("OUT-4 Lot C #8: chord matrix aggregation, top_n, and circlize draw", {
  skip_if_not_installed("circlize")
  links <- data.frame(
    from = c("Bulk", "Bulk", "Bulk", "SC", "Spatial"),
    to = c("LipidA", "LipidA", "ProtB", "ProtB", "ProtC"),
    weight = c(2, 3, 5, 4, 1),
    stringsAsFactors = FALSE
  )
  mat <- ts_cross_omics_chord_matrix(links, top_n = 10L)
  expect_true(is.matrix(mat))
  expect_equal(mat["Bulk", "LipidA"], 5)
  expect_equal(mat["Bulk", "ProtB"], 5)

  mat_top2 <- ts_cross_omics_chord_matrix(links, top_n = 2L)
  expect_equal(sum(mat_top2 > 0), 2L)

  out_png <- tempfile(fileext = ".png")
  on.exit(unlink(out_png), add = TRUE)
  grDevices::png(out_png, width = 500, height = 500, res = 100)
  ret <- ts_cross_omics_chord_draw(links, title = "Chord Test")
  grDevices::dev.off()
  expect_true(is.matrix(ret))
  expect_true(file.exists(out_png))
  expect_gt(file.info(out_png)$size, 1000)
})

test_that("OUT-4 Lot C #17: narrated subtitle, diverging lollipop, and dumbbell use ggtext", {
  skip_if_not_installed("ggtext")
  sub_txt <- ts_ggtext_narrated_subtitle(
    up_label = "Up", down_label = "Down",
    up_n = 7L, down_n = 5L,
    up_col = "#D62728", down_col = "#1F77B4",
    context = "Bulk DE"
  )
  expect_match(sub_txt, "#D62728", fixed = TRUE)
  expect_match(sub_txt, "#1F77B4", fixed = TRUE)
  expect_match(sub_txt, "(7)", fixed = TRUE)
  expect_match(sub_txt, "(5)", fixed = TRUE)
  expect_match(sub_txt, "Bulk DE", fixed = TRUE)

  bulk_df <- data.frame(
    gene = paste0("G", 1:8),
    log2FoldChange = c(3.2, -2.5, 1.8, -1.1, 0.9, -2.9, 2.1, -0.4),
    padj = c(0.001, 0.002, 0.01, 0.04, 0.08, 0.001, 0.005, 0.3),
    stringsAsFactors = FALSE
  )
  p_lol <- ts_diverging_lollipop_plot(bulk_df, top_n = 6L, title = "Bulk Lollipop")
  expect_s3_class(p_lol, "ggplot")
  expect_s3_class(p_lol$theme$plot.subtitle, "element_markdown")

  out_png1 <- tempfile(fileext = ".png")
  on.exit(unlink(out_png1), add = TRUE)
  ggplot2::ggsave(out_png1, plot = p_lol, width = 6, height = 4, dpi = 100)
  expect_gt(file.info(out_png1)$size, 1000)

  # scCODA-style input auto-detection
  sccoda_df <- data.frame(
    cell_type = c("T_cell", "B_cell", "Mono", "NK"),
    final_parameter = c(0.8, -0.6, 0.3, -0.2),
    is_credible = c(TRUE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  p_sc <- ts_diverging_lollipop_plot(sccoda_df, title = "scCODA Lollipop")
  expect_s3_class(p_sc, "ggplot")

  db_df <- data.frame(
    feature = c("TP53", "MYC", "BRCA1", "CDK2", "EGFR"),
    group_a = c(2.0, 5.1, 3.0, 1.5, 4.0),
    group_b = c(4.5, 2.2, 3.8, 3.9, 2.1),
    stringsAsFactors = FALSE
  )
  p_db <- ts_effect_dumbbell_plot(db_df, start_label = "Ctrl", end_label = "Treated")
  expect_s3_class(p_db, "ggplot")
  expect_s3_class(p_db$theme$plot.subtitle, "element_markdown")

  out_png2 <- tempfile(fileext = ".png")
  on.exit(unlink(out_png2), add = TRUE)
  ggplot2::ggsave(out_png2, plot = p_db, width = 6, height = 4, dpi = 100)
  expect_gt(file.info(out_png2)$size, 1000)
})

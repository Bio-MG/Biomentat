# ==============================================================================
# test-out4-lotabd-foundations.R — OUT-4 Lots A/B/D remaining gaps (#4, #5, #6)
# Pure ASCII guard file (CONVENTIONS C7).
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/export_bio_standards.R")

test_that("OUT-4 #5: ts_write_rnk writes sorted deduplicated 2-column GSEA .rnk", {
  bulk_df <- data.frame(
    gene = c("TP53", "MYC", "TP53", "EGFR", "BRCA1"),
    log2FoldChange = c(1.2, -3.1, 2.5, 0.4, -1.8),
    pvalue = c(0.05, 0.001, 0.0005, 0.4, 0.02),
    stringsAsFactors = FALSE
  )
  out_rnk <- tempfile(fileext = ".rnk")
  on.exit(unlink(out_rnk), add = TRUE)
  res <- ts_write_rnk(bulk_df, out_rnk)
  expect_identical(res, out_rnk)
  expect_true(file.exists(out_rnk))

  tab <- utils::read.delim(out_rnk, header = FALSE, stringsAsFactors = FALSE)
  expect_equal(ncol(tab), 2L)
  expect_equal(nrow(tab), 4L)
  expect_false(any(duplicated(tab[[1L]])))
  expect_true(all(diff(tab[[2L]]) <= 0))

  # SC markers style (avg_log2FC + p_val_adj)
  sc_df <- data.frame(
    gene = c("CD3D", "MS4A1", "LYZ"),
    avg_log2FC = c(2.1, -1.5, 0.8),
    p_val_adj = c(1e-6, 1e-4, 0.03),
    stringsAsFactors = FALSE
  )
  out_sc <- tempfile(fileext = ".rnk")
  on.exit(unlink(out_sc), add = TRUE)
  ts_write_rnk(sc_df, out_sc)
  tab_sc <- utils::read.delim(out_sc, header = FALSE, stringsAsFactors = FALSE)
  expect_equal(tab_sc[[1L]][1L], "CD3D")
})

test_that("OUT-4 #5: ts_write_gmt writes valid GMT lines", {
  sets <- list(
    Set_A = c("TP53", "MDM2", "CDKN1A", "TP53"),
    Set_B = c("MYC", "CDK4")
  )
  out_gmt <- tempfile(fileext = ".gmt")
  on.exit(unlink(out_gmt), add = TRUE)
  ts_write_gmt(sets, out_gmt, descriptions = c(Set_A = "p53 pathway", Set_B = "Cell cycle"))
  lines <- readLines(out_gmt)
  expect_equal(length(lines), 2L)
  p1 <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
  expect_equal(p1[1L], "Set_A")
  expect_equal(p1[2L], "p53 pathway")
  expect_equal(p1[-(1:2)], c("TP53", "MDM2", "CDKN1A"))
})

test_that("OUT-4 #5: ts_write_parquet_table round-trips via nanoparquet", {
  skip_if_not_installed("nanoparquet")
  df <- data.frame(
    gene = c("A", "B", "C"),
    score = c(1.5, -2.0, 0.3),
    stringsAsFactors = FALSE
  )
  out_pq <- tempfile(fileext = ".parquet")
  on.exit(unlink(out_pq), add = TRUE)
  ts_write_parquet_table(df, out_pq)
  expect_true(file.exists(out_pq))
  back <- as.data.frame(nanoparquet::read_parquet(out_pq))
  expect_equal(back$gene, df$gene)
  expect_equal(back$score, df$score)
})

test_that("OUT-4 #6: ts_write_sif writes Cytoscape 3-column SIF", {
  edges <- data.frame(
    ligand = c("TGFB1", "IL6"),
    receptor = c("TGFBR1", "IL6R"),
    pathway = c("TGFb", "JAK-STAT"),
    stringsAsFactors = FALSE
  )
  out_sif <- tempfile(fileext = ".sif")
  on.exit(unlink(out_sif), add = TRUE)
  ts_write_sif(edges, out_sif)
  tab <- utils::read.delim(out_sif, header = FALSE, stringsAsFactors = FALSE)
  expect_equal(ncol(tab), 3L)
  expect_equal(nrow(tab), 2L)
  expect_equal(tab[[2L]], c("TGFb", "JAK-STAT"))
})

test_that("OUT-4 #4/#5: new UI and server export IDs are wired", {
  read_txt <- function(p) paste(readLines(file.path(ts_project_root(), p), warn = FALSE), collapse = "\n")

  expect_match(read_txt("modules/bulk_de/mod_bulk_de_ui.R"), "dl_de_rnk", fixed = TRUE)
  expect_match(read_txt("modules/bulk_de/mod_bulk_de_viz.R"), "output$dl_de_rnk", fixed = TRUE)

  sc_m <- read_txt("modules/sc/mod_sc_markers.R")
  expect_match(sc_m, "dl_markers_rnk", fixed = TRUE)
  expect_match(sc_m, "dl_markers_parquet", fixed = TRUE)

  sp_qc <- read_txt("modules/spatial/mod_spatial_qc.R")
  expect_match(sp_qc, "dl_imaging_qc_png", fixed = TRUE)
  expect_match(sp_qc, "dl_imaging_qc_svg", fixed = TRUE)

  sp_multi <- read_txt("modules/spatial/mod_spatial_multi.R")
  expect_match(sp_multi, "dl_voltron_overlay_html", fixed = TRUE)
  expect_match(sp_multi, "dl_protigy_corr_html", fixed = TRUE)

  sp_viz <- read_txt("modules/spatial/mod_spatial_viz.R")
  sp_roi <- read_txt("modules/spatial/mod_spatial_viz_roi.R")
  expect_match(sp_viz, "dl_roi_zoom_html", fixed = TRUE)
  expect_match(sp_viz, "dl_roi_context_html", fixed = TRUE)
  expect_match(sp_roi, "output$dl_roi_zoom_html", fixed = TRUE)
  expect_match(sp_roi, "output$dl_roi_context_html", fixed = TRUE)
})

# tests/testthat/test-gene-scratchpad.R
# BH-28 : Global Gene Scratchpad unit tests + app wiring checks

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
source(file.path(ts_project_root(), "tools/pkg_skeleton/R/gene_scratchpad.R"))

test_that("ts_scratchpad_new creates valid canonical state", {
  pad <- ts_scratchpad_new()
  expect_identical(pad$version, 1L)
  expect_identical(pad$genes, character(0))
  expect_identical(pad$sources, list())

  pad2 <- ts_scratchpad_new(c(" CD4 ", "TP53", "CD4", "", NA), source = "bulk_de", label = "A_vs_B")
  expect_identical(pad2$genes, c("CD4", "TP53"))
  expect_identical(length(pad2$sources), 1L)
  expect_identical(pad2$sources[[1L]]$source, "bulk_de")
  expect_identical(pad2$sources[[1L]]$label, "A_vs_B")
  expect_identical(pad2$active_label, "A_vs_B")
})

test_that("ts_scratchpad_parse handles CSV, newlines, and R vector syntax", {
  expect_identical(ts_scratchpad_parse("TP53, CD4; PTPRC\nMS4A1  TP53"),
                   c("TP53", "CD4", "PTPRC", "MS4A1"))
  expect_identical(ts_scratchpad_parse('c("CD3D", "CD8A", "CD3D")'),
                   c("CD3D", "CD8A"))
  expect_identical(ts_scratchpad_parse("   "), character(0))
  expect_identical(ts_scratchpad_parse(NULL), character(0))
})

test_that("ts_scratchpad_add, remove, and clear mutate version and preserve order", {
  p0 <- ts_scratchpad_new(c("TP53", "CD4"), source = "manual")
  p1 <- ts_scratchpad_add(p0, c("CD4", "PTPRC", "MS4A1"), source = "sc_viz", label = "feature")
  expect_identical(p1$version, 2L)
  expect_identical(p1$genes, c("TP53", "CD4", "PTPRC", "MS4A1"))
  expect_identical(p1$sources[[2L]]$n_added, 2L)

  p2 <- ts_scratchpad_remove(p1, c("CD4", "MISSING"))
  expect_identical(p2$version, 3L)
  expect_identical(p2$genes, c("TP53", "PTPRC", "MS4A1"))

  p3 <- ts_scratchpad_clear(p2)
  expect_identical(p3$version, 4L)
  expect_identical(p3$genes, character(0))
})

test_that("ts_scratchpad_intersect supports exact and case-insensitive matching with limit", {
  pad <- ts_scratchpad_new(c("TP53", "cd4", "PTPRC", "NOTFOUND"))
  univ <- c("Cd4", "PTPRC", "Tp53", "GAPDH")
  matched <- ts_scratchpad_intersect(pad, univ, case_insensitive = TRUE)
  expect_identical(matched, c("PTPRC", "Tp53", "Cd4"))

  exact_only <- ts_scratchpad_intersect(pad, univ, case_insensitive = FALSE)
  expect_identical(exact_only, "PTPRC")

  capped <- ts_scratchpad_intersect(pad, univ, case_insensitive = TRUE, limit = 2L)
  expect_identical(length(capped), 2L)
})

test_that("ts_scratchpad_format_r formats empty and populated baskets", {
  expect_identical(ts_scratchpad_format_r(character(0)), "character(0)")
  expect_identical(ts_scratchpad_format_r(c("CD4", "PTPRC")), 'c("CD4", "PTPRC")')
})

test_that("app.R wires gene_scratchpad.R, dock pill, and session state", {
  root <- if (file.exists("app.R")) "." else normalizePath(file.path("..", ".."), mustWork = FALSE)
  app_txt <- paste(readLines(file.path(root, "app.R"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl('tools/pkg_skeleton/R/gene_scratchpad.R', app_txt, fixed = TRUE))
  expect_true(grepl('ts_dock_pill_scratchpad', app_txt, fixed = TRUE))
  expect_true(grepl('global_scratchpad_pip', app_txt, fixed = TRUE))
  expect_true(grepl('gene_scratchpad = ts_scratchpad_new()', app_txt, fixed = TRUE))
})

test_that("P2.1 Study Cart manages clusters, signatures, ROIs, concordance, and shared UI", {
  pad <- ts_scratchpad_new(c("CD4", "TP53"), source = "manual")
  pad <- ts_cart_add_item(pad, "clusters", c("Cluster_0", "Cluster_1"))
  pad <- ts_cart_add_item(pad, "signatures", "BulkDE_A_vs_B")
  pad <- ts_cart_add_item(pad, "rois", c("ROI_Tumor", "ROI_Stroma"))
  expect_identical(ts_cart_total_count(pad), 7L)

  pad <- ts_cart_remove_item(pad, "rois", "ROI_Stroma")
  expect_identical(pad$rois, "ROI_Tumor")
  expect_identical(ts_cart_total_count(pad), 6L)

  bulk_df <- data.frame(
    gene = c("CD4", "TP53"),
    log2FoldChange = c(1.85, -0.72),
    stringsAsFactors = FALSE
  )
  conc <- ts_cart_concordance_summary(pad$genes, bulk_de = bulk_df)
  expect_identical(nrow(conc), 2L)
  expect_equal(conc$bulk_log2fc, c(1.85, -0.72))

  ui_html <- as.character(ts_study_cart_render_body(pad, concordance_df = conc))
  expect_true(grepl("Cluster_0", ui_html, fixed = TRUE))
  expect_true(grepl("BulkDE_A_vs_B", ui_html, fixed = TRUE))
  expect_true(grepl("ROI_Tumor", ui_html, fixed = TRUE))
  expect_true(grepl("cart_project_target", ui_html, fixed = TRUE))
  expect_true(grepl("1.85", ui_html, fixed = TRUE))
})

test_that("P2.3 Guided Analysis Atlas reflects loaded datasets", {
  atlas_empty <- ts_guided_analysis_atlas()
  expect_true(length(atlas_empty) >= 5L)
  expect_false(any(vapply(atlas_empty, function(x) isTRUE(x$ready), logical(1))))

  atlas_sc_sp <- ts_guided_analysis_atlas(has_sc = TRUE, has_spatial = TRUE, has_bulk = FALSE)
  ready_ids <- vapply(Filter(function(x) isTRUE(x$ready), atlas_sc_sp), `[[`, character(1), "id")
  expect_true("sc_explore" %in% ready_ids)
  expect_true("spatial_lr" %in% ready_ids)
  expect_true("spatial_deconv" %in% ready_ids)
  expect_true("cross_concordance" %in% ready_ids)
  expect_false("bulk_de" %in% ready_ids)
})

test_that("P3.1 Cross-Omics Concordance helpers compute SC, Spatial & Bulk summaries and plots", {
  # Synthetic Bulk DE + Cox survival
  bulk_de <- data.frame(
    gene = c("CD3D", "MS4A1"),
    log2FoldChange = c(1.65, -0.84),
    padj = c(0.001, 0.04),
    stringsAsFactors = FALSE
  )
  bulk_surv <- list(cox = list(table = data.frame(
    feature = c("CD3D", "MS4A1"),
    hr = c(0.72, 1.45),
    ci_low = c(0.55, 1.05),
    ci_high = c(0.94, 2.01),
    p = c(0.015, 0.024),
    stringsAsFactors = FALSE
  )))
  b_df <- ts_concordance_bulk_data(bulk_de, bulk_surv, c("cd3d", "MS4A1"))
  expect_identical(nrow(b_df), 2L)
  expect_equal(b_df$log2fc, c(1.65, -0.84))
  expect_equal(b_df$cox_hr, c(0.72, 1.45))

  # Synthetic SC & Spatial data.frames for plot builders
  sc_df <- data.frame(
    cluster = c("T_cells", "B_cells"),
    mean_expr = c(2.4, 0.15),
    pct_expr = c(85.0, 12.0),
    n_cells = c(120L, 80L),
    stringsAsFactors = FALSE
  )
  sp_df <- data.frame(
    spot = paste0("S", 1:6),
    x = c(1, 2, 3, 1, 2, 3),
    y = c(1, 1, 1, 2, 2, 2),
    expr = c(0, 1.2, 2.5, 0.4, 1.8, 0.1),
    region = rep("Cortex", 6),
    stringsAsFactors = FALSE
  )
  pal <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7")
  p_sc <- ts_concordance_plot_sc(sc_df, "CD3D", pal)
  p_sp <- ts_concordance_plot_spatial(sp_df, "CD3D", pal)
  p_bk <- ts_concordance_plot_bulk(b_df, "CD3D", pal)
  expect_s3_class(p_sc, "ggplot")
  expect_s3_class(p_sp, "ggplot")
  expect_s3_class(p_bk, "ggplot")

  # Empty-state fallback never errors
  expect_s3_class(ts_concordance_plot_sc(NULL, "NONE", pal), "ggplot")
  expect_s3_class(ts_concordance_plot_spatial(NULL, "NONE", pal), "ggplot")
  expect_s3_class(ts_concordance_plot_bulk(NULL, "NONE", pal), "ggplot")
})

test_that("P3.2 1-Click Publication Bundle exports offline HTML, vector SVG/PDF, R script & provenance", {
  tmp_dir <- tempfile("pub_bundle_test_")
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
  sc_df <- data.frame(cluster = c("C0", "C1"), mean_expr = c(1.8, 0.3), pct_expr = c(75, 20), n_cells = c(50L, 40L))
  sp_df <- data.frame(spot = c("S1", "S2", "S3"), x = c(1, 2, 3), y = c(1, 2, 1), expr = c(0.5, 1.9, 0.1), region = "R1")
  bk_df <- data.frame(gene = "CD3D", log2fc = 1.42, padj = 0.002, cox_hr = 0.78, cox_ci_low = 0.6, cox_ci_high = 0.99, cox_p = 0.04)

  res <- ts_build_publication_bundle(
    bundle_dir = tmp_dir,
    feature_label = "CD3D",
    genes = c("CD3D"),
    sc_df = sc_df,
    sp_df = sp_df,
    bulk_df = bk_df,
    palette_name = "okabe_ito",
    palette_colors = c("#0072B2", "#E69F00", "#009E73", "#CC79A7"),
    provenance = list(has_sc = TRUE, has_spatial = TRUE, has_bulk = TRUE)
  )
  expect_true(file.exists(res$html_path))
  expect_true(file.exists(res$script_path))
  expect_true(file.exists(res$provenance_path))
  expect_true(file.exists(file.path(tmp_dir, "figures", "panel_sc.pdf")))
  expect_true(file.exists(file.path(tmp_dir, "figures", "panel_spatial.pdf")))
  expect_true(file.exists(file.path(tmp_dir, "figures", "panel_bulk.pdf")))
  expect_true(file.exists(file.path(tmp_dir, "tables", "concordance_sc.csv")))

  html_txt <- paste(readLines(res$html_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("Biomentat v1.4", html_txt, fixed = TRUE))
  expect_true(grepl("data:image/png;base64,", html_txt, fixed = TRUE))
  expect_true(grepl("okabe_ito", html_txt, fixed = TRUE))

  r_txt <- paste(readLines(res$script_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("ts_concordance_plot_sc", r_txt, fixed = TRUE))
  expect_true(grepl("CD3D", r_txt, fixed = TRUE))

  prov <- jsonlite::fromJSON(res$provenance_path)
  expect_identical(prov$feature_label, "CD3D")
  expect_identical(prov$palette_name, "okabe_ito")
  expect_identical(as.integer(prov$n_sc_clusters), 2L)
})

test_that("H-03 ts_cross_omics_gene_sets and ts_upset_compute_intersections compute exact overlaps", {
  bulk_df <- data.frame(
    gene = c("CD3D", "CD8A", "MS4A1", "FOXP3"),
    log2FoldChange = c(2.1, 1.5, -1.2, 0.2),
    padj = c(0.001, 0.01, 0.02, 0.4),
    stringsAsFactors = FALSE
  )
  sc_mk <- data.frame(
    gene = c("cd3d", "cd8a", "NKG7"),
    avg_log2FC = c(1.8, 1.2, 2.0),
    p_val_adj = c(0.001, 0.01, 0.002),
    stringsAsFactors = FALSE
  )
  sp_cache <- list(
    svg = data.frame(gene = c("CD3D", "MS4A1", "COL1A1"), padj = c(0.01, 0.02, 0.001))
  )

  gs <- ts_cross_omics_gene_sets(
    bulk_de = bulk_df,
    sc_markers = sc_mk,
    spatial_cache = sp_cache,
    tf_genes = c("FOXP3", "CD3D"),
    cart_genes = c("CD3D", "NKG7")
  )
  expect_true(all(c("Bulk DE", "SC Markers", "Spatial Niche", "TF / Regulons", "Study Cart") %in% names(gs$sets)))
  expect_false("FOXP3" %in% gs$sets[["Bulk DE"]])

  up <- ts_upset_compute_intersections(gs, max_combos = 20L)
  expect_true(nrow(up$combos_df) >= 3L)
  expect_equal(sum(up$combos_df$size), up$total_unique)
  all5 <- "Bulk DE & SC Markers & Spatial Niche & TF / Regulons & Study Cart"
  expect_true(all5 %in% up$combos_df$combo_id)
  expect_identical(up$genes_by_combo[[all5]], "CD3D")

  empty_up <- ts_upset_compute_intersections(list(`Only One` = c("A", "B")))
  expect_equal(nrow(empty_up$combos_df), 0L)
  expect_equal(empty_up$total_unique, 0L)
})

test_that("H-03 ts_upset_plot_plotly and ts_upset_plot_gg return valid plot objects", {
  up <- ts_upset_compute_intersections(list(
    `Bulk DE` = c("CD3D", "CD8A", "MS4A1"),
    `SC Markers` = c("CD3D", "NKG7"),
    `Spatial Niche` = c("CD3D", "MS4A1", "COL1A1")
  ))
  p_ly <- ts_upset_plot_plotly(up, palette_colors = c("#0072B2", "#D55E00"),
                               selected_combo = up$combos_df$combo_id[1L])
  expect_s3_class(p_ly, "plotly")

  p_ly_empty <- ts_upset_plot_plotly(ts_upset_compute_intersections(list(A = "X")))
  expect_s3_class(p_ly_empty, "plotly")

  p_gg <- ts_upset_plot_gg(up)
  expect_s3_class(p_gg, "ggplot")

  p_gg_empty <- ts_upset_plot_gg(ts_upset_compute_intersections(list(A = "X")))
  expect_s3_class(p_gg_empty, "ggplot")
})

test_that("H-14 ts_h5ad_preview_metadata reads obs/var without loading X", {
  skip_if_not_installed("anndataR")
  tf <- tempfile(fileext = ".h5ad")
  on.exit(unlink(tf), add = TRUE)
  ad <- anndataR::AnnData(
    X = Matrix::rsparsematrix(12L, 8L, 0.4),
    obs = data.frame(
      row.names = paste0("Cell_", seq_len(12L)),
      cell_type = rep(c("T_cell", "B_cell"), 6L),
      batch = rep(c("S1", "S2"), each = 6L),
      score = seq_len(12L) * 0.5,
      stringsAsFactors = FALSE
    ),
    var = data.frame(row.names = paste0("Gene_", seq_len(8L)), hvg = c(TRUE, TRUE, rep(FALSE, 6L)))
  )
  anndataR::write_h5ad(ad, tf)

  res <- ts_h5ad_preview_metadata(tf, file_name = "pbmc_demo.h5ad")
  expect_true(isTRUE(res$ok))
  expect_identical(res$file_name, "pbmc_demo.h5ad")
  expect_identical(res$n_cells, 12L)
  expect_identical(res$n_genes, 8L)
  expect_identical(res$n_obs_cols, 3L)
  expect_true(all(c("cell_type", "batch", "score") %in% res$col_summary$column))
  expect_identical(nrow(res$head_obs), 5L)

  bad_ext <- ts_h5ad_preview_metadata(tf, file_name = "not_h5ad.rds")
  expect_false(isTRUE(bad_ext$ok))

  bad_path <- ts_h5ad_preview_metadata(file.path(tempdir(), "missing_file_xyz.h5ad"))
  expect_false(isTRUE(bad_path$ok))
})

test_that("H-01 ts_cross_omics_alluvial_data and ggalluvial plot work across 3 modalities", {
  skip_if_not_installed("ggalluvial")
  skip_if_not_installed("SeuratObject")

  genes <- c("CD3D", "MS4A1", "LYZ", "COL1A1", "EPCAM", "MKI67")
  bulk_de <- data.frame(
    gene = genes,
    log2FoldChange = c(2.1, -1.8, 1.4, -0.1, 2.5, -1.2),
    padj = c(0.001, 0.002, 0.01, 0.8, 0.0005, 0.02),
    stringsAsFactors = FALSE
  )

  mat_sc <- methods::as(matrix(
    c(
      9, 8, 1, 1, 0, 0,
      1, 0, 9, 8, 1, 0,
      1, 1, 1, 1, 9, 8,
      0, 0, 2, 1, 1, 0,
      2, 1, 0, 0, 1, 9,
      4, 5, 1, 1, 2, 1
    ),
    nrow = 6L, ncol = 6L, byrow = TRUE,
    dimnames = list(genes, paste0("Cell_", 1:6))
  ), "dgCMatrix")
  sc_obj <- SeuratObject::CreateSeuratObject(counts = mat_sc)
  sc_obj$cell_type <- c("T_cell", "T_cell", "B_cell", "B_cell", "Epithelial", "Epithelial")

  mat_sp <- mat_sc
  colnames(mat_sp) <- paste0("Spot_", 1:6)
  sp_obj <- SeuratObject::CreateSeuratObject(counts = mat_sp)
  sp_obj$roi_label <- c("Tumor_Core", "Tumor_Core", "Stroma", "Stroma", "Margin", "Margin")

  res3 <- ts_cross_omics_alluvial_data(bulk_de = bulk_de, sc_obj = sc_obj, spatial_obj = sp_obj)
  expect_identical(res3$axes, c("Bulk", "SingleCell", "Spatial"))
  expect_identical(res3$n_genes, 6L)
  expect_true(nrow(res3$flows_df) > 0L)
  expect_true(all(c("Bulk", "SingleCell", "Spatial", "Freq") %in% colnames(res3$flows_df)))

  p3 <- ts_cross_omics_alluvial_plot(res3, palette_colors = c("#0072B2", "#E69F00", "#009E73"))
  expect_s3_class(p3, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p3))

  res2 <- ts_cross_omics_alluvial_data(bulk_de = bulk_de, sc_obj = sc_obj, spatial_obj = NULL)
  expect_identical(res2$axes, c("Bulk", "SingleCell"))
  p2 <- ts_cross_omics_alluvial_plot(res2)
  expect_no_error(ggplot2::ggplot_build(p2))

  res1 <- ts_cross_omics_alluvial_data(bulk_de = bulk_de, sc_obj = NULL, spatial_obj = NULL)
  expect_identical(res1$n_genes, 0L)
  p1 <- ts_cross_omics_alluvial_plot(res1)
  expect_s3_class(p1, "ggplot")
})

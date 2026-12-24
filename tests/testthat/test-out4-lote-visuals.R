# ==============================================================================
# tests/testthat/test-out4-lote-visuals.R
# OUT-4 Lot E (#11-#16) unit & rendering tests (0 new deps, offline-strict)
# ==============================================================================

load_project_pkg()

test_that("OUT-4 #11: Publication Figure Studio presets, palette, compose, and SVG export", {
  skip_if_not_installed("patchwork")
  skip_if_not_installed("svglite")

  presets <- ts_figure_studio_presets()
  expect_true(all(c("nature_single", "nature_double", "cell_single",
                    "cell_double", "science_single", "science_double") %in% names(presets)))
  expect_equal(presets$nature_double$width_mm, 183)

  pal <- ts_figure_studio_palette("npg", n = 12L)
  expect_length(pal, 12L)
  expect_true(all(grepl("^#", pal)))

  df <- data.frame(x = seq_len(20), y = sin(seq_len(20)), g = rep(c("A", "B"), 10))
  p1 <- ggplot2::ggplot(df, ggplot2::aes(x, y, colour = g)) + ggplot2::geom_point()
  p2 <- ggplot2::ggplot(df, ggplot2::aes(g, y, fill = g)) + ggplot2::geom_col()

  comp <- ts_figure_studio_compose(list(p1, p2), ncol = 2L, tag_levels = "A",
                                   palette = "npg", rasterize_points = TRUE, dpi = 150L)
  expect_s3_class(comp, "patchwork")

  svg_out <- tempfile(fileext = ".svg")
  on.exit(unlink(svg_out), add = TRUE)
  res <- ts_figure_studio_export(comp, svg_out, preset = "nature_double")
  expect_true(file.exists(res$path))
  expect_gt(res$size_bytes, 500)
})

test_that("OUT-4 #12: Linked Multi-Panel ggiraph Brushing widget builds and exports HTML", {
  skip_if_not_installed("ggiraph")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("htmlwidgets")

  de <- data.frame(
    gene = c("TP53", "BRCA1", "MYC", "EGFR", "SEPT2", "KRAS"),
    log2FoldChange = c(2.8, -2.1, 1.6, 0.3, -1.9, 2.2),
    padj = c(1e-8, 2e-5, 0.004, 0.65, 1e-4, 3e-6),
    stringsAsFactors = FALSE
  )
  pw <- data.frame(
    Description = c("Cell cycle", "Apoptosis"),
    geneID = c("TP53/MYC/KRAS", "TP53/BRCA1"),
    stringsAsFactors = FALSE
  )
  expr_df <- data.frame(
    gene = rep(c("TP53", "BRCA1", "MYC"), each = 4L),
    condition = rep(c("Ctrl", "Ctrl", "Treat", "Treat"), 3L),
    expression = c(2.1, 2.3, 4.9, 5.1, 4.5, 4.2, 2.0, 2.2, 3.0, 3.2, 4.7, 4.5),
    stringsAsFactors = FALSE
  )

  w <- ts_linked_brushing_plot(de, pathways = pw, expr_df = expr_df, top_genes = 5L)
  expect_s3_class(w, "girafe")

  html_out <- tempfile(fileext = ".html")
  on.exit(unlink(html_out), add = TRUE)
  res <- ts_export_linked_brushing_html(w, html_out, selfcontained = TRUE)
  expect_true(file.exists(res$path))
  expect_gt(res$size_bytes, 1000)
})

test_that("OUT-4 #13: Dendrogram-aligned Multi-Track DotPlot builds with ggtree and aplot", {
  skip_if_not_installed("ggtree")
  skip_if_not_installed("aplot")

  clusters <- c("T_cell", "B_cell", "Mono", "NK")
  genes <- c("CD3D", "MS4A1", "LYZ", "NKG7")
  grid <- expand.grid(cluster = clusters, gene = genes, stringsAsFactors = FALSE)
  grid$pct_expr <- seq(10, 95, length.out = nrow(grid))
  grid$avg_expr <- seq(-1.5, 2.0, length.out = nrow(grid))

  props <- data.frame(cluster = clusters, proportion = c(0.4, 0.25, 0.2, 0.15), stringsAsFactors = FALSE)
  qc <- data.frame(cluster = clusters, value = c(1200, 1100, 950, 1050), stringsAsFactors = FALSE)
  pa <- data.frame(gene = genes, pathway = c("TCR", "BCR", "Myeloid", "Cytotoxic"), stringsAsFactors = FALSE)

  p <- ts_multitrack_dotplot(grid, cluster_props = props, qc_track = qc, pathway_annot = pa)
  expect_true(inherits(p, "aplot") || inherits(p, "ggplot"))
})

test_that("OUT-4 #14: Spatial Dual-Scale Overlay with niche hulls and facet_zoom", {
  skip_if_not_installed("ggnewscale")
  skip_if_not_installed("ggforce")

  n <- 30L
  df <- data.frame(
    x = c(seq(0, 4, length.out = 10), seq(6, 10, length.out = 10), seq(2, 8, length.out = 10)),
    y = c(rep(c(1, 2, 3, 2.5, 1.5), 2), rep(c(6, 7, 8, 7.5, 6.5), 2), rep(c(3, 5, 4, 6, 3.5), 2)),
    sig_a = seq(0.1, 3.0, length.out = n),
    sig_b = seq(3.0, 0.1, length.out = n),
    niche = rep(c("Tumor", "Immune", "Stroma"), each = 10L),
    stringsAsFactors = FALSE
  )

  p <- ts_spatial_dual_scale_plot(df, signal_a_col = "sig_a", signal_b_col = "sig_b",
                                  niche_col = "niche", zoom_xlim = c(0, 5), zoom_ylim = c(0, 4))
  expect_s3_class(p, "ggplot")
})

test_that("OUT-4 #15: Multi-Study Meta-Analysis Visual Suite (Forest, Funnel, Concordance)", {
  skip_if_not_installed("metafor")

  study_df <- data.frame(
    study = c("Cohort_A", "Cohort_B", "Cohort_C", "Cohort_D"),
    log2FC = c(1.8, 1.4, 2.1, 1.6),
    se = c(0.30, 0.25, 0.40, 0.22),
    stringsAsFactors = FALSE
  )

  fit <- ts_meta_fit_gene(study_df)
  expect_equal(fit$k, 4L)
  expect_true(is.finite(fit$estimate))
  expect_true(is.finite(fit$I2))
  expect_true(is.finite(fit$egger_p))

  pf <- ts_meta_forest_plot(fit, gene_label = "TP53")
  pn <- ts_meta_funnel_plot(fit, gene_label = "TP53")
  expect_s3_class(pf, "ggplot")
  expect_s3_class(pn, "ggplot")

  da <- data.frame(gene = c("G1", "G2", "G3", "G4"), log2FC = c(2.0, -1.5, 0.8, -0.5))
  db <- data.frame(gene = c("G1", "G2", "G3", "G4"), log2FC = c(1.7, -1.2, 0.6, 0.2))
  pq <- ts_meta_concordance_quadrant(da, db)
  expect_s3_class(pq, "ggplot")
})

test_that("OUT-4 #16: Backbone/Stress/Hive networks and offline visNetwork HTML export", {
  skip_if_not_installed("tidygraph")
  skip_if_not_installed("ggraph")
  skip_if_not_installed("visNetwork")
  skip_if_not_installed("htmlwidgets")

  edges <- data.frame(
    from = c("A", "A", "B", "C", "D", "E", "F", "G", "B", "E"),
    to   = c("B", "C", "C", "D", "E", "F", "G", "H", "D", "G"),
    weight = rep(1, 10),
    stringsAsFactors = FALSE
  )

  g <- ts_network_build_tbl_graph(edges, weight_col = "weight")
  expect_s3_class(g, "tbl_graph")

  p_stress <- ts_network_plot_layout(g, layout = "stress")
  p_bb     <- ts_network_plot_layout(g, layout = "backbone")
  p_hive   <- ts_network_plot_layout(g, layout = "hive")
  expect_s3_class(p_stress, "ggplot")
  expect_s3_class(p_bb, "ggplot")
  expect_s3_class(p_hive, "ggplot")

  w <- ts_network_visnetwork_widget(g)
  expect_s3_class(w, "visNetwork")

  html_out <- tempfile(fileext = ".html")
  on.exit(unlink(html_out), add = TRUE)
  res <- ts_export_visnetwork_html(w, html_out, selfcontained = TRUE)
  expect_true(file.exists(res$path))
  expect_gt(res$size_bytes, 1000)
})

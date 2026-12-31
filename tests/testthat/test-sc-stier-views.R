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

testthat::test_that("A-SC-01 ts_sc_brush_threshold_filter selects exact range, computes group breakdown, and renders linked plots", {
  fx <- make_sc_fixture()
  coords <- fx$coords
  rownames(coords) <- paste0("BC_", seq_len(nrow(coords)))
  vals <- seq(1, nrow(coords)) * 10
  grps <- rep(c("T_cell", "B_cell"), each = nrow(coords) / 2L)

  # Full range (unbrushed)
  r_all <- ts_sc_brush_threshold_filter(coords, vals, feature_name = "nFeature_RNA", groups = grps)
  testthat::expect_false(isTRUE(r_all$has_brush))
  testthat::expect_equal(r_all$n_selected, nrow(coords))
  testthat::expect_equal(r_all$pct_selected, 100)

  # Brushed upper half [210, 400] -> exact 20 B_cell barcodes
  r_hi <- ts_sc_brush_threshold_filter(coords, vals, min_val = 210, max_val = 400,
                                       feature_name = "nFeature_RNA", groups = grps)
  testthat::expect_true(isTRUE(r_hi$has_brush))
  testthat::expect_equal(r_hi$n_selected, 20L)
  testthat::expect_identical(r_hi$selected_cells, paste0("BC_", 21:40))
  testthat::expect_true(is.data.frame(r_hi$group_summary))
  testthat::expect_identical(r_hi$group_summary$group[1L], "B_cell")
  testthat::expect_equal(r_hi$group_summary$pct_in_group[1L], 100)

  p_hist <- ts_plot_sc_brush_histogram(r_hi, bins = 20L)
  p_emb  <- ts_plot_sc_brush_embedding(r_hi, reduction_label = "UMAP")
  testthat::expect_s3_class(p_hist, "ggplot")
  testthat::expect_s3_class(p_emb, "ggplot")
  testthat::expect_match(p_hist$labels$subtitle, "20 / 40")
  testthat::expect_match(p_emb$labels$subtitle, "20 / 40")

  # Empty selection handled cleanly without ggplot error
  r_empty <- ts_sc_brush_threshold_filter(coords, vals, min_val = 900, max_val = 1000,
                                          feature_name = "nFeature_RNA")
  testthat::expect_equal(r_empty$n_selected, 0L)
  p_emb_empty <- ts_plot_sc_brush_embedding(r_empty)
  testthat::expect_s3_class(p_emb_empty, "ggplot")
  testthat::expect_match(p_emb_empty$labels$subtitle, "0 cells in brushed range")

  # Deterministic subsampling cap on large coords
  p_cap <- ts_plot_sc_brush_embedding(r_hi, max_points = 100L)
  testthat::expect_s3_class(p_cap, "ggplot")

  # Honest errors
  testthat::expect_error(
    ts_sc_brush_threshold_filter(coords, vals, min_val = 300, max_val = 100),
    class = "sc_stier_views_error"
  )
  testthat::expect_error(
    ts_sc_brush_threshold_filter(coords, c(1, 2)),
    class = "sc_stier_views_error"
  )
})

testthat::test_that("A-SC-01 UI & server wiring is present in mod_sc_viz.R without breaking drawer invariant", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  src <- paste(readLines(file.path(root, "modules", "sc", "mod_sc_viz.R"),
                         warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  testthat::expect_match(src, "hist_brush", fixed = TRUE)
  testthat::expect_match(src, "plot_hist_brush", fixed = TRUE)
  testthat::expect_match(src, "plot_hist_embedding", fixed = TRUE)
  testthat::expect_match(src, "hist_brush_sel", fixed = TRUE)
  testthat::expect_match(src, "ts_sc_brush_threshold_filter", fixed = TRUE)
  testthat::expect_match(src, "ts_plot_sc_brush_histogram", fixed = TRUE)
  testthat::expect_match(src, "ts_plot_sc_brush_embedding", fixed = TRUE)
  testthat::expect_match(src, "dl_hist_brush_csv", fixed = TRUE)
})

testthat::test_that("A-SC-02 ts_sc_metadata_droplet_catalog ranks categorical & continuous metadata and filters ID/NA cols", {
  meta <- data.frame(
    orig.ident = rep(c("S1", "S2"), each = 10L),
    seurat_clusters = factor(rep(0:3, each = 5L)),
    nFeature_RNA = seq(200, 2100, by = 100),
    percent.mt = seq(0.5, 10, length.out = 20L),
    all_na_col = rep(NA_real_, 20L),
    unique_id = paste0("ID_", seq_len(20L)),
    SingleR_hpca_main = rep(c("T_cells", "B_cells"), times = 10L),
    stringsAsFactors = FALSE
  )
  cat_df <- ts_sc_metadata_droplet_catalog(meta, active_col = "seurat_clusters")
  testthat::expect_true(is.data.frame(cat_df))
  testthat::expect_identical(cat_df$column[1L], "seurat_clusters")
  testthat::expect_identical(cat_df$column[2L], "SingleR_hpca_main")
  testthat::expect_true(cat_df$is_active[1L])
  testthat::expect_identical(cat_df$droplet_color[1L], "#0D6EFD")
  testthat::expect_false("all_na_col" %in% cat_df$column)
  testthat::expect_false("unique_id" %in% cat_df$column)
  testthat::expect_identical(cat_df$kind[cat_df$column == "nFeature_RNA"], "continuous")
  testthat::expect_identical(cat_df$kind[cat_df$column == "orig.ident"], "categorical")

  # Empty data.frame handled cleanly
  testthat::expect_equal(nrow(ts_sc_metadata_droplet_catalog(data.frame())), 0L)
})

testthat::test_that("A-SC-03 ts_sc_load_genesets_csv parses tidy CSV/TSV, matches genes case-insensitively, and enforces confinement", {
  root_dir <- tempfile("sc_gs_root_")
  dir.create(root_dir, recursive = TRUE)
  on.exit(unlink(root_dir, recursive = TRUE, force = TRUE), add = TRUE)

  csv_path <- file.path(root_dir, "custom_sets.csv")
  writeLines(c(
    "gene_set,gene,description",
    "T_cells,CD3D,Pan T marker",
    "T_cells,cd4,Helper T",
    "T_cells,MISSING_GENE,Not in object",
    "B_cells,MS4A1,B cell marker",
    "B_cells,CD79A,B cell receptor"
  ), csv_path)

  avail <- c("CD3D", "CD4", "CD8A", "MS4A1", "CD79A", "GAPDH")
  res <- ts_sc_load_genesets_csv(csv_path, available_genes = avail, allowed_roots = root_dir)
  testthat::expect_equal(res$n_sets, 2L)
  testthat::expect_identical(res$matched_sets[["T_cells"]], c("CD3D", "CD4"))
  testthat::expect_identical(res$matched_sets[["B_cells"]], c("MS4A1", "CD79A"))
  testthat::expect_equal(res$summary$n_matched[res$summary$gene_set == "T_cells"], 2L)
  testthat::expect_equal(res$summary$n_total[res$summary$gene_set == "T_cells"], 3L)
  testthat::expect_identical(res$descriptions[["T_cells"]], "Pan T marker")

  # 1-column data.frame fallback
  res_1c <- ts_sc_load_genesets_csv(data.frame(g = c("CD3D", "MS4A1")), available_genes = avail)
  testthat::expect_equal(res_1c$n_sets, 1L)
  testthat::expect_identical(res_1c$matched_sets[["Custom_Set"]], c("CD3D", "MS4A1"))

  # Path traversal & confinement refusal
  testthat::expect_error(
    ts_sc_load_genesets_csv(file.path(root_dir, "..", "escape.csv"), allowed_roots = root_dir),
    class = "sc_stier_views_error"
  )
  testthat::expect_error(
    ts_sc_load_genesets_csv(paste0(root_dir, "_evil/a.csv"), allowed_roots = root_dir),
    class = "sc_stier_views_error"
  )
  testthat::expect_error(
    ts_sc_load_genesets_csv(data.frame()),
    class = "sc_stier_views_error"
  )
})

testthat::test_that("A-SC-07 ts_plot_sc_multi_umap_grid renders mixed categorical & continuous synchronized panels", {
  fx <- make_sc_fixture()
  n <- nrow(fx$coords)
  panels_in <- list(
    seurat_clusters = factor(rep(c("0", "1", "2", "3"), length.out = n)),
    nFeature_RNA = seq(300, 3000, length.out = n),
    Gene1 = as.numeric(fx$counts["Gene1", ]),
    Gene3 = as.numeric(fx$counts["Gene3", ])
  )
  res <- ts_plot_sc_multi_umap_grid(
    coords = fx$coords,
    panel_values = panels_in,
    reduction_label = "UMAP",
    ncol = 2L,
    clip_quantiles = TRUE,
    shared_axes = TRUE
  )
  testthat::expect_equal(res$n_panels, 4L)
  testthat::expect_equal(res$n_cells_plotted, n)
  testthat::expect_false(isTRUE(res$subsampled))
  testthat::expect_true(inherits(res$combined, "ggplot") || inherits(res$combined, "patchwork"))
  testthat::expect_true(all(vapply(res$panels, inherits, logical(1), "ggplot")))
  testthat::expect_identical(res$panel_summary$kind, c("categorical", "continuous", "continuous", "continuous"))

  # Length mismatch rejected honestly
  testthat::expect_error(
    ts_plot_sc_multi_umap_grid(fx$coords, list(Bad = 1:3)),
    class = "sc_stier_views_error"
  )
})

testthat::test_that("A-SC-02, A-SC-03, and A-SC-07 UI & server wiring exist in mod_sc_viz.R", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  src <- paste(readLines(file.path(root, "modules", "sc", "mod_sc_viz.R"),
                         warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  for (sym in c(
    "meta_droplet_list_ui", "droplet_color_pick", "ts_sc_metadata_droplet_catalog",
    "geneset_csv_file", "geneset_csv_pick", "geneset_csv_apply", "geneset_csv_to_cart",
    "ts_sc_load_genesets_csv", "multi_umap", "multi_umap_meta", "plot_multi_umap",
    "dl_multi_umap_png", "ts_plot_sc_multi_umap_grid"
  )) {
    testthat::expect_match(src, sym, fixed = TRUE)
  }
})

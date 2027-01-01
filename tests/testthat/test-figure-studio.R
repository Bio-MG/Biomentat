# ==============================================================================
# tests/testthat/test-figure-studio.R
# Eponymous test for tools/pkg_skeleton/R/figure_studio.R (OUT-4 #11 + A-AI-08)
# Covers all existing ts_figure_studio_* and new ts_storyboard_* functions (C9/C9b).
# ==============================================================================

load_project_pkg()

test_that("OUT-4 #11: ts_figure_studio_* presets, palettes, rasterize, compose, and export work", {
  skip_if_not_installed("patchwork")
  skip_if_not_installed("ggplot2")

  presets <- ts_figure_studio_presets()
  expect_true(is.list(presets))
  expect_true(all(c("nature_single", "nature_double", "cell_single",
                    "cell_double", "science_single", "science_double") %in% names(presets)))
  expect_equal(presets$nature_single$width_mm, 89)
  expect_equal(presets$nature_double$width_mm, 183)

  for (nm in c("npg", "aaas", "nejm", "lancet", "jco", "d3", "unknown_fallback")) {
    pal <- ts_figure_studio_palette(nm, n = 10L)
    expect_length(pal, 10L)
    expect_true(all(grepl("^#[0-9A-Fa-f]{6,8}$", pal)))
  }

  df <- data.frame(x = seq_len(12), y = cos(seq_len(12)), g = rep(c("A", "B"), 6))
  p_pts <- ggplot2::ggplot(df, ggplot2::aes(x, y, colour = g)) + ggplot2::geom_point()
  p_bar <- ggplot2::ggplot(df, ggplot2::aes(g, y, fill = g)) + ggplot2::geom_col()

  expect_equal(.ts_fs_disc_scale_n(p_pts, "colour"), 2L)
  expect_equal(.ts_fs_disc_scale_n(p_bar, "fill"), 2L)
  expect_true(startsWith(.ts_storyboard_encode_png_uri(p_pts, width_mm = 80, height_mm = 60, dpi = 72L),
                         "data:image/png;base64,"))

  p_rast <- ts_figure_studio_rasterize_layer(p_pts, dpi = 150L)
  expect_s3_class(p_rast, "ggplot")
  expect_identical(ts_figure_studio_rasterize_layer(p_bar, dpi = 150L), p_bar)
  expect_identical(ts_figure_studio_rasterize_layer("not_a_plot"), "not_a_plot")

  expect_error(ts_figure_studio_compose(list()), "At least one ggplot")
  comp <- ts_figure_studio_compose(
    list(p_pts, p_bar), ncol = 2L, tag_levels = "A",
    title = "Studio Test", subtitle = "Sub", palette = "aaas",
    rasterize_points = TRUE, dpi = 120L
  )
  expect_s3_class(comp, "patchwork")

  png_out <- tempfile(fileext = ".png")
  on.exit(unlink(png_out), add = TRUE)
  res_png <- ts_figure_studio_export(comp, png_out, preset = "cell_single", dpi = 120L)
  expect_true(file.exists(res_png$path))
  expect_gt(res_png$size_bytes, 500)
  expect_equal(res_png$width_mm, 85)

  if (requireNamespace("svglite", quietly = TRUE)) {
    svg_out <- tempfile(fileext = ".svg")
    on.exit(unlink(svg_out), add = TRUE)
    res_svg <- ts_figure_studio_export(comp, svg_out, preset = "nature_double")
    expect_true(file.exists(res_svg$path))
    expect_gt(res_svg$size_bytes, 500)
  }
})

test_that("A-AI-08: ts_storyboard_* CRUD, validation, and reordering work cleanly", {
  expect_identical(.ts_storyboard_layouts()[1L], "1x1")
  expect_identical(.ts_storyboard_palettes()[1L], "npg")
  expect_true("volcano_de" %in% .ts_storyboard_panel_types())
  expect_identical(.ts_storyboard_default_panel_title("volcano_de"), "Bulk DE Volcano")

  sb <- ts_storyboard_new(
    title = "My Experiment",
    layout = "2x2",
    journal_preset = "nature_double",
    palette = "npg"
  )
  expect_identical(sb$schema, "biomentat-storyboard/v1")
  expect_identical(sb$title, "My Experiment")
  expect_length(sb$panels, 0L)
  expect_no_error(.ts_storyboard_validate_obj(sb))

  expect_error(ts_storyboard_new(title = 123), class = "storyboard_error")
  expect_error(ts_storyboard_new(layout = "9x9"), class = "storyboard_error")
  expect_error(ts_storyboard_new(journal_preset = "bogus_journal"), class = "storyboard_error")
  expect_error(ts_storyboard_new(palette = "bogus_palette"), class = "storyboard_error")
  expect_error(.ts_storyboard_validate_obj(list(schema = "wrong")), class = "storyboard_error")

  sb <- ts_storyboard_add_panel(sb, "volcano_de", title = "Volcano A", caption = "IFN genes", source_domain = "Bulk")
  sb <- ts_storyboard_add_panel(sb, "sc_umap", caption = "Clusters")
  sb <- ts_storyboard_add_panel(sb, "narrative_note", title = "Key Finding", caption = "Strong concordance")
  expect_length(sb$panels, 3L)
  expect_identical(names(sb$panels), c("panel_001", "panel_002", "panel_003"))
  expect_identical(sb$panels[[2L]]$title, "Single-Cell UMAP")

  expect_error(ts_storyboard_add_panel(sb, "invalid_type"), class = "storyboard_error")
  expect_error(ts_storyboard_add_panel(sb, "volcano_de", config = "bad"), class = "storyboard_error")

  sb <- ts_storyboard_update_panel(sb, "panel_001", title = "Volcano Updated",
                                   caption = "Updated caption", config = list(lfc_thresh = 1.5))
  expect_identical(sb$panels[["panel_001"]]$title, "Volcano Updated")
  expect_identical(sb$panels[["panel_001"]]$caption, "Updated caption")
  expect_equal(sb$panels[["panel_001"]]$config$lfc_thresh, 1.5)
  expect_error(ts_storyboard_update_panel(sb, "panel_999", title = "X"), class = "storyboard_error")

  sb <- ts_storyboard_reorder_panels(sb, "panel_003", direction = "up")
  expect_identical(names(sb$panels), c("panel_001", "panel_003", "panel_002"))
  sb <- ts_storyboard_reorder_panels(sb, "panel_001", direction = "down")
  expect_identical(names(sb$panels), c("panel_003", "panel_001", "panel_002"))
  sb_edge <- ts_storyboard_reorder_panels(sb, "panel_003", direction = "up")
  expect_identical(names(sb_edge$panels), c("panel_003", "panel_001", "panel_002"))
  expect_error(ts_storyboard_reorder_panels(sb, "panel_001", direction = "sideways"), class = "storyboard_error")
  expect_error(ts_storyboard_reorder_panels(sb, "missing", direction = "up"), class = "storyboard_error")

  sb <- ts_storyboard_remove_panel(sb, "panel_001")
  expect_length(sb$panels, 2L)
  expect_identical(names(sb$panels), c("panel_003", "panel_002"))
  sb <- ts_storyboard_add_panel(sb, "ma_de")
  expect_true("panel_004" %in% names(sb$panels) || length(unique(names(sb$panels))) == 3L)
  expect_error(ts_storyboard_remove_panel(sb, "missing"), class = "storyboard_error")
})

test_that("A-AI-08: ts_storyboard_compose_figure renders all 8 panel types and graceful fallbacks", {
  skip_if_not_installed("patchwork")
  skip_if_not_installed("ggplot2")

  sb_empty <- ts_storyboard_new()
  expect_error(ts_storyboard_compose_figure(sb_empty), class = "storyboard_error")

  ph <- .ts_storyboard_placeholder_plot("Empty", "Waiting for data")
  expect_s3_class(ph, "ggplot")

  bundle <- list(
    bulk_de = data.frame(
      gene = c("TP53", "IFNG", "MYC", "STAT1", "BRCA1"),
      log2FoldChange = c(2.4, 3.1, -1.8, 1.5, -0.3),
      padj = c(1e-6, 1e-8, 2e-4, 0.01, 0.45),
      baseMean = c(500, 920, 310, 440, 180),
      stringsAsFactors = FALSE
    ),
    sc_umap = data.frame(
      x = c(-1.2, -0.9, 1.1, 1.4, 0.2, 0.4),
      y = c(0.5, 0.8, -0.6, -0.3, 1.2, 1.0),
      cluster = c("T_cell", "T_cell", "B_cell", "B_cell", "Mono", "Mono"),
      stringsAsFactors = FALSE
    ),
    sc_qc_funnel = data.frame(
      step = c("Raw", "MinGenes", "MaxMito"),
      n_cells = c(5000, 4200, 3850),
      stringsAsFactors = FALSE
    ),
    spatial_coords = data.frame(
      x = c(10, 20, 30, 40),
      y = c(15, 25, 35, 45),
      cluster = c("Tumor", "Stroma", "Tumor", "Immune"),
      stringsAsFactors = FALSE
    ),
    pathways = data.frame(
      Description = c("Interferon alpha response", "Cell cycle G2M"),
      NES = c(2.3, -1.7),
      p.adjust = c(1e-5, 3e-3),
      stringsAsFactors = FALSE
    ),
    snapshot_metrics = list(SC_Cells = 3850, Bulk_DE = 5, Spatial_Spots = 4)
  )

  sb_all <- ts_storyboard_new(title = "Full 8-Panel Atlas", layout = "2x3", palette = "aaas")
  for (pt in .ts_storyboard_panel_types()) {
    sb_all <- ts_storyboard_add_panel(sb_all, pt, caption = paste("Caption for", pt))
  }
  p1 <- .ts_storyboard_build_panel_plot(sb_all$panels[[1L]], data_bundle = bundle, palette = "aaas")
  expect_s3_class(p1, "ggplot")

  comp_full <- ts_storyboard_compose_figure(sb_all, data_bundle = bundle)
  expect_s3_class(comp_full, "patchwork")

  comp_fallback <- ts_storyboard_compose_figure(sb_all, data_bundle = list())
  expect_s3_class(comp_fallback, "patchwork")
})

test_that("A-AI-08: offline HTML5 export escapes XSS and JSON persistence enforces confinement", {
  skip_if_not_installed("patchwork")
  skip_if_not_installed("htmltools")
  skip_if_not_installed("jsonlite")

  tmp_dir <- tempfile("sb_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

  expect_identical(
    basename(.ts_storyboard_confine_path(file.path(tmp_dir, "ok.json"), allowed_roots = tmp_dir)),
    "ok.json"
  )
  expect_error(.ts_storyboard_confine_path("", allowed_roots = tmp_dir), class = "storyboard_error")
  expect_error(.ts_storyboard_confine_path(file.path(tmp_dir, "..", "bad.json"), allowed_roots = tmp_dir),
               class = "storyboard_error")
  expect_error(.ts_storyboard_confine_path(file.path(tempdir(), "outside.json"), allowed_roots = tmp_dir),
               class = "storyboard_error")

  xss_title <- 'Study <script>alert("xss")</script> & "Canvas"'
  xss_cap   <- '<img src=x onerror="alert(1)"> Note'
  sb <- ts_storyboard_new(title = xss_title, layout = "1x2", journal_preset = "nature_single", palette = "nejm")
  sb <- ts_storyboard_add_panel(sb, "volcano_de", title = "<b>DE</b>", caption = xss_cap)
  sb <- ts_storyboard_add_panel(sb, "narrative_note", title = "Notes", caption = "Offline test")
  sb$panels[[1L]]$panel_id <- 'p" onclick="alert(9)'
  names(sb$panels)[1L] <- sb$panels[[1L]]$panel_id

  bundle <- list(
    bulk_de = data.frame(
      gene = c("TP53", "BRCA1", "MYC"),
      log2FoldChange = c(2.1, -1.9, 0.4),
      padj = c(1e-5, 2e-4, 0.5),
      stringsAsFactors = FALSE
    )
  )

  html_file <- file.path(tmp_dir, "storyboard.html")
  res_html <- ts_storyboard_export_html(sb, html_file, data_bundle = bundle, allowed_roots = tmp_dir)
  expect_true(file.exists(res_html$path))
  expect_equal(res_html$n_panels, 2L)
  expect_gt(res_html$size_bytes, 5000)

  html_txt <- paste(readLines(html_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl("data:image/png;base64,", html_txt, fixed = TRUE))
  expect_false(grepl("https?://", html_txt))
  expect_false(grepl("<script>alert", html_txt, fixed = TRUE))
  expect_false(grepl("<img src=x onerror", html_txt, fixed = TRUE))
  expect_true(grepl("&lt;script&gt;alert", html_txt, fixed = TRUE))
  expect_true(grepl("Biomentat Offline Experiment Storyboard", html_txt, fixed = TRUE))

  json_file <- file.path(tmp_dir, "storyboard.json")
  res_json <- ts_storyboard_save_json(sb, json_file, allowed_roots = tmp_dir)
  expect_true(file.exists(res_json$path))
  expect_equal(res_json$n_panels, 2L)

  sb_back <- ts_storyboard_load_json(json_file, allowed_roots = tmp_dir)
  expect_identical(sb_back$schema, "biomentat-storyboard/v1")
  expect_identical(sb_back$title, xss_title)
  expect_identical(sb_back$layout, "1x2")
  expect_identical(sb_back$journal_preset, "nature_single")
  expect_identical(sb_back$palette, "nejm")
  expect_length(sb_back$panels, 2L)
  expect_identical(sb_back$panels[[1L]]$caption, xss_cap)

  expect_error(ts_storyboard_load_json(json_file, max_bytes = 10L, allowed_roots = tmp_dir),
               class = "storyboard_error")
  bad_json <- file.path(tmp_dir, "bad_schema.json")
  writeLines('{"schema":"other/v0","panels":[]}', bad_json)
  expect_error(ts_storyboard_load_json(bad_json, allowed_roots = tmp_dir),
               class = "storyboard_error")
})

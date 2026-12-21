# =============================================================================
# test-mission1-2-wave2.R — Wave 2 verification (Mission 1 & Mission 2)
# =============================================================================
# Covers:
#   - Mission 1 (#2): sc_journal_figure_presets(), sc_journal_preset_choices_ui(),
#     sc_cvd_filter_css(), sc_cvd_svg_filters_html(),
#     sc_inject_svg_provenance(), sc_inject_png_provenance()
#   - Mission 2 (#3): Generic Omics wired into bulk_report_template.Rmd + PNG exports
#   - Mission 2 (#4): SC traj_glmm_* & Spatial imaging_qc/rankmap_* wired into reports
#     (verifies all chunks in spatial_report_dataset_child.Rmd remain anonymous)
#   - Mission 2 (#7): Bulk DE Parquet export (UI + server + nanoparquet round-trip)
# =============================================================================

source_project_file("tools/pkg_skeleton/R/sc_export.R")

test_that("sc_journal_figure_presets and choices UI are well-formed", {
  presets <- sc_journal_figure_presets()
  expect_true(is.list(presets))
  expected_keys <- c(
    "custom", "nature_single", "nature_1_5", "nature_double",
    "cell_single", "cell_double", "science_single", "science_double",
    "slide_16_9"
  )
  expect_true(all(expected_keys %in% names(presets)))

  ns <- presets$nature_single
  expect_equal(ns$width_mm, 89)
  expect_equal(ns$base_size_pt, 7)
  expect_equal(ns$width_in, 89 / 25.4, tolerance = 1e-6)
  expect_equal(ns$dpi, 300L)

  sc <- presets$science_single
  expect_equal(sc$base_size_pt, 6)
  expect_equal(sc$dpi, 600L)

  choices <- sc_journal_preset_choices_ui()
  expect_true(is.character(choices))
  expect_setequal(unname(choices), names(presets))
  expect_true(all(nzchar(names(choices))))
})

test_that("sc_cvd_filter_css and sc_cvd_svg_filters_html produce valid filters", {
  expect_identical(sc_cvd_filter_css("none"), "none")
  expect_identical(sc_cvd_filter_css("deuteranopia"), "url(#biomentat-cvd-deuteranopia)")
  expect_identical(sc_cvd_filter_css("protanopia"), "url(#biomentat-cvd-protanopia)")
  expect_identical(sc_cvd_filter_css("tritanopia"), "url(#biomentat-cvd-tritanopia)")
  expect_identical(sc_cvd_filter_css("achromatopsia"), "grayscale(100%)")
  expect_identical(sc_cvd_filter_css("unknown"), "none")

  html <- sc_cvd_svg_filters_html()
  expect_match(html, 'id="biomentat-cvd-deuteranopia"', fixed = TRUE)
  expect_match(html, 'id="biomentat-cvd-protanopia"', fixed = TRUE)
  expect_match(html, 'id="biomentat-cvd-tritanopia"', fixed = TRUE)
  expect_match(html, "<feColorMatrix", fixed = TRUE)
})

test_that("sc_inject_svg_provenance embeds escaped RDF metadata after <svg>", {
  tmp_svg <- tempfile(fileext = ".svg")
  on.exit(unlink(tmp_svg), add = TRUE)
  writeLines(c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="100">',
    '  <circle cx="50" cy="50" r="10"/>',
    '</svg>'
  ), tmp_svg)

  ok <- sc_inject_svg_provenance(tmp_svg, list(
    preset = "nature_single",
    plot_type = "dim",
    color_by = "cluster & type <A>",
    n_cells = 1234L
  ))
  expect_true(ok)

  txt <- paste(readLines(tmp_svg, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(txt, "<metadata>", fixed = TRUE)
  expect_match(txt, "<rdf:RDF", fixed = TRUE)
  expect_match(txt, "<dc:creator>Biomentat</dc:creator>", fixed = TRUE)
  expect_match(txt, "<bm:preset>nature_single</bm:preset>", fixed = TRUE)
  expect_match(txt, "<bm:n_cells>1234</bm:n_cells>", fixed = TRUE)
  expect_match(txt, "cluster &amp; type &lt;A&gt;", fixed = TRUE)
  expect_lt(regexpr("<metadata>", txt, fixed = TRUE), regexpr("<circle", txt, fixed = TRUE))
})

test_that("sc_inject_png_provenance injects valid tEXt chunks before IEND", {
  tmp_png <- tempfile(fileext = ".png")
  on.exit(unlink(tmp_png), add = TRUE)
  grDevices::png(tmp_png, width = 32, height = 32)
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot.new()
  grDevices::dev.off()

  orig_size <- file.info(tmp_png)$size
  ok <- sc_inject_png_provenance(tmp_png, list(
    preset = "cell_single",
    reduction = "umap",
    n_cells = 500L
  ))
  expect_true(ok)

  new_size <- file.info(tmp_png)$size
  expect_gt(new_size, orig_size)

  raw_b <- readBin(tmp_png, what = "raw", n = new_size)
  expect_identical(raw_b[1:8], as.raw(c(0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A)))
  iend <- as.raw(c(0x00, 0x00, 0x00, 0x00, 0x49, 0x45, 0x4E, 0x44, 0xAE, 0x42, 0x60, 0x82))
  expect_identical(raw_b[(length(raw_b) - 11L):length(raw_b)], iend)

  raw_ascii <- rawToChar(as.raw(ifelse(as.integer(raw_b) >= 32L & as.integer(raw_b) <= 126L, as.integer(raw_b), 46L)))
  expect_match(raw_ascii, "tEXtSoftware.Biomentat", fixed = TRUE)
  expect_match(raw_ascii, "tEXtBiomentat_preset.cell_single", fixed = TRUE)
  expect_match(raw_ascii, "tEXtBiomentat_reduction.umap", fixed = TRUE)

  if (requireNamespace("png", quietly = TRUE)) {
    img <- png::readPNG(tmp_png)
    expect_equal(dim(img)[1:2], c(32L, 32L))
  }
})

test_that("mod_sc_viz.R wires journal presets, CVD preview, and provenance", {
  src <- paste(readLines(file.path(ts_project_root(), "modules/sc/mod_sc_viz.R"), warn = FALSE), collapse = "\n")
  expect_match(src, "export_journal_preset", fixed = TRUE)
  expect_match(src, "cvd_sim_mode", fixed = TRUE)
  expect_match(src, "export_embed_provenance", fixed = TRUE)
  expect_match(src, "sc_cvd_svg_filters_html()", fixed = TRUE)
  expect_match(src, "sc_inject_svg_provenance", fixed = TRUE)
  expect_match(src, "sc_inject_png_provenance", fixed = TRUE)
})

test_that("Wave 2 report templates wire Generic Omics, traj_glmm, imaging_qc, and RankMap", {
  bulk_rmd <- paste(readLines(file.path(ts_project_root(), "reports/bulk_report_template.Rmd"), warn = FALSE), collapse = "\n")
  expect_match(bulk_rmd, "bulk_feature_meta:", fixed = TRUE)
  expect_match(bulk_rmd, "bulk_ptm_data:", fixed = TRUE)
  expect_match(bulk_rmd, "ts_plot_lipid_chain_heatmap", fixed = TRUE)
  expect_match(bulk_rmd, "ts_plot_lipid_lion_enrichment", fixed = TRUE)
  expect_match(bulk_rmd, "ts_plot_ptm_volcano", fixed = TRUE)
  expect_match(bulk_rmd, "ts_plot_ptm_ksea", fixed = TRUE)
  expect_match(bulk_rmd, "ts_plot_ptm_motif_logo", fixed = TRUE)
  expect_match(bulk_rmd, "ts_plot_metabolomics_msea_bubble", fixed = TRUE)

  sc_rmd <- paste(readLines(file.path(ts_project_root(), "reports/sc_report_template.Rmd"), warn = FALSE), collapse = "\n")
  expect_match(sc_rmd, "traj_glmm_result:", fixed = TRUE)
  expect_match(sc_rmd, "sc_plot_traj_glmm_summary", fixed = TRUE)
  expect_match(sc_rmd, "sc_plot_traj_glmm_dynamics", fixed = TRUE)

  sp_lines <- readLines(file.path(ts_project_root(), "reports/spatial_report_dataset_child.Rmd"), warn = FALSE)
  sp_rmd <- paste(sp_lines, collapse = "\n")
  expect_match(sp_rmd, "ts_plot_spatial_imaging_qc", fixed = TRUE)
  expect_match(sp_rmd, "plot_spatial_rankmap_map", fixed = TRUE)
  expect_match(sp_rmd, "plot_spatial_rankmap_confidence", fixed = TRUE)

  # CRITICAL: every chunk header in spatial_report_dataset_child.Rmd must be anonymous
  chunk_headers <- grep("^```\\{r", sp_lines, value = TRUE)
  expect_gt(length(chunk_headers), 10L)
  named_chunks <- grep("^```\\{r\\s+[A-Za-z0-9_.-]+", chunk_headers, value = TRUE)
  expect_length(named_chunks, 0L)
})

test_that("Bulk DE Parquet export and Generic Omics PNG exports are wired", {
  ui_src <- paste(readLines(file.path(ts_project_root(), "modules/bulk_de/mod_bulk_de_ui.R"), warn = FALSE), collapse = "\n")
  viz_src <- paste(readLines(file.path(ts_project_root(), "modules/bulk_de/mod_bulk_de_viz.R"), warn = FALSE), collapse = "\n")

  expect_match(ui_src, "dl_de_parquet", fixed = TRUE)
  expect_match(viz_src, "output$dl_de_parquet", fixed = TRUE)
  for (id in c("dl_lipid_chain_plot", "dl_lipid_lion_plot", "dl_ptm_volcano_plot",
               "dl_ptm_ksea_plot", "dl_ptm_motif_plot", "dl_metab_msea_plot")) {
    expect_match(viz_src, id, fixed = TRUE)
  }

  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    tmp_pq <- tempfile(fileext = ".parquet")
    on.exit(unlink(tmp_pq), add = TRUE)
    df <- data.frame(gene = c("G1", "G2"), log2FoldChange = c(2.1, -1.5), padj = c(0.001, 0.02))
    nanoparquet::write_parquet(df, tmp_pq)
    rt <- nanoparquet::read_parquet(tmp_pq)
    expect_equal(nrow(rt), 2L)
    expect_equal(as.character(rt$gene), c("G1", "G2"))
  }
})

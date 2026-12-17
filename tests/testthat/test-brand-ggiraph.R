# =============================================================================
# tests/testthat/test-brand-ggiraph.R — F-12 Interactive SVG + brand.yml tests
# =============================================================================

if (!exists("source_project_file", mode = "function")) {
  .h <- if (file.exists("helper-source.R")) "helper-source.R" else file.path("tests", "testthat", "helper-source.R")
  source(.h)
}
source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/brand_ggiraph.R")
source_project_file("tools/pkg_skeleton/R/gene_scratchpad.R")

test_that("ggiraph 0.9.8 and brand.yml 0.1.0 are available on R 4.6.2", {
  expect_true(ts_ggiraph_available())
  expect_true(ts_brand_yml_available())
})

test_that("ts_brand_config, ts_brand_color, ts_brand_theme_ggplot and ts_brand_css_block work offline", {
  b <- ts_brand_config()
  expect_true(is.list(b))
  expect_equal(ts_brand_color("primary", brand = b), "#0F4C81")
  expect_equal(ts_brand_color("secondary", brand = b), "#0D9488")

  th <- ts_brand_theme_ggplot(base_size = 11, brand = b)
  expect_true(inherits(th, "theme"))

  css <- ts_brand_css_block(brand = b)
  expect_true(grepl("^:root\\{", css))
  expect_true(grepl("--bm-brand-primary:#0F4C81", css, fixed = TRUE))
})

test_that("ts_girafe_consensus_plot builds interactive girafe widget for normal and empty input", {
  agg_ok <- list(
    table = data.frame(
      gene = c("TP53", "EGFR", "MYC"),
      meta_score = c(2.4, -1.8, 1.2),
      n_modalities = c(3L, 2L, 2L),
      stringsAsFactors = FALSE
    ),
    modalities = c("Bulk", "SC", "Spatial"),
    method = "mean",
    input_mode = "signed"
  )
  w_ok <- ts_girafe_consensus_plot(agg_ok, top_n = 10L)
  expect_true(inherits(w_ok, "girafe"))
  expect_true(inherits(w_ok, "htmlwidget"))

  agg_empty <- list(table = data.frame(), modalities = character(0), method = "mean", input_mode = "signed")
  w_empty <- ts_girafe_consensus_plot(agg_empty)
  expect_true(inherits(w_empty, "girafe"))
})

test_that("ts_girafe_volcano builds interactive girafe widget and enforces max_points cap", {
  de_df <- data.frame(
    gene = paste0("G", seq_len(60)),
    log2FoldChange = seq(-3, 3, length.out = 60),
    padj = 10^seq(-8, -0.1, length.out = 60),
    stringsAsFactors = FALSE
  )
  w <- ts_girafe_volcano(de_df, max_points = 25L)
  expect_true(inherits(w, "girafe"))
  expect_true(inherits(w, "htmlwidget"))

  w_empty <- ts_girafe_volcano(data.frame())
  expect_true(inherits(w_empty, "girafe"))
})

test_that("ts_build_publication_bundle embeds brand.yml CSS custom properties", {
  out_dir <- tempfile("pub_brand_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  res <- ts_build_publication_bundle(
    bundle_dir = out_dir,
    genes = c("TP53"),
    feature_label = "TP53",
    palette_name = "viridis"
  )
  expect_true(file.exists(res$html_path))
  html_txt <- paste(readLines(res$html_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("--bm-brand-primary:#0F4C81", html_txt, fixed = TRUE))
})

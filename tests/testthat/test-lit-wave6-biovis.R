test_that("LIT-41: Machado CVD matrices, SVG filter defs, perceptual audit, and contact sheet work", {
  mats <- ts_machado_cvd_matrices()
  expect_named(mats, c("normal", "protan", "deutan", "tritan", "gray"))
  expect_equal(dim(mats$deutan), c(3L, 3L))
  expect_equal(rowSums(mats$normal), c(1, 1, 1))

  defs <- ts_cvd_svg_filter_defs()
  html_defs <- as.character(defs)
  expect_match(html_defs, "ts-cvd-deutan")
  expect_match(html_defs, "ts-cvd-protan")
  expect_match(html_defs, "ts-cvd-tritan")
  expect_match(html_defs, "linearRGB")

  aud_ok <- ts_audit_palette_perceptual(c("#0072B2", "#E69F00", "#009E73"))
  expect_equal(aud_ok$n_colors, 3L)
  expect_true(is.finite(aud_ok$min_delta_e))
  expect_true(is.finite(aud_ok$min_cvd_delta_e))
  expect_true(aud_ok$status %in% c("pass", "warn", "fail"))

  aud_bad <- ts_audit_palette_perceptual(c("#FF0000", "#00AA00"))
  expect_true(aud_bad$status %in% c("warn", "fail"))

  p_sheet <- ts_plot_cvd_contact_sheet(c("#011959", "#33675E", "#DF9E4C", "#FACCFA"))
  expect_s3_class(p_sheet, "ggplot")
})

test_that("LIT-41: palettes.R exposes Crameri/scico scientific palettes", {
  ch <- ts_palette_choices()
  expect_true(all(c("batlow", "vik", "roma", "lipari", "bam") %in% unname(ch)))
  sc <- sc_continuous_scale(palette = "batlow", aesthetic = "fill")
  expect_s3_class(sc, "ScaleContinuous")
})

test_that("LIT-42: Inline visual DT SVG cells preserve numeric data-order", {
  fdr_svg <- ts_dt_svg_fdr_bar(c(1e-8, 0.05, NA))
  expect_length(fdr_svg, 3L)
  expect_match(fdr_svg[1L], "<svg")
  expect_match(fdr_svg[1L], "data-order=\"8\"")
  expect_match(fdr_svg[3L], "data-order=\"0\"")

  ci_svg <- ts_dt_svg_forest_ci(c(1.5, -1.2, 0.1), c(0.8, -2.0, -0.5), c(2.2, -0.4, 0.7))
  expect_length(ci_svg, 3L)
  expect_match(ci_svg[1L], "#DC2626")
  expect_match(ci_svg[2L], "#2563EB")
  expect_match(ci_svg[3L], "#64748B")

  dot_svg <- ts_dt_svg_dot_strip(c(1, 2, 1.5), c(4, 5, 4.5))
  expect_match(dot_svg, "<svg")
  expect_match(dot_svg, "data-order=")

  df <- data.frame(gene = c("G1", "G2"), padj = c(0.001, 0.2), est = c(1.2, -0.3), lo = c(0.5, -0.9), hi = c(1.9, 0.3))
  out <- ts_dt_add_visual_cells(df, fdr_col = "padj", est_col = "est", lo_col = "lo", hi_col = "hi")
  expect_true(all(c("FDR_bar", "CI_forest") %in% colnames(out)))
  expect_equal(nrow(out), 2L)
})

test_that("LIT-43: HOPs deterministic draws and inline SVG player work without mutating RNG", {
  df <- data.frame(x = seq(0, 10, length.out = 8), y = sin(seq(0, 3, length.out = 8)), se = 0.15)
  hops1 <- ts_compute_hops_draws(df, n_draws = 12L, seed = 99L)
  hops2 <- ts_compute_hops_draws(df, n_draws = 12L, seed = 99L)
  expect_equal(hops1$n_draws, 12L)
  expect_equal(hops1$draws[[1L]]$y, hops2$draws[[1L]]$y)

  ui <- ts_render_hops_svg(hops1, title = "Test HOPs", id = "test_hops")
  txt <- as.character(ui)
  expect_match(txt, "ts-hop-frame")
  expect_match(txt, "Draw 1/12")
  expect_match(txt, "Animate")
})

test_that("LIT-44: Figure Studio physical-mm font audit checks print scale", {
  p_ok <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    ggplot2::theme_minimal(base_size = 10)
  aud_ok <- ts_figure_studio_mm_audit(p_ok, width_mm = 120, height_mm = 90)
  expect_equal(aud_ok$status, "pass")
  expect_true(aud_ok$axis_text_pt >= 7)

  p_tiny <- p_ok + ggplot2::theme(axis.text = ggplot2::element_text(size = 4))
  aud_tiny <- ts_figure_studio_mm_audit(p_tiny, width_mm = 55, height_mm = 55)
  expect_equal(aud_tiny$status, "fail")
})

test_that("LIT-45: Pre-flight sanity traffic-light strip and attrition Sankey render", {
  checks <- list(
    norm  = list(label = "Norm/RLE", status = "pass", detail = "OK"),
    calib = list(label = "Calib", status = "warn", detail = "lambda=1.18"),
    reps  = list(label = "ICC", status = "fail", detail = "n=2"),
    model = list(label = "Fit", status = "na", detail = "Pending")
  )
  att <- data.frame(stage = c("Raw", "QC", "Filtered", "Sig"), count = c(1000, 820, 600, 45))
  ui <- ts_stat_sanity_strip_ui(checks, attrition = att)
  txt <- as.character(ui)
  expect_match(txt, "Norm/RLE")
  expect_match(txt, "Pipeline attrition")
  expect_match(txt, "<polygon")
})

test_that("LIT-46: Trelliscope small-multiples gallery renders sortable cards", {
  cards <- list(
    list(id = "c1", title = "GeneA", badge = "FDR 1e-4", score = 4.2, body = htmltools::tags$div("A")),
    list(id = "c2", title = "GeneB", badge = "FDR 2e-2", score = 1.7, body = htmltools::tags$div("B"))
  )
  ui <- ts_trelliscope_gallery_ui(cards, ncol = 3L, id = "test_trelli")
  txt <- as.character(ui)
  expect_match(txt, "ts-trelli-card")
  expect_match(txt, "2 cards")
  expect_match(txt, "repeat\\(3,minmax\\(0,1fr\\)\\)")
})

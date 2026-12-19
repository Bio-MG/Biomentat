# =============================================================================
# test-sc-webgl-vector-export-h24.R — H-24 (SVG/PDF WebGL2 1M Export vs plotomics)
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "sc_webgl_scatter.R"), local = FALSE)
})

test_that("H-24 pure_vector SVG export works for discrete and continuous coloring", {
  set.seed(123)
  df <- data.frame(
    x = rnorm(200),
    y = rnorm(200),
    cluster = sample(c("T-cell", "B-cell", "Monocyte", "NK"), 200, replace = TRUE),
    expr = runif(200, 0, 5),
    stringsAsFactors = FALSE
  )

  tmp_disc <- tempfile(fileext = ".svg")
  on.exit(unlink(tmp_disc), add = TRUE)
  res_d <- ts_export_webgl_scatter_vector(
    df, tmp_disc, format = "svg", color_col = "cluster",
    title = "Discrete Test", mode = "pure_vector"
  )
  expect_identical(res_d$mode, "pure_vector")
  expect_identical(res_d$format, "svg")
  expect_equal(res_d$n_cells, 200L)
  expect_true(file.exists(tmp_disc) && res_d$file_bytes > 500)
  txt_d <- paste(readLines(tmp_disc, warn = FALSE), collapse = "\n")
  expect_true(grepl("<svg", txt_d, fixed = TRUE))
  expect_true(grepl("<circle", txt_d, fixed = TRUE))
  expect_true(grepl('id="plot-frame"', txt_d, fixed = TRUE))
  expect_true(grepl('id="legend-group"', txt_d, fixed = TRUE))

  tmp_cont <- tempfile(fileext = ".svg")
  on.exit(unlink(tmp_cont), add = TRUE)
  res_c <- ts_export_webgl_scatter_vector(
    df, tmp_cont, format = "svg", color_col = "expr",
    title = "Continuous Test", mode = "pure_vector"
  )
  txt_c <- paste(readLines(tmp_cont, warn = FALSE), collapse = "\n")
  expect_true(grepl("linearGradient", txt_c, fixed = TRUE))
  expect_true(grepl("<circle", txt_c, fixed = TRUE))
})

test_that("H-24 hybrid SVG and PDF export embed PNG base64 point layer with vector axes", {
  set.seed(456)
  df <- data.frame(
    x = rnorm(5000),
    y = rnorm(5000),
    cluster = paste0("C", sample.int(6L, 5000, replace = TRUE)),
    stringsAsFactors = FALSE
  )

  tmp_svg <- tempfile(fileext = ".svg")
  tmp_pdf <- tempfile(fileext = ".pdf")
  on.exit(unlink(c(tmp_svg, tmp_pdf)), add = TRUE)

  res_svg <- ts_export_webgl_scatter_vector(
    df, tmp_svg, format = "svg", color_col = "cluster", mode = "hybrid", dpi = 150L
  )
  expect_identical(res_svg$mode, "hybrid")
  expect_true(file.exists(tmp_svg) && res_svg$file_bytes > 500)
  txt <- paste(readLines(tmp_svg, warn = FALSE), collapse = "\n")
  expect_true(grepl("data:image/png;base64,", txt, fixed = TRUE))
  expect_true(grepl('id="plot-frame"', txt, fixed = TRUE))
  expect_true(grepl('id="legend-group"', txt, fixed = TRUE))

  res_pdf <- ts_export_webgl_scatter_vector(
    df, tmp_pdf, format = "pdf", color_col = "cluster", mode = "hybrid", dpi = 150L
  )
  expect_identical(res_pdf$format, "pdf")
  expect_identical(res_pdf$mode, "hybrid")
  expect_true(file.exists(tmp_pdf) && res_pdf$file_bytes > 500)
  hdr <- readBin(tmp_pdf, what = "raw", n = 5L)
  expect_identical(rawToChar(hdr), "%PDF-")
})

test_that("H-24 auto mode switching and error handling work properly", {
  df_small <- data.frame(x = rnorm(50), y = rnorm(50))
  df_large <- data.frame(x = rnorm(150), y = rnorm(150))
  tmp1 <- tempfile(fileext = ".svg")
  tmp2 <- tempfile(fileext = ".svg")
  on.exit(unlink(c(tmp1, tmp2)), add = TRUE)

  r1 <- ts_export_webgl_scatter_vector(df_small, tmp1, pure_vector_max_cells = 100L)
  r2 <- ts_export_webgl_scatter_vector(df_large, tmp2, pure_vector_max_cells = 100L)
  expect_identical(r1$mode, "pure_vector")
  expect_identical(r2$mode, "hybrid")

  expect_error(
    ts_export_webgl_scatter_vector(data.frame(), tmp1),
    class = "sc_webgl_error"
  )
  expect_error(
    ts_export_webgl_scatter_vector(data.frame(a = 1:3, b = 1:3), tmp1, x_col = "x"),
    class = "sc_webgl_error"
  )
})

test_that("H-24 ts_benchmark_webgl_vector_export returns expected schema", {
  bm <- ts_benchmark_webgl_vector_export(n_cells = 10000L, formats = c("svg", "pdf"), dpi = 150L)
  expect_true(is.data.frame(bm) && nrow(bm) == 2L)
  expect_true(all(c(
    "n_cells", "format", "mode", "dpi", "elapsed_ms",
    "file_bytes", "vs_plotomics_ms", "faster_than_plotomics"
  ) %in% colnames(bm)))
  expect_true(all(bm$elapsed_ms >= 0))
  expect_true(all(bm$file_bytes > 500))
})

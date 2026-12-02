# =============================================================================
# test-mod-spatial-viz-clip-quantiles.R — BK-04 clip_quantiles in Spatial
# =============================================================================

test_that("BK-04 : mod_spatial_viz.R expose clip_quantiles (UI + i18n + rendu)", {
  src <- paste(readLines(file.path(ts_project_root(),
                                   "modules/spatial/mod_spatial_viz.R"),
                         warn = FALSE), collapse = "\n")
  expect_match(src, 'checkboxInput\\(ns\\("clip_quantiles"\\)')
  expect_match(src, 'updateCheckboxInput\\(session,\\s*"clip_quantiles"')
  expect_match(src, 'spatial_clip_quantile_values\\(')
})

test_that("BK-04 : render_spatial_static_map supporte clip_quantiles = FALSE/TRUE sans casser le defaut", {
  skip_if_not_installed("ggplot2")
  e <- new.env(parent = globalenv())
  root <- ts_project_root()
  for (f in c("tools/pkg_skeleton/R/palettes.R",
              "tools/pkg_skeleton/R/theme.R",
              "tools/pkg_skeleton/R/spatial_plotting.R",
              "tools/pkg_skeleton/R/spatial_export.R")) {
    sys.source(file.path(root, f), envir = e)
  }
  df <- data.frame(
    x = seq_len(100),
    y = seq_len(100),
    value = c(0, seq(1, 10, length.out = 98), 1000)
  )
  p_default <- e$render_spatial_static_map(df)
  p_false   <- e$render_spatial_static_map(df, clip_quantiles = FALSE)
  p_true    <- e$render_spatial_static_map(df, clip_quantiles = TRUE)

  expect_s3_class(p_default, "ggplot")
  expect_s3_class(p_false, "ggplot")
  expect_s3_class(p_true, "ggplot")
  expect_identical(p_default$data$value, df$value)
  expect_identical(p_false$data$value, df$value)
  expect_lt(max(p_true$data$value, na.rm = TRUE), 1000)
  expect_gt(min(p_true$data$value, na.rm = TRUE), 0)
})

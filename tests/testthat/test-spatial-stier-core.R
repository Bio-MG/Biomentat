# =============================================================================
# tests/testthat/test-spatial-stier-core.R
# Surgical tests for SP-01, SP-03, SP-04, SP-12 (spatial_stier_core.R)
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "spatial_stier_core.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "spatial_stier_core.R")
  )
  p <- candidates[file.exists(candidates)][1L]
  if (!is.na(p)) source(p, local = FALSE)
})

test_that("SP-01 ts_spatial_density_mode and auto-switching plot work", {
  expect_equal(ts_spatial_density_mode(100, threshold = 500), "points")
  expect_equal(ts_spatial_density_mode(500, threshold = 500), "points")
  expect_equal(ts_spatial_density_mode(501, threshold = 500), "density")
  expect_error(ts_spatial_density_mode(-5), class = "spatial_stier_core_error")

  set.seed(1)
  df <- data.frame(
    x = rnorm(120),
    y = rnorm(120),
    cluster = sample(c("A", "B", "C"), 120, replace = TRUE)
  )
  p_pts <- ts_plot_spatial_auto_density(df, color_col = "cluster", threshold = 500)
  expect_s3_class(p_pts, "ggplot")
  expect_equal(attr(p_pts, "ts_render_mode"), "points")

  p_den <- ts_plot_spatial_auto_density(df, threshold = 50, bins = 12)
  expect_s3_class(p_den, "ggplot")
  expect_equal(attr(p_den, "ts_render_mode"), "density")
})

test_that("SP-03 concentric ROI infiltration computes signed distances and plots", {
  set.seed(2)
  df <- data.frame(
    x = runif(100, 0, 10),
    y = runif(100, 0, 10),
    grp = sample(c("Tcell", "Macrophage"), 100, replace = TRUE)
  )
  df$in_roi <- ((df$x - 5)^2 + (df$y - 5)^2) <= 2.5^2

  res <- ts_spatial_concentric_infiltration(df, roi_col = "in_roi", group_col = "grp", n_bins = 8)
  expect_true(is.list(res))
  expect_true(res$n_roi > 0L && res$n_outside > 0L)
  expect_true(any(res$table$dist_mid < 0))
  expect_true(any(res$table$dist_mid > 0))
  expect_equal(nrow(res$table), 8L * 2L)

  p <- ts_plot_spatial_concentric_infiltration(res, metric = "density")
  expect_s3_class(p, "ggplot")
})

test_that("SP-04 hierarchical treemap layout sums to 100% and plots", {
  df <- data.frame(
    niche = rep(c("Tumor", "Stroma", "Immune"), times = c(50, 30, 20)),
    cluster = c(
      rep(c("C1", "C2"), times = c(30, 20)),
      rep(c("C3", "C4"), times = c(18, 12)),
      rep(c("C5", "C6"), times = c(10, 10))
    ),
    stringsAsFactors = FALSE
  )
  lay <- ts_spatial_treemap_layout(df, parent_col = "niche", child_col = "cluster")
  expect_equal(nrow(lay), 6L)
  expect_equal(sum(lay$pct), 100, tolerance = 1e-6)
  expect_true(all(lay$xmax > lay$xmin))
  expect_true(all(lay$ymax > lay$ymin))

  p <- ts_plot_spatial_treemap(lay)
  expect_s3_class(p, "ggplot")
})

test_that("SP-12 FOV & negative-probe outlier strip flags outliers without dropping rows", {
  set.seed(3)
  df <- data.frame(
    fov = rep(paste0("FOV_", 1:10), each = 5),
    nCount = rnorm(50, 1000, 50),
    neg_probe_1 = rnorm(50, 2, 0.3),
    stringsAsFactors = FALSE
  )
  df$nCount[df$fov == "FOV_10"] <- 3000
  df$neg_probe_1[df$fov == "FOV_10"] <- 12

  res <- ts_spatial_qc_outlier_strip(
    df,
    fov_col = "fov",
    metric_cols = "nCount",
    neg_probe_cols = "neg_probe_1",
    z_thresh = 2.5
  )
  expect_equal(nrow(res$summary), 10L)
  expect_true(res$n_flagged >= 1L)
  expect_equal(res$summary$status[res$summary$fov == "FOV_10"], "Flagged")

  p <- ts_plot_spatial_qc_outlier_strip(res)
  expect_s3_class(p, "ggplot")
})

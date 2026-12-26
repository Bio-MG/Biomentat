# =============================================================================
# tests/testthat/test-cross-omics-ai-views.R
# Surgical tests for AM-AI-08, AM-AI-09, AM-AI-13 (cross_omics_ai_views.R)
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "cross_omics_ai_views.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "cross_omics_ai_views.R")
  )
  p <- candidates[file.exists(candidates)][1L]
  if (!is.na(p)) source(p, local = FALSE)
})

test_that("AM-AI-09 quantile color bounds clip extreme outliers cleanly", {
  x <- c(-100, -1, -0.5, 0, 0.2, 0.5, 0.8, 1.0, 1.2, 50)
  qb <- ts_quantile_color_bounds(x, probs = c(0.10, 0.90), symmetric = TRUE, center = 0)
  expect_true(is.list(qb))
  expect_equal(length(qb$limits), 2L)
  expect_equal(qb$limits[1L], -qb$limits[2L], tolerance = 1e-8)
  expect_true(qb$n_low_clipped >= 1L)
  expect_true(qb$n_high_clipped >= 1L)
  expect_true(all(qb$clipped >= qb$limits[1L] & qb$clipped <= qb$limits[2L]))

  expect_error(ts_quantile_color_bounds(c(NA_real_, Inf)), class = "cross_omics_ai_views_error")
  expect_error(ts_quantile_color_bounds(1:5, probs = c(0.9, 0.1)), class = "cross_omics_ai_views_error")
})

test_that("AM-AI-08 pathway node grid heatmap renders with and without clipping", {
  mat <- matrix(
    c(-15, -1.2, 0.3, 1.4,
       0.2,  0.8, 1.1, 12.0,
      -0.9, -0.2, 0.5, 0.9),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("TP53", "STAT3", "IFNG"), c("Bulk_A", "Bulk_B", "SC_A", "Spatial_A"))
  )
  p_clip <- ts_plot_pathway_node_grid(
    mat,
    omics_layer = c("Bulk", "Bulk", "SC", "Spatial"),
    use_quantile_bounds = TRUE
  )
  expect_s3_class(p_clip, "ggplot")
  lims_clip <- attr(p_clip, "ts_color_limits")
  expect_true(lims_clip[2L] < 15)

  p_raw <- ts_plot_pathway_node_grid(mat, use_quantile_bounds = FALSE)
  expect_s3_class(p_raw, "ggplot")
  expect_equal(attr(p_raw, "ts_color_limits")[2L], 15, tolerance = 1e-6)
})

test_that("AM-AI-13 workflow plan diff classifies added, removed, changed, unchanged", {
  plan_a <- list(norm = "log1p", hvg = 2000, pca_dims = 30, old_step = TRUE)
  plan_b <- list(norm = "log1p", hvg = 3000, pca_dims = 30, new_step = "harmony")

  res <- ts_workflow_plan_diff(plan_a, plan_b)
  expect_equal(res$n_added, 1L)
  expect_equal(res$n_removed, 1L)
  expect_equal(res$n_changed, 1L)
  expect_equal(res$n_unchanged, 2L)

  txt <- ts_format_workflow_plan_diff(res)
  expect_match(txt, "\\+ new_step: harmony")
  expect_match(txt, "- old_step: TRUE")
  expect_match(txt, "~ hvg: 2000 -> 3000")
  expect_match(txt, "= norm: log1p")
})

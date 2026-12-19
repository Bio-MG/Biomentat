# =============================================================================
# test-spatial-imaging-qc-h19.R — H-19 SpaceTrooper-style Imaging Spatial QC
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "theme.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "spatial_stats.R"), local = FALSE)
})

test_that("ts_spatial_imaging_qc computes bounded [0,1] scores and flags low-count, low-density, and FOV border outliers", {
  set.seed(2026)
  n <- 60L
  area <- runif(n, 80, 180)
  counts <- round(area * 2.5 + rnorm(n, 0, 15))
  features <- pmax(5L, round(counts * 0.4))
  x <- runif(n, 20, 180)
  y <- runif(n, 20, 180)
  fov <- rep(c("FOV_A", "FOV_B"), each = n / 2L)

  # Inject synthetic QC failure modes
  counts[1L] <- 2 # LOW_COUNT
  area[2L] <- 5000; counts[2L] <- 80 # LOW_DENSITY (normal count, huge area)
  x[3L] <- 0.5; y[3L] <- 0.5 # BORDER_ARTIFACT (near FOV_A min edge)

  meta <- data.frame(
    nCount_Spatial = counts,
    nFeature_Spatial = features,
    cell_area = area,
    fov = fov,
    row.names = paste0("cell_", seq_len(n))
  )
  coords <- data.frame(x = x, y = y)

  res <- ts_spatial_imaging_qc(meta, coords = coords, border_dist_min = 10, mad_thresh = 3)
  expect_true(is.list(res))
  expect_equal(nrow(res$scores), n)
  expect_true(all(res$scores$qc_score >= 0 & res$scores$qc_score <= 1))
  expect_identical(as.character(res$scores$qc_flag[1L]), "LOW_COUNT")
  expect_identical(as.character(res$scores$qc_flag[2L]), "LOW_DENSITY")
  expect_identical(as.character(res$scores$qc_flag[3L]), "BORDER_ARTIFACT")
  expect_true(res$summary$pass_rate > 0.5 && res$summary$pass_rate < 1)
  expect_identical(res$summary$engine, "pure_r_glm")
})

test_that("ts_plot_spatial_imaging_qc returns valid ggplot objects for all 3 plot types", {
  set.seed(7)
  n <- 30L
  meta <- data.frame(
    transcript_counts = round(runif(n, 40, 200)),
    n_genes = round(runif(n, 15, 80)),
    Area.um2 = runif(n, 50, 150),
    FOV = rep(c("F1", "F2"), each = 15L),
    x = runif(n, 0, 100),
    y = runif(n, 0, 100)
  )
  res <- ts_spatial_imaging_qc(meta)

  p1 <- ts_plot_spatial_imaging_qc(res, plot_type = "score_map")
  p2 <- ts_plot_spatial_imaging_qc(res, plot_type = "density_vs_area")
  p3 <- ts_plot_spatial_imaging_qc(res, plot_type = "fov_summary")
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
  expect_s3_class(p3, "ggplot")
})

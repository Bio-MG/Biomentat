# =============================================================================
# test-spatial-voyager.R — H-11 Voyager spatial autocorrelation tests
# =============================================================================

source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/spatial_stats.R")

.voyager_test_fixture <- function() {
  set.seed(42)
  xy <- expand.grid(x = 1:8, y = 1:8)
  n <- nrow(xy)
  coords <- data.frame(
    id = paste0("S", seq_len(n)),
    x = as.numeric(xy$x),
    y = as.numeric(xy$y),
    stringsAsFactors = FALSE
  )
  mat <- matrix(stats::rnorm(3L * n, mean = 2, sd = 0.4), nrow = 3L,
                dimnames = list(c("G_grad", "G_partner", "G_noise"), coords$id))
  mat["G_grad", ] <- coords$x + coords$y + stats::rnorm(n, 0, 0.1)
  mat["G_partner", ] <- coords$x + coords$y + stats::rnorm(n, 0, 0.25)
  list(coords = coords, expr_mat = mat)
}

test_that("compute_spatial_voyager_autocorr computes Moran's I and Geary's C on real SFE", {
  skip_if_not_installed("Voyager")
  skip_if_not_installed("SpatialFeatureExperiment")
  fx <- .voyager_test_fixture()

  res_m <- compute_spatial_voyager_autocorr(
    coords = fx$coords, expr_mat = fx$expr_mat,
    features = c("G_grad", "G_noise"), k_neighbors = 6L, method = "moran"
  )
  expect_identical(res_m$method, "moran")
  expect_identical(res_m$n_spots, 64L)
  expect_true(is.data.frame(res_m$global_stats))
  i_grad <- res_m$global_stats$value[res_m$global_stats$feature == "G_grad"]
  i_noise <- res_m$global_stats$value[res_m$global_stats$feature == "G_noise"]
  expect_gt(i_grad, 0.5)
  expect_gt(i_grad, i_noise)

  res_g <- compute_spatial_voyager_autocorr(
    coords = fx$coords, expr_mat = fx$expr_mat,
    features = c("G_grad", "G_noise"), k_neighbors = 6L, method = "geary"
  )
  c_grad <- res_g$global_stats$value[res_g$global_stats$feature == "G_grad"]
  expect_lt(c_grad, 0.5)
})

test_that("compute_spatial_voyager_autocorr computes Local Moran LISA and Lee's L", {
  skip_if_not_installed("Voyager")
  skip_if_not_installed("SpatialFeatureExperiment")
  fx <- .voyager_test_fixture()

  res_lm <- compute_spatial_voyager_autocorr(
    coords = fx$coords, expr_mat = fx$expr_mat,
    features = c("G_grad"), k_neighbors = 6L, method = "localmoran"
  )
  expect_identical(nrow(res_lm$local_df), 64L)
  expect_true(all(c("id", "x", "y", "feature", "local_i", "p_value", "quadrant") %in%
                    colnames(res_lm$local_df)))

  res_lee <- compute_spatial_voyager_autocorr(
    coords = fx$coords, expr_mat = fx$expr_mat,
    features = c("G_grad", "G_partner"), k_neighbors = 6L, method = "lee"
  )
  expect_identical(nrow(res_lee$lee_df), 1L)
  expect_gt(res_lee$lee_df$lee_L[1L], 0.4)

  p_glob <- plot_spatial_voyager_global(res_lee)
  p_loc <- plot_spatial_voyager_local(res_lm, feature = "G_grad")
  expect_s3_class(p_glob, "ggplot")
  expect_s3_class(p_loc, "ggplot")
})

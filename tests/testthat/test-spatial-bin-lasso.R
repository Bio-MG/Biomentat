test_that("F-06 spatial_aggregate_bins preserves native and aggregates 8/16/32 um bins with member_ids", {
  root <- normalizePath(file.path(test_path("..", "..")), winslash = "/")
  source(file.path(root, "tools/pkg_skeleton/R/defaults.R"))
  source(file.path(root, "tools/pkg_skeleton/R/spatial_bin_lasso.R"))

  set.seed(11)
  n <- 100L
  df <- data.frame(
    id = paste0("spot_", seq_len(n)),
    x = runif(n, 0, 1000),
    y = runif(n, 0, 1000),
    cluster = rep(c("C0", "C1"), each = 50),
    value = rnorm(n, 5, 1),
    stringsAsFactors = FALSE
  )

  native <- spatial_aggregate_bins(df, bin_size_um = 0)
  expect_equal(nrow(native), n)
  expect_true(all(native$n_spots == 1L))
  expect_equal(spatial_expand_bin_selection(c("spot_1", "spot_2"), native), c("spot_1", "spot_2"))

  binned <- spatial_aggregate_bins(df, bin_size_um = 32, value_col = "value")
  expect_true(nrow(binned) < n && nrow(binned) >= 4L)
  expect_equal(sum(binned$n_spots), n)
  expect_true("member_ids" %in% colnames(binned))

  expanded <- spatial_expand_bin_selection(binned$id[1:2], binned)
  expect_equal(length(expanded), sum(binned$n_spots[1:2]))
  expect_true(all(expanded %in% df$id))
})

test_that("F-06 spatial_combine_dual_lasso handles replace, intersect, union, and diff", {
  root <- normalizePath(file.path(test_path("..", "..")), winslash = "/")
  source(file.path(root, "tools/pkg_skeleton/R/defaults.R"))
  source(file.path(root, "tools/pkg_skeleton/R/spatial_bin_lasso.R"))

  sp <- c("s1", "s2", "s3")
  um <- c("s2", "s3", "s4")

  expect_equal(spatial_combine_dual_lasso(sp, um, "replace", "spatial"), sp)
  expect_equal(spatial_combine_dual_lasso(sp, um, "replace", "umap"), um)
  expect_equal(spatial_combine_dual_lasso(sp, um, "intersect", "spatial"), c("s2", "s3"))
  expect_equal(spatial_combine_dual_lasso(sp, um, "union", "spatial"), c("s1", "s2", "s3", "s4"))
  expect_equal(spatial_combine_dual_lasso(sp, um, "diff", "spatial"), "s1")
  # Edge: if one side is empty in intersect, returns the non-empty side
  expect_equal(spatial_combine_dual_lasso(sp, character(0), "intersect", "spatial"), sp)
})

test_that("F-06 spatial_summarize_lasso_selection computes tissue percentage and top cluster", {
  root <- normalizePath(file.path(test_path("..", "..")), winslash = "/")
  source(file.path(root, "tools/pkg_skeleton/R/defaults.R"))
  source(file.path(root, "tools/pkg_skeleton/R/spatial_bin_lasso.R"))

  df <- data.frame(
    id = paste0("s", 1:10),
    cluster = c(rep("Tumor", 4), rep("Stroma", 6)),
    stringsAsFactors = FALSE
  )
  sm <- spatial_summarize_lasso_selection(df, c("s1", "s2", "s3", "s5"))
  expect_equal(sm$n_selected, 4L)
  expect_equal(sm$n_total, 10L)
  expect_equal(sm$pct_tissue, 40)
  expect_equal(sm$top_cluster, "Tumor")
  expect_equal(sm$top_cluster_pct, 75)

  sm0 <- spatial_summarize_lasso_selection(df, character(0))
  expect_equal(sm0$n_selected, 0L)
  expect_true(is.na(sm0$top_cluster))
})

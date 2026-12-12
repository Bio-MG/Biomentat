source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/spatial_niche.R")

test_that("H-10 compute_spatial_hoodscan et plots fonctionnent sur donnees spatiales", {
  skip_if_not_installed("hoodscanR")
  skip_if_not_installed("SpatialExperiment")

  set.seed(123)
  n <- 90L
  coords <- data.frame(
    id = paste0("cell_", seq_len(n)),
    x = c(runif(30, 0, 30), runif(30, 35, 65), runif(30, 70, 100)),
    y = runif(n, 0, 100),
    stringsAsFactors = FALSE
  )
  groups <- stats::setNames(
    c(rep("Tumor", 30), rep("Tcell", 30), rep("Macrophage", 30)),
    coords$id
  )

  res <- compute_spatial_hoodscan(coords, groups, k = 15L, n_clusters = 3L)
  expect_true(is.list(res))
  expect_true(is.data.frame(res$assignments))
  expect_identical(nrow(res$assignments), n)
  expect_true(all(c("id", "hood_cluster", "entropy", "perplexity", "cell_annotation") %in% colnames(res$assignments)))
  expect_true(all(is.finite(res$assignments$entropy)))
  expect_true(all(is.finite(res$assignments$perplexity)))
  expect_true(is.matrix(res$colocal_matrix))
  expect_identical(dim(res$colocal_matrix), c(3L, 3L))
  expect_true(is.data.frame(res$cluster_summary))

  p_col <- plot_spatial_hoodscan_colocal(res$colocal_matrix)
  p_ent <- plot_spatial_hoodscan_entropy(res$assignments)
  expect_s3_class(p_col, "ggplot")
  expect_s3_class(p_ent, "ggplot")

  expect_error(compute_spatial_hoodscan(coords[1:5, ], groups[1:5]), class = "spatial_niche_error")
})

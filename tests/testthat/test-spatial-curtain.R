# tests/testthat/test-spatial-curtain.R — BK-66 Spatial Split Curtain Slider tests

if (!exists("spatial_curtain_partition", mode = "function")) {
  mod_path <- testthat::test_path("../../modules/spatial/mod_spatial_viz.R")
  if (file.exists(mod_path)) {
    suppressMessages(source(mod_path, local = FALSE))
  }
}

test_that("spatial_curtain_partition splits x and y cleanly at split_pct", {
  skip_if_not(exists("spatial_curtain_partition", mode = "function"),
              "spatial_curtain_partition not loaded")
  df <- data.frame(
    id = paste0("s", 1:5),
    x = c(0, 25, 50, 75, 100),
    y = c(10, 20, 30, 40, 50),
    stringsAsFactors = FALSE
  )
  px <- spatial_curtain_partition(df, split_pct = 50, axis = "x")
  expect_equal(px$cutoff, 50)
  expect_equal(px$side, c("A", "A", "A", "B", "B"))

  px0 <- spatial_curtain_partition(df, split_pct = 0, axis = "x")
  expect_equal(px0$side, c("A", "B", "B", "B", "B"))

  py <- spatial_curtain_partition(df, split_pct = 25, axis = "y")
  expect_equal(py$cutoff, 20)
  expect_equal(py$side, c("A", "A", "B", "B", "B"))
})

test_that("spatial_curtain_available_layers and resolve_layer handle QC, cluster, deconv, and genes", {
  skip_if_not(exists("spatial_curtain_available_layers", mode = "function"),
              "spatial_curtain_available_layers not loaded")
  set.seed(1)
  mat <- Matrix::Matrix(matrix(rpois(60, 4), nrow = 6, ncol = 10), sparse = TRUE)
  rownames(mat) <- paste0("G", 1:6)
  colnames(mat) <- paste0("spot_", 1:10)
  sk <- SeuratObject::CreateSeuratObject(counts = mat)
  sk <- SeuratObject::SetAssayData(sk, layer = "data", new.data = log1p(mat))

  sp_obj <- list(sketch = sk)
  srv <- list(
    cluster_labels = stats::setNames(rep(c("C0", "C1"), 5), colnames(sk)),
    qc_metrics = data.frame(id = colnames(sk), nCount = seq_len(10) * 100),
    deconv_props = data.frame(id = colnames(sk), Astro = seq(0.1, 1.0, length.out = 10))
  )

  avail <- spatial_curtain_available_layers(sp_obj, srv)
  expect_true("cluster" %in% avail)
  expect_true("qc:nCount" %in% avail)
  expect_true("deconv:Astro" %in% avail)
  expect_true("gene:G1" %in% avail)

  r_cl <- spatial_curtain_resolve_layer("cluster", colnames(sk), sp_obj, srv)
  expect_true(r_cl$is_discrete)
  expect_equal(length(r_cl$values), 10L)

  r_g <- spatial_curtain_resolve_layer("gene:G1", colnames(sk), sp_obj, srv)
  expect_false(r_g$is_discrete)
  expect_equal(length(r_g$values), 10L)
})

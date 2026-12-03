# =============================================================================
# test-wave8-anndatar-rarr.R — Wave 8 R 4.6.2 / Bioc 3.24 smoke tests
# =============================================================================

testthat::test_that("Wave 8: edgeR >= 5.0.0 and limma >= 4.0.0 run cleanly on R 4.6.2", {
  testthat::skip_if_not_installed("edgeR")
  testthat::skip_if_not_installed("limma")

  testthat::expect_true(utils::packageVersion("edgeR") >= "5.0.0")
  testthat::expect_true(utils::packageVersion("limma") >= "4.0.0")

  set.seed(42)
  counts <- matrix(rpois(200, lambda = 20), nrow = 40, ncol = 5,
                   dimnames = list(paste0("G", 1:40), paste0("S", 1:5)))
  grp <- factor(c("A", "A", "B", "B", "B"))
  design <- stats::model.matrix(~ grp)

  dge <- edgeR::DGEList(counts = counts, group = grp)
  dge <- edgeR::calcNormFactors(dge)
  fit_ql <- edgeR::glmQLFit(dge, design)
  qlf <- edgeR::glmQLFTest(fit_ql, coef = 2L)
  testthat::expect_equal(nrow(qlf$table), 40L)

  v <- limma::voom(dge, design, plot = FALSE)
  fit_lm <- limma::eBayes(limma::lmFit(v, design))
  tt <- limma::topTable(fit_lm, coef = 2L, number = Inf)
  testthat::expect_equal(nrow(tt), 40L)
})

testthat::test_that("Wave 8: anndataR read_h5ad and Rarr Zarr round-trip to Seurat without Python", {
  testthat::skip_if_not_installed("anndataR")
  testthat::skip_if_not_installed("Rarr")
  testthat::skip_if_not_installed("Seurat")

  ad <- anndataR::generate_dataset(n_obs = 12L, n_vars = 20L, format = "AnnData")

  h5_path <- tempfile(fileext = ".h5ad")
  on.exit(unlink(h5_path, force = TRUE), add = TRUE)
  anndataR::write_h5ad(ad, h5_path)
  seu_h5 <- anndataR::read_h5ad(h5_path, as = "Seurat")
  testthat::expect_s4_class(seu_h5, "Seurat")
  testthat::expect_equal(ncol(seu_h5), 12L)
  testthat::expect_equal(nrow(seu_h5), 20L)

  zarr_dir <- tempfile(pattern = "wave8_zarr_")
  on.exit(unlink(zarr_dir, recursive = TRUE, force = TRUE), add = TRUE)
  anndataR::write_zarr(ad, zarr_dir)
  testthat::expect_true(dir.exists(zarr_dir))
  seu_z <- anndataR::read_zarr(zarr_dir, as = "Seurat")
  testthat::expect_s4_class(seu_z, "Seurat")
  testthat::expect_equal(ncol(seu_z), 12L)
  testthat::expect_equal(nrow(seu_z), 20L)
})

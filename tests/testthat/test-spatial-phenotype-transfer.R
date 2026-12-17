# =============================================================================
# test-spatial-phenotype-transfer.R — Tests F-04 SpacePhenotyper & spaTransfer
# =============================================================================

suppressPackageStartupMessages({
  library(testthat)
  library(Matrix)
  library(ggplot2)
})

if (!exists("spatial_transfer_bulk_phenotype", mode = "function")) {
  root_dir <- normalizePath(file.path(test_path("..", "..")), mustWork = FALSE)
  if (!file.exists(file.path(root_dir, "tools", "pkg_skeleton", "R", "spatial_phenotype_transfer.R"))) {
    root_dir <- normalizePath(".", mustWork = FALSE)
  }
  source(file.path(root_dir, "tools", "pkg_skeleton", "R", "defaults.R"))
  source(file.path(root_dir, "tools", "pkg_skeleton", "R", "theme.R"))
  source(file.path(root_dir, "tools", "pkg_skeleton", "R", "spatial_phenotype_transfer.R"))
}

.make_transfer_fixture <- function(n_genes = 40L, n_spots = 60L, seed = 101L) {
  set.seed(seed)
  genes <- paste0("Gene_", seq_len(n_genes))
  spots <- paste0("Spot_", seq_len(n_spots))
  mat <- matrix(rpois(n_genes * n_spots, lambda = 6) + stats::runif(n_genes * n_spots, 0, 2),
                nrow = n_genes, ncol = n_spots,
                dimnames = list(genes, spots))
  # Inject spatial gradient on top 8 genes across x > 5
  x <- ((seq_len(n_spots) - 1L) %% 10L) + 1L
  y <- ((seq_len(n_spots) - 1L) %/% 10L) + 1L
  high_spots <- x > 5
  mat[1:4, high_spots] <- mat[1:4, high_spots] + 8
  mat[5:8, !high_spots] <- mat[5:8, !high_spots] + 6

  coords <- data.frame(id = spots, x = x, y = y, stringsAsFactors = FALSE)
  clusters <- stats::setNames(ifelse(high_spots, "Tumor_Core", "Stroma"), spots)
  list(mat = Matrix::Matrix(mat, sparse = TRUE), coords = coords, clusters = clusters)
}

test_that("spatial_transfer_bulk_phenotype scores weighted_z and ridge_corr with niche Kruskal-Wallis", {
  fx <- .make_transfer_fixture()
  weights_df <- data.frame(
    gene = paste0("Gene_", 1:10),
    weight = c(2.5, 2.0, 1.8, 1.5, -2.0, -1.8, -1.5, -1.2, 0.5, -0.4),
    stringsAsFactors = FALSE
  )

  res_wz <- spatial_transfer_bulk_phenotype(
    expr_mat = fx$mat, coords = fx$coords, weights_df = weights_df,
    method = "weighted_z", cluster_labels = fx$clusters
  )
  expect_s3_class(res_wz$spot_scores, "data.frame")
  expect_equal(nrow(res_wz$spot_scores), ncol(fx$mat))
  expect_true(all(c("id", "x", "y", "phenotype_score", "risk_tier", "cluster") %in% colnames(res_wz$spot_scores)))
  expect_true(is.finite(res_wz$meta$kruskal_p))
  expect_lt(res_wz$meta$kruskal_p, 0.01)
  expect_equal(nrow(res_wz$niche_summary), 2L)
  expect_equal(res_wz$niche_summary$cluster[1L], "Tumor_Core")

  res_rc <- spatial_transfer_bulk_phenotype(
    expr_mat = fx$mat, coords = fx$coords, weights_df = weights_df,
    method = "ridge_corr"
  )
  expect_equal(nrow(res_rc$spot_scores), ncol(fx$mat))
  expect_true(all(res_rc$spot_scores$phenotype_score >= -1.01 & res_rc$spot_scores$phenotype_score <= 1.01))
})

test_that("spatial_transfer_bulk_phenotype supports case-insensitive human/mouse matching and guards low overlap", {
  fx <- .make_transfer_fixture()
  weights_upper <- data.frame(
    gene = toupper(paste0("Gene_", 1:8)),
    weight = c(2, 2, 1.5, 1.5, -2, -2, -1.5, -1.5),
    stringsAsFactors = FALSE
  )
  res <- spatial_transfer_bulk_phenotype(fx$mat, fx$coords, weights_upper, min_overlap = 5L)
  expect_true(isTRUE(res$meta$case_matched))
  expect_equal(res$meta$n_overlap, 8L)

  bad_weights <- data.frame(gene = c("NONEXISTENT_1", "NONEXISTENT_2"), weight = c(1, -1))
  expect_error(
    spatial_transfer_bulk_phenotype(fx$mat, fx$coords, bad_weights, min_overlap = 5L),
    class = "spatial_transfer_error"
  )
})

test_that("spatial_transfer_nmf runs RcppML NMF + projection and handles negative reference values", {
  skip_if_not_installed("RcppML")
  fx <- .make_transfer_fixture(n_genes = 35L, n_spots = 50L, seed = 202L)
  ref_mat <- as.matrix(fx$mat) - 2.0  # includes negative values (VST-like)

  res <- spatial_transfer_nmf(
    ref_mat = ref_mat, spatial_mat = fx$mat, coords = fx$coords,
    k = 4L, max_features = 30L, seed = 42L
  )
  expect_equal(res$meta$k, 4L)
  expect_equal(res$meta$engine, "RcppML")
  expect_equal(nrow(res$factor_scores), ncol(fx$mat))
  expect_equal(nrow(res$factor_summary), 4L)
  fcols <- paste0("NMF_", 1:4)
  expect_true(all(fcols %in% colnames(res$factor_scores)))
  row_sums <- rowSums(res$factor_scores[, fcols, drop = FALSE])
  expect_true(all(abs(row_sums - 1) < 1e-2))
})

test_that("F-04 plotting helpers return valid ggplot objects without bare theme_*()", {
  fx <- .make_transfer_fixture()
  weights_df <- data.frame(gene = paste0("Gene_", 1:8), weight = c(2, 2, 1, 1, -2, -2, -1, -1))
  res_p <- spatial_transfer_bulk_phenotype(fx$mat, fx$coords, weights_df, cluster_labels = fx$clusters)

  p1 <- plot_spatial_phenotype_map(res_p$spot_scores)
  p2 <- plot_spatial_niche_risk_boxplot(res_p$spot_scores, kruskal_p = res_p$meta$kruskal_p)
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")

  skip_if_not_installed("RcppML")
  res_n <- spatial_transfer_nmf(fx$mat, fx$mat, fx$coords, k = 3L, max_features = 25L)
  p3 <- plot_spatial_nmf_map(res_n$factor_scores, factor_col = "dominant_factor")
  p4 <- plot_spatial_nmf_map(res_n$factor_scores, factor_col = "NMF_1")
  expect_s3_class(p3, "ggplot")
  expect_s3_class(p4, "ggplot")
})

test_that("mod_spatial_transfer.R is wired into mod_spatial.R, app.R, and manifest", {
  root_dir <- normalizePath(file.path(test_path("..", "..")), mustWork = FALSE)
  if (!file.exists(file.path(root_dir, "app.R"))) root_dir <- normalizePath(".", mustWork = FALSE)

  app_txt <- paste(readLines(file.path(root_dir, "app.R"), warn = FALSE), collapse = "\n")
  sp_txt <- paste(readLines(file.path(root_dir, "modules", "spatial", "mod_spatial.R"), warn = FALSE), collapse = "\n")
  man_txt <- paste(readLines(file.path(root_dir, "R", ".sources_manifest.txt"), warn = FALSE), collapse = "\n")

  expect_match(app_txt, "spatial_phenotype_transfer\\.R")
  expect_match(app_txt, "mod_spatial_transfer\\.R")
  expect_match(sp_txt, "mod_spatial_transfer_controls_ui")
  expect_match(sp_txt, "mod_spatial_transfer_ui")
  expect_match(sp_txt, "mod_spatial_transfer_server")
  expect_match(man_txt, "spatial_phenotype_transfer\\.R")
  expect_match(man_txt, "mod_spatial_transfer\\.R")
})

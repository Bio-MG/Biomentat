# =============================================================================
# test-sc-spatial-aucell.R — Pilot A ([sapho] Hidden Gem): AUCell scoring
# =============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/validation.R")
source_project_file("tools/pkg_skeleton/R/provenance.R")
source_project_file("tools/pkg_skeleton/R/sc_spatial_aucell.R")

.mk_aucell_fixture <- function(n_genes = 60L, n_cells = 20L, seed = 7L) {
  set.seed(seed)
  genes <- paste0("G", seq_len(n_genes))
  cells <- paste0("C", seq_len(n_cells))
  mat <- matrix(stats::rpois(n_genes * n_cells, lambda = 2), nrow = n_genes, ncol = n_cells,
                dimnames = list(genes, cells))
  # SetA strongly enriched in GroupA (cells 1..10)
  mat[1:8, 1:10] <- mat[1:8, 1:10] + 25L
  # SetB strongly enriched in GroupB (cells 11..20)
  mat[9:16, 11:20] <- mat[9:16, 11:20] + 25L
  gene_sets <- list(
    SetA = paste0("G", 1:8),
    SetB = paste0("G", 9:16),
    TooSmall = c("G1", "MISSING1")
  )
  groups <- stats::setNames(c(rep("GroupA", 10L), rep("GroupB", 10L)), cells)
  list(mat = mat, gene_sets = gene_sets, groups = groups)
}

test_that("run_sc_spatial_aucell validates inputs cleanly", {
  skip_if_not(sc_spatial_aucell_available(), "AUCell not installed")
  fx <- .mk_aucell_fixture()

  err1 <- tryCatch(run_sc_spatial_aucell(NULL, fx$gene_sets), error = function(e) e)
  expect_s3_class(err1, "sc_spatial_aucell_error")

  err2 <- tryCatch(run_sc_spatial_aucell(fx$mat, list()), error = function(e) e)
  expect_s3_class(err2, "sc_spatial_aucell_error")

  err3 <- tryCatch(run_sc_spatial_aucell(fx$mat, list(Bad = c("NO_SUCH_1", "NO_SUCH_2"))), error = function(e) e)
  expect_s3_class(err3, "sc_spatial_aucell_error")
})

test_that("run_sc_spatial_aucell separates active sets across dense and sparse matrices", {
  skip_if_not(sc_spatial_aucell_available(), "AUCell not installed")
  fx <- .mk_aucell_fixture()

  res <- run_sc_spatial_aucell(
    fx$mat, fx$gene_sets,
    auc_max_rank = 12L, min_genes = 3L, group_by = fx$groups
  )
  expect_identical(res$n_sets, 2L)
  expect_identical(res$n_cells, 20L)
  expect_identical(res$dropped_sets, "TooSmall")
  expect_identical(dim(res$auc_matrix), c(2L, 20L))

  ga_a <- res$group_summary$mean_auc[res$group_summary$gene_set == "SetA" & res$group_summary$group == "GroupA"]
  gb_a <- res$group_summary$mean_auc[res$group_summary$gene_set == "SetA" & res$group_summary$group == "GroupB"]
  expect_gt(ga_a, gb_a + 0.3)

  top_df <- aucell_top_sets_by_group(res, top_n = 1L)
  expect_identical(top_df$gene_set[top_df$group == "GroupA"], "SetA")
  expect_identical(top_df$gene_set[top_df$group == "GroupB"], "SetB")

  if (requireNamespace("Matrix", quietly = TRUE)) {
    sp <- Matrix::Matrix(fx$mat, sparse = TRUE)
    res_sp <- run_sc_spatial_aucell(sp, fx$gene_sets[1:2], auc_max_rank = 12L)
    expect_identical(dim(res_sp$auc_matrix), c(2L, 20L))
  }
})

# =============================================================================
# test-sc-nichenet.R — H-12 NicheNet ligand-target activity tests
# =============================================================================

source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/thresholds.R")
source_project_file("tools/pkg_skeleton/R/sc_communication_engine.R")

test_that("compute_nichenet_ligand_activity works in local-first mode on pbmc_small", {
  skip_if_not_installed("nichenetr")
  skip_if_not_installed("SeuratObject")
  obj <- SeuratObject::pbmc_small
  lvls <- levels(SeuratObject::Idents(obj))
  obj$test_grp <- as.character(SeuratObject::Idents(obj))

  res <- compute_nichenet_ligand_activity(
    seurat_obj = obj,
    group_col = "test_grp",
    sender_groups = lvls[-1L],
    receiver_group = lvls[1L],
    top_ligands = 8L,
    top_targets_per_ligand = 5L
  )

  expect_identical(res$prior_source, "local_prior")
  expect_true(is.data.frame(res$ligand_activities))
  expect_gt(nrow(res$ligand_activities), 0L)
  expect_true(all(c("test_ligand", "aupr", "aupr_corrected", "pearson") %in%
                    colnames(res$ligand_activities)))
  expect_s3_class(plot_nichenet_ligand_activity(res), "ggplot")
  expect_s3_class(plot_nichenet_ligand_target_heatmap(res), "ggplot")
})

test_that("compute_nichenet_ligand_activity honors custom ligand_target_matrix", {
  skip_if_not_installed("nichenetr")
  skip_if_not_installed("SeuratObject")
  obj <- SeuratObject::pbmc_small
  obj$test_grp <- as.character(SeuratObject::Idents(obj))
  lvls <- sort(unique(obj$test_grp))
  genes <- rownames(obj)
  set.seed(7)
  lt <- matrix(stats::runif(length(genes) * 10L, 0, 0.4),
               nrow = length(genes), ncol = 10L,
               dimnames = list(genes, genes[1:10]))
  lt[1:15, 1] <- 0.95

  res <- compute_nichenet_ligand_activity(
    seurat_obj = obj,
    group_col = "test_grp",
    sender_groups = lvls[-1L],
    receiver_group = lvls[1L],
    geneset = genes[1:15],
    ligand_target_matrix = lt,
    potential_ligands = genes[1:10],
    top_ligands = 5L
  )

  expect_identical(res$prior_source, "custom_rds")
  expect_gt(nrow(res$ligand_activities), 0L)
  expect_true(is.matrix(res$vis_matrix))
})

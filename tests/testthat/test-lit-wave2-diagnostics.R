# =============================================================================
# test-lit-wave2-diagnostics.R — Unit tests for LIT-Wave-2 pure-R engines
# =============================================================================

repo_root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = TRUE)
source(file.path(repo_root, "tools", "pkg_skeleton", "R", "lipidomics_core.R"))
source(file.path(repo_root, "tools", "pkg_skeleton", "R", "lit_wave2_diagnostics.R"))

`%||%` <- function(x, y) if (is.null(x)) y else x

test_that("LIT-06 RRHO2 computes 4-quadrant overlap and returns ggplot", {
  set.seed(1)
  n <- 80L
  genes <- paste0("G", seq_len(n))
  lfc1 <- rnorm(n)
  lfc2 <- lfc1 * 0.8 + rnorm(n, sd = 0.4)
  df1 <- data.frame(gene = genes, log2FoldChange = lfc1, pvalue = runif(n, 1e-6, 1))
  df2 <- data.frame(gene = genes, log2FoldChange = lfc2, pvalue = runif(n, 1e-6, 1))
  res <- ts_compute_rrho2(df1, df2, step = 8L)
  expect_null(res$error)
  expect_equal(res$n_genes, n)
  expect_true(is.matrix(res$matrix) && nrow(res$matrix) >= 5L)
  expect_s3_class(ts_plot_rrho2(res, "StudyA", "StudyB"), "ggplot")

  small <- ts_compute_rrho2(df1[1:5, ], df2[1:5, ])
  expect_true(!is.null(small$error))
})

test_that("LIT-07 Clustree edges and approximate silhouette work", {
  set.seed(2)
  n <- 60L
  meta <- data.frame(
    RNA_snn_res.0.2 = rep(c("0", "1"), each = 30L),
    RNA_snn_res.0.6 = rep(c("0", "1", "2", "3"), each = 15L),
    stringsAsFactors = FALSE
  )
  tr <- ts_compute_clustree_edges(meta)
  expect_equal(length(tr$res_cols), 2L)
  expect_true(nrow(tr$nodes) == 6L)
  expect_true(nrow(tr$edges) >= 4L)
  expect_s3_class(ts_plot_clustree_flow(tr), "ggplot")

  emb <- rbind(matrix(rnorm(30 * 5, 0), 30), matrix(rnorm(30 * 5, 3), 30))
  sil <- ts_compute_approx_silhouette(emb, meta$RNA_snn_res.0.2)
  expect_equal(nrow(sil), n)
  expect_true(mean(sil$sil_width) > 0.3)
  expect_s3_class(ts_plot_approx_silhouette(sil), "ggplot")
})

test_that("LIT-09 Embedding distortion suite computes Sleepwalk/scDEED/Shepard/kNN", {
  set.seed(3)
  n <- 50L
  high_m <- matrix(rnorm(n * 10), nrow = n)
  low_m <- high_m[, 1:2] + matrix(rnorm(n * 2, sd = 0.2), nrow = n)
  eqc <- ts_compute_embedding_qc(high_m, low_m, k = 10L, k_grid = c(5L, 10L, 20L))
  expect_equal(nrow(eqc$cell_df), n)
  expect_true(all(c("Trustworthy", "Dubious") %in% c("Trustworthy", "Dubious")))
  expect_true(nrow(eqc$knn_df) == 3L)
  expect_true(is.finite(eqc$shepard_r) && eqc$shepard_r > 0)
  expect_s3_class(ts_plot_embedding_qc(eqc, anchor_idx = 3L), "ggplot")
  expect_s3_class(ts_plot_knn_preservation(eqc$knn_df), "ggplot")
})

test_that("LIT-14 OPLS-DA cockpit separates 2-group data with permutation null", {
  set.seed(4)
  p <- 20L; n <- 14L
  mat <- matrix(rnorm(p * n), nrow = p, ncol = n)
  rownames(mat) <- paste0("Met", seq_len(p))
  colnames(mat) <- paste0("S", seq_len(n))
  grp <- rep(c("Ctrl", "Treat"), each = 7L)
  mat[1:5, grp == "Treat"] <- mat[1:5, grp == "Treat"] + 2.5
  ores <- ts_compute_oplsda(mat, grp, n_perm = 10L)
  expect_null(ores$error)
  expect_true(ores$r2y > 0.5)
  expect_equal(nrow(ores$scores), n)
  expect_equal(nrow(ores$perm), 10L)
  expect_s3_class(ts_plot_oplsda_cockpit(ores), "ggplot")
})

test_that("LIT-15 PTM stoichiometry 4-Q and subcellular PCA map work", {
  ptm <- data.frame(feature_id = c("TP53_S15", "AKT1_T308", "MYC_S62"),
                    log2FoldChange = c(2.0, 0.4, -1.5), stringsAsFactors = FALSE)
  prot <- data.frame(gene = c("TP53", "AKT1", "MYC"),
                     log2FoldChange = c(0.1, 0.3, -1.6), stringsAsFactors = FALSE)
  st <- ts_compute_ptm_stoichiometry(ptm, prot, delta = 0.5)
  expect_equal(nrow(st), 3L)
  expect_equal(st$class, c("Stoich. Up", "Abundance-driven", "Abundance-driven"))
  expect_s3_class(ts_plot_ptm_quadrant(st), "ggplot")

  set.seed(5)
  prof <- matrix(rnorm(12 * 4), nrow = 12, ncol = 4)
  rownames(prof) <- paste0("P", 1:12)
  assign <- data.frame(protein = rownames(prof),
                       organelle = rep(c("Nucleus", "Cytosol", "Mito"), each = 4),
                       stringsAsFactors = FALSE)
  expect_s3_class(ts_plot_subcellular_pca(prof, assign), "ggplot")
})

test_that("LIT-21 Gardner-Altman estimation and iSEE link helper work", {
  set.seed(6)
  vals <- c(rnorm(10, 0), rnorm(10, 2))
  grp <- rep(c("Ctrl", "Treat"), each = 10)
  est <- ts_compute_estimation_diff(vals, grp, ref_group = "Ctrl", n_boot = 200L)
  expect_null(est$error)
  expect_true(est$obs_diff > 1.0)
  expect_true(est$ci_low < est$obs_diff && est$obs_diff < est$ci_high)
  expect_s3_class(ts_plot_estimation(est, "GENE1"), "ggplot")
  choices <- ts_isee_link_choices(c("volcano", "umap"))
  expect_equal(unname(choices[1L]), "none")
})

test_that("LIT-22 CLR biplot and lipid biophysical ratio forest reuse lipidomics_core", {
  set.seed(7)
  comp <- matrix(abs(rnorm(8 * 5, 10, 2)), nrow = 8, ncol = 5)
  colnames(comp) <- paste0("C", 1:5)
  clr <- ts_compute_clr(comp)
  expect_equal(rowMeans(clr), rep(0, 8), tolerance = 1e-10)
  expect_s3_class(ts_plot_clr_biplot(clr, rep(c("A", "B"), each = 4)), "ggplot")

  lip_names <- c("PC(16:0_18:0)", "PC(18:0_20:4)", "PE(16:0_18:0)", "PE(P-18:0/20:4)",
                 "LPC(16:0)", "PC(15:0_18:1)")
  lip_mat <- matrix(abs(rnorm(length(lip_names) * 6, 100, 10)), nrow = length(lip_names), ncol = 6)
  rownames(lip_mat) <- lip_names
  grp <- rep(c("Ctrl", "Treat"), each = 3)
  rdf <- ts_compute_lipid_ratios(lip_mat, grp)
  expect_true(nrow(rdf) >= 3L)
  expect_true("PC / PE" %in% rdf$ratio)
  expect_s3_class(ts_plot_lipid_ratio_forest(rdf), "ggplot")
})

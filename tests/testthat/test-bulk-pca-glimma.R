# =============================================================================
# tests/testthat/test-bulk-pca-glimma.R — Wave 1 AM-BE-04,05,06,07,09
# =============================================================================

local({
  src_file <- file.path(testthat::test_path(), "..", "..", "tools", "pkg_skeleton", "R", "bulk_pca_glimma.R")
  if (file.exists(src_file)) source(src_file, local = FALSE)
})

make_bulk_fixture <- function(seed = 42L) {
  set.seed(seed)
  n_genes <- 80L
  n_samp <- 12L
  mat <- matrix(stats::rnorm(n_genes * n_samp, mean = 6, sd = 0.7), nrow = n_genes, ncol = n_samp)
  rownames(mat) <- paste0("G", seq_len(n_genes))
  colnames(mat) <- paste0("S", seq_len(n_samp))
  group <- rep(c("Ctrl", "TreatA", "TreatB"), each = 4L)
  mat[1:10, group == "TreatA"] <- mat[1:10, group == "TreatA"] + 3.0
  mat[11:20, group == "TreatB"] <- mat[11:20, group == "TreatB"] - 2.5
  meta <- data.frame(
    group = factor(group),
    batch = factor(rep(c("B1", "B2"), times = 6L)),
    age = seq(25, 80, length.out = n_samp),
    row.names = colnames(mat),
    stringsAsFactors = FALSE
  )
  de_a <- data.frame(
    gene = rownames(mat),
    log2FoldChange = stats::rnorm(n_genes, 0, 1.2),
    padj = stats::runif(n_genes, 0, 0.5),
    baseMean = stats::runif(n_genes, 5, 500),
    stringsAsFactors = FALSE
  )
  de_a$log2FoldChange[1:5] <- c(3.2, 2.8, -2.9, 2.4, -3.1)
  de_a$padj[1:5] <- c(1e-6, 1e-5, 2e-5, 1e-4, 3e-4)

  de_b <- data.frame(
    gene = rownames(mat),
    logFC = stats::rnorm(n_genes, 0, 1.0),
    adj.P.Val = stats::runif(n_genes, 0, 0.6),
    AveExpr = stats::runif(n_genes, 10, 400),
    stringsAsFactors = FALSE
  )
  de_b$logFC[11:14] <- c(-2.6, -2.2, 2.1, -3.0)
  de_b$adj.P.Val[11:14] <- c(1e-5, 5e-5, 2e-4, 4e-4)

  list(mat = mat, meta = meta, contrasts = list(TreatA_vs_Ctrl = de_a, TreatB_vs_Ctrl = de_b))
}

testthat::test_that("AM-BE-04 ts_bulk_mds_scree computes coords and eigen scree", {
  fx <- make_bulk_fixture()
  res <- ts_bulk_mds_scree(fx$mat, meta = fx$meta, top = 50L, k = 4L)
  testthat::expect_equal(nrow(res$coords), ncol(fx$mat))
  testthat::expect_true(all(c("sample", "dim_1", "dim_2", "group") %in% names(res$coords)))
  testthat::expect_equal(nrow(res$eigen), 4L)
  testthat::expect_equal(res$top_used, 50L)
  testthat::expect_true(all(res$eigen$var_exp >= 0))

  plots <- ts_plot_bulk_mds_scree(res, dims = c(1L, 2L), color_by = "group")
  testthat::expect_s3_class(plots$mds_plot, "ggplot")
  testthat::expect_s3_class(plots$scree_plot, "ggplot")
})

testthat::test_that("AM-BE-04 rejects degenerate matrix", {
  flat <- matrix(1, nrow = 5L, ncol = 4L)
  testthat::expect_error(ts_bulk_mds_scree(flat), class = "bulk_pca_glimma_error")
})

testthat::test_that("AM-BE-05 ts_bulk_contrast_bundle standardizes mixed DE schemas", {
  fx <- make_bulk_fixture()
  bundle <- ts_bulk_contrast_bundle(fx$contrasts, fdr_cutoff = 0.05, lfc_cutoff = 1.0)
  testthat::expect_equal(bundle$contrast_names, c("TreatA_vs_Ctrl", "TreatB_vs_Ctrl"))
  testthat::expect_equal(nrow(bundle$summary), 2L)
  testthat::expect_true(all(bundle$summary$n_sig >= 4L))

  sw <- ts_bulk_switch_contrast(bundle, "TreatB_vs_Ctrl")
  testthat::expect_true(all(c("feature", "log2fc", "padj", "ave_expr", "status") %in% names(sw)))
  testthat::expect_equal(unique(sw$contrast), "TreatB_vs_Ctrl")
  testthat::expect_error(ts_bulk_switch_contrast(bundle, "Missing"), class = "bulk_pca_glimma_error")
})

testthat::test_that("AM-BE-06 ts_bulk_linked_de_panel builds volcano and MA linked views", {
  fx <- make_bulk_fixture()
  bundle <- ts_bulk_contrast_bundle(fx$contrasts)

  v_pan <- ts_bulk_linked_de_panel(bundle, "TreatA_vs_Ctrl", fx$mat, groups = fx$meta$group, plot_type = "volcano")
  testthat::expect_s3_class(v_pan$overview_plot, "ggplot")
  testthat::expect_s3_class(v_pan$profile_plot, "ggplot")
  testthat::expect_equal(v_pan$selected_feature, "G1")

  ma_pan <- ts_bulk_linked_de_panel(bundle, "TreatB_vs_Ctrl", fx$mat, feature = "G11", groups = fx$meta$group, plot_type = "ma")
  testthat::expect_s3_class(ma_pan$overview_plot, "ggplot")
  testthat::expect_s3_class(ma_pan$profile_plot, "ggplot")
  testthat::expect_equal(ma_pan$selected_feature, "G11")
})

testthat::test_that("AM-BE-07 ts_bulk_hi_loadings extracts and plots top pos/neg loadings", {
  fx <- make_bulk_fixture()
  pca <- stats::prcomp(t(fx$mat), center = TRUE, scale. = FALSE)
  df <- ts_bulk_hi_loadings(pca, pc = 1L, top_n = 5L)
  testthat::expect_true(nrow(df) >= 5L && nrow(df) <= 10L)
  testthat::expect_true(all(c("Positive", "Negative") %in% df$direction))
  testthat::expect_s3_class(ts_plot_bulk_hi_loadings(pca, pc = 1L, top_n = 5L), "ggplot")
  testthat::expect_error(ts_bulk_hi_loadings(list()), class = "bulk_pca_glimma_error")
})

testthat::test_that("AM-BE-09 ts_bulk_correlate_pcs handles numeric and categorical covariates", {
  fx <- make_bulk_fixture()
  pca <- stats::prcomp(t(fx$mat), center = TRUE, scale. = FALSE)
  cor_df <- ts_bulk_correlate_pcs(pca, meta = fx$meta, pcs = 1:3, method = "pearson")
  testthat::expect_equal(nrow(cor_df), 3L * ncol(fx$meta))
  testthat::expect_true(all(c("numeric", "categorical") %in% cor_df$type))
  testthat::expect_true(all(cor_df$r_sq >= 0 & cor_df$r_sq <= 1))
  testthat::expect_true(all(is.finite(cor_df$fdr)))

  p1 <- ts_plot_bulk_correlate_pcs(cor_df, metric = "neg_log10_p")
  p2 <- ts_plot_bulk_correlate_pcs(cor_df, metric = "r_sq")
  testthat::expect_s3_class(p1, "ggplot")
  testthat::expect_s3_class(p2, "ggplot")
})

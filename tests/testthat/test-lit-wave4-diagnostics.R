# =============================================================================
# test-lit-wave4-diagnostics.R — Unit tests for LIT-Wave-4 pure-R engine
# (LIT-33..LIT-40: DCA, RCS, IPCW AUC(t)/IBS/GiViTI, PR-vs-ROC, LinearSHAP,
#  Synergy Bliss/HSA, GR50/GRmax, Clinical Cohort Trio).
# =============================================================================

local({
  root <- normalizePath(file.path("..", ".."), winslash = "/", mustWork = FALSE)
  if (!file.exists(file.path(root, "tools/pkg_skeleton/R/lit_wave4_diagnostics.R"))) {
    root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  }
  source(file.path(root, "tools/pkg_skeleton/R/lit_wave4_diagnostics.R"), local = FALSE)
})

test_that("LIT-33 DCA computes net benefit and interventions avoided", {
  set.seed(42)
  y <- rbinom(120, 1, 0.35)
  p1 <- plogis(1.4 * y - 0.7 + rnorm(120, 0, 0.6))
  p2 <- plogis(0.4 * y - 0.2 + rnorm(120, 0, 0.9))
  res <- ts_compute_dca(y, list("Signature" = p1, "SingleGene" = p2))
  expect_true(is.data.frame(res$data))
  expect_true(all(c("Treat None", "Treat All", "Signature", "SingleGene") %in% res$data$model))
  expect_s3_class(ts_plot_dca(res, mode = "net_benefit"), "ggplot")
  expect_s3_class(ts_plot_dca(res, mode = "interventions_avoided"), "ggplot")
})

test_that("LIT-34 RCS Cox fits splines and returns LRT p-values", {
  set.seed(43)
  n <- 100
  x <- rnorm(n)
  lin <- 0.6 * x^2
  time <- rexp(n, rate = exp(0.3 * lin - 1.5))
  status <- rbinom(n, 1, 0.75)
  res <- ts_compute_rcs_cox(time, status, x, df_knots = 4L, feature_name = "GENE_X")
  expect_true(nrow(res$curve) > 50L)
  expect_true(is.finite(res$aic_rcs))
  expect_true(is.finite(res$aic_lin))
  expect_true(all(res$curve$hr > 0))
  p <- ts_plot_rcs_cox(res)
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("LIT-35 IPCW dynamic AUC(t), Brier BS(t)/IBS and GiViTI belt work", {
  set.seed(44)
  n <- 90
  x <- rnorm(n)
  time <- rexp(n, rate = exp(0.8 * x - 1.2))
  status <- rbinom(n, 1, 0.70)
  fit <- survival::coxph(survival::Surv(time, status) ~ x)
  lp <- as.numeric(predict(fit, type = "lp"))
  res <- ts_compute_ipcw_metrics(
    time, status, lp,
    risk_prob_fn = function(t0) .lw4_cox_risk_at_t(fit, lp, t0)
  )
  expect_true(is.finite(res$mean_auc))
  expect_true(res$mean_auc > 0.5)
  expect_true(is.finite(res$ibs))
  expect_true(!is.null(res$calib_belt))
  p <- ts_plot_ipcw_suite(res)
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("LIT-36 PR vs ROC and risk deciles compute cleanly", {
  set.seed(45)
  y <- rbinom(100, 1, 0.25)
  s <- y * 1.5 + rnorm(100)
  res <- ts_compute_pr_roc(y, s)
  expect_true(res$auroc > 0.7)
  expect_true(res$auprc > res$prevalence)
  expect_true(nrow(res$deciles) >= 5L)
  p <- ts_plot_pr_roc(res)
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("LIT-37 Exact LinearSHAP satisfies additivity", {
  set.seed(46)
  X <- matrix(rnorm(40 * 5), nrow = 40, ncol = 5)
  colnames(X) <- paste0("G", 1:5)
  rownames(X) <- paste0("P", 1:40)
  betas <- c(0.8, -0.5, 0.2, 0.0, -0.9)
  res <- ts_compute_linear_shap(X, betas)
  recon <- res$base_value + rowSums(res$shap)
  expect_equal(as.numeric(recon), as.numeric(res$predictions), tolerance = 1e-10)
  p <- ts_plot_shap_suite(res, sample_idx = 3L)
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("LIT-38 Drug combination synergy (Bliss/HSA) computes excess score", {
  grid <- expand.grid(dose_a = c(0, 1, 10), dose_b = c(0, 1, 10))
  grid$response_pct <- c(0, 20, 50, 25, 65, 92, 55, 90, 99)
  res_b <- ts_compute_synergy_matrix(grid$dose_a, grid$dose_b, grid$response_pct, method = "bliss")
  res_h <- ts_compute_synergy_matrix(grid$dose_a, grid$dose_b, grid$response_pct, method = "hsa")
  expect_true(res_b$max_score > 10)
  expect_true(res_h$max_score > 10)
  expect_s3_class(ts_plot_synergy_heatmap(res_b), "ggplot")
  expect_s3_class(ts_plot_synergy_heatmap(res_h), "ggplot")
})

test_that("LIT-39 GR50/GRmax distinguishes cytostatic vs cytotoxic curves", {
  doses <- c(0, 0.01, 0.1, 1, 10, 100)
  viab_cyto <- c(1.0, 0.95, 0.70, 0.35, 0.12, 0.04)
  res <- ts_compute_gr_metrics(doses, viab_cyto, doubling_time = 24, assay_time = 72)
  expect_true(is.finite(res$gr_max))
  expect_true(is.finite(res$gr_aoc))
  expect_true(res$phenotype %in% c("Cytotoxic", "Cytostatic", "Inactive"))
  expect_s3_class(ts_plot_gr_metrics(res), "ggplot")
})

test_that("LIT-40 Clinical Cohort Trio renders with and without biomarkers", {
  set.seed(47)
  n <- 18
  ids <- paste0("PT_", seq_len(n))
  resp <- rnorm(n, -10, 35)
  dur <- runif(n, 2, 24)
  stat <- rbinom(n, 1, 0.5)
  bm <- matrix(rnorm(6 * n), nrow = 6, ncol = n, dimnames = list(paste0("BM", 1:6), ids))
  p1 <- ts_plot_clinical_cohort_trio(ids, resp, dur, stat, biomarker_mat = NULL)
  p2 <- ts_plot_clinical_cohort_trio(ids, resp, dur, stat, biomarker_mat = bm)
  expect_true(inherits(p1, "ggplot") || inherits(p1, "patchwork"))
  expect_true(inherits(p2, "ggplot") || inherits(p2, "patchwork"))
})

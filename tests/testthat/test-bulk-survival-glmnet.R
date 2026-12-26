# =============================================================================
# test-bulk-survival-glmnet.R — Pilot C ([sapho] Hidden Gem): penalized Cox
# =============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/validation.R")
source_project_file("tools/pkg_skeleton/R/provenance.R")
load_project_pkg()
source_project_file("tools/pkg_skeleton/R/bulk_survival.R")
source_project_file("tools/pkg_skeleton/R/bulk_survival_glmnet.R")

.mk_glmnet_surv_fixture <- function(n_samples = 60L, n_genes = 20L, seed = 101L) {
  set.seed(seed)
  samples <- paste0("S", seq_len(n_samples))
  genes <- paste0("G", seq_len(n_genes))
  mat <- matrix(stats::rnorm(n_genes * n_samples), nrow = n_genes, ncol = n_samples,
                dimnames = list(genes, samples))
  # Strong true signal in G1 and G2
  lin_pred <- 1.1 * mat["G1", ] - 0.9 * mat["G2", ]
  time <- stats::rexp(n_samples, rate = exp(lin_pred) / 10) + 0.1
  status <- stats::rbinom(n_samples, size = 1L, prob = 0.75)
  meta <- data.frame(time = time, status = status, row.names = samples)
  surv <- bulk_survival_validate_metadata(meta, "time", "status", "0/1")
  list(mat = mat, meta = meta, surv = surv)
}

test_that("bulk_survival_glmnet_fit validates inputs and classifies errors", {
  skip_if_not(bulk_survival_glmnet_available(), "glmnet not installed")
  fx <- .mk_glmnet_surv_fixture()

  err1 <- tryCatch(bulk_survival_glmnet_fit(fx$mat, fx$surv, alpha = 1.5), error = function(e) e)
  expect_s3_class(err1, "bulk_survival_glmnet_error")

  err2 <- tryCatch(bulk_survival_glmnet_fit(fx$mat, fx$surv, lambda_rule = "bad"), error = function(e) e)
  expect_s3_class(err2, "bulk_survival_glmnet_error")

  err3 <- tryCatch(bulk_survival_glmnet_fit(fx$mat[, 1:10], fx$surv), error = function(e) e)
  expect_s3_class(err3, "bulk_survival_glmnet_error")
})

test_that("bulk_survival_glmnet_fit fits LASSO and Elastic-Net Cox signatures + plot", {
  skip_if_not(bulk_survival_glmnet_available(), "glmnet not installed")
  fx <- .mk_glmnet_surv_fixture()

  res_lasso <- bulk_survival_glmnet_fit(fx$mat, fx$surv, alpha = 1, nfolds = 5L, seed = 42L)
  expect_identical(res_lasso$type, "bulk_survival_glmnet")
  expect_identical(res_lasso$status, "valid")
  expect_true(is.data.frame(res_lasso$signature))
  expect_true(all(c("feature", "coef", "hr", "direction") %in% colnames(res_lasso$signature)))
  expect_true(nrow(res_lasso$signature) >= 1L)
  expect_true(any(c("G1", "G2") %in% res_lasso$signature$feature))
  expect_true(is.numeric(res_lasso$c_index_1se) && res_lasso$c_index_1se > 0.5)
  expect_identical(length(res_lasso$risk_score), fx$surv$n_obs)
  expect_true(is.list(res_lasso$provenance))

  p <- plot_survival_glmnet_signature(res_lasso)
  expect_s3_class(p, "ggplot")

  res_en <- bulk_survival_glmnet_fit(fx$mat, fx$surv, alpha = 0.5, lambda_rule = "lambda.min", seed = 42L)
  expect_identical(res_en$lambda_rule, "lambda.min")
  expect_true(nrow(res_en$signature) >= 1L)
})

test_that("bulk_survival_glmnet.R stays Shiny-pure and ggplot2-autonomous", {
  src <- paste(readLines(file.path(ts_project_root(), "tools/pkg_skeleton/R/bulk_survival_glmnet.R")),
               collapse = "\n")
  expect_false(grepl("shiny::|reactive\\(|renderPlot|observeEvent\\(|showNotification\\(|moduleServer", src))
})

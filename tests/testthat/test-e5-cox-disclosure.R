# =============================================================================
# test-e5-cox-disclosure.R — E5 slice 3: Cox glmnet disclosure & nested CV
# =============================================================================

local({
  source_project_file("tools/pkg_skeleton/R/stat_disclosure.R")
  source_project_file("tools/pkg_skeleton/R/bulk_survival_glmnet.R")
})

test_that("E5: bulk_survival_glmnet_fit emits cross_validated disclosure and nested CV emits nested", {
  skip_if_not(bulk_survival_glmnet_available(), "glmnet not installed")

  set.seed(123)
  n_samp <- 36L
  n_feat <- 12L
  samples <- paste0("S", seq_len(n_samp))
  fmat <- matrix(rnorm(n_feat * n_samp), nrow = n_feat, ncol = n_samp,
                 dimnames = list(paste0("G", seq_len(n_feat)), samples))
  # Inject real signal into first 2 genes
  lin <- 1.1 * fmat[1L, ] - 0.9 * fmat[2L, ]
  time <- rexp(n_samp, rate = exp(0.5 * lin)) + 0.1
  status <- sample(c(0L, 1L), n_samp, replace = TRUE, prob = c(0.3, 0.7))
  if (sum(status == 1L) < 12L) status[seq_len(12L)] <- 1L
  surv <- list(time = time, status = status, samples = samples)

  fit <- bulk_survival_glmnet_fit(fmat, surv, alpha = 1, nfolds = 3L, seed = 42L)
  expect_s3_class(fit$disclosure, "ts_stat_disclosure")
  expect_identical(fit$disclosure$cv_type, "cross_validated")
  expect_true(grepl("nested", ts_format_stat_disclosure(fit$disclosure), ignore.case = TRUE))

  ncv <- bulk_survival_glmnet_nested_cv(fmat, surv, alpha = 1, outer_folds = 3L, inner_folds = 3L, seed = 42L)
  expect_s3_class(ncv$disclosure, "ts_stat_disclosure")
  expect_identical(ncv$disclosure$cv_type, "nested")
  expect_identical(ncv$disclosure$severity, "warning")
  expect_true(is.numeric(ncv$mean_nested_c_index))
  expect_equal(length(ncv$outer_c_indices), ncv$outer_folds)
})

test_that("E5: mod_bulk_survival.R renders ts_stat_disclosure banner", {
  src <- paste(readLines(file.path(ts_project_root(), "modules/bulk/mod_bulk_survival.R"), warn = FALSE),
               collapse = "\n")
  expect_true(grepl("ts_format_stat_disclosure", src, fixed = TRUE))
  expect_true(grepl("ts_stat_disclosure_badge_class", src, fixed = TRUE))
})

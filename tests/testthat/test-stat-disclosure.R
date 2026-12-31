# =============================================================================
# test-stat-disclosure.R — E5 slice 1: statistical disclosure layer tests
# =============================================================================

local({
  source_project_file("tools/pkg_skeleton/R/stat_disclosure.R")
})

test_that("E5: ts_stat_disclosure builds valid info record and formats cleanly", {
  d <- ts_stat_disclosure(
    method = "DESeq2",
    test = "Wald",
    adjustment = "BH",
    n = c(ctrl = 6L, treated = 6L)
  )
  expect_s3_class(d, "ts_stat_disclosure")
  expect_identical(d$severity, "info")
  expect_identical(ts_stat_disclosure_badge_class(d), "alert-info")

  txt <- ts_format_stat_disclosure(d, format = "text")
  expect_true(grepl("Method: DESeq2", txt, fixed = TRUE))
  expect_true(grepl("Test: Wald", txt, fixed = TRUE))
  expect_true(grepl("Adjustment: BH", txt, fixed = TRUE))
  expect_true(grepl("n: ctrl=6, treated=6", txt, fixed = TRUE))

  md <- ts_format_stat_disclosure(d, format = "markdown")
  expect_true(grepl("**Method:** DESeq2", md, fixed = TRUE))
})

test_that("E5: missing/none adjustment or NA p_adjusted requires explicit reason", {
  expect_error(
    ts_stat_disclosure(method = "LIANA", adjustment = "none"),
    "adjustment_na_reason"
  )
  expect_error(
    ts_stat_disclosure(method = "CellChat", adjustment = "BH", p_adjusted_has_na = TRUE),
    "adjustment_na_reason"
  )

  d_ok <- ts_stat_disclosure(
    method = "CellChat",
    test = "permutation",
    adjustment = "none",
    adjustment_na_reason = "network-level score does not emit adjusted p-values",
    p_adjusted_has_na = TRUE
  )
  expect_identical(d_ok$severity, "warning")
  expect_identical(ts_stat_disclosure_badge_class(d_ok), "alert-warning")
  expect_true(grepl("network-level score", ts_format_stat_disclosure(d_ok), fixed = TRUE))
})

test_that("E5: apparent CV or fallback automatically escalates severity to caution", {
  d_app <- ts_stat_disclosure(
    method = "Cox signature",
    test = "log-rank",
    adjustment = "BH",
    cv_type = "apparent"
  )
  expect_identical(d_app$severity, "caution")
  expect_identical(ts_stat_disclosure_badge_class(d_app), "alert-danger")
  expect_true(grepl("optimistic", ts_format_stat_disclosure(d_app), fixed = TRUE))

  d_fb <- ts_stat_disclosure(
    method = "DESeq2",
    test = "Wald",
    adjustment = "BH",
    fallbacks = "poscounts size factor fallback"
  )
  expect_identical(d_fb$severity, "caution")
  expect_true(grepl("poscounts size factor fallback", ts_format_stat_disclosure(d_fb), fixed = TRUE))
})

test_that("E5: ts_stat_disclosure rejects empty method and unknown cv_type", {
  expect_error(ts_stat_disclosure(method = ""), "non-empty")
  expect_error(ts_stat_disclosure(method = "glm", cv_type = "magic"), "cv_type")
})

test_that("E5: ts_validate_padj_disclosure flags unexplained NA p_adjusted values", {
  df_ok <- data.frame(p_value = c(0.01, 0.2), p_adjusted = c(0.02, 0.2))
  v_ok <- ts_validate_padj_disclosure(df_ok)
  expect_true(v_ok$ok)
  expect_identical(v_ok$n_na, 0L)

  df_na <- data.frame(p_value = c(0.01, 0.2), p_adjusted = c(0.02, NA_real_))
  v_bad <- ts_validate_padj_disclosure(df_na)
  expect_false(v_bad$ok)
  expect_identical(v_bad$n_na, 1L)

  v_explained <- ts_validate_padj_disclosure(df_na, reason = "independent filtering excluded low-count gene")
  expect_true(v_explained$ok)
})

test_that("E5: mod_sc_communication.R renders ts_stat_disclosure banner for LIANA / NA p_adjusted", {
  src <- paste(readLines(file.path(ts_project_root(), "modules/sc/mod_sc_communication.R"), warn = FALSE),
               collapse = "\n")
  expect_true(grepl("ts_format_stat_disclosure", src, fixed = TRUE))
  expect_true(grepl("ts_stat_disclosure_badge_class", src, fixed = TRUE))
  expect_true(grepl("adjustment_na_reason", src, fixed = TRUE))
})

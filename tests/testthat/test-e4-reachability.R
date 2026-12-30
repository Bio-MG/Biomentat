# =============================================================================
# test-e4-reachability.R — E4 slice 1: reachability inventory gate tests
# =============================================================================

test_that("E4: check_reachability.R runs cleanly and writes structured JSON ledger", {
  out_json <- tempfile("e4_reachability_", fileext = ".json")
  on.exit(unlink(out_json), add = TRUE)

  rscript <- file.path(R.home("bin"), "Rscript")
  script <- file.path(ts_project_root(), "tools", "check_reachability.R")
  old_wd <- getwd()
  setwd(ts_project_root())
  on.exit(setwd(old_wd), add = TRUE)

  res <- suppressWarnings(system2(
    rscript,
    c(shQuote(script), shQuote(paste0("--json=", out_json))),
    stdout = TRUE, stderr = TRUE
  ))
  expect_true(file.exists(out_json))
  ledger <- jsonlite::fromJSON(out_json, simplifyVector = FALSE)
  expect_true(is.numeric(ledger$total) && ledger$total >= 160L)
  expect_true(is.character(ledger$head_sha) && nzchar(ledger$head_sha))
  expect_true(is.character(ledger$generated_at) && nzchar(ledger$generated_at))
  expect_equal(length(ledger$entries), ledger$total)

  # Every entry carries required classification fields
  sample_e <- ledger$entries[[1L]]
  expect_true(all(c("file", "basename", "status", "in_app", "in_script", "in_test", "dom_refs") %in% names(sample_e)))
  valid_statuses <- c("app_reachable", "domain_referenced", "script_only", "allowlisted", "orphan")
  all_statuses <- vapply(ledger$entries, `[[`, character(1), "status")
  expect_true(all(all_statuses %in% valid_statuses))
  expect_true(any(grepl("E4 Reachability Inventory", res, fixed = TRUE)))
})

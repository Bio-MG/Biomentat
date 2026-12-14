# =============================================================================
# test-session-full-restore-contract.R — Jalon 7B: full .rds session save/load
# =============================================================================

test_that("app.R persists and restores bulk_results and extended SC shared fields without S4 DESeqDataSet", {
  root <- if (file.exists("app.R")) "." else "../.."
  src <- paste(readLines(file.path(root, "modules", "session", "mod_session_io.R"), warn = FALSE), collapse = "\n")

  expect_match(src, "bulk_results = bulk_results_snap", fixed = TRUE)
  expect_match(src, "bulk_restore = bulk_res", fixed = TRUE)
  expect_match(src, "sc_extra = sc_extra_pay", fixed = TRUE)

  for (fld in c("markers_data", "pathway_results", "population_rarity_result",
                "da_design_result", "da_milo_result", "da_sccoda_result")) {
    expect_match(src, fld, fixed = TRUE)
  }

  # Heavy S4 DESeqDataSet objects must remain excluded from bulk_allow
  allow_block <- sub(".*bulk_allow <- c\\(([^)]+)\\).*", "\\1", src)
  expect_false(grepl("dds_blind", allow_block, fixed = TRUE))
  expect_false(grepl("dds_full", allow_block, fixed = TRUE))
  expect_false(grepl("de_padj_ctx", allow_block, fixed = TRUE))
})

test_that("mod_spatial_multi.R hydrates integration_result from global_data$spatial_multi_integration", {
  root <- if (file.exists("app.R")) "." else "../.."
  src <- paste(readLines(file.path(root, "modules/spatial/mod_spatial_multi.R"), warn = FALSE), collapse = "\n")
  expect_match(src, "observeEvent(global_data$spatial_multi_integration", fixed = TRUE)
})

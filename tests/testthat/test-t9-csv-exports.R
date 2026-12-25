# ==============================================================================
# tests/testthat/test-t9-csv-exports.R
# T9 Data Export Parity : verify standalone CSV buttons & downloadHandlers exist
# alongside PNG exports in modules/bulk_de/mod_bulk_de_viz.R.
# ==============================================================================

test_that("T9 generic omics diagnostics expose standalone CSV buttons and handlers", {
  src <- paste(
    readLines(file.path(ts_project_root(), "modules", "bulk_de", "mod_bulk_de_viz.R"), warn = FALSE),
    collapse = "\n"
  )
  ids <- c(
    "dl_lipid_lion_csv",
    "dl_ptm_de_csv",
    "dl_ptm_ksea_csv",
    "dl_proteo_missingness_csv",
    "dl_metab_msea_csv"
  )
  for (id in ids) {
    expect_true(grepl(sprintf('ns\\("%s"\\)', id), src), info = paste("button:", id))
    expect_true(grepl(sprintf("output\\$%s\\s*<-\\s*downloadHandler\\(", id), src), info = paste("handler:", id))
  }
})

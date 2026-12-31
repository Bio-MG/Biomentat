# =============================================================================
# test-s3-store-contract-freeze.R — E7 slice 2 : gel du contrat
# docs/contracts/S3_STORE_CONTRACT.md (biomentat-s3-store/v1 & DRUG_PARQUET_SCHEMA)
# =============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/sc_zarr_anndata_store.R")
source_project_file("tools/pkg_skeleton/R/sc_duckdb_query.R")
source_project_file("tools/pkg_skeleton/R/drug_repurposing.R")

.s3cf_read <- function(relpath) {
  p <- file.path(ts_project_root(), relpath)
  if (grepl("^docs/contracts/", relpath) && !file.exists(p)) {
    skip(paste("Contrat absent :", relpath))
  }
  paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

test_that("public API surface and signatures of sc_zarr_anndata_store.R are frozen", {
  expect_setequal(
    s3_store_public_api(),
    c("s3_store_public_api", "s3_store_error_states", "ts_export_s3_store",
      "ts_inspect_s3_store", "ts_read_s3_slice", "ts_import_s3_store")
  )
  for (fn_name in s3_store_public_api()) {
    expect_true(exists(fn_name, mode = "function"), info = paste("missing fn:", fn_name))
  }
  expect_identical(
    names(formals(ts_export_s3_store)),
    c("obj", "out_dir", "format", "assay", "include_parquet")
  )
  expect_identical(
    names(formals(ts_inspect_s3_store)),
    c("path", "allowed_roots")
  )
  expect_identical(
    names(formals(ts_read_s3_slice)),
    c("path", "what", "name", "columns", "limit", "where_col", "where_values",
      "max_cells_in_memory", "allowed_roots")
  )
  expect_identical(
    names(formals(ts_import_s3_store)),
    c("path", "prefer", "max_cells_in_memory", "allow_large_in_memory", "allowed_roots")
  )
  expect_identical(TS_S3_BPCELLS_CELL_THRESHOLD, 150000L)
})

test_that("error states enum and contract anchors in S3_STORE_CONTRACT.md are frozen", {
  expect_setequal(
    s3_store_error_states(),
    c("invalid_input", "path_traversal", "path_outside_root", "not_found",
      "corrupt_manifest", "unsupported_format", "missing_dependency",
      "missing_element", "missing_matrix", "cell_mismatch", "capacity_exceeded")
  )
  err <- tryCatch(ts_read_s3_slice(tempfile("missing_"), what = "obs"), error = function(e) e)
  expect_s3_class(err, "s3_store_error")
  expect_true(err$state %in% s3_store_error_states())

  doc <- .s3cf_read("docs/contracts/S3_STORE_CONTRACT.md")
  for (anchor in c(
    "biomentat-s3-store/v1",
    "DRUG_PARQUET_SCHEMA",
    "TS_S3_BPCELLS_CELL_THRESHOLD",
    "150000L",
    "shared_home = FALSE",
    "path_traversal",
    "corrupt_manifest",
    "missing_matrix",
    "cell_mismatch",
    "capacity_exceeded",
    "nanoparquet",
    "BPCells",
    "qs2",
    "spatial_export.R",
    "mod_import_sc.R"
  )) {
    expect_match(doc, anchor, fixed = TRUE, info = anchor)
  }
})

test_that("sc_zarr_anndata_store.R is pure R (zero Shiny symbols)", {
  src <- .s3cf_read("tools/pkg_skeleton/R/sc_zarr_anndata_store.R")
  for (sym in c("reactiveVal", "reactiveValues", "observeEvent", "output\\$",
                "input\\$", "moduleServer", "showNotification",
                "isolate\\(", "reactive\\(")) {
    expect_false(grepl(sym, src, perl = TRUE), info = paste("Shiny symbol found:", sym))
  }
})

test_that("offline-strict DuckDB rule: shared_home = FALSE enforced across all 4 data-plane files", {
  targets <- c(
    "tools/pkg_skeleton/R/sc_zarr_anndata_store.R",
    "tools/pkg_skeleton/R/sc_duckdb_query.R",
    "tools/pkg_skeleton/R/drug_repurposing.R",
    "tools/pkg_skeleton/R/spatial_export.R"
  )
  for (rel in targets) {
    src <- .s3cf_read(rel)
    expect_false(grepl("duckdb::duckdb\\(\\s*\\)", src, perl = TRUE),
                 info = paste("bare duckdb::duckdb() without shared_home = FALSE in", rel))
    expect_match(src, "shared_home\\s*=\\s*FALSE", perl = TRUE, info = rel)
  }
})

test_that("DRUG_PARQUET_SCHEMA and max_rows guard are frozen", {
  expect_identical(DRUG_PARQUET_SCHEMA$required, c("drug_id", "drug_name", "gene", "score"))
  expect_identical(DRUG_PARQUET_SCHEMA$optional, c("moa", "cell_line", "dose", "source"))
  expect_true("max_rows" %in% names(formals(drug_read_parquet_library)))
  expect_identical(formals(drug_read_parquet_library)$max_rows, 500000L)
})

test_that("mod_import_sc.R wires ts_inspect_s3_store and ts_import_s3_store and excludes Spatial", {
  src <- .s3cf_read("modules/import/mod_import_sc.R")
  expect_match(src, "ts_inspect_s3_store", fixed = TRUE)
  expect_match(src, "ts_import_s3_store", fixed = TRUE)
  expect_match(src, "s3_dir_preview_ui", fixed = TRUE)
  expect_match(src, "has_spatial", fixed = TRUE)
})

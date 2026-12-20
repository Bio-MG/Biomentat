# =============================================================================
# Wave R4 (acceptance observations & edge-case polish) regression tests
# Covers: H-19 (engine disclosure), H-11 (Voyager skipped genes warning),
#         H-22 (SpatialData export toast), F-05 (Marsilea all-zero banner),
#         D4 (PTM auto-detection via bo$ptm_data).
# =============================================================================

test_root <- normalizePath(file.path("..", ".."), winslash = "/", mustWork = TRUE)

test_that("H-19: mod_spatial_qc.R discloses Imaging QC engine in summary banner", {
  src <- paste(readLines(file.path(test_root, "modules", "spatial", "mod_spatial_qc.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("res\\$engine", src))
  expect_true(grepl('.tr("Moteur")', src, fixed = TRUE))
})

test_that("H-11: mod_spatial_niche.R tracks requested Voyager genes and warns on drops", {
  src <- paste(readLines(file.path(test_root, "modules", "spatial", "mod_spatial_niche.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("voyager_req_feats <- reactiveVal", src, fixed = TRUE))
  expect_true(grepl("dropped <- setdiff(req_f, analysed_f)", src, fixed = TRUE))
  expect_true(grepl("Voyager : %d gène(s) ignoré(s)", src, fixed = TRUE))
})

test_that("H-22: mod_spatial_export.R emits completion toast after SpatialData zip", {
  src <- paste(readLines(file.path(test_root, "modules", "spatial", "mod_spatial_export.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("✓ Export SpatialData OME-NGFF (.zarr.zip) terminé (%d observations).", src, fixed = TRUE))
})

test_that("F-05: mod_cross_omics_hub.R warns when Marsilea matrix body is all-zero", {
  src <- paste(readLines(file.path(test_root, "modules", "session", "mod_cross_omics_hub.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("all_zero <- length(fin_vals) > 0L && all(abs(fin_vals) < 1e-8)", src, fixed = TRUE))
  expect_true(grepl("Corps de matrice nul (z-score = 0)", src, fixed = TRUE))
})

test_that("D4: mod_bulk_de_viz.R detects PTM bundles via bo$ptm_data", {
  src <- paste(readLines(file.path(test_root, "modules", "bulk_de", "mod_bulk_de_viz.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("!is.null(bo$ptm_data)", src, fixed = TRUE))
})

test_that("Wave R4 i18n keys exist in i18n/translation.json", {
  tr_json <- jsonlite::fromJSON(file.path(test_root, "i18n", "translation.json"), simplifyVector = TRUE)
  fr_keys <- tr_json$translation$fr
  expect_true("Moteur" %in% fr_keys)
  expect_true("Voyager : %d gène(s) ignoré(s) (absent ou variance nulle) : %s" %in% fr_keys)
  expect_true("✓ Export SpatialData OME-NGFF (.zarr.zip) terminé (%d observations)." %in% fr_keys)
  expect_true("Corps de matrice nul (z-score = 0) : un seul cluster/groupe détecté par modalité — lancez le clustering (>= 2 groupes) pour révéler les contrastes." %in% fr_keys)
})

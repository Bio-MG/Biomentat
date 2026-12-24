# =============================================================================
# Wave R3 (P2) regression tests — WEEK_FEATURE_TEST_2026-12-19 remediation
# Covers: D8 (export_audit relative path), D1 (invalid scenario last_seq),
#         D6 (drive allowlist generic_omics/mnar), D7 (dataset_health modality),
#         D17 (FR/EN i18n strings), Gate #20 (BPCells relink restore wiring).
# =============================================================================

test_root <- normalizePath(file.path("..", ".."), winslash = "/", mustWork = TRUE)

load_project_pkg()

# ---------------------------------------------------------------------------
# D8: export_audit resolves relative paths against TRANSCRIPTO_DRIVE_ROOT
# ---------------------------------------------------------------------------
test_that("D8: .ts_audit_validate_path resolves relative paths against TRANSCRIPTO_DRIVE_ROOT", {
  old_root <- Sys.getenv("TRANSCRIPTO_DRIVE_ROOT", unset = NA_character_)
  on.exit({
    if (is.na(old_root)) Sys.unsetenv("TRANSCRIPTO_DRIVE_ROOT")
    else Sys.setenv(TRANSCRIPTO_DRIVE_ROOT = old_root)
  }, add = TRUE)

  priv_root <- tempfile("biomentat_d8_root_")
  drive_dir <- file.path(priv_root, "tools", "_drive")
  dir.create(drive_dir, recursive = TRUE, showWarnings = FALSE)
  Sys.setenv(TRANSCRIPTO_DRIVE_ROOT = priv_root)
  on.exit(unlink(priv_root, recursive = TRUE), add = TRUE)

  resolved <- .ts_audit_validate_path("tools/_drive/test_audit.qmd",
                                      allowed_exts = c(".qmd", ".rmd"),
                                      allow_null = FALSE)
  expect_true(startsWith(tolower(resolved), tolower(normalizePath(drive_dir, winslash = "/", mustWork = FALSE))))
  expect_equal(basename(resolved), "test_audit.qmd")

  resolved_bare <- .ts_audit_validate_path("bare_audit.rmd",
                                           allowed_exts = c(".qmd", ".rmd"),
                                           allow_null = FALSE)
  expect_true(startsWith(tolower(resolved_bare), tolower(normalizePath(drive_dir, winslash = "/", mustWork = FALSE))))
  expect_equal(basename(resolved_bare), "bare_audit.rmd")

  expect_error(
    .ts_audit_validate_path("../escape.qmd", allowed_exts = c(".qmd", ".rmd"), allow_null = FALSE),
    class = "drive_audit_error"
  )
})

test_that("D8: mcp_server.R .ts_mcp_confine_drive_path resolves relative paths against TRANSCRIPTO_DRIVE_ROOT", {
  src <- paste(readLines(file.path(test_root, "scripts", "mcp_server.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("rel <- sub(", src, fixed = TRUE))
  expect_true(grepl("file.path(drive_root, rel)", src, fixed = TRUE))
  expect_true(grepl("is_abs <- grepl", src, fixed = TRUE))
})

# ---------------------------------------------------------------------------
# D1: ts_drive_tick advances out$last_seq on validation-time invalid
# ---------------------------------------------------------------------------
test_that("D1: drive_watcher.R assigns out$last_seq when validation returns invalid", {
  src <- paste(readLines(file.path(test_root, "tools", "pkg_skeleton", "R", "drive_watcher.R"), warn = FALSE), collapse = "\n")
  expect_match(src, "out\\$consumed <- TRUE\\s*\\n\\s*out\\$new_scenario <- TRUE\\s*\\n\\s*out\\$last_seq <- inv_seq")
})

# ---------------------------------------------------------------------------
# D6: drive allowlist + mcp_server enum allow generic_omics and mnar
# ---------------------------------------------------------------------------
test_that("D6: bulk-de-de_engine allows generic_omics and mnar in mcp_server.R and drive_allowlist.R", {
  mcp_src <- paste(readLines(file.path(test_root, "scripts", "mcp_server.R"), warn = FALSE), collapse = "\n")
  expect_match(mcp_src, '"bulk-de-de_engine"\\s*=\\s*list\\(type = "enum", values = c\\("deseq2", "edger", "limma", "generic_omics", "mnar"\\)\\)')

  al_src <- paste(readLines(file.path(test_root, "tools", "pkg_skeleton", "R", "drive_allowlist.R"), warn = FALSE), collapse = "\n")
  expect_match(al_src, "generic_omics \\| mnar")
})

# ---------------------------------------------------------------------------
# D7: ts_dataset_health gates RNA-seq checks to transcriptomic modalities
# ---------------------------------------------------------------------------
test_that("D7: ts_dataset_health skips scale/MT warnings on proteomics and lipidomics", {
  mat <- matrix(c(22.5, 23.1, 21.8, 24.0,
                  18.2, 19.0, 17.5, 18.8,
                  25.1, 24.9, 25.4, 24.7),
                nrow = 3, byrow = TRUE,
                dimnames = list(c("P01234", "Q99999", "PC(16:0_18:1)"),
                                c("S1", "S2", "S3", "S4")))

  h_prot <- ts_dataset_health(mat = mat, modality = "proteomics")
  expect_false(any(h_prot$findings$id %in% c("scale", "mt", "mt_absent")))
  expect_equal(h_prot$verdict, "ok")

  h_lip <- ts_dataset_health(mat = mat, modality = "lipidomics")
  expect_false(any(h_lip$findings$id %in% c("scale", "mt", "mt_absent")))
  expect_equal(h_lip$verdict, "ok")

  # Duplicate rownames still warn across all modalities
  mat_dup <- mat
  rownames(mat_dup) <- c("P01234", "P01234", "PC(16:0_18:1)")
  h_dup <- ts_dataset_health(mat = mat_dup, modality = "proteomics")
  expect_true("dup_rownames" %in% h_dup$findings$id)
  expect_equal(h_dup$verdict, "warn")

  # Default rnaseq behavior preserved
  h_rna <- ts_dataset_health(mat = mat)
  expect_true("mt_absent" %in% h_rna$findings$id)
})

# ---------------------------------------------------------------------------
# D17: i18n fixes & translation.json keys
# ---------------------------------------------------------------------------
test_that("D17: translation.json contains new FR/EN entries and UI files wrap strings", {
  tr_json <- jsonlite::fromJSON(file.path(test_root, "i18n", "translation.json"), simplifyVector = TRUE)
  fr_keys <- tr_json$translation$fr
  expect_true("%d gènes × %d colonnes" %in% fr_keys)
  expect_true("Diagnostics Omiques Génériques" %in% fr_keys)

  hub_src <- paste(readLines(file.path(test_root, "modules", "session", "mod_cross_omics_hub.R"), warn = FALSE), collapse = "\n")
  expect_match(hub_src, '\\.tr\\("%d gènes × %d colonnes"\\)')

  viz_src <- paste(readLines(file.path(test_root, "modules", "bulk_de", "mod_bulk_de_viz.R"), warn = FALSE), collapse = "\n")
  expect_match(viz_src, '\\.trl\\("Diagnostics Omiques Génériques"\\)')

  mk_src <- paste(readLines(file.path(test_root, "modules", "sc", "mod_sc_markers.R"), warn = FALSE), collapse = "\n")
  expect_match(mk_src, '(?:i18n\\$t|\\.tr_plain)\\("scrapper C\\+\\+ \\(rapide\\)"\\)')
  expect_match(mk_src, 'updateSelectInput\\(\\s*session, "marker_test"')

  qc_src <- paste(readLines(file.path(test_root, "modules", "spatial", "mod_spatial_qc.R"), warn = FALSE), collapse = "\n")
  expect_match(qc_src, 'spatial_hotspot_csv_write\\(df, file, tr = \\.tr\\)')
})

# ---------------------------------------------------------------------------
# Gate #20 & env drift: relink wiring and R 4.6.2 alignment
# ---------------------------------------------------------------------------
test_that("Gate #20: session_checkpoint.R and mod_session_io.R wire BPCells relink", {
  sc_src <- paste(readLines(file.path(test_root, "tools", "pkg_skeleton", "R", "session_checkpoint.R"), warn = FALSE), collapse = "\n")
  expect_match(sc_src, "sc_bpcells_relink_matrix_dir\\(")

  io_src <- paste(readLines(file.path(test_root, "modules", "session", "mod_session_io.R"), warn = FALSE), collapse = "\n")
  expect_match(io_src, "bpcells_asset")
  expect_match(io_src, "ts_session_find_asset_by_checksum\\(")
  expect_match(io_src, "sc_bpcells_relink_matrix_dir\\(")
})

test_that("Env drift: .zcode/config.json and AGENTS.md point to R-4.6.2", {
  zcfg <- paste(readLines(file.path(test_root, ".zcode", "config.json"), warn = FALSE), collapse = "\n")
  expect_match(zcfg, "R-4\\.6\\.2/bin/x64/Rscript\\.exe")
  ag <- paste(readLines(file.path(test_root, "AGENTS.md"), warn = FALSE), collapse = "\n")
  expect_match(ag, "R-4\\.6\\.2\\\\bin\\\\x64\\\\Rscript\\.exe")
})

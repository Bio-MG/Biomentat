# =============================================================================
# tests/testthat/test-wave-r1-fixes.R — P0 Regression Tests (WEEK_FEATURE_TEST)
# =============================================================================

source_project_file("tools/pkg_skeleton/R/defaults.R")
source_project_file("tools/pkg_skeleton/R/generic_omics_t9.R")
source_project_file("tools/pkg_skeleton/R/sc_scrapper_fast.R")
source_project_file("tools/pkg_skeleton/R/reproducible_code_drawer.R")

test_that("D3: .trl is defined inside .de_viz_server before any .trl( call", {
  root <- ts_project_root()
  viz_path <- file.path(root, "modules", "bulk_de", "mod_bulk_de_viz.R")
  lines <- readLines(viz_path, warn = FALSE)

  def_idx <- grep("^\\s*\\.trl\\s*<-", lines)
  call_idx <- grep("\\.trl\\(", lines)
  expect_true(length(def_idx) >= 1L)
  expect_true(length(call_idx) >= 1L)
  expect_lt(min(def_idx), min(call_idx))
})

test_that("D4: ts_ptm_parse_sites parses 2-field and multi-field underscore PTM IDs", {
  ids <- c(
    "Q7TPV4_MYBBP1A_S1321",
    "P31749_AKT1_S473",
    "AKT1_S473",
    "MAPK1-T185",
    "EGFR(Y1068)",
    "INVALID_NO_SITE"
  )
  parsed <- ts_ptm_parse_sites(ids)
  expect_equal(parsed$gene, c("MYBBP1A", "AKT1", "AKT1", "MAPK1", "EGFR", NA_character_))
  expect_equal(parsed$residue, c("S", "S", "S", "T", "Y", NA_character_))
  expect_equal(parsed$position, c(1321L, 473L, 473L, 185L, 1068L, NA_integer_))
  expect_equal(
    parsed$site_id,
    c("MYBBP1A_S1321", "AKT1_S473", "AKT1_S473", "MAPK1_T185", "EGFR_Y1068", NA_character_)
  )
})

test_that("D13: sc_pipeline.R respects bpcells_threshold / TS_BPCELLS_AUTO_THRESHOLD instead of hardcoded 10000L", {
  root <- ts_project_root()
  pipe_lines <- readLines(file.path(root, "tools", "pkg_skeleton", "R", "sc_pipeline.R"), warn = FALSE)
  expect_false(any(grepl("ncol\\(obj\\)\\s*>\\s*10000L", pipe_lines)))
  expect_true(any(grepl("bpcells_threshold", pipe_lines, fixed = TRUE)))
  expect_true(any(grepl("TS_BPCELLS_AUTO_THRESHOLD", pipe_lines, fixed = TRUE)))
})

test_that("D9 + D15: ts_sc_scrapper_markers filters NA groups and computes finite p_val / p_val_adj", {
  set.seed(123)
  mat <- Matrix::Matrix(matrix(rpois(60 * 32, lambda = 1.5), nrow = 60, ncol = 32), sparse = TRUE)
  rownames(mat) <- paste0("G", seq_len(60))
  colnames(mat) <- paste0("C", seq_len(32))
  mat[1:6, 1:10] <- mat[1:6, 1:10] + 15
  mat[7:12, 11:20] <- mat[7:12, 11:20] + 15
  groups <- c(rep("A", 10), rep("B", 10), rep("C", 10), NA_character_, "")

  mk <- ts_sc_scrapper_markers(mat, group_col = groups,
                               min_pct = 0.1, logfc_threshold = 0.25, only_pos = TRUE)
  expect_s3_class(mk, "data.frame")
  expect_true(nrow(mk) > 0L)
  expect_true(all(is.finite(mk$p_val)))
  expect_true(all(is.finite(mk$p_val_adj)))
  expect_true(all(mk$p_val >= 0 & mk$p_val <= 1))
  expect_true(all(mk$p_val_adj >= 0 & mk$p_val_adj <= 1))
})

test_that("F-10: ts_collect_session_provenance does not hardcode limma-voom fallback", {
  prov_empty <- ts_collect_session_provenance(list())
  expect_equal(prov_empty$active_bulk_de_method, "none")

  prov_deseq <- ts_collect_session_provenance(list(bulk_de_method = "deseq2"))
  expect_equal(prov_deseq$active_bulk_de_method, "deseq2")

  prov_obj <- ts_collect_session_provenance(list(bulk_obj = list(de_method = "edger")))
  expect_equal(prov_obj$active_bulk_de_method, "edger")
})

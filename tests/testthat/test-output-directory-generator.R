# =============================================================================
# test-output-directory-generator.R — AUDIT-OUT Session 2 hardening regressions
# =============================================================================

.load_gen_env <- function(root) {
  gen_path <- file.path(root, "tools", "generate_output_directory.R")
  lines <- readLines(gen_path, warn = FALSE, encoding = "UTF-8")
  exprs <- parse(text = lines)
  env <- new.env(parent = globalenv())
  for (ex in exprs) {
    if (is.call(ex) && identical(as.character(ex[[1L]]), "<-")) {
      rhs <- ex[[3L]]
      if (is.call(rhs) && identical(as.character(rhs[[1L]]), "function")) {
        eval(ex, envir = env)
      }
    }
  }
  env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  env
}

test_that("AUDIT-OUT #1: .write_lines_lf() guards against UTF-8 truncation under LC_CTYPE=C", {
  root <- ts_project_root()
  env <- .load_gen_env(root)
  expect_true(is.function(env$.write_lines_lf))

  tmp_bad <- tempfile(fileext = ".md")
  tmp_ok <- tempfile(fileext = ".md")
  on.exit(unlink(c(tmp_bad, tmp_ok)), add = TRUE)

  old_loc <- Sys.getlocale("LC_CTYPE")
  on.exit(try(Sys.setlocale("LC_CTYPE", old_loc), silent = TRUE), add = TRUE)

  # Unmarked UTF-8 em-dash string under LC_CTYPE=C triggers enc2utf8() truncation
  # in Windows R; .write_lines_lf() must throw instead of writing a 13-byte file.
  Sys.setlocale("LC_CTYPE", "C")
  raw_utf8 <- charToRaw("# Biomentat \xe2\x80\x94 Output Directory")
  unmarked <- rawToChar(raw_utf8)
  Encoding(unmarked) <- "unknown"

  if (length(charToRaw(enc2utf8(unmarked))) < nchar(unmarked, type = "bytes")) {
    expect_error(env$.write_lines_lf(c(unmarked, "Line 2"), tmp_bad), "truncation")
    expect_false(file.exists(tmp_bad))
  } else {
    # Fallback assertion when the runtime locale preserves raw bytes intact.
    n_bytes <- env$.write_lines_lf(c(unmarked, "Line 2"), tmp_bad)
    expect_gte(n_bytes, nchar(unmarked, type = "bytes"))
  }

  # Properly UTF-8-marked string must write exact byte count with pure LF.
  Sys.setlocale("LC_CTYPE", old_loc)
  ok_str <- "# Biomentat \u2014 Output Directory"
  Encoding(ok_str) <- "UTF-8"
  n_written <- env$.write_lines_lf(c(ok_str, "Line 2"), tmp_ok)
  expect_true(file.exists(tmp_ok))
  raw_out <- readBin(tmp_ok, what = "raw", n = file.info(tmp_ok)$size)
  expect_identical(length(raw_out), as.integer(n_written))
  expect_false(as.raw(0x0d) %in% raw_out)
  expect_true(grepl("Line 2", readLines(tmp_ok, warn = FALSE, encoding = "UTF-8")[2L], fixed = TRUE))
})

test_that("AUDIT-OUT #2: scorecard_rows persisted to JSON and 3 HTML panels rendered", {
  skip_if_not_installed("jsonlite")
  root <- ts_project_root()
  json_path <- file.path(root, "docs", "OUTPUT DIRECTORY", "OUTPUT_DIRECTORY.json")
  html_path <- file.path(root, "docs", "OUTPUT DIRECTORY", "OUTPUT_DIRECTORY.html")
  sc_path <- file.path(root, "docs", "OUTPUT DIRECTORY", "OUTPUT_SCORECARD.md")

  expect_true(file.exists(json_path))
  expect_true(file.exists(html_path))
  expect_true(file.exists(sc_path))
  expect_gt(file.info(html_path)$size, 100000)
  expect_gt(file.info(sc_path)$size, 4000)

  od <- jsonlite::fromJSON(json_path, simplifyVector = TRUE)
  expect_true(is.data.frame(od$scorecard_rows))
  expect_gt(nrow(od$scorecard_rows), 200L)

  req_cols <- c(
    "output_key", "branch", "step", "output_id", "source", "provenance",
    "has_plot", "has_table", "has_fig_export", "has_data_export",
    "in_report", "has_mcp_tool", "has_test", "score_7"
  )
  expect_true(all(req_cols %in% names(od$scorecard_rows)))

  html_txt <- paste(readLines(html_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl("chart-heatmap", html_txt, fixed = TRUE))
  expect_true(grepl("chart-histogram", html_txt, fixed = TRUE))
  expect_true(grepl("chart-treemap", html_txt, fixed = TRUE))
  expect_true(grepl("SCORECARD_ROWS", html_txt, fixed = TRUE))
})

test_that("AUDIT-OUT #4: unique output_key, provenance labels, non-saturated test probe, Generic Omics exports", {
  skip_if_not_installed("jsonlite")
  root <- ts_project_root()
  od <- jsonlite::fromJSON(
    file.path(root, "docs", "OUTPUT DIRECTORY", "OUTPUT_DIRECTORY.json"),
    simplifyVector = TRUE
  )

  expect_true("output_key" %in% names(od$outputs))
  expect_true("provenance" %in% names(od$outputs))
  expect_identical(anyDuplicated(od$outputs$output_key), 0L)
  expect_identical(anyDuplicated(od$scorecard_rows$output_key), 0L)
  expect_true(all(od$outputs$provenance %in% c("scanned", "spec")))

  # Test probe must distinguish covered vs uncovered outputs (no uniform 100%).
  expect_lt(mean(od$scorecard_rows$has_test), 1.0)

  # Generic Omics spec rows should resolve exports from their underlying modules.
  sc_by_b <- od$scorecard_by_branch
  go_rows <- sc_by_b[grepl("^Generic Omics", sc_by_b$branch), , drop = FALSE]
  expect_gt(nrow(go_rows), 0L)
  expect_true(any(go_rows$data_export_pct > 0 | go_rows$fig_export_pct > 0))
})

test_that("AUDIT-OUT #5: per-module _ly pair detector finds 5 real pairs and excludes mod_bulk_network.R", {
  skip_if_not_installed("jsonlite")
  root <- ts_project_root()
  od <- jsonlite::fromJSON(
    file.path(root, "docs", "OUTPUT DIRECTORY", "OUTPUT_DIRECTORY.json"),
    simplifyVector = TRUE
  )

  pairs <- od$dual_static_plotly_pairs
  expect_length(pairs, 5L)
  expect_true("mod_bulk_pathways.R: network_plot <-> network_plot_ly" %in% pairs)
  expect_true("mod_sc_pathways.R: network_plot <-> network_plot_ly" %in% pairs)
  expect_false(any(grepl("mod_bulk_network\\.R", pairs)))
})

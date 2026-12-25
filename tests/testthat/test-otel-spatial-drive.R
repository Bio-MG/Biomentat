# ==============================================================================
# tests/testthat/test-otel-spatial-drive.R
# Wave 1 : OTel 0.3.0 observability hooks in spatial_async.R & drive_watcher.R
# ==============================================================================

.otel_root <- ts_project_root()

test_that("drive_watcher emits otel span JSONL when BIOMENTAT_OTEL_LOG is set", {
  log_file <- tempfile(fileext = ".jsonl")
  tmp_dir <- tempfile("otel_drive_")
  dir.create(tmp_dir, recursive = TRUE)
  old_log <- Sys.getenv("BIOMENTAT_OTEL_LOG", unset = NA_character_)
  on.exit({
    if (is.na(old_log)) Sys.unsetenv("BIOMENTAT_OTEL_LOG") else Sys.setenv(BIOMENTAT_OTEL_LOG = old_log)
    unlink(c(log_file, tmp_dir), recursive = TRUE)
  }, add = TRUE)

  if (!exists("TS_DRIVE_DIR", inherits = TRUE)) {
    source(file.path(.otel_root, "tools", "pkg_skeleton", "R", "drive_allowlist.R"))
  }
  if (!exists("ts_otel_with_span", mode = "function")) {
    source(file.path(.otel_root, "tools", "pkg_skeleton", "R", "mcp_typed_otel.R"))
  }
  if (!exists("ts_drive_write_json", mode = "function")) {
    source(file.path(.otel_root, "tools", "pkg_skeleton", "R", "drive_watcher.R"))
  }
  old_root <- Sys.getenv("TRANSCRIPTO_DRIVE_ROOT", unset = NA_character_)
  Sys.setenv(TRANSCRIPTO_DRIVE_ROOT = tmp_dir)
  on.exit({
    if (is.na(old_root)) Sys.unsetenv("TRANSCRIPTO_DRIVE_ROOT") else Sys.setenv(TRANSCRIPTO_DRIVE_ROOT = old_root)
  }, add = TRUE)

  Sys.setenv(BIOMENTAT_OTEL_LOG = log_file)
  out_json <- file.path(tmp_dir, "state.json")
  ok <- ts_drive_write_json(list(status = "ok"), out_json)
  expect_true(ok)
  expect_true(file.exists(log_file))
  lines <- readLines(log_file, warn = FALSE)
  expect_true(length(lines) >= 1L)
  rec <- jsonlite::fromJSON(lines[length(lines)])
  expect_identical(rec$span, "drive.ipc.write_json")
  expect_identical(rec$status, "ok")
  expect_identical(rec$attributes$file, "state.json")
})

test_that("spatial_async.R wraps reset_spatial_daemons with ts_otel_with_span", {
  src <- paste(
    readLines(file.path(.otel_root, "tools", "pkg_skeleton", "R", "spatial_async.R"), warn = FALSE),
    collapse = "\n"
  )
  expect_true(grepl("spatial\\.daemons\\.reset", src))
  expect_true(grepl("ts_otel_with_span", src))
})

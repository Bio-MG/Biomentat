# =============================================================================
# test-e6-session-sandbox.R — E6 slice 1: test sandbox profile isolation
# =============================================================================
# Verifies that test runs default to isolated TRANSCRIPTO_DRIVE_ROOT and
# TRANSCRIPTO_CHECKPOINT_DIR directories under tempdir(), so suites never
# rewrite live tools/_drive/ or datasets/session_checkpoints/.

test_that("E6: helper-source sets isolated drive and checkpoint sandboxes by default", {
  drive_env <- Sys.getenv("TRANSCRIPTO_DRIVE_ROOT", unset = "")
  ckpt_env <- Sys.getenv("TRANSCRIPTO_CHECKPOINT_DIR", unset = "")
  expect_true(nzchar(drive_env))
  expect_true(nzchar(ckpt_env))

  tmp_norm <- tolower(normalizePath(tempdir(), winslash = "/", mustWork = FALSE))
  repo_norm <- tolower(normalizePath(ts_project_root(), winslash = "/", mustWork = FALSE))
  drive_norm <- tolower(normalizePath(drive_env, winslash = "/", mustWork = FALSE))
  ckpt_norm <- tolower(normalizePath(ckpt_env, winslash = "/", mustWork = FALSE))

  expect_true(startsWith(drive_norm, tmp_norm))
  expect_true(startsWith(ckpt_norm, tmp_norm))
  expect_false(identical(drive_norm, repo_norm))
  expect_false(startsWith(ckpt_norm, file.path(repo_norm, "datasets", "session_checkpoints")))
})

test_that("E6: ts_drive_root and ts_session_checkpoint_dir resolve inside sandbox", {
  e <- new.env(parent = globalenv())
  sys.source(file.path(ts_project_root(), "tools/pkg_skeleton/R/drive_allowlist.R"), envir = e)
  sys.source(file.path(ts_project_root(), "tools/pkg_skeleton/R/drive_watcher.R"), envir = e)
  sys.source(file.path(ts_project_root(), "tools/pkg_skeleton/R/session_checkpoint.R"), envir = e)

  d_root <- tolower(normalizePath(e$ts_drive_root(), winslash = "/", mustWork = FALSE))
  d_env <- tolower(normalizePath(Sys.getenv("TRANSCRIPTO_DRIVE_ROOT"), winslash = "/", mustWork = FALSE))
  expect_identical(d_root, d_env)

  c_dir <- tolower(normalizePath(e$ts_session_checkpoint_dir(), winslash = "/", mustWork = FALSE))
  c_env <- tolower(normalizePath(Sys.getenv("TRANSCRIPTO_CHECKPOINT_DIR"), winslash = "/", mustWork = FALSE))
  expect_identical(c_dir, c_env)

  # Writing to ts_drive_path() lands strictly inside the sandbox
  e$ts_drive_ensure_dir()
  probe <- e$ts_drive_path("e6_probe.json")
  writeLines("{}", probe)
  on.exit(unlink(probe), add = TRUE)
  expect_true(file.exists(probe))
  expect_false(file.exists(file.path(ts_project_root(), "tools", "_drive", "e6_probe.json")))
})

test_that("E6: run_full_suite.R declares per-process sandbox bootstrap", {
  src <- paste(readLines(file.path(ts_project_root(), "tools/run_full_suite.R"), warn = FALSE),
               collapse = "\n")
  expect_true(grepl("TRANSCRIPTO_DRIVE_ROOT", src, fixed = TRUE))
  expect_true(grepl("TRANSCRIPTO_CHECKPOINT_DIR", src, fixed = TRUE))
  expect_true(grepl("biomentat_suite_sandbox_", src, fixed = TRUE))
})

# ==============================================================================
# test-launch-dev-drive-pidfile.R — W1.4 contract for session pidfile & teardown
# ==============================================================================

.ldd_root <- function(rel) {
  if (file.exists(rel)) return(rel)
  file.path("..", "..", rel)
}

test_that("launch_dev_drive.R writes session pidfile and registers mirai/unlink on.exit after --print", {
  src <- readLines(.ldd_root("tools/launch_dev_drive.R"), warn = FALSE, encoding = "UTF-8")
  txt <- paste(src, collapse = "\n")

  pos_print <- regexpr('if\\s*\\("--print"\\s*%in%\\s*args\\)', txt)
  pos_pid   <- regexpr("BIOMENTAT_SESSION_PIDFILE", txt, fixed = TRUE)
  pos_exit  <- regexpr("on\\.exit\\(", txt)
  pos_mirai <- regexpr("mirai::daemons\\(0\\)", txt)
  pos_unlk  <- regexpr("unlink\\(pidfile\\)", txt)
  pos_run   <- regexpr("\nshiny::runApp\\(", txt)

  expect_gt(pos_print, 0L)
  expect_gt(pos_pid, pos_print)
  expect_gt(pos_exit, pos_pid)
  expect_gt(pos_mirai, pos_exit)
  expect_gt(pos_unlk, pos_exit)
  expect_gt(pos_run, pos_exit)
})

test_that("launch_dev_drive.R --print exits cleanly without creating a session pidfile", {
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  drive_dir <- .ldd_root("tools/_drive")
  before <- if (dir.exists(drive_dir)) list.files(drive_dir, pattern = "^session_[0-9]+\\.pid$") else character(0L)

  out <- suppressWarnings(system2(
    rscript,
    args = c(.ldd_root("tools/launch_dev_drive.R"), "--print"),
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(out, "status") %||% 0L
  expect_identical(as.integer(status), 0L)

  after <- if (dir.exists(drive_dir)) list.files(drive_dir, pattern = "^session_[0-9]+\\.pid$") else character(0L)
  expect_identical(setdiff(after, before), character(0L))
})

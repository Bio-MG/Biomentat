# ==============================================================================
# test-cleanup-zombie-r.R — Unit tests for tools/cleanup_zombie_r.R
# ==============================================================================

.zombie_test_root <- function(rel) {
  if (file.exists(rel)) return(rel)
  file.path("..", "..", rel)
}

test_that("classify_r_processes protects self/parent/keep PIDs and flags stale workers only", {
  source(.zombie_test_root("tools/cleanup_zombie_r.R"), local = TRUE)

  df <- data.frame(
    pid = c(1001L, 1002L, 1003L, 1004L, 1005L, 1006L),
    name = rep("Rscript.exe", 6L),
    command_line = c(
      "Rscript.exe -e mirai::daemon('tcp://127.0.0.1:5555')",
      "Rscript.exe -e parallel:::.workRSOCK()",
      "Rscript.exe -e mirai::daemon('tcp://127.0.0.1:5556')",
      "Rscript.exe -e mirai::daemon('tcp://127.0.0.1:5557')",
      "Rterm.exe --interactive",
      "Rscript.exe tools/launch_dev_drive.R"
    ),
    age_min = c(120, 90, 80, 5, 180, 60),
    rss_mb  = c(400, 350, 300, 250, 500, 2000),
    stringsAsFactors = FALSE
  )

  res <- classify_r_processes(
    df,
    self_pid = 1001L,
    parent_pid = 1002L,
    keep_pids = 1003L,
    min_age_min = 30
  )

  expect_false(res$is_candidate[1])
  expect_identical(res$reason[1], "protected_pid")
  expect_false(res$is_candidate[2])
  expect_identical(res$reason[2], "protected_pid")
  expect_false(res$is_candidate[3])
  expect_identical(res$reason[3], "protected_pid")
  expect_false(res$is_candidate[4])
  expect_identical(res$reason[4], "too_young")
  expect_false(res$is_candidate[5])
  expect_identical(res$reason[5], "non_worker")
  expect_true(res$is_candidate[6])
  expect_identical(res$reason[6], "zombie_candidate")

  empty_res <- classify_r_processes(df[0, , drop = FALSE])
  expect_equal(nrow(empty_res), 0L)
  expect_true(all(c("is_candidate", "reason") %in% colnames(empty_res)))
})

test_that("read_active_session_pids parses pid= and bare integer pidfiles and ignores malformed ones", {
  source(.zombie_test_root("tools/cleanup_zombie_r.R"), local = TRUE)

  expect_identical(read_active_session_pids(file.path(tempdir(), "nonexistent_dir_xyz")), integer(0L))

  d <- tempfile("pidtest_")
  dir.create(d, recursive = TRUE)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)

  writeLines(c("pid=4242", "started_at=2026-11-27T00:00:00Z", "viewer=headless"),
             file.path(d, "session_4242.pid"))
  writeLines("5151", file.path(d, "session_5151.pid"))
  writeLines("pid=4242", file.path(d, "session_9999.pid"))
  writeLines("not_a_pid", file.path(d, "session_7777.pid"))
  writeLines("pid=8888", file.path(d, "unrelated.pid"))

  got <- read_active_session_pids(d)
  expect_identical(sort(got), c(4242L, 5151L))
})

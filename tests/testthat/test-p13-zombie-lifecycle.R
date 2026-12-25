# ==============================================================================
# test-p13-zombie-lifecycle.R — Tests for P1.3 kill_zombies extensions & hooks
# ==============================================================================

source_project_file("tools/kill_zombies.R")

test_that("parse_zombie_cli_args supports --json additively while defaulting to dry-run", {
  d <- parse_zombie_cli_args(c("--json"))
  expect_true(d$dry_run)
  expect_false(d$kill)
  expect_true(d$json)
  expect_identical(d$protect_pids, integer(0))

  k <- parse_zombie_cli_args(c("--kill", "--json", "--protect-pids=111,222"))
  expect_false(k$dry_run)
  expect_true(k$kill)
  expect_true(k$json)
  expect_identical(k$protect_pids, c(111L, 222L))

  base <- parse_zombie_cli_args(character(0))
  expect_false(base$json)
})

test_that("collect_unix_processes helper is defined for non-Windows hosts", {
  expect_true(is.function(collect_unix_processes))
})

test_that("app.R keeps explicit mirai and spatial daemon teardown hooks", {
  app_path <- testthat::test_path("..", "..", "app.R")
  lines <- readLines(app_path, warn = FALSE, encoding = "UTF-8")
  expect_true(any(grepl("onStop(stop_spatial_daemons)", lines, fixed = TRUE)))
  expect_true(any(grepl("mirai::daemons(0)", lines, fixed = TRUE)))
})

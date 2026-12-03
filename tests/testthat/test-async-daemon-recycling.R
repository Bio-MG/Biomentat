# =============================================================================
# test-async-daemon-recycling.R — Async timeout detection & daemon recycling
# =============================================================================

local({
  # Load spatial_async.R if not already sourced by helper-source.R
  if (!exists("ts_async_reset_on_timeout", mode = "function")) {
    source(file.path("..", "..", "tools", "pkg_skeleton", "R", "spatial_async.R"),
           local = FALSE)
  }

  testthat::test_that("ts_async_is_timeout_error detects timeout conditions and strings", {
    testthat::expect_true(ts_async_is_timeout_error(simpleError("Operation timed out after 1200000 ms")))
    testthat::expect_true(ts_async_is_timeout_error("mirai timeout reached"))
    testthat::expect_false(ts_async_is_timeout_error(simpleError("object 'x' not found")))
    testthat::expect_false(ts_async_is_timeout_error(NULL))
  })

  testthat::test_that("ts_async_reset_on_timeout recycles daemons ONLY on timeout errors", {
    called <- 0L
    fake_reset <- function() {
      called <<- called + 1L
      TRUE
    }

    # Non-timeout ExtendedTask-like error -> no reset
    non_timeout_task <- list2env(list(result = function() stop("singular matrix")))
    testthat::expect_false(ts_async_reset_on_timeout(non_timeout_task, reset_fn = fake_reset))
    testthat::expect_identical(called, 0L)

    # Timeout ExtendedTask-like error -> triggers reset once
    timeout_task <- list2env(list(result = function() stop("Operation timed out")))
    testthat::expect_true(suppressMessages(
      ts_async_reset_on_timeout(timeout_task, reset_fn = fake_reset)
    ))
    testthat::expect_identical(called, 1L)
  })
})

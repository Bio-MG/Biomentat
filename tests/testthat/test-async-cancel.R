# =============================================================================
# test-async-cancel.R — Unit & wiring tests for ts_async_handle_* cancellation
# =============================================================================

source_project_file("tools/pkg_skeleton/R/job_timebox.R")

test_that("ts_async_handle_* lifecycle tracks generations, cancels cleanly, and resets on re-track", {
  h <- ts_async_handle_new()
  expect_true(is.environment(h))
  expect_false(ts_async_handle_is_cancelled(h))

  # Idle cancel is a no-op
  res_idle <- ts_async_handle_cancel(h)
  expect_identical(res_idle$cancelled, FALSE)
  expect_identical(res_idle$generation, 0L)
  expect_false(ts_async_handle_is_cancelled(h))

  # Track generation 1 and cancel
  m1 <- structure(list(stub = TRUE), class = "mirai")
  expect_identical(ts_async_handle_track(h, m1), m1)
  expect_identical(h$generation, 1L)
  expect_false(ts_async_handle_is_cancelled(h))

  res1 <- ts_async_handle_cancel(h)
  expect_identical(res1$cancelled, TRUE)
  expect_identical(res1$generation, 1L)
  expect_true(ts_async_handle_is_cancelled(h))
  expect_null(h$active_mirai)

  # Second cancel on same generation is a no-op
  res1_again <- ts_async_handle_cancel(h)
  expect_identical(res1_again$cancelled, FALSE)

  # Re-track generation 2 resets cancelled state for the new run
  m2 <- structure(list(stub = 2L), class = "mirai")
  ts_async_handle_track(h, m2)
  expect_identical(h$generation, 2L)
  expect_false(ts_async_handle_is_cancelled(h))

  ts_async_handle_clear(h)
  expect_null(h$active_mirai)
  expect_false(ts_async_handle_is_cancelled(h))
})

test_that("Bulk DE and Spatial Deconv/Cluster modules wire cancel buttons and ts_async_handle_*", {
  root <- ts_project_root()
  checks <- list(
    "modules/bulk_de/mod_bulk_de_ui.R"                = "btn_cancel_de",
    "modules/bulk_de/mod_bulk_de_run.R"               = "ts_async_handle_cancel(",
    "modules/spatial/deconv/mod_spatial_deconv_ui.R"  = "btn_cancel_deconv",
    "modules/spatial/deconv/mod_spatial_deconv.R"     = "ts_async_handle_cancel(",
    "modules/spatial/mod_spatial_cluster.R"           = "btn_cancel_cluster"
  )
  for (rel in names(checks)) {
    txt <- paste(readLines(file.path(root, rel), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    expect_match(txt, checks[[rel]], fixed = TRUE, info = rel)
  }
})

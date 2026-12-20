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

test_that("Bulk DE, WGCNA, SC and Spatial modules wire cancel buttons and ts_async_handle_*", {
  root <- ts_project_root()
  checks <- list(
    "modules/bulk_de/mod_bulk_de_ui.R"                = "btn_cancel_de",
    "modules/bulk_de/mod_bulk_de_run.R"               = "ts_async_handle_cancel(",
    "modules/bulk/mod_bulk_wgcna.R"                   = "wgcna_power_handle",
    "modules/bulk/mod_bulk_wgcna.R#modules"           = "wgcna_modules_handle",
    "modules/bulk/mod_bulk_wgcna.R#cancel"            = "ts_async_handle_cancel(",
    "modules/sc/mod_sc.R"                             = "ts_async_handle_cancel(",
    "modules/sc/mod_sc_communication.R"               = "ts_async_handle_cancel(",
    "modules/sc/mod_sc_velocity.R"                    = "ts_async_handle_cancel(",
    "modules/spatial/deconv/mod_spatial_deconv_ui.R"  = "btn_cancel_deconv",
    "modules/spatial/deconv/mod_spatial_deconv.R"     = "ts_async_handle_cancel(",
    "modules/spatial/mod_spatial_cluster.R"           = "btn_cancel_cluster"
  )
  for (key in names(checks)) {
    rel <- sub("#.*$", "", key)
    txt <- paste(readLines(file.path(root, rel), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    expect_match(txt, checks[[key]], fixed = TRUE, info = key)
  }
})

test_that("ts_async_handle_generation/is_stale/accept reject cancelled and superseded results", {
  h <- ts_async_handle_new()
  expect_identical(ts_async_handle_generation(h), 0L)
  expect_identical(ts_async_handle_generation(NULL), 0L)
  expect_true(ts_async_handle_is_stale(NULL, 1L))
  expect_identical(ts_async_handle_accept(NULL, 1L, "x")$reason, "invalid_handle")

  # Track generation 1 -> accepted while active
  m1 <- structure(list(stub = 1L), class = "mirai")
  ts_async_handle_track(h, m1)
  g1 <- ts_async_handle_generation(h)
  expect_identical(g1, 1L)
  expect_false(ts_async_handle_is_stale(h, g1))
  acc1 <- ts_async_handle_accept(h, g1, "val1")
  expect_true(acc1$accepted)
  expect_identical(acc1$reason, "ok")
  expect_identical(acc1$value, "val1")

  # Cancel generation 1 -> rejected as cancelled
  ts_async_handle_cancel(h)
  expect_true(ts_async_handle_is_stale(h, g1))
  rej_c <- ts_async_handle_accept(h, g1, "late1")
  expect_false(rej_c$accepted)
  expect_identical(rej_c$reason, "cancelled")
  expect_null(rej_c$value)

  # Track generation 2 -> g1 rejected as superseded, g2 accepted
  m2 <- structure(list(stub = 2L), class = "mirai")
  ts_async_handle_track(h, m2)
  g2 <- ts_async_handle_generation(h)
  expect_identical(g2, 2L)
  expect_true(ts_async_handle_is_stale(h, g1))
  expect_false(ts_async_handle_is_stale(h, g2))

  rej_s <- ts_async_handle_accept(h, g1, "late1")
  expect_false(rej_s$accepted)
  expect_identical(rej_s$reason, "superseded")
  expect_null(rej_s$value)

  acc2 <- ts_async_handle_accept(h, g2, "fresh2")
  expect_true(acc2$accepted)
  expect_identical(acc2$reason, "ok")
  expect_identical(acc2$value, "fresh2")
})

test_that("E2E mirai cancellation rejects stale generation and recovers cleanly on next run", {
  skip_if_not_installed("mirai")
  mirai::daemons(1L)
  on.exit(mirai::daemons(0L), add = TRUE)

  h <- ts_async_handle_new()

  # Generation 1: slow job launched then immediately cancelled
  m1 <- mirai::mirai({ Sys.sleep(0.5); "gen1_late" })
  ts_async_handle_track(h, m1)
  gen1 <- ts_async_handle_generation(h)
  ts_async_handle_cancel(h)

  # Generation 2: fresh replacement job resolves and is accepted
  m2 <- mirai::mirai({ "gen2_fresh" })
  ts_async_handle_track(h, m2)
  gen2 <- ts_async_handle_generation(h)
  mirai::call_mirai(m2)

  res2 <- ts_async_handle_accept(h, gen2, m2$data)
  expect_true(res2$accepted)
  expect_identical(res2$reason, "ok")
  expect_identical(res2$value, "gen2_fresh")

  # Late gen1 arrival must be rejected as superseded
  expect_true(ts_async_handle_is_stale(h, gen1))
  res1 <- ts_async_handle_accept(h, gen1, "gen1_late")
  expect_false(res1$accepted)
  expect_identical(res1$reason, "superseded")
  expect_null(res1$value)

  # Recovery: clear handle and run generation 3
  ts_async_handle_clear(h)
  m3 <- mirai::mirai({ 42L })
  ts_async_handle_track(h, m3)
  gen3 <- ts_async_handle_generation(h)
  mirai::call_mirai(m3)

  res3 <- ts_async_handle_accept(h, gen3, m3$data)
  expect_true(res3$accepted)
  expect_identical(res3$reason, "ok")
  expect_identical(res3$value, 42L)
})

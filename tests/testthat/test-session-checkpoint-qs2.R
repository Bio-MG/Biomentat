# =============================================================================
# test-session-checkpoint-qs2.R — W8.2a opt-in qs2 codec for Layer-1 payloads
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "session_checkpoint.R"), local = FALSE)
})

test_that("W8.2a: default codec remains rds while codec='qs2' writes layer1_*.qs2 and round-trips", {
  skip_if_not_installed("qs2")
  store <- tempfile("ck_qs2_")
  dir.create(store, recursive = TRUE)
  on.exit(unlink(store, recursive = TRUE, force = TRUE), add = TRUE)

  set.seed(42)
  payload <- list(mat = matrix(rnorm(4000), nrow = 40, ncol = 100), tag = "sc_demo")
  layers <- list(
    layer1 = list(sc_obj = payload),
    layer2 = ts_session_checkpoint_layer2(pipeline_steps_completed = "qc"),
    layer3 = ts_session_checkpoint_layer3()
  )

  res_rds <- ts_session_checkpoint_write(layers, dir = store, trigger = "manual")
  expect_true(isTRUE(res_rds$ok))
  expect_identical(list.files(res_rds$path, pattern = "^layer1_"), "layer1_sc_obj.rds")

  res_qs2 <- ts_session_checkpoint_write(layers, dir = store, trigger = "manual",
                                         now = Sys.time() + 5, codec = "qs2")
  expect_true(isTRUE(res_qs2$ok))
  expect_identical(list.files(res_qs2$path, pattern = "^layer1_"), "layer1_sc_obj.qs2")
  expect_lt(res_qs2$manifest$layer1_sizes$sc_obj, res_rds$manifest$layer1_sizes$sc_obj)

  plan <- ts_session_checkpoint_restore_plan(id = res_qs2$id, dir = store)
  expect_true(isTRUE(plan$ok))
  expect_identical(plan$items$sc_obj$status, "restored")
  expect_identical(plan$items$sc_obj$payload, payload)
})

test_that("W8.2a: option biomentat.checkpoint_codec='qs2' and corrupted .qs2 refusal", {
  skip_if_not_installed("qs2")
  store <- tempfile("ck_qs2_opt_")
  dir.create(store, recursive = TRUE)
  on.exit(unlink(store, recursive = TRUE, force = TRUE), add = TRUE)

  layers <- list(
    layer1 = list(bulk_obj = list(counts = matrix(1:20, nrow = 4))),
    layer2 = ts_session_checkpoint_layer2(),
    layer3 = ts_session_checkpoint_layer3()
  )

  res <- withr::with_options(list(biomentat.checkpoint_codec = "qs2"), {
    ts_session_checkpoint_write(layers, dir = store, trigger = "manual")
  })
  expect_true(isTRUE(res$ok))
  expect_true(file.exists(file.path(res$path, "layer1_bulk_obj.qs2")))

  # Corrupt .qs2 payload -> plan_restore must refuse honestly
  writeBin(as.raw(c(0x00, 0x01, 0x02)), file.path(res$path, "layer1_bulk_obj.qs2"))
  bad_plan <- ts_session_checkpoint_restore_plan(id = res$id, dir = store)
  expect_false(isTRUE(bad_plan$ok))
  expect_true(isTRUE(bad_plan$refused))
})

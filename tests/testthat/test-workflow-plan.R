# =============================================================================
# test-workflow-plan.R — W8.2c frozen workflow.json export, validation, replay
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "provenance.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "workflow_plan.R"), local = FALSE)
})

test_that("W8.2c: build/write/read/replay workflow.json round-trips deterministically", {
  e1 <- new_provenance_entry(
    analysis_id = "bulk-de-CoV2_vs_mock",
    method = "deseq2",
    parameters = list(condition_col = "condition", lfc_thresh = 1, padj_thresh = 0.05),
    seed = 42L
  )
  e2 <- new_provenance_entry(
    analysis_id = "bulk-pathway-ora",
    method = "clusterProfiler",
    parameters = list(db = "GO_BP", padj_thresh = 0.05),
    seed = 42L
  )

  plan <- build_workflow_plan(list(e1, e2), dataset_label = "GSE147507_demo", domain = "bulk")
  expect_identical(plan$schema, TS_WORKFLOW_PLAN_SCHEMA)
  expect_identical(plan$n_steps, 2L)
  expect_identical(plan$steps[[1]]$method, "deseq2")
  expect_identical(plan$steps[[2]]$method, "clusterProfiler")

  tf <- tempfile(fileext = ".json")
  on.exit(unlink(tf), add = TRUE)
  write_workflow_plan(plan, tf)
  expect_true(file.exists(tf))

  plan_in <- read_workflow_plan(tf)
  expect_identical(plan_in$schema, TS_WORKFLOW_PLAN_SCHEMA)
  expect_identical(length(plan_in$steps), 2L)
  expect_identical(plan_in$steps[[1]]$parameters$condition_col, "condition")

  handlers <- list(
    deseq2 = function(step, ctx) {
      ctx$ran <- c(ctx$ran, paste0(step$analysis_id, ":", step$parameters$condition_col))
      list(context = ctx)
    },
    clusterProfiler = function(step, ctx) {
      ctx$ran <- c(ctx$ran, paste0(step$analysis_id, ":", step$parameters$db))
      list(context = ctx)
    }
  )
  rep_res <- replay_workflow_plan(plan_in, handlers = handlers, context = list(ran = character(0)))
  expect_true(isTRUE(rep_res$ok))
  expect_identical(rep_res$context$ran,
                   c("bulk-de-CoV2_vs_mock:condition", "bulk-pathway-ora:GO_BP"))
  expect_identical(vapply(rep_res$trace, `[[`, character(1), "status"), c("ok", "ok"))
})

test_that("W8.2c: read_workflow_plan refuses foreign schema and replay handles strict/missing", {
  tf <- tempfile(fileext = ".json")
  on.exit(unlink(tf), add = TRUE)
  writeLines('{"schema":"foreign/v9","steps":[]}', tf)
  expect_error(read_workflow_plan(tf), "schema invalide")

  plan <- build_workflow_plan(list(new_provenance_entry("s1", "unknown_method")))
  skip_res <- replay_workflow_plan(plan, handlers = list(), strict = FALSE)
  expect_true(isTRUE(skip_res$ok))
  expect_identical(skip_res$trace[[1]]$status, "skipped")
  expect_error(replay_workflow_plan(plan, handlers = list(), strict = TRUE), "aucun handler")
})

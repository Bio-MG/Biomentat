# =============================================================================
# test-mcp-blind-spots.R — Tests for MCP piloting blind spots (B2,B4,B6,B7,
#   B12,C1,C2,C3,C6,C7,C8,C13,I1,I2,I5,I6,I8,I10,I11,I12,I14)
# =============================================================================

.bs_mcp_env <- function() {
  path <- file.path(ts_project_root(), "scripts", "mcp_server.R")
  e <- new.env(parent = globalenv())
  sys.source(file.path(ts_project_root(), "tools", "pkg_skeleton", "R", "drive_allowlist.R"), envir = e)
  watcher_path <- if (file.exists(file.path(ts_project_root(), "R", "core", "drive_watcher.R"))) {
    file.path(ts_project_root(), "R", "core", "drive_watcher.R")
  } else {
    file.path(ts_project_root(), "tools", "pkg_skeleton", "R", "drive_watcher.R")
  }
  sys.source(watcher_path, envir = e)

  expressions <- parse(path, keep.source = TRUE)
  labels <- vapply(expressions, function(x) paste(deparse(x, width.cutoff = 500L), collapse = "\n"), character(1))
  first <- which(grepl("^\\.ts_json <- function", labels))[1L]
  last <- which(grepl("^\\.ts_serve <- function", labels))[1L]
  if (is.na(first) || is.na(last) || last <= first) {
    stop("mcp_server.R internal definition boundaries were not found")
  }
  for (i in seq.int(first, last - 1L)) eval(expressions[[i]], envir = e)

  root <- file.path(tempdir(), paste0("tsdrive-bs-", as.integer(runif(1, 1, 1e9))))
  dir.create(file.path(root, "tools", "_drive"), recursive = TRUE, showWarnings = FALSE)
  e$ts_drive_boot(root)
  attr(e, "sandbox_root") <- root
  e
}

.bs_write_ready <- function(e, pid = Sys.getpid(), started_at = NULL,
                            hb_at = NULL, token = "tok_bs_001",
                            armed = TRUE, last_seq = 1L) {
  now <- Sys.time()
  if (is.null(started_at)) started_at <- format(now - 10, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  if (is.null(hb_at)) hb_at <- format(now, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  payload <- list(
    protocol = e$TS_DRIVE_PROTOCOL,
    pid = as.integer(pid),
    started_at = started_at,
    session_token = token,
    viewer = "visible",
    armed = isTRUE(armed),
    last_seq = as.integer(last_seq),
    hb_at = hb_at,
    hb_n = 5L,
    hb_timeout_s = 15L
  )
  e$ts_drive_write_json(payload, e$ts_drive_path("ready.json"))
  sid <- e$.ts_session_id(as.character(pid), started_at, token)
  list(pid = as.integer(pid), started_at = started_at, token = token, sid = sid)
}

.bs_write_result <- function(e, ack_seq = 1L, status = "done", active_module = "bulk_de",
                             applied_at = NULL, errors = list(), warnings = list(),
                             snapshot = NULL, job = NULL) {
  if (is.null(applied_at)) applied_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  payload <- list(
    protocol = e$TS_DRIVE_PROTOCOL,
    ack_seq = as.integer(ack_seq),
    status = status,
    applied_at = applied_at,
    active_module = active_module,
    armed = TRUE,
    preserve_data = TRUE,
    errors = errors,
    warnings = warnings,
    snapshot = snapshot
  )
  if (!is.null(job)) payload$job <- job
  e$ts_drive_write_json(payload, e$ts_drive_path("result.json"))
}

# ── B4 / I2: wait(observe=TRUE) must not overwrite error/invalid/ignored ─────

test_that("B4/I2: wait(observe=TRUE) skips observe on error/invalid/ignored and surfaces errors", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  fx <- .bs_write_ready(e, last_seq = 5L)
  .bs_write_result(
    e, ack_seq = 5L, status = "invalid", active_module = "bulk_de",
    errors = list("err1", "err2", "err3", "err4", "err5", "err6"),
    warnings = list("warn1", "warn2")
  )
  unlink(e$ts_drive_path("scenario.json"))

  res <- e$.ts_tool_wait(
    seq = 5L, module = "bulk_de", timeout_s = 1, poll_ms = 50, observe = TRUE,
    expect = list(session_id = fx$sid)
  )
  expect_false(res$isError)
  sc <- res$structuredContent
  expect_identical(sc$state, "invalid")
  expect_identical(sc$observe_error, "OBSERVE_SKIPPED_ERROR_VERDICT")
  expect_false(file.exists(e$ts_drive_path("scenario.json")))
  expect_identical(sc$errors_total, 6L)
  expect_identical(sc$warnings_total, 2L)
  expect_length(sc$errors, 5L)
  expect_length(sc$warnings, 2L)
})

# ── B6 / I6: snapshot prioritizes active_module when >10 modules exist ───────

test_that("B6/I6: .ts_project_snapshot prioritizes active_module beyond max_modules", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  mods <- e$TS_DRIVE_MODULES
  expect_gt(length(mods), 10L)
  target_mod <- mods[length(mods)]
  snap_mods <- stats::setNames(
    lapply(mods, function(m) list(has_data = TRUE, status = "done")),
    mods
  )
  snap <- list(has_data = TRUE, object_class = "SummarizedExperiment",
               n_genes = 100L, n_samples = 4L, modules = snap_mods)

  proj <- e$.ts_project_snapshot(snap, active_module = target_mod)
  expect_true(target_mod %in% names(proj$modules))
  expect_lte(length(proj$modules), 10L)
  expect_true(proj$truncated)
})

# ── B7 / I6: snapshot distinguishes stale_kind and session_alive ─────────────

test_that("B7/I6: snapshot reports stale_kind and session_alive", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  now <- Sys.time()
  fx <- .bs_write_ready(e, started_at = format(now - 120, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                        hb_at = format(now, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
  .bs_write_result(e, ack_seq = 1L, status = "done",
                   applied_at = format(now - 30, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))

  res <- e$.ts_tool_snapshot(expect = list(session_id = fx$sid))
  expect_false(res$isError)
  obs <- res$structuredContent$observation
  expect_true(obs$stale)
  expect_identical(obs$stale_kind, "verdict_aged_session_live")
  expect_true(isTRUE(obs$session_alive))
})

# ── B2 / I5: leftover result.json preserves RESULT_SESSION_MISMATCH + detail ─

test_that("B2/I5: leftover result.json includes no_verdict_yet detail", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  now <- Sys.time()
  fx <- .bs_write_ready(e, started_at = format(now, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
  .bs_write_result(e, ack_seq = 1L, status = "done",
                   applied_at = format(now - 60, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))

  r1 <- e$.ts_tool_read_result()
  expect_true(r1$isError)
  expect_identical(r1$structuredContent$code, "RESULT_SESSION_MISMATCH")
  expect_true(isTRUE(r1$structuredContent$detail$no_verdict_yet))

  r2 <- e$.ts_tool_snapshot(expect = list(session_id = fx$sid))
  expect_true(r2$isError)
  expect_identical(r2$structuredContent$code, "RESULT_SESSION_MISMATCH")
  expect_true(isTRUE(r2$structuredContent$detail$no_verdict_yet))
})

# ── B12 / I8: set_armed accepts expect.session_id in runtime and schema ──────

test_that("B12/I8: set_armed accepts expect.session_id and exposes it in schema", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  fx <- .bs_write_ready(e, armed = FALSE)
  res <- e$.ts_tool_set_armed(armed = TRUE, expect = list(session_id = fx$sid))
  expect_false(res$isError)
  expect_true(isTRUE(res$structuredContent$pinned$session_id))

  sa <- e$.ts_tool_registry[["transcripto_drive_set_armed"]]
  expect_true("session_id" %in% names(sa$inputSchema$properties$expect$properties))
})

# ── C1 / C2 / I10: status reads live job state from wire result.json ─────────

test_that("C1/C2/I10: status reads job.busy and job.state from wire result.json", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  now <- Sys.time()
  .bs_write_ready(e, started_at = format(now - 60, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
  .bs_write_result(
    e, ack_seq = 2L, status = "running", active_module = "bulk_de",
    applied_at = format(now - 5, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    job = list(job_id = "job_42", started_at = format(now - 5, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
  )

  res <- e$.ts_tool_status()
  expect_false(res$isError)
  job <- res$structuredContent$job
  expect_true(isTRUE(job$busy))
  expect_identical(job$state, "running")
  expect_identical(job$job_id, "job_42")
})

# ── C3 / I14: read_result & snapshot expose errors_total / warnings_total ────

test_that("C3/I14: read_result and snapshot expose errors/warnings totals", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  fx <- .bs_write_ready(e)
  .bs_write_result(
    e, ack_seq = 1L, status = "invalid", active_module = "bulk_de",
    errors = as.list(paste0("e", 1:7)),
    warnings = as.list(paste0("w", 1:6))
  )

  rr <- e$.ts_tool_read_result()
  expect_false(rr$isError)
  expect_identical(rr$structuredContent$errors_total, 7L)
  expect_identical(rr$structuredContent$warnings_total, 6L)

  sn <- e$.ts_tool_snapshot(expect = list(session_id = fx$sid))
  expect_false(sn$isError)
  expect_identical(sn$structuredContent$errors_total, 7L)
  expect_identical(sn$structuredContent$warnings_total, 6L)
  expect_length(sn$structuredContent$errors, 5L)
  expect_length(sn$structuredContent$warnings, 5L)
})

# ── C7: wait reports actual heartbeat_age_s from ready.json ──────────────────

test_that("C7: wait reports actual heartbeat_age_s from ready.json", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  now <- Sys.time()
  fx <- .bs_write_ready(e, hb_at = format(now - 7, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                        last_seq = 1L)
  .bs_write_result(e, ack_seq = 1L, status = "done")

  res <- e$.ts_tool_wait(
    seq = 1L, module = "bulk_de", timeout_s = 1, poll_ms = 50, observe = FALSE,
    expect = list(session_id = fx$sid)
  )
  expect_false(res$isError)
  expect_gte(res$structuredContent$session$heartbeat_age_s, 5.0)
})

# ── C8 / I12: preserve_data = FALSE is refused by set_inputs and run ─────────

test_that("C8/I12: preserve_data=FALSE is refused with PAYLOAD_REFUSED", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  fx <- .bs_write_ready(e, last_seq = 1L)
  r1 <- e$.ts_tool_set_inputs(
    seq = 2L, module = "bulk_de",
    inputs = list(`bulk-de-de_engine` = "DESeq2"),
    preserve_data = FALSE,
    expect = list(session_id = fx$sid)
  )
  expect_true(r1$isError)
  expect_identical(r1$structuredContent$code, "PAYLOAD_REFUSED")

  r2 <- e$.ts_tool_run(
    seq = 2L, module = "bulk_de",
    preserve_data = FALSE,
    expect = list(session_id = fx$sid)
  )
  expect_true(r2$isError)
  expect_identical(r2$structuredContent$code, "PAYLOAD_REFUSED")
})

# ── C6 / I11 & I1: state freshness + snapshot state_conflict ─────────────────

test_that("C6/I11 & I1: state exposes freshness/session_match and snapshot flags state_conflict", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  fx <- .bs_write_ready(e, token = "tok_live_111", last_seq = 1L)
  e$ts_drive_emit_passive_state(token = "tok_other_999", force = TRUE)

  st <- e$.ts_tool_state()
  expect_false(st$isError)
  expect_false(isTRUE(st$structuredContent$session_match))
  expect_true(is.logical(st$structuredContent$state_fresh))

  .bs_write_result(
    e, ack_seq = 1L, status = "done", active_module = "bulk_de",
    snapshot = list(has_data = TRUE, object_class = "SummarizedExperiment",
                    n_genes = 100L, n_samples = 4L)
  )
  sn <- e$.ts_tool_snapshot(expect = list(session_id = fx$sid))
  expect_false(sn$isError)
  expect_true(isTRUE(sn$structuredContent$business_state$state_conflict))
})

# ── C13: drive README documents ~2 s heartbeat cadence ───────────────────────

test_that("C13: tools/_drive/README.md documents ~2 s heartbeat cadence", {
  txt <- paste(readLines(file.path(ts_project_root(), "tools", "_drive", "README.md"), warn = FALSE),
               collapse = "\n")
  expect_true(grepl("~2 s", txt, fixed = TRUE))
  expect_false(grepl("~3 s", txt, fixed = TRUE))
})

# ── B5 / I3: post-set_inputs vocabulary refresh for bulk_de ──────────────────

test_that("B5/I3: set_inputs bulk-de-condition_col updates pending override and refreshes drive_vocabulary", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  gd <- new.env(parent = emptyenv())
  gd$bulk_obj <- list(
    metadata = data.frame(
      old_col = c("A", "B"),
      new_col = c("CoV2", "mock"),
      stringsAsFactors = FALSE
    )
  )
  scn <- list(
    protocol = e$TS_DRIVE_PROTOCOL,
    seq = 1L,
    module = "bulk_de",
    action = "set_inputs",
    inputs = list(`bulk-de-condition_col` = "new_col")
  )
  res <- e$ts_drive_apply(
    session = NULL,
    input = list(),
    scn = scn,
    global_data = gd,
    inject = function(inputs, module) list(warnings = character(0))
  )
  expect_identical(res$status, "applied")
  expect_identical(gd$ts_drive_pending_condition_col, "new_col")

  # Verify mod_bulk_de_run.R drive_vocabulary() reads ts_drive_pending_condition_col
  # and mod_bulk_de_engine.R clears it in observeEvent(input$condition_col, ...)
  run_txt <- paste(readLines(file.path(ts_project_root(), "modules", "bulk_de", "mod_bulk_de_run.R"),
                             warn = FALSE), collapse = "\n")
  eng_txt <- paste(readLines(file.path(ts_project_root(), "modules", "bulk_de", "mod_bulk_de_engine.R"),
                             warn = FALSE), collapse = "\n")
  expect_true(grepl("ts_drive_pending_condition_col", run_txt, fixed = TRUE))
  expect_true(grepl("ts_drive_pending_condition_col <- NULL", eng_txt, fixed = TRUE))
})

# ── B10: bulk-de-run_dtu under bulk_de ────────────────────────────────────────

test_that("B10: bulk_de exposes bulk-de-run_de and bulk-de-run_dtu; omitting button yields ACTION_AMBIGUOUS", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  expect_identical(e$.ts_mcp_run_problems(), character(0))
  expect_true("bulk-de-run_dtu" %in% e$TS_DRIVE_BUTTONS)
  expect_identical(e$ts_drive_module_of("bulk-de-run_dtu"), "bulk_de")

  r_de  <- e$.ts_mcp_resolve_button("bulk_de", "bulk-de-run_de")
  r_dtu <- e$.ts_mcp_resolve_button("bulk_de", "bulk-de-run_dtu")
  r_nil <- e$.ts_mcp_resolve_button("bulk_de", NULL)
  expect_true(r_de$ok)
  expect_identical(r_de$button, "bulk-de-run_de")
  expect_true(r_dtu$ok)
  expect_identical(r_dtu$button, "bulk-de-run_dtu")
  expect_false(r_nil$ok)

  fx <- .bs_write_ready(e, last_seq = 1L)
  res <- e$.ts_tool_run(seq = 2L, module = "bulk_de", button = NULL,
                        expect = list(session_id = fx$sid))
  expect_true(res$isError)
  expect_identical(res$structuredContent$code, "ACTION_AMBIGUOUS")
})

# ── C5: transcripto_drive_state redacts session_token ─────────────────────────

test_that("C5: transcripto_drive_state redacts session_token while preserving session_match", {
  e <- .bs_mcp_env()
  on.exit(unlink(attr(e, "sandbox_root"), recursive = TRUE, force = TRUE), add = TRUE)

  fx <- .bs_write_ready(e, token = "tok_secret_c5")
  e$ts_drive_emit_passive_state(token = fx$token, force = TRUE)

  res <- e$.ts_tool_state()
  expect_false(res$isError)
  expect_identical(res$structuredContent$session_token, "<redacted>")
  expect_true(isTRUE(res$structuredContent$session_match))
})

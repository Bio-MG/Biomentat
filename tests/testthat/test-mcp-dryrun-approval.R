# =============================================================================
# test-mcp-dryrun-approval.R — BK-83 Dry-Run & Write-Approval Gate Tests
# =============================================================================

.mcp_guard_env <- function() {
  e <- new.env(parent = globalenv())
  old_libpaths <- .libPaths()
  on.exit(.libPaths(old_libpaths), add = TRUE)
  src_lines <- readLines(file.path(ts_project_root(), "scripts", "mcp_server.R"),
                         encoding = "UTF-8", warn = FALSE)
  serve_idx <- which(grepl("^\\.ts_serve\\(\\)", src_lines))
  if (length(serve_idx)) src_lines <- src_lines[-serve_idx]
  tmp <- tempfile(fileext = ".R")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(src_lines, tmp, useBytes = TRUE)

  e$.cmd_args_override <- c("Rscript", paste0("--file=", file.path(ts_project_root(), "scripts", "mcp_server.R")))
  e$commandArgs <- function(trailingOnly = FALSE) {
    if (isTRUE(trailingOnly)) character(0L) else e$.cmd_args_override
  }
  sys.source(tmp, envir = e)
  e
}

.with_env <- function(vars, expr) {
  old <- Sys.getenv(names(vars), unset = NA_character_)
  on.exit({
    for (nm in names(old)) {
      if (is.na(old[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv, stats::setNames(list(old[[nm]]), nm))
    }
  }, add = TRUE)
  do.call(Sys.setenv, as.list(vars))
  force(expr)
}

test_that("BK-83 read-only tools bypass dry_run and approval gates", {
  e <- .mcp_guard_env()
  .with_env(c(BIOMENTAT_MCP_DRY_RUN = "1", BIOMENTAT_MCP_REQUIRE_APPROVAL = "1"), {
    resp <- e$.ts_dispatch(list(
      jsonrpc = "2.0", id = 1L, method = "tools/call",
      params = list(name = "transcripto_drive_datasets", arguments = list())
    ))
    expect_null(resp$error)
    expect_false(isTRUE(resp$result$isError))
    expect_null(resp$result$structuredContent$dry_run)

    resp_st <- e$.ts_dispatch(list(
      jsonrpc = "2.0", id = 2L, method = "tools/call",
      params = list(name = "transcripto_drive_status", arguments = list())
    ))
    expect_null(resp_st$error)
    expect_null(resp_st$result$structuredContent$dry_run)
    expect_false(identical(resp_st$result$structuredContent$code, "APPROVAL_REQUIRED"))
  })
})

test_that("BK-83 BIOMENTAT_MCP_DRY_RUN=1 intercepts write tools without modifying drive files", {
  e <- .mcp_guard_env()
  tmp_drive <- tempfile("mcp_dry_drive_")
  dir.create(tmp_drive, recursive = TRUE)
  on.exit(unlink(tmp_drive, recursive = TRUE, force = TRUE), add = TRUE)
  e$ts_drive_path <- function(...) file.path(tmp_drive, ...)

  .with_env(c(BIOMENTAT_MCP_DRY_RUN = "1", BIOMENTAT_MCP_REQUIRE_APPROVAL = "0"), {
    calls <- list(
      list(name = "transcripto_drive_set_armed", arguments = list(armed = TRUE)),
      list(name = "transcripto_drive_export_audit", arguments = list(format = "qmd")),
      list(name = "transcripto_drive_export", arguments = list(
        seq = 1L, module = "bulk_de", expect = list(session_id = "s1", session_token = "t1")
      )),
      list(name = "transcripto_drive_set_inputs", arguments = list(
        seq = 2L, module = "bulk_de", inputs = list(a = 1),
        expect = list(session_id = "s1", session_token = "t1")
      )),
      list(name = "transcripto_drive_run", arguments = list(
        seq = 3L, module = "bulk_de",
        expect = list(session_id = "s1", session_token = "t1")
      ))
    )
    for (i in seq_along(calls)) {
      resp <- e$.ts_dispatch(list(
        jsonrpc = "2.0", id = i, method = "tools/call", params = calls[[i]]
      ))
      expect_null(resp$error)
      expect_false(isTRUE(resp$result$isError))
      expect_true(isTRUE(resp$result$structuredContent$dry_run))
      expect_false(isTRUE(resp$result$structuredContent$executed))
    }
    expect_false(file.exists(file.path(tmp_drive, "arm.json")))
    expect_false(file.exists(file.path(tmp_drive, "scenario.json")))
  })
})

test_that("BK-83 protocol -32602 validation runs before dry_run/approval guard", {
  e <- .mcp_guard_env()
  .with_env(c(BIOMENTAT_MCP_DRY_RUN = "1", BIOMENTAT_MCP_REQUIRE_APPROVAL = "1"), {
    resp <- e$.ts_dispatch(list(
      jsonrpc = "2.0", id = 99L, method = "tools/call",
      params = list(name = "transcripto_drive_set_armed", arguments = list(armed = "bad"))
    ))
    expect_identical(resp$error$code, -32602)
  })
})

test_that("BK-83 BIOMENTAT_MCP_REQUIRE_APPROVAL=1 blocks missing/expired/mismatched approval.json and allows valid", {
  e <- .mcp_guard_env()
  tmp_drive <- tempfile("mcp_app_drive_")
  dir.create(tmp_drive, recursive = TRUE)
  on.exit(unlink(tmp_drive, recursive = TRUE, force = TRUE), add = TRUE)
  e$ts_drive_path <- function(...) file.path(tmp_drive, ...)

  .with_env(c(
    BIOMENTAT_MCP_DRY_RUN = "0",
    BIOMENTAT_MCP_REQUIRE_APPROVAL = "1",
    BIOMENTAT_MCP_APPROVAL_TOKEN = "secret-tok"
  ), {
    resp_missing <- e$.ts_dispatch(list(
      jsonrpc = "2.0", id = 10L, method = "tools/call",
      params = list(name = "transcripto_drive_set_armed", arguments = list(armed = TRUE))
    ))
    expect_true(isTRUE(resp_missing$result$isError))
    expect_identical(resp_missing$result$structuredContent$code, "APPROVAL_REQUIRED")

    # Valid approval for specific tool
    jsonlite::write_json(list(
      approved = TRUE,
      tool = "transcripto_drive_set_armed",
      expires_at = format(Sys.time() + 3600, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      token = "secret-tok"
    ), file.path(tmp_drive, "approval.json"), auto_unbox = TRUE)
    expect_true(isTRUE(e$.ts_mcp_check_write_approval("transcripto_drive_set_armed")$ok))
    expect_false(isTRUE(e$.ts_mcp_check_write_approval("transcripto_drive_run")$ok))

    # Expired approval
    jsonlite::write_json(list(
      approved = TRUE,
      tool = "*",
      expires_at = "2020-01-01T00:00:00Z",
      token = "secret-tok"
    ), file.path(tmp_drive, "approval.json"), auto_unbox = TRUE)
    expect_false(isTRUE(e$.ts_mcp_check_write_approval("transcripto_drive_set_armed")$ok))
  })
})

# =============================================================================
# test-mcp-typed-otel.R — F-11 Typed MCP Tools & OpenTelemetry 0.3.0 Tests
# =============================================================================

if (!exists("ts_project_root", mode = "function")) {
  .h <- if (file.exists("tests/testthat/helper-source.R")) "tests/testthat/helper-source.R" else "helper-source.R"
  source(.h, local = FALSE)
}
if (!exists("ts_otel_available", mode = "function")) {
  source_project_file("tools/pkg_skeleton/R/io_helpers.R")
  source_project_file("tools/pkg_skeleton/R/capability_registry.R")
  source_project_file("tools/pkg_skeleton/R/mcp_typed_otel.R")
}

.f11_load_mcp_env <- function() {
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

test_that("ts_otel_available() and ts_otel_with_span() work cleanly without stdout noise", {
  skip_if_not_installed("otel")
  expect_true(ts_otel_available())

  otel_log <- tempfile(fileext = ".jsonl")
  on.exit(unlink(otel_log), add = TRUE)
  old_env <- Sys.getenv("BIOMENTAT_OTEL_LOG", unset = NA_character_)
  Sys.setenv(BIOMENTAT_OTEL_LOG = otel_log)
  on.exit({
    if (is.na(old_env)) Sys.unsetenv("BIOMENTAT_OTEL_LOG") else Sys.setenv(BIOMENTAT_OTEL_LOG = old_env)
  }, add = TRUE)

  captured <- capture.output({
    val <- ts_otel_with_span("test.span.ok", attributes = list(tool = "demo"), expr = { 42L })
  }, type = "output")
  expect_identical(captured, character(0L))
  expect_identical(val, 42L)

  expect_error(
    ts_otel_with_span("test.span.err", attributes = list(tool = "demo"), expr = { stop("boom_otel") }),
    "boom_otel"
  )

  lines <- readLines(otel_log, warn = FALSE)
  expect_length(lines, 2L)
  rec1 <- jsonlite::fromJSON(lines[1L])
  rec2 <- jsonlite::fromJSON(lines[2L])
  expect_identical(rec1$span, "test.span.ok")
  expect_identical(rec1$status, "ok")
  expect_identical(rec2$status, "error")
})

test_that("ts_mcp_validate_typed_args() enforces required, types, enums, bounds, and additionalProperties", {
  schema <- list(
    type = "object",
    properties = list(
      path = list(type = "string"),
      domain = list(type = "string", enum = c("all", "sc", "spatial")),
      limit = list(type = "integer", minimum = 1L, maximum = 100L),
      columns = list(type = "array", items = list(type = "string"))
    ),
    required = list("path"),
    additionalProperties = FALSE
  )

  ok_res <- ts_mcp_validate_typed_args(
    list(path = "obs.parquet", domain = "sc", limit = 10L, columns = c("a", "b")),
    schema
  )
  expect_true(isTRUE(ok_res$ok))
  expect_length(ok_res$errors, 0L)

  expect_false(ts_mcp_validate_typed_args(list(domain = "sc"), schema)$ok)
  expect_false(ts_mcp_validate_typed_args(list(path = "x", extra_field = 1L), schema)$ok)
  expect_false(ts_mcp_validate_typed_args(list(path = "x", domain = "bad_domain"), schema)$ok)
  expect_false(ts_mcp_validate_typed_args(list(path = "x", limit = 0L), schema)$ok)
  expect_false(ts_mcp_validate_typed_args(list(path = "x", limit = 999L), schema)$ok)
  expect_false(ts_mcp_validate_typed_args(list(path = 123L), schema)$ok)
})

test_that("F-11 typed MCP tools dispatch via .ts_dispatch() and reject invalid schemas with -32602", {
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  skip_if_not_installed("arrow")

  e <- .f11_load_mcp_env()

  # 1. transcripto_capabilities with domain = "spatial" + RAM estimate
  req_cap <- list(
    jsonrpc = "2.0", id = 101L, method = "tools/call",
    params = list(
      name = "transcripto_capabilities",
      arguments = list(domain = "spatial", n_genes = 2000L, n_cells = 5000L)
    )
  )
  resp_cap <- e$.ts_dispatch(req_cap)
  expect_false(isTRUE(resp_cap$result$isError))
  sc_cap <- resp_cap$result$structuredContent
  expect_true(isTRUE(sc_cap$ok))
  expect_identical(sc_cap$domain, "spatial")
  expect_true(sc_cap$n_capabilities >= 1L)
  expect_true(is.list(sc_cap$ram_estimate))

  # Invalid enum -> JSON-RPC -32602
  bad_cap <- e$.ts_dispatch(list(
    jsonrpc = "2.0", id = 102L, method = "tools/call",
    params = list(name = "transcripto_capabilities", arguments = list(domain = "invalid"))
  ))
  expect_identical(bad_cap$error$code, -32602)

  # 2. transcripto_query_s3_store on a real Parquet file
  pq <- tempfile(fileext = ".parquet")
  on.exit(unlink(pq), add = TRUE)
  arrow::write_parquet(data.frame(
    cell_id = paste0("c", seq_len(6L)),
    cluster = c("T", "T", "B", "B", "B", "NK"),
    stringsAsFactors = FALSE
  ), pq)

  req_s3 <- list(
    jsonrpc = "2.0", id = 103L, method = "tools/call",
    params = list(
      name = "transcripto_query_s3_store",
      arguments = list(path = pq, group_by = "cluster", limit = 10L)
    )
  )
  resp_s3 <- e$.ts_dispatch(req_s3)
  expect_false(isTRUE(resp_s3$result$isError))
  sc_s3 <- resp_s3$result$structuredContent
  expect_true(isTRUE(sc_s3$ok))
  expect_identical(sc_s3$backend, "duckdb")
  expect_equal(sc_s3$n_rows, 3L)

  # Missing required 'path' -> JSON-RPC -32602
  bad_s3 <- e$.ts_dispatch(list(
    jsonrpc = "2.0", id = 104L, method = "tools/call",
    params = list(name = "transcripto_query_s3_store", arguments = list(limit = 5L))
  ))
  expect_identical(bad_s3$error$code, -32602)
})

# =============================================================================
# test-mcp-audit-qmd.R — M1 (H-23) MCP Quarto Audit Export & Portable Skills
# =============================================================================

.mcp_stdio_call <- function(requests, drive_root, env_extra = character(0)) {
  rscript <- file.path(R.home("bin"), "Rscript.exe")
  if (!file.exists(rscript)) rscript <- "Rscript"
  root <- ts_project_root()
  srv <- file.path(root, "scripts", "mcp_server.R")

  req_lines <- vapply(requests, function(r) {
    as.character(jsonlite::toJSON(r, auto_unbox = TRUE, null = "null"))
  }, character(1L))

  env_vars <- c(TRANSCRIPTO_DRIVE_ROOT = drive_root, env_extra)
  withr::local_dir(root)
  withr::local_envvar(env_vars)

  out <- suppressWarnings(system2(
    rscript,
    args = c("--no-init-file", shQuote(srv)),
    input = req_lines,
    stdout = TRUE,
    stderr = TRUE
  ))
  json_lines <- out[grepl("^\\s*\\{", out)]
  lapply(json_lines, function(ln) {
    jsonlite::fromJSON(ln, simplifyVector = FALSE)
  })
}

.make_mcp_audit_sandbox <- function() {
  root <- tempfile("mcp_audit_sbx_")
  drive_dir <- file.path(root, "tools", "_drive")
  dir.create(drive_dir, recursive = TRUE, showWarnings = FALSE)
  audit_path <- file.path(drive_dir, "agent_audit.jsonl")
  writeLines(c(
    '{"timestamp":"2026-12-10T09:00:00Z","seq":1,"tool":"import_bulk","status":"done","session_token":"MCP_SECRET_TOK_1","summary":"loaded demo"}',
    '{"timestamp":"2026-12-10T09:05:00Z","seq":2,"tool":"run_de","status":"done","api_key":"MCP_SECRET_KEY_2","summary":"DE finished"}',
    '{"timestamp":"2026-12-10T09:10:00Z","seq":3,"tool":"export_tsv","status":"error","summary":"token=MCP_SECRET_INLINE_3 minor error"}'
  ), audit_path, useBytes = TRUE)
  list(root = root, drive_dir = drive_dir, audit_path = audit_path)
}

test_that("H-23 MCP stdio: transcripto_drive_export_audit exports deterministic byte-identical .qmd", {
  skip_if_not_installed("jsonlite")
  sbx <- .make_mcp_audit_sandbox()
  on.exit(unlink(sbx$root, recursive = TRUE, force = TRUE), add = TRUE)

  out1 <- file.path(sbx$drive_dir, "audit_run1.qmd")
  out2 <- file.path(sbx$drive_dir, "audit_run2.qmd")

  reqs <- list(
    list(
      jsonrpc = "2.0", id = 1L, method = "initialize",
      params = list(protocolVersion = "2024-11-05", capabilities = structure(list(), names = character(0)))
    ),
    list(
      jsonrpc = "2.0", id = 2L, method = "tools/call",
      params = list(
        name = "transcripto_drive_export_audit",
        arguments = list(
          format = "qmd",
          title = "Deterministic Audit",
          audit_path = sbx$audit_path,
          out_path = out1
        )
      )
    ),
    list(
      jsonrpc = "2.0", id = 3L, method = "tools/call",
      params = list(
        name = "transcripto_drive_export_audit",
        arguments = list(
          format = "qmd",
          title = "Deterministic Audit",
          audit_path = sbx$audit_path,
          out_path = out2
        )
      )
    )
  )

  resps <- .mcp_stdio_call(reqs, drive_root = sbx$root,
                           env_extra = c(BIOMENTAT_MCP_DRY_RUN = "0", BIOMENTAT_MCP_REQUIRE_APPROVAL = "0"))
  expect_length(resps, 3L)

  r2 <- resps[[2L]]
  r3 <- resps[[3L]]
  expect_null(r2$error)
  expect_null(r3$error)
  expect_false(isTRUE(r2$result$isError))
  expect_false(isTRUE(r3$result$isError))

  sc2 <- r2$result$structuredContent
  sc3 <- r3$result$structuredContent
  expect_identical(as.integer(sc2$n_events), 3L)
  expect_gt(as.integer(sc2$n_lines), 4L)
  expect_true(isTRUE(sc2$deterministic))
  expect_identical(sc2$format, "qmd")
  expect_true(nzchar(sc2$preview))

  expect_true(file.exists(out1))
  expect_true(file.exists(out2))

  disk1 <- readLines(out1, warn = FALSE, encoding = "UTF-8")
  expect_identical(as.integer(sc2$n_lines), length(disk1))
  expect_identical(
    as.integer(sc2$content_bytes),
    as.integer(nchar(paste(disk1, collapse = "\n"), type = "bytes"))
  )

  raw1 <- readBin(out1, what = "raw", n = file.info(out1)$size)
  raw2 <- readBin(out2, what = "raw", n = file.info(out2)$size)
  expect_identical(raw1, raw2)

  txt1 <- paste(disk1, collapse = "\n")
  expect_match(txt1, 'date: "2026-12-10"', fixed = TRUE)
  expect_match(txt1, "## Execution Summary", fixed = TRUE)
  expect_match(txt1, "## Reproducible Pipeline Replay", fixed = TRUE)
  expect_false(grepl("MCP_SECRET_TOK_1", txt1, fixed = TRUE))
  expect_false(grepl("MCP_SECRET_KEY_2", txt1, fixed = TRUE))
  expect_false(grepl("MCP_SECRET_INLINE_3", txt1, fixed = TRUE))
  expect_identical(sc2$content_bytes, sc3$content_bytes)
})

test_that("H-23 MCP stdio: drive-root path confinement rejects ../.Renviron, approval.json, and non-jsonl/qmd", {
  skip_if_not_installed("jsonlite")
  sbx <- .make_mcp_audit_sandbox()
  on.exit(unlink(sbx$root, recursive = TRUE, force = TRUE), add = TRUE)

  root <- ts_project_root()
  reqs <- list(
    list(jsonrpc = "2.0", id = 10L, method = "tools/call",
         params = list(name = "transcripto_drive_export_audit",
                       arguments = list(audit_path = "../.Renviron"))),
    list(jsonrpc = "2.0", id = 11L, method = "tools/call",
         params = list(name = "transcripto_drive_export_audit",
                       arguments = list(audit_path = file.path(sbx$drive_dir, "approval.json")))),
    list(jsonrpc = "2.0", id = 12L, method = "tools/call",
         params = list(name = "transcripto_drive_export_audit",
                       arguments = list(audit_path = file.path(root, ".Renviron")))),
    list(jsonrpc = "2.0", id = 13L, method = "tools/call",
         params = list(name = "transcripto_drive_export_audit",
                       arguments = list(out_path = file.path(sbx$drive_dir, "evil.txt")))),
    list(jsonrpc = "2.0", id = 14L, method = "tools/call",
         params = list(name = "transcripto_drive_export_audit",
                       arguments = list(out_path = file.path(root, "outside.qmd")))),
    list(jsonrpc = "2.0", id = 15L, method = "tools/call",
         params = list(name = "transcripto_drive_export_audit",
                       arguments = list(format = 123L)))
  )

  resps <- .mcp_stdio_call(reqs, drive_root = sbx$root,
                           env_extra = c(BIOMENTAT_MCP_DRY_RUN = "0", BIOMENTAT_MCP_REQUIRE_APPROVAL = "0"))
  expect_length(resps, 6L)

  for (i in 1:5) {
    expect_null(resps[[i]]$error, info = paste("Case", i))
    expect_true(isTRUE(resps[[i]]$result$isError), info = paste("Case", i))
    expect_identical(resps[[i]]$result$structuredContent$code, "OUTSIDE_ALLOWLIST", info = paste("Case", i))
  }
  expect_identical(as.integer(resps[[6L]]$error$code), -32602L)
})

test_that("H-23 MCP stdio: DRY_RUN and REQUIRE_APPROVAL govern transcripto_drive_export_audit", {
  skip_if_not_installed("jsonlite")
  sbx <- .make_mcp_audit_sandbox()
  on.exit(unlink(sbx$root, recursive = TRUE, force = TRUE), add = TRUE)

  dry_out <- file.path(sbx$drive_dir, "dry_run_audit.qmd")
  call_req <- list(
    list(jsonrpc = "2.0", id = 20L, method = "tools/call",
         params = list(name = "transcripto_drive_export_audit",
                       arguments = list(format = "qmd", out_path = dry_out)))
  )

  dry_resp <- .mcp_stdio_call(call_req, drive_root = sbx$root,
                              env_extra = c(BIOMENTAT_MCP_DRY_RUN = "1", BIOMENTAT_MCP_REQUIRE_APPROVAL = "0"))
  expect_true(isTRUE(dry_resp[[1L]]$result$structuredContent$dry_run))
  expect_false(isTRUE(dry_resp[[1L]]$result$structuredContent$executed))
  expect_false(file.exists(dry_out))

  no_app_resp <- .mcp_stdio_call(call_req, drive_root = sbx$root,
                                 env_extra = c(BIOMENTAT_MCP_DRY_RUN = "0", BIOMENTAT_MCP_REQUIRE_APPROVAL = "1",
                                               BIOMENTAT_MCP_APPROVAL_TOKEN = "tok-h23"))
  expect_true(isTRUE(no_app_resp[[1L]]$result$isError))
  expect_identical(no_app_resp[[1L]]$result$structuredContent$code, "APPROVAL_REQUIRED")
  expect_false(file.exists(dry_out))

  jsonlite::write_json(list(
    approved = TRUE,
    tool = "transcripto_drive_export_audit",
    expires_at = format(Sys.time() + 3600, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    token = "tok-h23"
  ), file.path(sbx$drive_dir, "approval.json"), auto_unbox = TRUE)

  ok_resp <- .mcp_stdio_call(call_req, drive_root = sbx$root,
                             env_extra = c(BIOMENTAT_MCP_DRY_RUN = "0", BIOMENTAT_MCP_REQUIRE_APPROVAL = "1",
                                           BIOMENTAT_MCP_APPROVAL_TOKEN = "tok-h23"))
  expect_false(isTRUE(ok_resp[[1L]]$result$isError))
  expect_true(file.exists(dry_out))
})

test_that("H-23 portable skills/ pack exists with valid YAML frontmatter and real repo refs", {
  root <- ts_project_root()
  skills_dir <- file.path(root, "skills")
  expect_true(dir.exists(skills_dir))
  readme_path <- file.path(skills_dir, "README.md")
  expect_true(file.exists(readme_path))
  readme_txt <- paste(readLines(readme_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")

  expected_skills <- c(
    "biomentat-bulk-rnaseq",
    "biomentat-single-cell",
    "biomentat-spatial",
    "biomentat-generic-omics",
    "biomentat-mcp-drive"
  )
  for (sk in expected_skills) {
    expect_match(readme_txt, sk, fixed = TRUE)
    sk_path <- file.path(skills_dir, sk, "SKILL.md")
    expect_true(file.exists(sk_path), info = paste("Missing:", sk_path))
    lines <- readLines(sk_path, warn = FALSE, encoding = "UTF-8")
    delim <- which(trimws(lines) == "---")
    expect_gte(length(delim), 2L)
    expect_identical(delim[1L], 1L)
    fm <- paste(lines[(delim[1L] + 1L):(delim[2L] - 1L)], collapse = "\n")
    expect_match(fm, paste0("name:\\s*\"?", sk, "\"?"), perl = TRUE)
    expect_match(fm, "display_name:\\s*.+", perl = TRUE)
    expect_match(fm, "description:\\s*.+", perl = TRUE)
    expect_match(fm, 'version:\\s*"?1\\.0\\.0"?', perl = TRUE)
    expect_match(fm, 'license:\\s*"?GPL-3\\.0-or-later"?', perl = TRUE)
  }

  mcp_sk <- paste(readLines(file.path(skills_dir, "biomentat-mcp-drive", "SKILL.md"),
                            warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(mcp_sk, "scripts/mcp_server.R", fixed = TRUE)
  expect_match(mcp_sk, "transcripto_drive_export_audit", fixed = TRUE)
})

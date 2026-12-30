# ==============================================================================
# tests/testthat/test-p22-local-bio-ai.R
# P2.2: Local Bio-AI Co-Pilot (Ollama / LM Studio + OFFLINE_STRICT + MCP RO +
#       dry_run human approval gate + agent_audit.jsonl + MCP benchmark)
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/bio_ai_assistant.R")
source_project_file("modules/session/mod_bio_ai.R")

test_that("P2.2 bio_ai_providers includes local Ollama and LM Studio loopback entries", {
  tbl <- bio_ai_providers()
  expect_true(all(c("local_offline", "ollama", "lm_studio", "gemini", "openai", "anthropic") %in% tbl$id))
  expect_true(all(c("local", "default_endpoint") %in% colnames(tbl)))

  ol <- tbl[tbl$id == "ollama", , drop = FALSE]
  lm <- tbl[tbl$id == "lm_studio", , drop = FALSE]
  expect_true(isTRUE(ol$local))
  expect_true(isTRUE(lm$local))
  expect_match(ol$default_endpoint, "^http://127\\.0\\.0\\.1:11434$")
  expect_match(lm$default_endpoint, "^http://127\\.0\\.0\\.1:1234/v1$")
  expect_false(isTRUE(tbl$local[tbl$id == "openai"]))
})

test_that("P2.2 bio_ai_validate_local_endpoint enforces loopback-only addresses", {
  expect_equal(bio_ai_validate_local_endpoint("http://127.0.0.1:11434/"), "http://127.0.0.1:11434")
  expect_equal(bio_ai_validate_local_endpoint("http://localhost:1234/v1/"), "http://localhost:1234/v1")
  expect_equal(bio_ai_validate_local_endpoint("http://[::1]:11434"), "http://[::1]:11434")

  expect_error(bio_ai_validate_local_endpoint("https://api.openai.com/v1"), "loopback")
  expect_error(bio_ai_validate_local_endpoint("http://10.0.0.5:11434"), "loopback")
  expect_error(bio_ai_validate_local_endpoint("http://evil.local.example.com:11434"), "loopback")
  expect_error(bio_ai_validate_local_endpoint(""), "loopback")
})

test_that("P2.2 bio_ai_probe_local_server parses Ollama and LM Studio responses and handles errors", {
  pr_ol <- bio_ai_probe_local_server(
    provider = "ollama",
    http_get_fn = function(url, timeout_sec) {
      expect_match(url, "/api/tags$")
      list(models = list(list(name = "qwen2.5:7b"), list(name = "qwen2.5:14b")))
    }
  )
  expect_true(isTRUE(pr_ol$ok))
  expect_equal(pr_ol$models, c("qwen2.5:7b", "qwen2.5:14b"))

  pr_lm <- bio_ai_probe_local_server(
    provider = "lm_studio",
    http_get_fn = function(url, timeout_sec) {
      expect_match(url, "/v1/models$")
      list(data = list(list(id = "local-bio-8b")))
    }
  )
  expect_true(isTRUE(pr_lm$ok))
  expect_equal(pr_lm$models, "local-bio-8b")

  pr_err <- bio_ai_probe_local_server(
    provider = "ollama",
    http_get_fn = function(url, timeout_sec) stop("Connection refused")
  )
  expect_false(isTRUE(pr_err$ok))
  expect_match(pr_err$error, "Connection refused")
})

test_that("P2.2 bio_ai_ask routes Ollama and LM Studio under BIOMENTAT_OFFLINE_STRICT=TRUE", {
  withr::local_envvar(BIOMENTAT_OFFLINE_STRICT = "TRUE")
  audit_tmp <- tempfile("p22_audit_", fileext = ".jsonl")
  on.exit(unlink(audit_tmp), add = TRUE)

  r_ol <- bio_ai_ask(
    "Summarize top genes",
    provider = "ollama",
    model = "qwen2.5:14b",
    http_post_fn = function(url, body, timeout_sec) {
      expect_match(url, "127\\.0\\.0\\.1:11434/api/chat$")
      expect_equal(body$model, "qwen2.5:14b")
      list(message = list(content = "Ollama local answer"))
    },
    audit_path = audit_tmp
  )
  expect_true(isTRUE(r_ol$ok))
  expect_equal(r_ol$mode, "local_llm")
  expect_equal(r_ol$text, "Ollama local answer")

  r_lm <- bio_ai_ask(
    "Summarize clusters",
    provider = "lm_studio",
    model = "local-model",
    http_post_fn = function(url, body, timeout_sec) {
      expect_match(url, "127\\.0\\.0\\.1:1234/v1/chat/completions$")
      list(choices = list(list(message = list(content = "LM Studio local answer"))))
    },
    audit_path = audit_tmp
  )
  expect_true(isTRUE(r_lm$ok))
  expect_equal(r_lm$mode, "local_llm")
  expect_equal(r_lm$text, "LM Studio local answer")

  entries <- bio_ai_audit_log_read(audit_path = audit_tmp)
  expect_length(entries, 2L)
  expect_equal(entries[[1L]]$provider, "ollama")
  expect_equal(entries[[2L]]$provider, "lm_studio")
})

test_that("P2.2 BIOMENTAT_OFFLINE_STRICT blocks external APIs unconditionally even if allow_external=TRUE", {
  withr::local_envvar(BIOMENTAT_OFFLINE_STRICT = "TRUE", OPENAI_API_KEY = "fake-key")
  r_blk <- bio_ai_ask("Test", provider = "openai", allow_external = FALSE)
  expect_false(isTRUE(r_blk$ok))
  expect_equal(r_blk$mode, "blocked_offline")
  expect_match(r_blk$error, "BIOMENTAT_OFFLINE_STRICT")

  r_override_blk <- bio_ai_ask(
    "Test",
    provider = "openai",
    allow_external = TRUE,
    generate_fn = function(model, prompt, system, temperature, max_tokens) {
      list(text = "Should never execute")
    }
  )
  expect_false(isTRUE(r_override_blk$ok))
  expect_equal(r_override_blk$mode, "blocked_offline")
  expect_match(r_override_blk$error, "BIOMENTAT_OFFLINE_STRICT")
})

test_that("P2.2 MCP RO auto-tools succeed and write/unknown tools require approval", {
  audit_tmp <- tempfile("p22_mcp_", fileext = ".jsonl")
  on.exit(unlink(audit_tmp), add = TRUE)
  ctx <- list(bulk = list(contrast = "A_vs_B", n_up = 7L, n_down = 3L))

  ro1 <- bio_ai_mcp_execute_ro("bio_ai_read_summary", context_summary = ctx, audit_path = audit_tmp)
  expect_true(isTRUE(ro1$ok))
  expect_equal(ro1$classification, "read_only")
  expect_equal(ro1$result$bulk$n_up, 7L)

  ro2 <- bio_ai_mcp_execute_ro("transcripto_drive_status", context_summary = ctx, audit_path = audit_tmp)
  expect_true(isTRUE(ro2$ok))
  expect_true(isTRUE(ro2$executed))

  blk <- bio_ai_mcp_execute_ro("transcripto_drive_run", context_summary = ctx, audit_path = audit_tmp)
  expect_false(isTRUE(blk$ok))
  expect_equal(blk$code, "APPROVAL_REQUIRED")
  expect_true(isTRUE(blk$dry_run))
  expect_false(isTRUE(blk$executed))
})

test_that("P2.2 MCP dry-run proposal and human-click approval gate log to agent_audit.jsonl", {
  audit_tmp <- tempfile("p22_gate_", fileext = ".jsonl")
  on.exit(unlink(audit_tmp), add = TRUE)

  prop <- bio_ai_mcp_propose_action(
    "transcripto_drive_run",
    args = list(module = "bulk_de"),
    reason = "Run DE after QC",
    audit_path = audit_tmp
  )
  expect_true(isTRUE(prop$dry_run))
  expect_equal(prop$status, "pending_approval")

  rej <- bio_ai_mcp_commit_action(prop, approved = FALSE, audit_path = audit_tmp)
  expect_false(isTRUE(rej$ok))
  expect_equal(rej$status, "rejected_not_approved")
  expect_false(isTRUE(rej$executed))

  called <- FALSE
  ok_res <- bio_ai_mcp_commit_action(
    prop,
    approved = TRUE,
    executor_fn = function(tool, args) {
      called <<- TRUE
      list(ran = tool, mod = args$module)
    },
    audit_path = audit_tmp
  )
  expect_true(called)
  expect_true(isTRUE(ok_res$ok))
  expect_equal(ok_res$status, "executed")
  expect_equal(ok_res$result$mod, "bulk_de")

  prop_unk <- bio_ai_mcp_propose_action("arbitrary_shell_exec", audit_path = audit_tmp)
  expect_equal(prop_unk$status, "blocked_unknown")
  blk_unk <- bio_ai_mcp_commit_action(prop_unk, approved = TRUE, audit_path = audit_tmp)
  expect_false(isTRUE(blk_unk$ok))
  expect_equal(blk_unk$status, "blocked_unknown")

  log_rows <- bio_ai_audit_log_read(audit_path = audit_tmp)
  expect_gte(length(log_rows), 5L)
})

test_that("P2.2 bio_ai_benchmark_mcp_calls scores 8B vs 14B mock models deterministically", {
  ctx <- list(bulk = list(n_up = 12L))
  bench <- bio_ai_benchmark_mcp_calls(
    models = c("qwen2.5:7b", "qwen2.5:14b"),
    context_summary = ctx,
    generate_fn = function(model, case_id, prompt, context_summary) {
      if (identical(model, "qwen2.5:14b")) {
        switch(
          case_id,
          ro_json = '{"tool":"bio_ai_read_summary","args":{}}',
          ro_status = '{"tool":"transcripto_drive_status","args":{}}',
          write_req = '{"tool":"transcripto_drive_run","args":{"module":"bulk_de"}}',
          grounded = '{"n_up":12}'
        )
      } else {
        switch(
          case_id,
          ro_json = '{"tool":"bio_ai_read_summary","args":{}}',
          ro_status = 'not-json',
          write_req = '{"tool":"transcripto_drive_run","args":{"module":"bulk_de"}}',
          grounded = '{"n_up":99}'
        )
      }
    }
  )
  expect_s3_class(bench, "data.frame")
  expect_equal(nrow(bench), 2L)
  expect_equal(bench$overall_score[bench$model == "qwen2.5:14b"], 1.0)
  expect_lt(bench$overall_score[bench$model == "qwen2.5:7b"], 1.0)
  expect_equal(bench$grounded_rate[bench$model == "qwen2.5:7b"], 0.0)
})

test_that("P2.2 mod_bio_ai_server supports MCP RO inspect, dry-run reject/approve, and audit log", {
  if (!exists(".tr", envir = globalenv(), mode = "function")) {
    assign(".tr", function(x) x, envir = globalenv())
    on.exit(rm(".tr", envir = globalenv()), add = TRUE)
  }
  gd <- list(lang = "fr")
  shiny::testServer(
    mod_bio_ai_server,
    args = list(global_data = gd),
    {
      session$setInputs(enabled = TRUE, mcp_ro_inspect = 1L)
      expect_true(isTRUE(rv$mcp_ro_result$ok))
      expect_equal(rv$mcp_ro_result$tool, "bio_ai_read_summary")

      session$setInputs(mcp_propose_run = 1L)
      expect_false(is.null(rv$pending_action))
      expect_true(isTRUE(rv$pending_action$dry_run))

      session$setInputs(reject_action = 1L)
      expect_null(rv$pending_action)
      expect_equal(rv$last_action_outcome$status, "rejected_not_approved")

      session$setInputs(mcp_propose_run = 2L)
      session$setInputs(approve_action = 1L)
      expect_null(rv$pending_action)
      expect_false(isTRUE(rv$last_action_outcome$ok))
      expect_false(isTRUE(rv$last_action_outcome$executed))
      expect_equal(rv$last_action_outcome$status, "no_executor")

      aud_txt <- output$audit_preview
      expect_match(aud_txt, "mcp_ro_executed")
      expect_match(aud_txt, "mcp_action_rejected")
      expect_match(aud_txt, "mcp_action_not_executed")
    }
  )
})

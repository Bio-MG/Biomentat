# ==============================================================================
# tests/testthat/test-aminus-ai-wave1.R
# SOTA Wave 1 — Lane A: AM-AI-01, AM-AI-03, AM-AI-04, AM-AI-11, AM-AI-12, AM-BE-03
# Pure R, ZERO-DEP, offline-safe, deterministic.
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/state.R")
source_project_file("tools/pkg_skeleton/R/bio_ai_assistant.R")
source_project_file("tools/pkg_skeleton/R/provenance.R")
source_project_file("tools/pkg_skeleton/R/workflow_plan.R")
source_project_file("tools/pkg_skeleton/R/capability_registry.R")

# ------------------------------------------------------------------------------
# AM-AI-01: Schema-enforced visualize_data MCP dispatch validator/builder
# ------------------------------------------------------------------------------
test_that("AM-AI-01: bio_ai_validate_visualize_dispatch validates schema, bounds, and forbidden keys", {
  ok_v <- bio_ai_validate_visualize_dispatch(
    list(plot_type = "volcano", x_col = "logFC", y_col = "padj", title = "T vs C", alpha = 0.7, palette = "RdBu"),
    available_columns = c("gene", "logFC", "padj")
  )
  expect_true(ok_v$ok)
  expect_identical(ok_v$tool, "visualize_data")
  expect_identical(ok_v$payload$plot_type, "volcano")
  expect_identical(ok_v$payload$alpha, 0.7)

  # Missing required field
  bad_req <- bio_ai_validate_visualize_dispatch(list(plot_type = "volcano", x_col = "logFC"))
  expect_false(bad_req$ok)
  expect_true(any(grepl("requires field 'y_col'", bad_req$errors)))

  # Invalid plot_type
  bad_pt <- bio_ai_validate_visualize_dispatch(list(plot_type = "pie3d"))
  expect_false(bad_pt$ok)
  expect_true(any(grepl("Invalid plot_type", bad_pt$errors)))

  # Forbidden code/path keys
  bad_forb <- bio_ai_validate_visualize_dispatch(list(plot_type = "pca", code = "system('whoami')", file_path = "/etc/passwd"))
  expect_false(bad_forb$ok)
  expect_true(any(grepl("Disallowed parameter", bad_forb$errors)))

  # Column not present & gene bounds exceeded
  bad_col <- bio_ai_validate_visualize_dispatch(
    list(plot_type = "scatter", x_col = "logFC", y_col = "missing_col"),
    available_columns = c("logFC", "padj")
  )
  expect_false(bad_col$ok)
  expect_true(any(grepl("not found in available_columns", bad_col$errors)))

  bad_genes <- bio_ai_validate_visualize_dispatch(
    list(plot_type = "heatmap", genes = paste0("G", seq_len(60))),
    max_genes = 50L
  )
  expect_false(bad_genes$ok)
  expect_true(any(grepl("exceeds bound", bad_genes$errors)))

  bad_hex <- bio_ai_validate_visualize_dispatch(list(plot_type = "pca", palette = "javascript:alert(1)"))
  expect_false(bad_hex$ok)
})

# ------------------------------------------------------------------------------
# AM-AI-03: Interactive numbered planning checklist builder & XSS-safe HTML
# ------------------------------------------------------------------------------
test_that("AM-AI-03: plan checklist creates, updates, and escapes HTML safely", {
  cl <- bio_ai_plan_checklist_new(
    title = "Bulk DE Plan <script>alert(1)</script>",
    steps = list(
      list(id = "qc", label = "Run QC checks", status = "done"),
      list(id = "de", label = "Run DESeq2 <img onerror=x>", status = "pending", requires_approval = TRUE),
      list(id = "ora", label = "Pathway ORA", status = "pending")
    )
  )
  expect_identical(cl$schema, "biomentat-plan-checklist/v1")
  expect_length(cl$items, 3L)

  cl2 <- bio_ai_plan_checklist_update(cl, step = "de", status = "in_progress", note = "Note <b>raw</b>")
  expect_identical(cl2$items[[2]]$status, "in_progress")
  cl3 <- bio_ai_plan_checklist_update(cl2, step = 3L, status = "done")
  expect_identical(cl3$items[[3]]$status, "done")

  html <- bio_ai_render_plan_checklist_html(cl3, checklist_id = "plan1", lang = "en")
  expect_match(html, "2/3 \\(67%\\)")
  expect_match(html, "list-group-numbered")
  expect_match(html, "approval")
  expect_false(grepl("<script>", html, fixed = TRUE))
  expect_false(grepl("<img onerror=", html, fixed = TRUE))
  expect_false(grepl("<b>raw</b>", html, fixed = TRUE))

  expect_error(bio_ai_plan_checklist_update(cl3, step = 99L, status = "done"), "not found")
  expect_error(bio_ai_plan_checklist_update(cl3, step = "de", status = "flying"), "Invalid checklist status")

  empty_html <- bio_ai_render_plan_checklist_html(bio_ai_plan_checklist_new("Empty"))
  expect_match(empty_html, "No plan steps defined")
})

# ------------------------------------------------------------------------------
# AM-AI-04: Deterministic self-critic & iterative verification loop
# ------------------------------------------------------------------------------
test_that("AM-AI-04: self-critic detects taint, numeric mismatch, exclusion collision, and loop revises", {
  ctx <- bio_ai_redact_summary_context(
    bulk_summary = list(contrast = "T_vs_C", n_up = 12L, n_down = 8L, top_genes = data.frame(gene = "IL6", logFC = 2.0))
  )
  exc <- bio_ai_exclusion_add(bio_ai_exclusion_new(), "KEGG apoptosis", kind = "pathway")

  good_txt <- "Contrast T_vs_C shows 12 up-regulated and 8 down-regulated genes, led by IL6 [1]."
  good_res <- bio_ai_self_critic_check(good_txt, context_summary = ctx, exclusions = exc, require_citations = TRUE)
  expect_identical(good_res$verdict, "pass")
  expect_equal(good_res$score, 1.0)

  bad_txt <- "We found 99 up-regulated genes; re-run KEGG apoptosis. Contact alice@example.com."
  bad_res <- bio_ai_self_critic_check(bad_txt, context_summary = ctx, exclusions = exc, require_citations = TRUE)
  expect_identical(bad_res$verdict, "revise")
  expect_false(bad_res$checks$taint_clean)
  expect_false(bad_res$checks$numeric_ok)
  expect_false(bad_res$checks$exclusion_clean)
  expect_false(bad_res$checks$citation_ok)
  expect_true(length(bad_res$revision_hints) >= 3L)

  # Without revise_fn, loop stops after 1 check
  loop_no_rev <- bio_ai_run_critic_loop(bad_txt, context_summary = ctx, exclusions = exc, max_iters = 3L)
  expect_false(loop_no_rev$ok)
  expect_equal(loop_no_rev$iterations, 1L)

  # With revise_fn, loop converges to pass
  loop_ok <- bio_ai_run_critic_loop(
    bad_txt,
    context_summary = ctx,
    exclusions = exc,
    require_citations = TRUE,
    max_iters = 3L,
    revise_fn = function(txt, res, iter) {
      "Contrast T_vs_C shows 12 up-regulated and 8 down-regulated genes (IL6) [PMID:123456]."
    }
  )
  expect_true(loop_ok$ok)
  expect_equal(loop_ok$iterations, 2L)
  expect_identical(loop_ok$final_verdict, "pass")
})

# ------------------------------------------------------------------------------
# AM-AI-11: Citation-backed AI pathway narrative (offline-safe)
# ------------------------------------------------------------------------------
test_that("AM-AI-11: bio_ai_pathway_narrative grounds matching pathways and flags ungrounded ones", {
  pw_df <- data.frame(
    Description = c("TNF signaling pathway", "Hypoxia response", "Novel unlinked module"),
    NES = c(2.4, 1.9, -1.5),
    p.adjust = c(1e-5, 0.004, 0.02),
    core_enrichment = c("TNF/IL6/CXCL8", "HIF1A/VEGFA", "GENE1/GENE2"),
    stringsAsFactors = FALSE
  )
  cit_df <- data.frame(
    pathway = c("TNF signaling pathway", "hypoxia response"),
    pmid = c("34567890", "39876543"),
    title = c("TNF drives inflammation", "HIF1A in hypoxia"),
    stringsAsFactors = FALSE
  )

  res <- bio_ai_pathway_narrative(pw_df, citations_df = cit_df, lang = "en")
  expect_equal(res$grounded_count, 2L)
  expect_equal(res$ungrounded_count, 1L)
  expect_identical(res$ungrounded_pathways, "Novel unlinked module")
  expect_match(res$narrative, "PMID:34567890")
  expect_match(res$narrative, "PMID:39876543")
  expect_match(res$narrative, "ungrounded")

  res_fr <- bio_ai_pathway_narrative(pw_df, citations_df = NULL, lang = "fr")
  expect_equal(res_fr$grounded_count, 0L)
  expect_equal(res_fr$ungrounded_count, 3L)
  expect_match(res_fr$narrative, "non sourc")

  expect_error(bio_ai_pathway_narrative(data.frame()), "non-empty")
  expect_error(bio_ai_pathway_narrative(data.frame(foo = "bar")), "pathway name column")
})

# ------------------------------------------------------------------------------
# AM-AI-12: Frozen-plan summary & verification (backward compatible)
# ------------------------------------------------------------------------------
test_that("AM-AI-12: ts_workflow_plan_summary and ts_verify_workflow_frozen enforce hash & no-LLM invariant", {
  entries <- list(
    new_provenance_entry("s1", "deseq2", parameters = list(alpha = 0.05, lfc = 1), seed = 42L),
    new_provenance_entry("s2", "clusterProfiler", parameters = list(db = "GO_BP"), seed = 42L)
  )
  p1 <- build_workflow_plan(entries, dataset_label = "DEMO", domain = "bulk")
  p2 <- build_workflow_plan(entries, dataset_label = "DEMO", domain = "bulk")
  p2$created_utc <- "2099-01-01T00:00:00Z" # timestamp must not alter canonical hash

  s1 <- ts_workflow_plan_summary(p1)
  s2 <- ts_workflow_plan_summary(p2)
  expect_identical(s1$plan_hash, s2$plan_hash)
  expect_identical(s1$n_steps, 2L)
  expect_identical(s1$methods, c("deseq2", "clusterProfiler"))
  expect_false(s1$has_llm_calls)

  ver_ok <- ts_verify_workflow_frozen(p1, expected_hash = s1$plan_hash)
  expect_true(ver_ok$valid)
  expect_true(ver_ok$frozen)
  expect_true(ver_ok$no_llm_verified)
  expect_true(ver_ok$checksum_match)

  ver_bad_hash <- ts_verify_workflow_frozen(p1, expected_hash = "deadbeef")
  expect_false(ver_bad_hash$valid)
  expect_false(ver_bad_hash$frozen)
  expect_false(ver_bad_hash$checksum_match)

  # No-LLM invariant catches LLM method or API key params
  p_llm <- p1
  p_llm$steps[[2]]$method <- "openai_chat"
  p_llm$steps[[1]]$parameters$api_key <- "sk-secret"
  ver_llm <- ts_verify_workflow_frozen(p_llm, strict_no_llm = TRUE)
  expect_false(ver_llm$valid)
  expect_false(ver_llm$no_llm_verified)
  expect_true(length(ver_llm$errors) >= 2L)

  ver_llm_warn <- ts_verify_workflow_frozen(p_llm, strict_no_llm = FALSE)
  expect_true(ver_llm_warn$valid)
  expect_false(ver_llm_warn$frozen)
  expect_true(length(ver_llm_warn$warnings) >= 2L)
})

# ------------------------------------------------------------------------------
# AM-BE-03: Self-describing tool catalog introspection
# ------------------------------------------------------------------------------
test_that("AM-BE-03: ts_introspect_tool_catalog returns JSON-serializable schema", {
  cat_obj <- ts_introspect_tool_catalog()
  expect_identical(cat_obj$schema, "biomentat-tool-catalog/v1")
  expect_true(isTRUE(cat_obj$offline_default))
  expect_equal(cat_obj$n_mcp_tools, 23L)
  expect_gte(cat_obj$n_capabilities, 20L)
  expect_equal(cat_obj$summary$mcp_read_only + cat_obj$summary$mcp_write, 23L)

  # Check structured args & side effects on a known write tool
  run_idx <- which(vapply(cat_obj$mcp_tools, function(t) identical(t$name, "transcripto_drive_run"), logical(1)))
  expect_length(run_idx, 1L)
  run_tool <- cat_obj$mcp_tools[[run_idx]]
  expect_true(all(c("seq", "module", "expect") %in% unlist(run_tool$required_args)))
  expect_identical(run_tool$side_effects, "writes_scenario_json")
  expect_identical(run_tool$badges$risk, "HIGH")

  # Fully JSON-serializable round-trip
  json_txt <- as.character(jsonlite::toJSON(cat_obj, auto_unbox = TRUE, null = "null"))
  parsed <- jsonlite::fromJSON(json_txt, simplifyVector = FALSE)
  expect_identical(parsed$schema, "biomentat-tool-catalog/v1")
  expect_equal(length(parsed$mcp_tools), 23L)

  # Filtered call
  sc_only <- ts_introspect_tool_catalog(include_capabilities = TRUE, include_mcp_tools = FALSE, domain = "sc")
  expect_equal(sc_only$n_mcp_tools, 0L)
  expect_true(all(vapply(sc_only$capabilities, function(x) identical(x$domain, "sc"), logical(1))))
})

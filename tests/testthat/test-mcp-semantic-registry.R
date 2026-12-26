# =============================================================================
# test-mcp-semantic-registry.R — BK-12 Formal MCP Semantic Tool Schema Tests
# =============================================================================

.mcp_sem_env <- function() {
  e <- new.env(parent = globalenv())
  # mcp_server.R appelle .libPaths() à SOURCE. Ce test le source 4× dans la
  # process de la suite : sans restauration, la librairie du mauvais R reste
  # devant dans .libPaths() et casse les library() suivants (mesuré 12-04).
  old_libpaths <- .libPaths()
  on.exit(.libPaths(old_libpaths), add = TRUE)
  old <- commandArgs
  # Load scripts/mcp_server.R without triggering --check or .ts_serve()
  src_lines <- readLines(file.path(ts_project_root(), "scripts", "mcp_server.R"),
                         encoding = "UTF-8", warn = FALSE)
  # Strip final .ts_serve() call so sourcing only loads definitions
  serve_idx <- which(grepl("^\\.ts_serve\\(\\)", src_lines))
  if (length(serve_idx)) src_lines <- src_lines[-serve_idx]
  tmp <- tempfile(fileext = ".R")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(src_lines, tmp, useBytes = TRUE)

  # Provide --file= via mocked commandArgs in local env
  e$.cmd_args_override <- c("Rscript", paste0("--file=", file.path(ts_project_root(), "scripts", "mcp_server.R")))
  e$commandArgs <- function(trailingOnly = FALSE) {
    if (isTRUE(trailingOnly)) character(0L) else e$.cmd_args_override
  }
  sys.source(tmp, envir = e)
  e
}

test_that("BK-12 semantic registry registers all 18 tools cleanly", {
  e <- .mcp_sem_env()
  expect_identical(e$.ts_mcp_semantic_problems(), character(0L))
  tools <- e$.ts_tools()
  expect_length(tools, 23L)
  for (tl in tools) {
    expect_true("annotations" %in% names(tl))
    expect_true("x_semantic" %in% names(tl))
    expect_identical(tl$x_semantic$schema_version, "1.0.0")
    expect_true(tl$x_semantic$category %in% e$TS_MCP_SEMANTIC_CATEGORIES)
    expect_true(length(tl$x_semantic$intents) >= 1L)
  }
})

test_that("BK-12 .ts_register_tool enforces schema, handler, and readOnlyHint invariants", {
  e <- .mcp_sem_env()
  valid_ann <- list(title = "T", readOnlyHint = TRUE, destructiveHint = FALSE,
                    idempotentHint = TRUE, openWorldHint = FALSE)
  valid_sem <- list(category = "observation", modalities = "session",
                    intents = "test_intent", side_effects = "none",
                    requires_armed = FALSE, requires_session = FALSE)
  valid_schema <- list(type = "object", properties = list(), additionalProperties = FALSE)

  expect_error(
    e$.ts_register_tool("", "desc", valid_schema, function() {}, valid_ann, valid_sem),
    "non-empty scalar string"
  )
  expect_error(
    e$.ts_register_tool("x", "desc", list(type = "array"), function() {}, valid_ann, valid_sem),
    "object schema"
  )
  expect_error(
    e$.ts_register_tool("x", "desc", valid_schema, "not_a_fn", valid_ann, valid_sem),
    "must be a function"
  )
  bad_sem <- valid_sem
  bad_sem$category <- "unknown_cat"
  expect_error(
    e$.ts_register_tool("x", "desc", valid_schema, function() {}, valid_ann, bad_sem),
    "invalid semantic category"
  )
  # Contradiction: readOnlyHint = TRUE with side_effects != "none"
  bad_side <- valid_sem
  bad_side$side_effects <- "writes_scenario_json"
  expect_error(
    e$.ts_register_tool("x", "desc", valid_schema, function() {}, valid_ann, bad_side),
    "contradicts side_effects"
  )
})

test_that("BK-12 .ts_resolve_semantic_tools filters by read_only, category, modality, and intent", {
  e <- .mcp_sem_env()
  ro <- e$.ts_resolve_semantic_tools(read_only = TRUE)
  expect_length(ro, 13L)
  ro_names <- vapply(ro, function(x) x$name, character(1L))
  expect_setequal(ro_names, c(
    "transcripto_drive_status", "transcripto_drive_read_result",
    "transcripto_drive_snapshot", "transcripto_drive_state",
    "transcripto_drive_datasets", "transcripto_drive_read_audit",
    "transcripto_analyze_cmap", "transcripto_capabilities",
    "transcripto_query_s3_store", "transcripto_sc_summary",
    "transcripto_cross_omics_summary",
    "transcripto_router_search_tools", "transcripto_spatial_viewer_state"
  ))

  exec_tools <- e$.ts_resolve_semantic_tools(category = "execution")
  expect_length(exec_tools, 1L)
  expect_identical(exec_tools[[1L]]$name, "transcripto_drive_run")

  spatial_tools <- e$.ts_resolve_semantic_tools(modality = "spatial")
  expect_true(length(spatial_tools) >= 7L)

  by_intent <- e$.ts_resolve_semantic_tools(intent = "import_dataset")
  expect_length(by_intent, 1L)
  expect_identical(by_intent[[1L]]$name, "transcripto_drive_import")
})

test_that("scripts/mcp_server.R --check passes with semantic check OK", {
  rscript <- file.path(R.home("bin"), "Rscript.exe")
  if (!file.exists(rscript)) rscript <- "Rscript"
  srv <- file.path(ts_project_root(), "scripts", "mcp_server.R")
  out <- suppressWarnings(system2(rscript, c("--no-init-file", shQuote(srv), "--check"),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  expect_true(is.null(status) || identical(status, 0L))
  expect_true(any(grepl("semantic check: OK", out, fixed = TRUE)))
})

test_that("SOTA R3 audit and CMap MCP handlers execute cleanly", {
  e <- .mcp_sem_env()
  ra <- e$.ts_tool_read_audit(max_rows = 10L)
  expect_false(isTRUE(ra$isError))

  ea <- e$.ts_tool_export_audit(format = "qmd", title = "Test Audit")
  expect_false(isTRUE(ea$isError))
  expect_true(file.exists(ts_drive_path("audit_notebook.qmd")))

  cm <- e$.ts_tool_analyze_cmap(up_genes = c("CDKN1A", "BAX", "MDM2"), down_genes = c("MYC"), top_n = 5L)
  expect_false(isTRUE(cm$isError))
  expect_match(cm$content[[1L]]$text, "CMap connectivity scored 3 up / 1 down")
})

# --- RED-first garde (2026-12-04) ------------------------------------------
# Mesuré : .ts_renv_libs() globait TOUS les renv/library/*/R-* du projet. Sous
# R 4.6.2, sourcing mcp_server.R prépendait donc R-4.4 AVANT R-4.6 dans
# .libPaths() ; le DOSE 4.4 (sans export `geneID`) gagnait la résolution et
# `library(clusterProfiler)` échouait ensuite DANS LA MÊME PROCESS pour tous
# les fichiers de test suivants. Série polluée, shards propres => FALSIFIED.
test_that(".ts_renv_libs() exposes only the library of the RUNNING R version", {
  skip_if(!dir.exists(file.path(ts_project_root(), "renv", "library")),
          "renv/library not provisioned in lightweight CI")
  before <- .libPaths()
  on.exit(.libPaths(before), add = TRUE)
  e <- .mcp_sem_env()
  libs <- e$.ts_renv_libs(ts_project_root())
  # Anti-vacuité : une liste vide rendrait le test vert sur 0 entrée.
  expect_true(length(libs) > 0L, info = "aucune librairie renv détectée")
  tag <- sprintf("R-%s.%s", getRversion()$major, getRversion()$minor)
  expect_true(all(grepl(tag, libs, fixed = TRUE)),
              info = paste("attendu", tag, "/ obtenu :", paste(libs, collapse = ", ")))
  expect_false(any(grepl("R-4\\.4", libs)))
})

test_that("sourcing mcp_server.R in-process does not leak .libPaths()", {
  before <- .libPaths()
  on.exit(.libPaths(before), add = TRUE)
  e <- .mcp_sem_env()  # sourit 4× dans ce fichier : chaque copie doit être locale
  expect_identical(.libPaths(), before)
})

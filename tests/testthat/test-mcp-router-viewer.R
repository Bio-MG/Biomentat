# =============================================================================
# test-mcp-router-viewer.R — A-AI-06 Dynamic Router & A-SP-12 Live Viewer Tests
# =============================================================================

if (!exists("ts_project_root", mode = "function")) {
  .h <- if (file.exists("tests/testthat/helper-source.R")) "tests/testthat/helper-source.R" else "helper-source.R"
  source(.h, local = FALSE)
}
if (!exists("ts_mcp_router_search", mode = "function")) {
  source_project_file("tools/pkg_skeleton/R/io_helpers.R")
  source_project_file("tools/pkg_skeleton/R/capability_registry.R")
  source_project_file("tools/pkg_skeleton/R/mcp_typed_otel.R")
  source_project_file("tools/pkg_skeleton/R/mcp_router_viewer.R")
}

.rv_load_mcp_env <- function() {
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

test_that("A-AI-06 ts_mcp_router_search() ranks and filters without leaking schemas by default", {
  specs <- list(
    list(
      name = "tool_spatial_qc",
      description = "Inspect spatial QC metrics",
      inputSchema = list(type = "object", properties = list(a = list(type = "string"))),
      annotations = list(title = "Spatial QC", readOnlyHint = TRUE),
      x_semantic = list(category = "observation", modalities = c("spatial"), intents = c("qc"))
    ),
    list(
      name = "tool_bulk_run",
      description = "Execute bulk DE pipeline",
      inputSchema = list(type = "object", properties = list()),
      annotations = list(title = "Bulk Run", readOnlyHint = FALSE),
      x_semantic = list(category = "execution", modalities = c("bulk"), intents = c("run_de"))
    )
  )

  r_all <- ts_mcp_router_search(specs, query = "spatial", include_schema = FALSE)
  expect_true(isTRUE(r_all$ok))
  expect_identical(r_all$n_matched, 1L)
  expect_identical(r_all$tools[[1L]]$name, "tool_spatial_qc")
  expect_false("inputSchema" %in% names(r_all$tools[[1L]]))

  r_sch <- ts_mcp_router_search(specs, query = "spatial", include_schema = TRUE)
  expect_true("inputSchema" %in% names(r_sch$tools[[1L]]))

  r_ro <- ts_mcp_router_search(specs, read_only = TRUE)
  expect_identical(r_ro$n_matched, 1L)
  expect_identical(r_ro$tools[[1L]]$name, "tool_spatial_qc")

  r_lim <- ts_mcp_router_search(specs, limit = 1L)
  expect_true(isTRUE(r_lim$truncated))
  expect_identical(r_lim$returned, 1L)
})

test_that("A-AI-06 ts_mcp_router_validate_call() enforces anti-recursion, allowlist, and schema", {
  schema <- list(
    type = "object",
    properties = list(domain = list(type = "string", enum = c("all", "spatial"))),
    required = list("domain"),
    additionalProperties = FALSE
  )

  expect_false(ts_mcp_router_validate_call("transcripto_router_call_tool", list(), allowed_tools = "transcripto_router_call_tool")$ok)
  expect_false(ts_mcp_router_validate_call("transcripto_router_search_tools", list(), allowed_tools = "transcripto_router_search_tools")$ok)
  expect_false(ts_mcp_router_validate_call("unknown_tool", list(), allowed_tools = c("transcripto_capabilities"))$ok)
  expect_false(ts_mcp_router_validate_call("transcripto_capabilities", "not_a_list", allowed_tools = c("transcripto_capabilities"))$ok)
  expect_false(ts_mcp_router_validate_call("transcripto_capabilities", list(domain = "bad"), allowed_tools = c("transcripto_capabilities"), schema = schema)$ok)
  expect_true(ts_mcp_router_validate_call("transcripto_capabilities", list(domain = "spatial"), allowed_tools = c("transcripto_capabilities"), schema = schema)$ok)
})

test_that("A-SP-12 ts_spatial_viewer_state_summary() handles NULL and populated states safely", {
  empty_st <- ts_spatial_viewer_state_summary(state_list = NULL)
  expect_true(isTRUE(empty_st$ok))
  expect_false(isTRUE(empty_st$session_alive))
  expect_false(isTRUE(empty_st$dataset_loaded))
  expect_identical(empty_st$viewport$palette, "viridis")

  pop <- ts_spatial_viewer_state_summary(state_list = list(
    session_alive = TRUE,
    active_tab = "tab_spatial",
    spatial = list(
      active_tab = "results_viz",
      active_panel = "panel_viz",
      loaded = TRUE,
      dims = list(n_spots = 3200L, n_genes = 18000L),
      selected_gene = "EPCAM",
      roi_count = 3L,
      viewport = list(zoom = 2.5, center_x = 120.5, center_y = 88.0, layer_opacity = 1.4, palette = "magma")
    )
  ))
  expect_true(isTRUE(pop$session_alive))
  expect_true(isTRUE(pop$dataset_loaded))
  expect_identical(pop$n_spots, 3200L)
  expect_identical(pop$selected_gene, "EPCAM")
  expect_identical(pop$roi_count, 3L)
  expect_identical(pop$viewport$layer_opacity, 1.0)
  expect_identical(pop$viewport$palette, "magma")
})

test_that("A-SP-12 ts_spatial_viewer_command_spec() validates allowlisted commands strictly", {
  expect_true(ts_spatial_viewer_command_spec("set_gene", list(gene = "CD3D"))$ok)
  expect_true(ts_spatial_viewer_command_spec("set_palette", list(palette = "viridis"))$ok)
  expect_true(ts_spatial_viewer_command_spec("set_opacity", list(opacity = 0.65))$ok)
  expect_true(ts_spatial_viewer_command_spec("set_zoom_region", list(xmin = 0, xmax = 10, ymin = 0, ymax = 20))$ok)
  expect_true(ts_spatial_viewer_command_spec("toggle_layer", list(layer = "polygons", visible = TRUE))$ok)
  expect_true(ts_spatial_viewer_command_spec("focus_tab", list(tab = "results_viz"))$ok)
  snap <- ts_spatial_viewer_command_spec("snapshot", list(format = "json"))
  expect_true(snap$ok)
  expect_false(isTRUE(snap$requires_armed))
  expect_identical(snap$side_effects, "none")

  expect_false(ts_spatial_viewer_command_spec("delete_everything", list())$ok)
  expect_false(ts_spatial_viewer_command_spec("set_gene", list(gene = ""))$ok)
  expect_false(ts_spatial_viewer_command_spec("set_palette", list(palette = "neon_rainbow"))$ok)
  expect_false(ts_spatial_viewer_command_spec("set_opacity", list(opacity = 1.8))$ok)
  expect_false(ts_spatial_viewer_command_spec("set_zoom_region", list(xmin = 10, xmax = 5, ymin = 0, ymax = 1))$ok)
  expect_false(ts_spatial_viewer_command_spec("toggle_layer", list(layer = "polygons", visible = "yes"))$ok)
})

test_that("A-AI-06 and A-SP-12 dispatch end-to-end via scripts/mcp_server.R .ts_dispatch()", {
  e <- .rv_load_mcp_env()

  # 1. Dynamic search finds viewer + capabilities tools
  r_search <- e$.ts_dispatch(list(
    jsonrpc = "2.0", id = 201L, method = "tools/call",
    params = list(
      name = "transcripto_router_search_tools",
      arguments = list(query = "spatial viewer", modality = "spatial", read_only = TRUE)
    )
  ))
  expect_false(isTRUE(r_search$result$isError))
  found_names <- vapply(r_search$result$structuredContent$tools, function(x) x$name, character(1L))
  expect_true("transcripto_spatial_viewer_state" %in% found_names)

  # 2. Dynamic call routes cleanly to transcripto_capabilities
  r_call <- e$.ts_dispatch(list(
    jsonrpc = "2.0", id = 202L, method = "tools/call",
    params = list(
      name = "transcripto_router_call_tool",
      arguments = list(tool_name = "transcripto_capabilities", arguments = list(domain = "spatial"))
    )
  ))
  expect_false(isTRUE(r_call$result$isError))
  expect_identical(r_call$result$structuredContent$domain, "spatial")

  # 3. Anti-recursion blocks calling router itself
  r_rec <- e$.ts_dispatch(list(
    jsonrpc = "2.0", id = 203L, method = "tools/call",
    params = list(
      name = "transcripto_router_call_tool",
      arguments = list(tool_name = "transcripto_router_call_tool", arguments = list(tool_name = "transcripto_capabilities"))
    )
  ))
  expect_identical(as.integer(r_rec$error$code), -32602L)

  # 4. Live viewer tool returns state + validated command_preview
  r_vw <- e$.ts_dispatch(list(
    jsonrpc = "2.0", id = 204L, method = "tools/call",
    params = list(
      name = "transcripto_spatial_viewer_state",
      arguments = list(command_action = "set_gene", command_params = list(gene = "MKI67"))
    )
  ))
  expect_false(isTRUE(r_vw$result$isError))
  expect_true(isTRUE(r_vw$result$structuredContent$command_preview$ok))
  expect_identical(r_vw$result$structuredContent$command_preview$params$gene, "MKI67")

  # 5. Invalid viewer action rejected with -32602
  r_bad <- e$.ts_dispatch(list(
    jsonrpc = "2.0", id = 205L, method = "tools/call",
    params = list(
      name = "transcripto_spatial_viewer_state",
      arguments = list(command_action = "rm_rf")
    )
  ))
  expect_identical(as.integer(r_bad$error$code), -32602L)
})

test_that("Security hardening (M2, L1-L3): fail-closed router, safe limit, relative state_source, snapshot format", {
  # M2: empty allowed_tools fails closed
  expect_false(ts_mcp_router_validate_call("transcripto_capabilities", list(), allowed_tools = character(0L))$ok)

  # L1: non-scalar and NA tool_name rejected
  expect_false(ts_mcp_router_validate_call(c("transcripto_capabilities", "other"), list(), allowed_tools = c("transcripto_capabilities"))$ok)
  expect_false(ts_mcp_router_validate_call(NA_character_, list(), allowed_tools = c("transcripto_capabilities"))$ok)

  # L2: non-numeric limit safely defaults instead of NA crash
  specs <- list(
    list(name = "t1", description = "d", annotations = list(title = "t1", readOnlyHint = TRUE),
         x_semantic = list(category = "observation", modalities = c("spatial"), intents = c("qc")))
  )
  r_lim <- ts_mcp_router_search(specs, limit = "not_a_number")
  expect_true(isTRUE(r_lim$ok))
  expect_identical(r_lim$returned, 1L)

  # L3: state_source returns relative label, not full filesystem path
  td <- tempfile("viewer-sec-")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  writeLines('{"session_alive": true}', file.path(td, "state.json"))
  st <- ts_spatial_viewer_state_summary(drive_dir = td)
  expect_identical(st$state_source, "state.json")

  # L3: snapshot format allowlisted to json
  expect_true(ts_spatial_viewer_command_spec("snapshot", list(format = "json"))$ok)
  expect_false(ts_spatial_viewer_command_spec("snapshot", list(format = "html"))$ok)
})

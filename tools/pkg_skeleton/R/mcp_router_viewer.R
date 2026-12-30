# =============================================================================
# tools/pkg_skeleton/R/mcp_router_viewer.R — A-AI-06 Dynamic Router & A-SP-12
# =============================================================================
# Pure R functions (ZERO Shiny dependency, C2 compliant) providing:
#   1. A-AI-06 (BioMCP pattern): Two-tool dynamic MCP router helpers
#      - ts_mcp_router_search(): ranked discovery over registered MCP tools
#        without blowing up LLM context with every full JSON Schema upfront.
#      - ts_mcp_router_validate_call(): anti-recursion + allowlist + typed
#        JSON Schema validation before dynamic dispatch.
#   2. A-SP-12 (odon_mcp pattern): Live Spatial viewer state inspection &
#      allowlisted command validation (never bypasses ts-drive/1 arm.json).
# =============================================================================

TS_MCP_ROUTER_RECURSION_BLOCK <- c(
  "transcripto_router_call_tool",
  "transcripto_router_search_tools"
)

TS_SPATIAL_VIEWER_ACTIONS <- c(
  "set_gene",
  "set_palette",
  "set_opacity",
  "set_zoom_region",
  "toggle_layer",
  "focus_tab",
  "snapshot"
)

TS_SPATIAL_VIEWER_PALETTES <- c(
  "viridis", "magma", "inferno", "plasma", "cividis",
  "RdBu", "Spectral", "okabe_ito"
)

TS_SPATIAL_VIEWER_LAYERS <- c(
  "image", "spots", "polygons", "labels", "transcripts", "roi", "network"
)

.ts_router_text_score <- function(spec, query_tokens) {
  if (length(query_tokens) == 0L) return(1L)
  sem <- spec$x_semantic %||% list()
  hay <- tolower(paste(
    spec$name %||% "",
    spec$description %||% "",
    spec$annotations$title %||% "",
    sem$category %||% "",
    paste(unlist(sem$modalities %||% character(0L)), collapse = " "),
    paste(unlist(sem$intents %||% character(0L)), collapse = " "),
    sep = " "
  ))
  score <- 0L
  nm_low <- tolower(spec$name %||% "")
  for (tok in query_tokens) {
    if (!nzchar(tok)) next
    if (grepl(tok, nm_low, fixed = TRUE)) {
      score <- score + 4L
    } else if (grepl(tok, hay, fixed = TRUE)) {
      score <- score + 1L
    }
  }
  as.integer(score)
}

#' Project a registered MCP tool entry into a compact router descriptor
#'
#' @param spec Registered tool spec list (`name`, `description`, `inputSchema`,
#'   `annotations`, `x_semantic`).
#' @param include_schema Logical; include full `inputSchema` only when requested.
#' @param score Integer relevance score from search.
#' @return Named list descriptor.
ts_mcp_router_build_descriptor <- function(spec, include_schema = FALSE, score = 0L) {
  sem <- spec$x_semantic %||% list()
  ann <- spec$annotations %||% list()
  out <- list(
    name = as.character(spec$name %||% "")[1L],
    title = as.character(ann$title %||% spec$name %||% "")[1L],
    description = as.character(spec$description %||% "")[1L],
    category = as.character(sem$category %||% "")[1L],
    modalities = as.character(unlist(sem$modalities %||% character(0L))),
    intents = as.character(unlist(sem$intents %||% character(0L))),
    read_only = isTRUE(ann$readOnlyHint),
    requires_armed = isTRUE(sem$requires_armed),
    requires_session = isTRUE(sem$requires_session),
    side_effects = as.character(sem$side_effects %||% "none")[1L],
    score = as.integer(score)
  )
  if (isTRUE(include_schema)) {
    out$inputSchema <- spec$inputSchema %||% list(type = "object", properties = list())
  }
  out
}

#' Dynamic MCP tool discovery (A-AI-06 BioMCP search_tools pattern)
#'
#' Searches registered MCP tool specs by free-text query and semantic filters,
#' returning compact descriptors (without full JSON Schemas unless requested)
#' to keep LLM context small as the catalog grows.
#'
#' @param tool_specs List of tool spec lists (as stored in `.ts_tool_registry`).
#' @param query Optional character search string (space-separated tokens).
#' @param modality Optional modality filter (`"bulk"`, `"sc"`, `"spatial"`, `"session"`).
#' @param category Optional category filter (`"observation"`, `"control"`, `"execution"`, etc.).
#' @param read_only Optional logical filter on `readOnlyHint`.
#' @param include_schema Logical; attach full `inputSchema` to each match.
#' @param limit Integer maximum number of results (default `15L`, capped to `[1, 50]`).
#' @return Named list `{ ok, query, total_registered, n_matched, tools }`.
ts_mcp_router_search <- function(tool_specs,
                                 query = "",
                                 modality = NULL,
                                 category = NULL,
                                 read_only = NULL,
                                 include_schema = FALSE,
                                 limit = 15L) {
  if (!is.list(tool_specs)) {
    return(list(ok = FALSE, error = "tool_specs must be a list."))
  }
  q <- trimws(as.character(query %||% "")[1L])
  tokens <- if (nzchar(q)) unique(strsplit(tolower(q), "\\s+")[[1L]]) else character(0L)
  lim_raw <- suppressWarnings(as.integer(limit %||% 15L)[1L])
  lim <- if (is.finite(lim_raw)) max(1L, min(50L, lim_raw)) else 15L

  scored <- list()
  for (spec in tool_specs) {
    if (!is.list(spec) || !nzchar(as.character(spec$name %||% "")[1L])) next
    sem <- spec$x_semantic %||% list()
    ann <- spec$annotations %||% list()
    if (!is.null(category) && nzchar(category) && !identical(sem$category, category)) next
    if (!is.null(modality) && nzchar(modality) && !(modality %in% unlist(sem$modalities))) next
    if (!is.null(read_only) && !identical(isTRUE(ann$readOnlyHint), isTRUE(read_only))) next

    sc <- .ts_router_text_score(spec, tokens)
    if (length(tokens) > 0L && sc <= 0L) next
    scored[[length(scored) + 1L]] <- ts_mcp_router_build_descriptor(
      spec, include_schema = include_schema, score = sc
    )
  }

  if (length(scored) > 1L) {
    ord <- order(
      -vapply(scored, function(x) x$score, integer(1L)),
      vapply(scored, function(x) x$name, character(1L))
    )
    scored <- scored[ord]
  }
  total_matched <- length(scored)
  if (total_matched > lim) {
    scored <- scored[seq_len(lim)]
  }

  list(
    ok = TRUE,
    query = q,
    total_registered = as.integer(length(tool_specs)),
    n_matched = as.integer(total_matched),
    returned = as.integer(length(scored)),
    truncated = isTRUE(total_matched > lim),
    tools = scored
  )
}

#' Validate a dynamic router call_tool request (anti-recursion + allowlist)
#'
#' @param tool_name Target MCP tool name.
#' @param arguments Named list of arguments for the target tool.
#' @param allowed_tools Character vector of registered tool names.
#' @param schema Optional JSON Schema object for the target tool.
#' @param recursion_block Character vector of router tool names forbidden from self-call.
#' @return Named list `{ ok, error, tool_name }`.
ts_mcp_router_validate_call <- function(tool_name,
                                        arguments = list(),
                                        allowed_tools = character(0L),
                                        schema = NULL,
                                        recursion_block = TS_MCP_ROUTER_RECURSION_BLOCK) {
  if (!is.character(tool_name) || length(tool_name) != 1L || is.na(tool_name)) {
    return(list(ok = FALSE, error = "Target `tool_name` must be a single non-empty string.", tool_name = ""))
  }
  nm <- trimws(tool_name)
  if (!nzchar(nm)) {
    return(list(ok = FALSE, error = "Target `tool_name` must be a non-empty string.", tool_name = ""))
  }
  if (nm %in% recursion_block) {
    return(list(
      ok = FALSE,
      error = sprintf("Recursive router call to '%s' is forbidden.", nm),
      tool_name = nm
    ))
  }
  if (!is.character(allowed_tools) || length(allowed_tools) == 0L || !(nm %in% allowed_tools)) {
    return(list(
      ok = FALSE,
      error = sprintf("Unknown or unallowlisted tool '%s'. Use transcripto_router_search_tools first.", nm),
      tool_name = nm
    ))
  }
  if (!is.null(arguments) && !is.list(arguments)) {
    return(list(ok = FALSE, error = "`arguments` must be a JSON object.", tool_name = nm))
  }
  if (!is.null(schema)) {
    if (!exists("ts_mcp_validate_typed_args", mode = "function")) {
      return(list(
        ok = FALSE,
        error = "Typed argument validator unavailable; refusing dynamic router dispatch.",
        tool_name = nm
      ))
    }
    chk <- ts_mcp_validate_typed_args(arguments %||% list(), schema)
    if (!isTRUE(chk$ok)) {
      return(list(
        ok = FALSE,
        error = sprintf("Invalid arguments for '%s': %s", nm, paste(chk$errors, collapse = " ")),
        tool_name = nm
      ))
    }
  }
  list(ok = TRUE, error = NULL, tool_name = nm)
}

#' Summarize live Spatial viewer state (A-SP-12 odon_mcp read-only pattern)
#'
#' Reads an in-memory drive state list or a `state.json` file (if provided) and
#' projects a compact, read-only Spatial viewer descriptor without mutating state.
#'
#' @param state_list Optional list parsed from `state.json`.
#' @param drive_dir Optional path to `tools/_drive` containing `state.json`.
#' @return Named list with live viewer status, active tab/panel, dataset dims,
#'   and viewport defaults.
ts_spatial_viewer_state_summary <- function(state_list = NULL, drive_dir = NULL) {
  st <- state_list
  state_source <- "in_memory"
  if (is.null(st) && !is.null(drive_dir) && nzchar(as.character(drive_dir)[1L])) {
    st_path <- file.path(as.character(drive_dir)[1L], "state.json")
    if (file.exists(st_path) && requireNamespace("jsonlite", quietly = TRUE)) {
      st <- tryCatch(jsonlite::fromJSON(st_path, simplifyVector = FALSE), error = function(e) NULL)
      state_source <- "state.json"
    } else {
      state_source <- "missing"
    }
  } else if (is.null(st)) {
    state_source <- "none"
  }

  if (is.null(st) || !is.list(st)) {
    return(list(
      ok = TRUE,
      session_alive = FALSE,
      state_source = state_source,
      active_tab = "",
      spatial_tab = "",
      active_panel = "",
      dataset_loaded = FALSE,
      n_spots = NA_integer_,
      n_genes = NA_integer_,
      selected_gene = "",
      roi_count = 0L,
      viewport = list(
        zoom = 1.0,
        center_x = NA_real_,
        center_y = NA_real_,
        layer_opacity = 0.85,
        palette = "viridis"
      ),
      supported_actions = TS_SPATIAL_VIEWER_ACTIONS
    ))
  }

  sp <- if (is.list(st$spatial)) st$spatial else list()
  vp <- if (is.list(sp$viewport)) sp$viewport else list()
  dims <- if (is.list(sp$dims)) sp$dims else list()

  safe_int <- function(x) {
    v <- suppressWarnings(as.integer(x %||% NA_integer_)[1L])
    if (is.finite(v)) v else NA_integer_
  }
  safe_num <- function(x, default = NA_real_) {
    v <- suppressWarnings(as.numeric(x %||% default)[1L])
    if (is.finite(v)) v else default
  }

  list(
    ok = TRUE,
    session_alive = isTRUE(st$alive %||% st$session_alive %||% nzchar(as.character(st$session_id %||% "")[1L])),
    state_source = state_source,
    active_tab = as.character(st$active_tab %||% st$main_nav %||% "")[1L],
    spatial_tab = as.character(sp$active_tab %||% st$spatial_tab %||% "")[1L],
    active_panel = as.character(sp$active_panel %||% "")[1L],
    dataset_loaded = isTRUE(sp$loaded %||% (!is.na(safe_int(dims$n_spots)) && safe_int(dims$n_spots) > 0L)),
    n_spots = safe_int(dims$n_spots %||% sp$n_spots),
    n_genes = safe_int(dims$n_genes %||% sp$n_genes),
    selected_gene = as.character(sp$selected_gene %||% "")[1L],
    roi_count = as.integer(max(0L, safe_int(sp$roi_count %||% 0L) %||% 0L)),
    viewport = list(
      zoom = safe_num(vp$zoom, 1.0),
      center_x = safe_num(vp$center_x, NA_real_),
      center_y = safe_num(vp$center_y, NA_real_),
      layer_opacity = max(0, min(1, safe_num(vp$layer_opacity, 0.85))),
      palette = as.character(vp$palette %||% "viridis")[1L]
    ),
    supported_actions = TS_SPATIAL_VIEWER_ACTIONS
  )
}

#' Validate an odon_mcp-style live Spatial viewer control command spec
#'
#' Produces a safe, normalized command preview object. Does NOT write to disk
#' or mutate a live session; execution must still flow through `ts-drive/1`
#' with `arm.json` enabled.
#'
#' @param action Character scalar; one of `TS_SPATIAL_VIEWER_ACTIONS`.
#' @param params Named list of parameters for the action.
#' @return Named list `{ ok, action, params, requires_armed, side_effects, error }`.
ts_spatial_viewer_command_spec <- function(action, params = list()) {
  act <- trimws(as.character(action %||% "")[1L])
  if (!(act %in% TS_SPATIAL_VIEWER_ACTIONS)) {
    return(list(
      ok = FALSE,
      action = act,
      error = sprintf(
        "Unsupported viewer action '%s'. Allowed: %s.",
        act, paste(TS_SPATIAL_VIEWER_ACTIONS, collapse = ", ")
      )
    ))
  }
  if (is.null(params)) params <- list()
  if (!is.list(params)) {
    return(list(ok = FALSE, action = act, error = "`params` must be a named list."))
  }

  norm_params <- list()
  if (identical(act, "set_gene")) {
    gene <- trimws(as.character(params$gene %||% "")[1L])
    if (!nzchar(gene)) {
      return(list(ok = FALSE, action = act, error = "`params$gene` must be a non-empty string."))
    }
    norm_params <- list(gene = gene)
  } else if (identical(act, "set_palette")) {
    pal <- trimws(as.character(params$palette %||% "")[1L])
    if (!(pal %in% TS_SPATIAL_VIEWER_PALETTES)) {
      return(list(
        ok = FALSE, action = act,
        error = sprintf("Unsupported palette '%s'. Allowed: %s.", pal, paste(TS_SPATIAL_VIEWER_PALETTES, collapse = ", "))
      ))
    }
    norm_params <- list(palette = pal)
  } else if (identical(act, "set_opacity")) {
    op <- suppressWarnings(as.numeric(params$opacity %||% NA_real_)[1L])
    if (!is.finite(op) || op < 0 || op > 1) {
      return(list(ok = FALSE, action = act, error = "`params$opacity` must be a finite number in [0, 1]."))
    }
    norm_params <- list(opacity = round(op, 4))
  } else if (identical(act, "set_zoom_region")) {
    coords <- c("xmin", "xmax", "ymin", "ymax")
    vals <- vapply(coords, function(k) suppressWarnings(as.numeric(params[[k]] %||% NA_real_)[1L]), numeric(1L))
    if (any(!is.finite(vals)) || vals[["xmin"]] >= vals[["xmax"]] || vals[["ymin"]] >= vals[["ymax"]]) {
      return(list(ok = FALSE, action = act, error = "Zoom region requires finite xmin < xmax and ymin < ymax."))
    }
    norm_params <- as.list(vals)
  } else if (identical(act, "toggle_layer")) {
    lyr <- trimws(as.character(params$layer %||% "")[1L])
    vis <- params$visible
    if (!(lyr %in% TS_SPATIAL_VIEWER_LAYERS)) {
      return(list(
        ok = FALSE, action = act,
        error = sprintf("Unsupported layer '%s'. Allowed: %s.", lyr, paste(TS_SPATIAL_VIEWER_LAYERS, collapse = ", "))
      ))
    }
    if (!is.logical(vis) || length(vis) != 1L || is.na(vis)) {
      return(list(ok = FALSE, action = act, error = "`params$visible` must be a logical scalar."))
    }
    norm_params <- list(layer = lyr, visible = isTRUE(vis))
  } else if (identical(act, "focus_tab")) {
    tab <- trimws(as.character(params$tab %||% "")[1L])
    if (!nzchar(tab)) {
      return(list(ok = FALSE, action = act, error = "`params$tab` must be a non-empty string."))
    }
    norm_params <- list(tab = tab)
  } else if (identical(act, "snapshot")) {
    fmt <- trimws(as.character(params$format %||% "json")[1L])
    if (!(fmt %in% c("json"))) {
      return(list(
        ok = FALSE, action = act,
        error = sprintf("Unsupported snapshot format '%s'. Allowed: json.", fmt)
      ))
    }
    norm_params <- list(format = fmt)
  }

  is_ro <- identical(act, "snapshot")
  list(
    ok = TRUE,
    action = act,
    params = norm_params,
    requires_armed = !is_ro,
    side_effects = if (is_ro) "none" else "preview_only_requires_drive_ipc",
    protocol = "ts-drive/1",
    error = NULL
  )
}

# =============================================================================
# tools/pkg_skeleton/R/mcp_typed_otel.R — F-11 Typed MCP Schemas & OTel 0.3.0
# =============================================================================
# Pure R functions (zero Shiny dependency) for OpenTelemetry span wrapping
# (otel 0.3.0) with optional JSONL file sink (BIOMENTAT_OTEL_LOG), JSON Schema
# argument validation for typed MCP tools, and capability catalog projection.
# =============================================================================

#' Check whether the otel package is available
#'
#' @return Logical scalar.
ts_otel_available <- function() {
  requireNamespace("otel", quietly = TRUE)
}

.ts_otel_write_log <- function(span_name, status, elapsed_ms, attributes) {
  log_path <- Sys.getenv("BIOMENTAT_OTEL_LOG", "")
  if (!nzchar(log_path) || !requireNamespace("jsonlite", quietly = TRUE)) {
    return(invisible(NULL))
  }
  rec <- list(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC"),
    span = as.character(span_name)[1L],
    status = as.character(status)[1L],
    elapsed_ms = round(as.numeric(elapsed_ms)[1L], 3),
    attributes = if (is.list(attributes)) attributes else list()
  )
  line <- tryCatch(
    jsonlite::toJSON(rec, auto_unbox = TRUE, null = "null"),
    error = function(e) NULL
  )
  if (is.character(line) && length(line) == 1L && nzchar(line)) {
    try(cat(line, "\n", sep = "", file = log_path, append = TRUE), silent = TRUE)
  }
  invisible(NULL)
}

#' Execute an expression inside an OpenTelemetry span (otel 0.3.0)
#'
#' @param name Span name.
#' @param attributes Named list of scalar attributes.
#' @param expr Expression to evaluate.
#' @return Result of evaluating `expr`.
ts_otel_with_span <- function(name, attributes = list(), expr) {
  t0 <- proc.time()[["elapsed"]]
  if (ts_otel_available()) {
    attrs <- tryCatch(otel::as_attributes(attributes), error = function(e) list())
    tryCatch(
      otel::start_local_active_span(as.character(name)[1L], attributes = attrs),
      error = function(e) NULL
    )
  }
  status <- "ok"
  err_obj <- NULL
  res <- tryCatch(
    expr,
    error = function(e) {
      status <<- "error"
      err_obj <<- e
      NULL
    }
  )
  elapsed_ms <- (proc.time()[["elapsed"]] - t0) * 1000
  .ts_otel_write_log(name, status, elapsed_ms, attributes)
  if (!is.null(err_obj)) {
    stop(err_obj)
  }
  res
}

.ts_mcp_check_scalar_type <- function(val, expected_type) {
  switch(
    expected_type,
    string = is.character(val) && length(val) == 1L && !is.na(val),
    integer = is.numeric(val) && length(val) == 1L && is.finite(val) && (val == floor(val)),
    number = is.numeric(val) && length(val) == 1L && is.finite(val),
    boolean = is.logical(val) && length(val) == 1L && !is.na(val),
    object = is.list(val),
    array = is.list(val) || (is.atomic(val) && length(val) >= 0L),
    TRUE
  )
}

#' Validate MCP tool arguments against a JSON Schema object
#'
#' @param args Named list of arguments.
#' @param schema JSON Schema object (`type = "object"`, `properties`, `required`, `additionalProperties`).
#' @return Named list `list(ok = logical(1L), errors = character())`.
ts_mcp_validate_typed_args <- function(args, schema) {
  if (is.null(args)) args <- list()
  if (!is.list(args)) {
    return(list(ok = FALSE, errors = "Les arguments doivent etre un objet JSON."))
  }
  errors <- character(0L)
  props <- schema$properties %||% list()
  req <- unlist(schema$required %||% character(0L))

  for (r in req) {
    if (!(r %in% names(args)) || is.null(args[[r]])) {
      errors <- c(errors, sprintf("Champ requis manquant : '%s'.", r))
    }
  }

  if (isFALSE(schema$additionalProperties) && length(names(args)) > 0L) {
    unknown <- setdiff(names(args), names(props))
    if (length(unknown) > 0L) {
      errors <- c(errors, sprintf("Champ(s) inconnu(s) : %s.", paste(unknown, collapse = ", ")))
    }
  }

  for (nm in intersect(names(args), names(props))) {
    val <- args[[nm]]
    if (is.null(val)) next
    pspec <- props[[nm]]
    tp <- pspec$type
    if (!is.null(tp) && !.ts_mcp_check_scalar_type(val, tp)) {
      errors <- c(errors, sprintf("Champ '%s' : type '%s' attendu.", nm, tp))
      next
    }
    if (!is.null(pspec$enum)) {
      allowed <- unlist(pspec$enum)
      if (!(as.character(val)[1L] %in% as.character(allowed))) {
        errors <- c(errors, sprintf("Champ '%s' : valeur non autorisee ('%s').",
                                    nm, as.character(val)[1L]))
      }
    }
    if (tp %in% c("integer", "number") && is.numeric(val) && length(val) == 1L) {
      if (!is.null(pspec$minimum) && val < pspec$minimum) {
        errors <- c(errors, sprintf("Champ '%s' < minimum (%s).", nm, pspec$minimum))
      }
      if (!is.null(pspec$maximum) && val > pspec$maximum) {
        errors <- c(errors, sprintf("Champ '%s' > maximum (%s).", nm, pspec$maximum))
      }
    }
    if (identical(tp, "array") && !is.null(pspec$items$type)) {
      item_tp <- pspec$items$type
      elems <- if (is.list(val)) val else as.list(val)
      bad_idx <- which(!vapply(elems, function(el) .ts_mcp_check_scalar_type(el, item_tp), logical(1L)))
      if (length(bad_idx) > 0L) {
        errors <- c(errors, sprintf("Champ '%s' : elements invalides (type '%s' attendu).", nm, item_tp))
      }
    }
  }

  list(ok = length(errors) == 0L, errors = errors)
}

#' Project the declarative Biomentat capability catalog for typed MCP discovery
#'
#' @param domain Domain filter (`"all"`, `"bulk"`, `"sc"`, `"spatial"`, `"core"`).
#' @param n_genes Optional gene count for RAM estimation.
#' @param n_cells Optional cell/sample count for RAM estimation.
#' @return Named list with `ok`, `domain`, `n_capabilities`, `capabilities`, `ram_estimate`.
ts_mcp_capability_catalog <- function(domain = "all", n_genes = NULL, n_cells = NULL) {
  if (!exists("ts_capability_registry", mode = "function")) {
    return(list(ok = FALSE, error = "Registre de capacites (capability_registry.R) indisponible."))
  }
  reg <- ts_capability_registry()
  if (is.data.frame(reg)) {
    if (!identical(domain, "all")) {
      reg <- reg[reg$domain == domain, , drop = FALSE]
    }
    caps <- lapply(seq_len(nrow(reg)), function(i) {
      list(
        id = as.character(reg$operation_id[i]),
        domain = as.character(reg$domain[i]),
        storage = as.character(reg$storage[i]),
        materialization = as.character(reg$materialization[i]),
        worker_mode = as.character(reg$worker_mode[i]),
        network_policy = as.character(reg$network_policy[i]),
        description = as.character(reg$description[i])
      )
    })
  } else {
    if (!identical(domain, "all")) {
      reg <- Filter(function(x) identical(x$domain, domain), reg)
    }
    caps <- lapply(reg, function(entry) {
      list(
        id = entry$id %||% entry$operation_id,
        domain = entry$domain,
        storage = entry$storage %||% "",
        materialization = entry$materialization %||% "",
        worker_mode = entry$worker_mode %||% "",
        network_policy = entry$network_policy %||% "",
        description = entry$description %||% ""
      )
    })
  }
  names(caps) <- NULL

  ram_est <- NULL
  if (!is.null(n_genes) && !is.null(n_cells) &&
      exists("ts_estimate_matrix_ram_mb", mode = "function")) {
    ram_est <- ts_estimate_matrix_ram_mb(
      n_rows = as.integer(n_genes[1L]),
      n_cols = as.integer(n_cells[1L])
    )
  }

  list(
    ok = TRUE,
    domain = domain,
    n_capabilities = as.integer(length(caps)),
    capabilities = caps,
    ram_estimate = ram_est,
    otel_available = ts_otel_available(),
    duckdb_available = if (exists("ts_duckdb_available", mode = "function")) ts_duckdb_available() else FALSE
  )
}

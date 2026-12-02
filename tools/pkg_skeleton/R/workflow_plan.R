# =============================================================================
# workflow_plan.R — Plans gelés reproductibles workflow.json (Wave 8 W8.2c)
# =============================================================================
# Sépare la phase de planification de la phase d'exécution déterministe :
#   - build_workflow_plan()  : exporte un plan gelé biomentat-workflow/v1 depuis
#                              la provenance enregistrée (new_provenance_entry)
#   - write_workflow_plan()  : sérialise en JSON déterministe
#   - read_workflow_plan()   : valide le schéma biomentat-workflow/v1 à la lecture
#   - replay_workflow_plan() : rejoue chaque étape de façon déterministe
#                              contre un registre explicite de handlers
#
# Zéro dépendance Shiny, zéro appel LLM.
# =============================================================================

TS_WORKFLOW_PLAN_SCHEMA <- "biomentat-workflow/v1"

.wf_extract_entries <- function(state_or_entries) {
  if (is.null(state_or_entries)) return(list())
  if (is.list(state_or_entries) && !is.null(state_or_entries$provenance)) {
    return(state_or_entries$provenance)
  }
  if (inherits(state_or_entries, "reactivevalues") || is.environment(state_or_entries)) {
    if (exists("state_get", mode = "function")) {
      return(state_get(state_or_entries, "provenance") %||% list())
    }
    return(state_or_entries[["provenance"]] %||% list())
  }
  if (is.list(state_or_entries) &&
      all(vapply(state_or_entries, function(x) is.list(x) && !is.null(x$analysis_id), logical(1)))) {
    return(state_or_entries)
  }
  list()
}

#' Build a frozen biomentat-workflow/v1 plan from recorded provenance entries
#'
#' @param state_or_entries Shared state object or list of `new_provenance_entry()` records.
#' @param dataset_label Optional human-readable dataset label.
#' @param domain Optional analysis domain (`"bulk"`, `"sc"`, `"spatial"`).
#' @return A list conforming to `biomentat-workflow/v1`.
build_workflow_plan <- function(state_or_entries,
                                dataset_label = NULL,
                                domain = NULL) {
  entries <- .wf_extract_entries(state_or_entries)
  versions <- list(R = paste0(R.version$major, ".", R.version$minor))
  steps <- vector("list", length(entries))

  for (i in seq_along(entries)) {
    e <- entries[[i]]
    if (length(e$versions) > 0L && !is.null(names(e$versions))) {
      for (nm in names(e$versions)) {
        versions[[nm]] <- as.character(e$versions[[nm]])
      }
    }
    steps[[i]] <- list(
      step_index = as.integer(i),
      analysis_id = as.character(e$analysis_id %||% paste0("step-", i)),
      method = as.character(e$method %||% "unknown"),
      parameters = e$parameters %||% list(),
      seed = if (!is.null(e$seed) && !is.na(e$seed)) as.integer(e$seed) else NULL,
      dataset_hash = if (!is.null(e$dataset) && !is.null(e$dataset$hash) && !is.na(e$dataset$hash)) {
        as.character(e$dataset$hash)
      } else {
        NULL
      }
    )
  }

  list(
    schema = TS_WORKFLOW_PLAN_SCHEMA,
    created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    domain = if (!is.null(domain) && nzchar(as.character(domain)[1L])) as.character(domain)[1L] else NULL,
    dataset_label = if (!is.null(dataset_label) && nzchar(as.character(dataset_label)[1L])) as.character(dataset_label)[1L] else NULL,
    versions = versions,
    n_steps = length(steps),
    steps = steps
  )
}

#' Write a frozen workflow plan to a JSON file
#'
#' @param plan Workflow plan list from [build_workflow_plan()].
#' @param path Output JSON file path.
#' @return Invisibly returns `normalizePath(path, winslash = "/", mustWork = FALSE)`.
write_workflow_plan <- function(plan, path) {
  if (!is.list(plan) || !identical(plan$schema, TS_WORKFLOW_PLAN_SCHEMA)) {
    stop("write_workflow_plan() : schema invalide (attendu : ", TS_WORKFLOW_PLAN_SCHEMA, ").",
         call. = FALSE)
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("write_workflow_plan() : package 'jsonlite' requis.", call. = FALSE)
  }
  parent <- dirname(path)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  txt <- jsonlite::toJSON(plan, auto_unbox = TRUE, pretty = TRUE, null = "null")
  writeLines(txt, con = path, useBytes = TRUE)
  invisible(normalizePath(path, winslash = "/", mustWork = FALSE))
}

#' Read and validate a frozen workflow.json plan
#'
#' @param path Path to a `workflow.json` file.
#' @return Validated workflow plan list.
read_workflow_plan <- function(path) {
  if (!file.exists(path)) {
    stop("read_workflow_plan() : fichier introuvable : ", path, call. = FALSE)
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("read_workflow_plan() : package 'jsonlite' requis.", call. = FALSE)
  }
  plan <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  if (!is.list(plan) || !identical(plan$schema, TS_WORKFLOW_PLAN_SCHEMA)) {
    stop("read_workflow_plan() : schema invalide (attendu : ", TS_WORKFLOW_PLAN_SCHEMA, ").",
         call. = FALSE)
  }
  if (!is.list(plan$steps)) {
    stop("read_workflow_plan() : champ 'steps' manquant ou invalide.", call. = FALSE)
  }
  for (i in seq_along(plan$steps)) {
    st <- plan$steps[[i]]
    if (!is.list(st) || is.null(st$analysis_id) || is.null(st$method)) {
      stop(sprintf("read_workflow_plan() : etape %d invalide (analysis_id/method requis).", i),
           call. = FALSE)
    }
  }
  plan
}

#' Deterministically replay a frozen workflow plan against explicit handlers
#'
#' @param plan Validated workflow plan list.
#' @param handlers Named list of functions `function(step, context)` keyed by `method`.
#' @param context Optional initial context passed through each handler.
#' @param strict Logical; if `TRUE`, missing handler aborts instead of `"skipped"`.
#' @return `list(ok = <logical>, n_steps = <int>, trace = <list>, context = <any>)`.
replay_workflow_plan <- function(plan,
                                 handlers = list(),
                                 context = list(),
                                 strict = FALSE) {
  if (!is.list(plan) || !identical(plan$schema, TS_WORKFLOW_PLAN_SCHEMA)) {
    stop("replay_workflow_plan() : schema invalide (attendu : ", TS_WORKFLOW_PLAN_SCHEMA, ").",
         call. = FALSE)
  }
  trace <- vector("list", length(plan$steps))
  ok_all <- TRUE

  for (i in seq_along(plan$steps)) {
    st <- plan$steps[[i]]
    t0 <- proc.time()[["elapsed"]]
    fn <- handlers[[st$method]] %||% handlers[[st$analysis_id]]
    if (!is.function(fn)) {
      if (isTRUE(strict)) {
        stop(sprintf("replay_workflow_plan() : aucun handler pour '%s' (%s).",
                     st$method, st$analysis_id), call. = FALSE)
      }
      trace[[i]] <- list(
        step_index = st$step_index %||% i,
        analysis_id = st$analysis_id,
        method = st$method,
        status = "skipped",
        duration_s = round(proc.time()[["elapsed"]] - t0, 4),
        error = NULL
      )
      next
    }
    res <- tryCatch(
      list(ok = TRUE, val = fn(st, context)),
      error = function(e) list(ok = FALSE, err = conditionMessage(e))
    )
    if (isTRUE(res$ok)) {
      if (is.list(res$val) && !is.null(res$val$context)) {
        context <- res$val$context
      }
      trace[[i]] <- list(
        step_index = st$step_index %||% i,
        analysis_id = st$analysis_id,
        method = st$method,
        status = "ok",
        duration_s = round(proc.time()[["elapsed"]] - t0, 4),
        error = NULL
      )
    } else {
      ok_all <- FALSE
      trace[[i]] <- list(
        step_index = st$step_index %||% i,
        analysis_id = st$analysis_id,
        method = st$method,
        status = "error",
        duration_s = round(proc.time()[["elapsed"]] - t0, 4),
        error = res$err
      )
    }
  }

  list(
    ok = ok_all,
    n_steps = length(plan$steps),
    trace = trace,
    context = context
  )
}

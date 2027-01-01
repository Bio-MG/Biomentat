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

# ==============================================================================
# AM-AI-12: Frozen-plan summary & integrity/determinism/no-LLM verification
# All existing workflow_plan.R signatures remain 100% backward-compatible.
# ==============================================================================

.wf_llm_method_patterns <- c(
  "openai", "anthropic", "gemini", "ollama", "lm_studio",
  "llm", "bio_ai_ask", "generate_text", "chatgpt", "claude"
)

.wf_llm_param_keys <- c("api_key", "llm_model", "system_prompt", "prompt", "openai_key", "anthropic_key", "gemini_key")

.wf_canonical_payload <- function(plan) {
  steps_norm <- lapply(plan$steps %||% list(), function(st) {
    params <- st$parameters %||% list()
    if (is.list(params) && length(params) > 0L && !is.null(names(params))) {
      params <- params[order(names(params))]
    }
    list(
      step_index = as.integer(st$step_index %||% 0L),
      analysis_id = as.character(st$analysis_id %||% ""),
      method = as.character(st$method %||% ""),
      parameters = params,
      seed = if (!is.null(st$seed) && !is.na(st$seed)) as.integer(st$seed) else NULL,
      dataset_hash = if (!is.null(st$dataset_hash) && !is.na(st$dataset_hash)) as.character(st$dataset_hash) else NULL
    )
  })
  vers <- plan$versions %||% list()
  if (is.list(vers) && length(vers) > 0L && !is.null(names(vers))) {
    vers <- vers[order(names(vers))]
  }
  list(
    schema = as.character(plan$schema %||% ""),
    domain = if (!is.null(plan$domain)) as.character(plan$domain)[1L] else NULL,
    dataset_label = if (!is.null(plan$dataset_label)) as.character(plan$dataset_label)[1L] else NULL,
    versions = vers,
    n_steps = as.integer(length(steps_norm)),
    steps = steps_norm
  )
}

.wf_canonical_hash <- function(plan) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(".wf_canonical_hash() : package 'jsonlite' requis.", call. = FALSE)
  }
  canon <- .wf_canonical_payload(plan)
  txt <- as.character(jsonlite::toJSON(canon, auto_unbox = TRUE, pretty = FALSE, null = "null", digits = 12))
  if (requireNamespace("digest", quietly = TRUE)) {
    return(as.character(digest::digest(txt, algo = "sha256", serialize = FALSE)))
  }
  # Pure-R deterministic fallback (FNV-1a 32-bit x2 over UTF-8 bytes)
  raw_b <- as.integer(charToRaw(enc2utf8(txt)))
  h1 <- 2166136261.0
  h2 <- 3735928559.0
  for (b in raw_b) {
    h1 <- bitwXor(as.integer(h1 %% 2147483647), b) * 16777619.0
    h1 <- h1 %% 4294967296.0
    h2 <- bitwXor(as.integer(h2 %% 2147483647), b) * 2246822519.0
    h2 <- h2 %% 4294967296.0
  }
  sprintf("%08x%08x", as.integer(h1 %% 2147483647), as.integer(h2 %% 2147483647))
}

.wf_detect_llm_violations <- function(plan) {
  hits <- character(0)
  steps <- plan$steps %||% list()
  for (i in seq_along(steps)) {
    st <- steps[[i]]
    m_low <- tolower(as.character(st$method %||% ""))
    if (any(vapply(.wf_llm_method_patterns, function(p) grepl(p, m_low, fixed = TRUE), logical(1)))) {
      hits <- c(hits, sprintf("step %d uses disallowed LLM method '%s'", i, as.character(st$method %||% "")))
    }
    if (is.list(st$parameters) && length(st$parameters) > 0L && !is.null(names(st$parameters))) {
      bad_p <- intersect(tolower(names(st$parameters)), .wf_llm_param_keys)
      if (length(bad_p) > 0L) {
        hits <- c(hits, sprintf("step %d contains disallowed LLM parameter(s): %s", i, paste(bad_p, collapse = ", ")))
      }
    }
  }
  unique(hits)
}

#' AM-AI-12: Summarize a frozen workflow plan with deterministic content hash
#'
#' @param plan Workflow plan list from [build_workflow_plan()] or [read_workflow_plan()].
#' @return Named list summarizing steps, methods, seeds, versions, `plan_hash`, and `has_llm_calls`.
ts_workflow_plan_summary <- function(plan) {
  if (!is.list(plan) || !identical(plan$schema, TS_WORKFLOW_PLAN_SCHEMA)) {
    stop("ts_workflow_plan_summary() : schema invalide (attendu : ", TS_WORKFLOW_PLAN_SCHEMA, ").",
         call. = FALSE)
  }
  steps <- plan$steps %||% list()
  methods <- unique(vapply(steps, function(st) as.character(st$method %||% "unknown"), character(1)))
  seeds <- unique(unlist(lapply(steps, function(st) {
    if (!is.null(st$seed) && !is.na(st$seed)) as.integer(st$seed) else NULL
  })))
  n_params <- sum(vapply(steps, function(st) length(st$parameters %||% list()), integer(1)))
  llm_hits <- .wf_detect_llm_violations(plan)

  list(
    schema = TS_WORKFLOW_PLAN_SCHEMA,
    plan_hash = .wf_canonical_hash(plan),
    domain = plan$domain %||% NULL,
    dataset_label = plan$dataset_label %||% NULL,
    created_utc = plan$created_utc %||% NULL,
    n_steps = as.integer(length(steps)),
    methods = methods,
    seeds = if (length(seeds)) as.integer(seeds) else integer(0),
    n_parameters_total = as.integer(n_params),
    versions = plan$versions %||% list(),
    has_llm_calls = length(llm_hits) > 0L,
    llm_violations = llm_hits
  )
}

#' AM-AI-12: Verify frozen-plan schema, checksums, no-LLM invariant, and hash stability
#'
#' @param plan Workflow plan list.
#' @param expected_hash Optional expected canonical hash (overrides `plan$checksum`).
#' @param strict_no_llm Logical; if `TRUE`, reject any step referencing LLM methods or API-key params.
#' @return Named list with `valid`, `frozen`, `plan_hash`, `no_llm_verified`,
#'   `checksum_match`, `errors`, `warnings`, and `n_steps`.
ts_verify_workflow_frozen <- function(plan, expected_hash = NULL, strict_no_llm = TRUE) {
  errors <- character(0)
  warnings <- character(0)

  if (!is.list(plan)) {
    return(list(
      valid = FALSE, frozen = FALSE, plan_hash = NA_character_,
      no_llm_verified = FALSE, checksum_match = NA,
      errors = "Plan must be a list.", warnings = warnings, n_steps = 0L
    ))
  }
  if (!identical(plan$schema, TS_WORKFLOW_PLAN_SCHEMA)) {
    errors <- c(errors, sprintf("Invalid schema '%s' (expected '%s').",
                                as.character(plan$schema %||% "NULL"), TS_WORKFLOW_PLAN_SCHEMA))
  }
  if (!is.list(plan$steps)) {
    errors <- c(errors, "Missing or invalid 'steps' field.")
    return(list(
      valid = FALSE, frozen = FALSE, plan_hash = NA_character_,
      no_llm_verified = FALSE, checksum_match = NA,
      errors = errors, warnings = warnings, n_steps = 0L
    ))
  }
  if (!is.null(plan$n_steps) && as.integer(plan$n_steps) != length(plan$steps)) {
    errors <- c(errors, sprintf("n_steps mismatch (%s vs %d actual steps).",
                                as.character(plan$n_steps), length(plan$steps)))
  }

  for (i in seq_along(plan$steps)) {
    st <- plan$steps[[i]]
    if (!is.list(st)) {
      errors <- c(errors, sprintf("Step %d is not a list.", i))
      next
    }
    if (is.null(st$analysis_id) || !nzchar(as.character(st$analysis_id)[1L])) {
      errors <- c(errors, sprintf("Step %d missing analysis_id.", i))
    }
    if (is.null(st$method) || !nzchar(as.character(st$method)[1L])) {
      errors <- c(errors, sprintf("Step %d missing method.", i))
    }
    if (!is.null(st$step_index) && as.integer(st$step_index) != i) {
      warnings <- c(warnings, sprintf("Step %d has non-contiguous step_index (%s).", i, as.character(st$step_index)))
    }
    if (!is.null(st$parameters) && !is.list(st$parameters)) {
      errors <- c(errors, sprintf("Step %d parameters must be a list.", i))
    }
  }

  llm_hits <- .wf_detect_llm_violations(plan)
  no_llm_ok <- length(llm_hits) == 0L
  if (!no_llm_ok) {
    if (isTRUE(strict_no_llm)) {
      errors <- c(errors, llm_hits)
    } else {
      warnings <- c(warnings, llm_hits)
    }
  }

  h1 <- .wf_canonical_hash(plan)
  h2 <- .wf_canonical_hash(.wf_canonical_payload(plan))
  if (!identical(h1, h2)) {
    errors <- c(errors, "Canonical hash instability detected across replay.")
  }

  exp_h <- expected_hash %||% plan$checksum %||% NULL
  checksum_match <- NA
  if (!is.null(exp_h) && length(exp_h) == 1L && !is.na(exp_h) && nzchar(as.character(exp_h))) {
    checksum_match <- identical(as.character(h1), as.character(exp_h))
    if (!isTRUE(checksum_match)) {
      errors <- c(errors, sprintf("Checksum mismatch: computed '%s' != expected '%s'.", h1, as.character(exp_h)))
    }
  }

  ok <- length(errors) == 0L
  list(
    valid = ok,
    frozen = ok && no_llm_ok && identical(h1, h2) && !identical(checksum_match, FALSE),
    plan_hash = h1,
    no_llm_verified = no_llm_ok,
    checksum_match = checksum_match,
    errors = unique(errors),
    warnings = unique(warnings),
    n_steps = as.integer(length(plan$steps))
  )
}

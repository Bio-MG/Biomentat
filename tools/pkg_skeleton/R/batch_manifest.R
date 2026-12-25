# ==============================================================================
# tools/pkg_skeleton/R/batch_manifest.R
# BK-13 : Declarative Pipeline Manifest Contract & Pure-R Batch Runner
# Schema : biomentat-batch/v1
# Invariant C2 : Pure R (ZERO shiny:: calls, ZERO set.seed(), ZERO new deps).
# Reuses existing tools/pkg_skeleton/R/ helpers where available.
# ==============================================================================

TS_BATCH_MANIFEST_SCHEMA <- "biomentat-batch/v1"

TS_BATCH_STEP_TYPES <- c(
  "preseq_power",
  "preseq_design_audit",
  "percentile_autoscale",
  "blend_summary",
  "attrition_summary",
  "repro_capsule"
)

#' Return the declarative schema descriptor for `biomentat-batch/v1`.
#'
#' @return Named list describing schema version, required fields, and step types.
ts_batch_manifest_schema <- function() {
  list(
    schema = TS_BATCH_MANIFEST_SCHEMA,
    required_top_level = c("schema", "run_id", "output_dir", "steps"),
    optional_top_level = c("description", "created_utc", "metadata"),
    step_types = TS_BATCH_STEP_TYPES,
    step_required_fields = c("id", "type"),
    step_params = list(
      preseq_power = c("modality (optional: bulk_nb|sc_pseudobulk|spatial_fov)", "n_range (optional)", "log2fc (optional)", "alpha (optional)"),
      preseq_design_audit = c("input_csv", "condition_col", "batch_col (optional)", "subject_col (optional)"),
      percentile_autoscale = c("input_csv", "low_q (optional, default 0.01)", "high_q (optional, default 0.99)", "markers (optional)"),
      blend_summary = c("channels (named numeric weights)", "input_csv (optional matrix CSV for PNG blend render)", "width (optional)", "height (optional)"),
      attrition_summary = c("stages (list of {label, count}) or input_csv (columns label,count)"),
      repro_capsule = c("tables (named list of CSV paths)", "db_name (optional, default study.duckdb)")
    )
  )
}

#' Safe relative/absolute path resolution rejecting `..` traversal.
#' @keywords internal
.ts_batch_has_traversal <- function(p) {
  if (!is.character(p) || length(p) != 1L || is.na(p) || !nzchar(trimws(p))) {
    return(TRUE)
  }
  parts <- strsplit(gsub("\\\\", "/", p), "/", fixed = TRUE)[[1L]]
  any(parts == "..")
}

#' Safe file path resolution relative to `base_dir`.
#' @keywords internal
.ts_batch_resolve_path <- function(p, base_dir = getwd()) {
  if (.ts_batch_has_traversal(p)) {
    stop(sprintf("Unsafe path rejected (empty or traversal): '%s'", as.character(p)), call. = FALSE)
  }
  is_abs <- grepl("^(/|[A-Za-z]:[/\\\\])", p)
  if (is_abs) normalizePath(p, mustWork = FALSE) else normalizePath(file.path(base_dir, p), mustWork = FALSE)
}

#' Read a CSV or TSV file into a data.frame.
#' @keywords internal
.ts_batch_read_table <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Input file not found: %s", path), call. = FALSE)
  }
  ext <- tolower(tools::file_ext(path))
  sep <- if (ext %in% c("tsv", "tab")) "\t" else ","
  utils::read.table(
    path,
    header = TRUE,
    sep = sep,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    quote = "\""
  )
}

#' Compute SHA-256 checksum of a file when digest/tools supports it.
#' @keywords internal
.ts_batch_sha256 <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(file = path, algo = "sha256"))
  }
  unname(tools::md5sum(path))[1L]
}

#' Validate a parsed batch manifest list.
#'
#' @param manifest Named list parsed from `biomentat_manifest.json`.
#' @return Named list `list(ok, errors, warnings, normalized)`.
ts_validate_batch_manifest <- function(manifest) {
  errors <- character(0)
  warnings <- character(0)

  if (!is.list(manifest)) {
    return(list(ok = FALSE, errors = "Manifest must be a JSON object / named R list.", warnings = warnings, normalized = NULL))
  }

  req <- c("schema", "run_id", "output_dir", "steps")
  missing_top <- setdiff(req, names(manifest))
  if (length(missing_top) > 0L) {
    errors <- c(errors, sprintf("Missing required top-level field(s): %s", paste(missing_top, collapse = ", ")))
  }

  schema_val <- if (!is.null(manifest$schema)) as.character(manifest$schema)[1L] else ""
  if (!identical(schema_val, TS_BATCH_MANIFEST_SCHEMA)) {
    errors <- c(errors, sprintf("Unsupported schema '%s' (expected '%s').", schema_val, TS_BATCH_MANIFEST_SCHEMA))
  }

  run_id <- if (!is.null(manifest$run_id)) trimws(as.character(manifest$run_id)[1L]) else ""
  if (!nzchar(run_id) || !grepl("^[A-Za-z0-9._-]+$", run_id)) {
    errors <- c(errors, "Field 'run_id' must be non-empty and match ^[A-Za-z0-9._-]+$.")
  }

  out_dir <- if (!is.null(manifest$output_dir)) as.character(manifest$output_dir)[1L] else ""
  if (.ts_batch_has_traversal(out_dir)) {
    errors <- c(errors, "Field 'output_dir' must be non-empty and must not contain '..'.")
  }

  steps <- manifest$steps
  if (!is.list(steps) || length(steps) == 0L) {
    errors <- c(errors, "Field 'steps' must be a non-empty array of step objects.")
  } else {
    seen_ids <- character(0)
    for (i in seq_along(steps)) {
      st <- steps[[i]]
      if (!is.list(st)) {
        errors <- c(errors, sprintf("Step %d must be an object.", i))
        next
      }
      sid <- if (!is.null(st$id)) trimws(as.character(st$id)[1L]) else ""
      stype <- if (!is.null(st$type)) trimws(as.character(st$type)[1L]) else ""
      if (!nzchar(sid) || !grepl("^[A-Za-z0-9._-]+$", sid)) {
        errors <- c(errors, sprintf("Step %d: 'id' must be non-empty and match ^[A-Za-z0-9._-]+$.", i))
      } else if (sid %in% seen_ids) {
        errors <- c(errors, sprintf("Step %d: duplicate step id '%s'.", i, sid))
      } else {
        seen_ids <- c(seen_ids, sid)
      }
      if (!stype %in% TS_BATCH_STEP_TYPES) {
        errors <- c(errors, sprintf("Step '%s': unsupported type '%s'. Allowed: %s",
                                    sid, stype, paste(TS_BATCH_STEP_TYPES, collapse = ", ")))
        next
      }
      params <- if (is.list(st$params)) st$params else list()
      if (stype == "preseq_design_audit") {
        if (is.null(params$input_csv) || .ts_batch_has_traversal(as.character(params$input_csv)[1L])) {
          errors <- c(errors, sprintf("Step '%s': preseq_design_audit requires safe 'params.input_csv'.", sid))
        }
        if (is.null(params$condition_col) || !nzchar(trimws(as.character(params$condition_col)[1L]))) {
          errors <- c(errors, sprintf("Step '%s': preseq_design_audit requires 'params.condition_col'.", sid))
        }
      } else if (stype == "percentile_autoscale") {
        if (is.null(params$input_csv) || .ts_batch_has_traversal(as.character(params$input_csv)[1L])) {
          errors <- c(errors, sprintf("Step '%s': percentile_autoscale requires safe 'params.input_csv'.", sid))
        }
        lq <- if (!is.null(params$low_q)) suppressWarnings(as.numeric(params$low_q)[1L]) else 0.01
        hq <- if (!is.null(params$high_q)) suppressWarnings(as.numeric(params$high_q)[1L]) else 0.99
        if (is.na(lq) || is.na(hq) || lq < 0 || hq > 1 || lq >= hq) {
          errors <- c(errors, sprintf("Step '%s': require 0 <= low_q < high_q <= 1.", sid))
        }
      } else if (stype == "blend_summary") {
        ch <- params$channels
        if (!is.list(ch) && !is.numeric(ch)) {
          errors <- c(errors, sprintf("Step '%s': blend_summary requires 'params.channels' (named numeric weights).", sid))
        } else if (length(ch) == 0L || is.null(names(ch))) {
          errors <- c(errors, sprintf("Step '%s': 'params.channels' must be non-empty and named.", sid))
        }
        if (!is.null(params$input_csv) && .ts_batch_has_traversal(as.character(params$input_csv)[1L])) {
          errors <- c(errors, sprintf("Step '%s': unsafe 'params.input_csv'.", sid))
        }
      } else if (stype == "attrition_summary") {
        has_stages <- is.list(params$stages) && length(params$stages) > 0L
        has_csv <- !is.null(params$input_csv) && !.ts_batch_has_traversal(as.character(params$input_csv)[1L])
        if (!has_stages && !has_csv) {
          errors <- c(errors, sprintf("Step '%s': attrition_summary requires 'params.stages' or safe 'params.input_csv'.", sid))
        }
      } else if (stype == "repro_capsule") {
        tbls <- params$tables
        if (!is.list(tbls) || length(tbls) == 0L || is.null(names(tbls))) {
          errors <- c(errors, sprintf("Step '%s': repro_capsule requires named 'params.tables' CSV paths.", sid))
        } else {
          for (tnm in names(tbls)) {
            if (.ts_batch_has_traversal(as.character(tbls[[tnm]])[1L])) {
              errors <- c(errors, sprintf("Step '%s': unsafe table path for '%s'.", sid, tnm))
            }
          }
        }
      }
    }
  }

  ok <- length(errors) == 0L
  normalized <- if (ok) {
    list(
      schema = TS_BATCH_MANIFEST_SCHEMA,
      run_id = run_id,
      description = if (!is.null(manifest$description)) as.character(manifest$description)[1L] else "",
      output_dir = out_dir,
      metadata = if (is.list(manifest$metadata)) manifest$metadata else list(),
      steps = lapply(steps, function(st) {
        list(
          id = trimws(as.character(st$id)[1L]),
          type = trimws(as.character(st$type)[1L]),
          enabled = if (is.null(st$enabled)) TRUE else isTRUE(st$enabled),
          params = if (is.list(st$params)) st$params else list()
        )
      })
    )
  } else {
    NULL
  }

  list(ok = ok, errors = errors, warnings = warnings, normalized = normalized)
}

#' Read and validate a `biomentat_manifest.json` file.
#'
#' @param path Path to JSON manifest file.
#' @return Named list `list(ok, errors, warnings, normalized, source_path)`.
ts_read_batch_manifest <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    return(list(
      ok = FALSE,
      errors = sprintf("Manifest file not found: %s", as.character(path)),
      warnings = character(0),
      normalized = NULL,
      source_path = as.character(path)
    ))
  }
  parsed <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) e
  )
  if (inherits(parsed, "error")) {
    return(list(
      ok = FALSE,
      errors = sprintf("Failed to parse JSON manifest: %s", conditionMessage(parsed)),
      warnings = character(0),
      normalized = NULL,
      source_path = normalizePath(path, mustWork = FALSE)
    ))
  }
  v <- ts_validate_batch_manifest(parsed)
  v$source_path <- normalizePath(path, mustWork = FALSE)
  v
}

#' Write a starter `biomentat_manifest.json` template.
#'
#' @param path Destination JSON path.
#' @param run_id Run identifier (default `"biomentat_batch_demo"`).
#' @param output_dir Output directory (default `"batch_out"`).
#' @return Invisibly returns `normalizePath(path, mustWork = FALSE)`.
ts_write_batch_manifest_template <- function(path,
                                             run_id = "biomentat_batch_demo",
                                             output_dir = "batch_out") {
  tmpl <- list(
    schema = TS_BATCH_MANIFEST_SCHEMA,
    run_id = run_id,
    description = "Biomentat declarative headless batch manifest (BK-13)",
    created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    output_dir = output_dir,
    steps = list(
      list(
        id = "power_bulk",
        type = "preseq_power",
        enabled = TRUE,
        params = list(modality = "bulk_nb", n_range = 2L:10L)
      ),
      list(
        id = "cohort_attrition",
        type = "attrition_summary",
        enabled = TRUE,
        params = list(
          stages = list(
            list(label = "Screened", count = 120L),
            list(label = "QC passed", count = 104L),
            list(label = "Analyzed", count = 96L)
          )
        )
      )
    )
  )
  parent <- dirname(path)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(tmpl, path, auto_unbox = TRUE, pretty = TRUE)
  invisible(normalizePath(path, mustWork = FALSE))
}

#' Execute a single validated batch step.
#' @keywords internal
.ts_batch_exec_step <- function(step, step_out_dir, base_dir, helper_dir) {
  if (!dir.exists(step_out_dir)) dir.create(step_out_dir, recursive = TRUE, showWarnings = FALSE)
  p <- step$params
  artifacts <- character(0)
  summary_obj <- list()

  if (step$type == "preseq_power") {
    if (!exists("preseq_power_curve", mode = "function")) {
      pf <- file.path(helper_dir, "preseq_clinic.R")
      if (file.exists(pf)) source(pf, local = FALSE)
    }
    modality <- if (!is.null(p$modality)) as.character(p$modality)[1L] else "bulk_nb"
    n_range <- if (!is.null(p$n_range)) as.integer(unlist(p$n_range)) else 2L:20L
    extra <- list()
    if (!is.null(p$log2fc)) extra$log2fc <- as.numeric(p$log2fc)[1L]
    if (!is.null(p$alpha)) extra$alpha <- as.numeric(p$alpha)[1L]
    if (!is.null(p$dispersion)) extra$dispersion <- as.numeric(p$dispersion)[1L]
    curve <- do.call(preseq_power_curve, c(list(modality = modality, n_range = n_range), extra))
    csv_path <- file.path(step_out_dir, paste0(step$id, "_power_curve.csv"))
    utils::write.csv(curve, csv_path, row.names = FALSE)
    artifacts <- c(artifacts, csv_path)
    min_n_80 <- curve$n_per_group[which(curve$power >= 0.80)[1L]]
    summary_obj <- list(
      modality = modality,
      rows = nrow(curve),
      min_n_80 = if (length(min_n_80) == 0L || is.na(min_n_80)) NULL else as.integer(min_n_80),
      max_power = round(max(curve$power, na.rm = TRUE), 4)
    )
  } else if (step$type == "preseq_design_audit") {
    if (!exists("preseq_audit_design_csv", mode = "function")) {
      pf <- file.path(helper_dir, "preseq_clinic.R")
      if (file.exists(pf)) source(pf, local = FALSE)
    }
    in_path <- .ts_batch_resolve_path(as.character(p$input_csv)[1L], base_dir)
    df <- .ts_batch_read_table(in_path)
    audit <- preseq_audit_design_csv(
      df,
      condition_col = as.character(p$condition_col)[1L],
      batch_col = if (!is.null(p$batch_col)) as.character(p$batch_col)[1L] else NULL,
      subject_col = if (!is.null(p$subject_col)) as.character(p$subject_col)[1L] else NULL
    )
    audit_json <- audit
    if (!is.null(audit_json$contingency) && inherits(audit_json$contingency, "table")) {
      ct <- audit_json$contingency
      audit_json$contingency <- as.data.frame(ct, stringsAsFactors = FALSE)
    }
    out_json <- file.path(step_out_dir, paste0(step$id, "_design_audit.json"))
    jsonlite::write_json(audit_json, out_json, auto_unbox = TRUE, pretty = TRUE)
    artifacts <- c(artifacts, out_json)
    summary_obj <- list(
      n_samples = nrow(df),
      status = if (!is.null(audit$status)) audit$status else "ok",
      score = if (!is.null(audit$score)) audit$score else NA_real_,
      n_checks = if (is.data.frame(audit$checks)) nrow(audit$checks) else 0L
    )
  } else if (step$type == "percentile_autoscale") {
    in_path <- .ts_batch_resolve_path(as.character(p$input_csv)[1L], base_dir)
    df <- .ts_batch_read_table(in_path)
    low_q <- if (!is.null(p$low_q)) as.numeric(p$low_q)[1L] else 0.01
    high_q <- if (!is.null(p$high_q)) as.numeric(p$high_q)[1L] else 0.99
    num_cols <- names(df)[vapply(df, is.numeric, logical(1L))]
    if (!is.null(p$markers)) {
      req_m <- as.character(unlist(p$markers))
      num_cols <- intersect(num_cols, req_m)
    }
    if (length(num_cols) == 0L) {
      stop("percentile_autoscale found no numeric marker columns.", call. = FALSE)
    }
    bounds <- lapply(num_cols, function(col) {
      vals <- df[[col]]
      vals <- vals[is.finite(vals)]
      if (length(vals) == 0L) {
        return(list(marker = col, min = NA_real_, max = NA_real_, n_finite = 0L))
      }
      qs <- stats::quantile(vals, probs = c(low_q, high_q), names = FALSE, type = 7)
      list(marker = col, min = unname(qs[1L]), max = unname(qs[2L]), n_finite = length(vals))
    })
    names(bounds) <- num_cols
    payload <- list(
      schema = "biomentat-autoscale/v1",
      low_q = low_q,
      high_q = high_q,
      source = basename(in_path),
      markers = bounds
    )
    out_json <- file.path(step_out_dir, paste0(step$id, "_autoscale.json"))
    jsonlite::write_json(payload, out_json, auto_unbox = TRUE, pretty = TRUE)
    artifacts <- c(artifacts, out_json)
    summary_obj <- list(n_markers = length(num_cols), low_q = low_q, high_q = high_q)
  } else if (step$type == "blend_summary") {
    weights <- unlist(p$channels)
    wnames <- names(weights)
    wvals <- as.numeric(weights)
    names(wvals) <- wnames
    wsum <- sum(abs(wvals), na.rm = TRUE)
    norm_w <- if (is.finite(wsum) && wsum > 0) wvals / wsum else wvals
    png_path <- NULL
    if (!is.null(p$input_csv)) {
      in_path <- .ts_batch_resolve_path(as.character(p$input_csv)[1L], base_dir)
      df <- .ts_batch_read_table(in_path)
      common <- intersect(wnames, names(df))
      if (length(common) == 0L) {
        stop("blend_summary found no matching channel columns in input_csv.", call. = FALSE)
      }
      mat <- as.matrix(df[, common, drop = FALSE])
      storage.mode(mat) <- "double"
      score <- as.numeric(mat %*% norm_w[common])
      w_px <- if (!is.null(p$width)) as.integer(p$width)[1L] else 640L
      h_px <- if (!is.null(p$height)) as.integer(p$height)[1L] else 400L
      png_path <- file.path(step_out_dir, paste0(step$id, "_blend.png"))
      grDevices::png(filename = png_path, width = w_px, height = h_px, res = 96)
      tryCatch({
        graphics::par(mar = c(4, 4, 3, 1))
        graphics::plot(
          seq_along(score), score, type = "l", lwd = 2, col = "#0ea5e9",
          xlab = "Observation index", ylab = "Blended intensity",
          main = sprintf("Blend Preview: %s", step$id)
        )
        graphics::grid(col = "#cbd5e1")
      }, finally = grDevices::dev.off())
      artifacts <- c(artifacts, png_path)
    }
    payload <- list(
      schema = "biomentat-blend/v1",
      raw_weights = as.list(wvals),
      normalized_weights = as.list(round(norm_w, 6)),
      rendered_png = if (is.null(png_path)) NULL else basename(png_path)
    )
    out_json <- file.path(step_out_dir, paste0(step$id, "_blend.json"))
    jsonlite::write_json(payload, out_json, auto_unbox = TRUE, pretty = TRUE)
    artifacts <- c(artifacts, out_json)
    summary_obj <- list(n_channels = length(wvals), rendered_png = !is.null(png_path))
  } else if (step$type == "attrition_summary") {
    if (!is.null(p$stages) && is.list(p$stages) && length(p$stages) > 0L) {
      labels <- vapply(p$stages, function(x) as.character(x$label)[1L], character(1L))
      counts <- vapply(p$stages, function(x) as.numeric(x$count)[1L], numeric(1L))
    } else {
      in_path <- .ts_batch_resolve_path(as.character(p$input_csv)[1L], base_dir)
      df <- .ts_batch_read_table(in_path)
      if (!all(c("label", "count") %in% names(df))) {
        stop("attrition_summary input_csv must contain columns 'label' and 'count'.", call. = FALSE)
      }
      labels <- as.character(df$label)
      counts <- as.numeric(df$count)
    }
    base_n <- counts[1L]
    dropped <- c(0, pmax(0, -diff(counts)))
    pct_ret <- if (is.finite(base_n) && base_n > 0) round(100 * counts / base_n, 2) else rep(NA_real_, length(counts))
    attr_df <- data.frame(
      stage = seq_along(labels),
      label = labels,
      retained = counts,
      dropped_from_prev = dropped,
      pct_retained = pct_ret,
      stringsAsFactors = FALSE
    )
    csv_path <- file.path(step_out_dir, paste0(step$id, "_attrition.csv"))
    json_path <- file.path(step_out_dir, paste0(step$id, "_attrition.json"))
    utils::write.csv(attr_df, csv_path, row.names = FALSE)
    jsonlite::write_json(attr_df, json_path, auto_unbox = TRUE, pretty = TRUE)
    artifacts <- c(artifacts, csv_path, json_path)
    summary_obj <- list(stages = nrow(attr_df), start_n = counts[1L], final_n = counts[length(counts)])
  } else if (step$type == "repro_capsule") {
    if (!exists("ts_build_study_lakehouse", mode = "function")) {
      rf <- file.path(helper_dir, "repro_capsule.R")
      if (file.exists(rf)) source(rf, local = FALSE)
    }
    tbls <- list()
    for (tnm in names(p$tables)) {
      tpath <- .ts_batch_resolve_path(as.character(p$tables[[tnm]])[1L], base_dir)
      tbls[[tnm]] <- .ts_batch_read_table(tpath)
    }
    db_name <- if (!is.null(p$db_name)) as.character(p$db_name)[1L] else "study.duckdb"
    cap <- ts_build_study_lakehouse(out_dir = step_out_dir, tables = tbls, db_name = db_name)
    artifacts <- c(artifacts, cap$db_path, cap$parquet_files)
    summary_obj <- list(tables = length(cap$table_names), db = basename(cap$db_path))
  }

  checksums <- lapply(artifacts, function(f) {
    list(file = basename(f), bytes = file.info(f)$size, sha256 = .ts_batch_sha256(f))
  })
  list(artifacts = artifacts, checksums = checksums, summary = summary_obj)
}

#' Run a declarative `biomentat-batch/v1` manifest headlessly.
#'
#' @param manifest_or_path Path to JSON manifest OR parsed manifest list.
#' @param out_dir Optional override for `manifest$output_dir`.
#' @param dry_run Logical; when `TRUE`, validates and returns plan without executing steps.
#' @param base_dir Directory for resolving relative input/output paths.
#' @param helper_dir Directory containing `tools/pkg_skeleton/R/` helpers.
#' @return Named list report (`ok`, `run_id`, `dry_run`, `output_dir`, `steps`, `report_path`).
ts_run_batch_manifest <- function(manifest_or_path,
                                  out_dir = NULL,
                                  dry_run = FALSE,
                                  base_dir = getwd(),
                                  helper_dir = file.path(getwd(), "tools", "pkg_skeleton", "R")) {
  val <- if (is.character(manifest_or_path)) {
    ts_read_batch_manifest(manifest_or_path)
  } else {
    ts_validate_batch_manifest(manifest_or_path)
  }
  if (!isTRUE(val$ok)) {
    return(list(
      ok = FALSE,
      errors = val$errors,
      run_id = NA_character_,
      dry_run = isTRUE(dry_run),
      output_dir = NA_character_,
      steps = list(),
      report_path = NA_character_
    ))
  }

  m <- val$normalized
  target_dir <- if (!is.null(out_dir) && nzchar(trimws(out_dir))) {
    .ts_batch_resolve_path(out_dir, base_dir)
  } else {
    .ts_batch_resolve_path(m$output_dir, base_dir)
  }

  step_reports <- vector("list", length(m$steps))
  overall_ok <- TRUE
  t_start <- proc.time()[["elapsed"]]

  if (isTRUE(dry_run)) {
    for (i in seq_along(m$steps)) {
      st <- m$steps[[i]]
      step_reports[[i]] <- list(
        id = st$id,
        type = st$type,
        status = if (isTRUE(st$enabled)) "planned" else "skipped",
        elapsed_sec = 0
      )
    }
    return(list(
      ok = TRUE,
      schema = TS_BATCH_MANIFEST_SCHEMA,
      run_id = m$run_id,
      dry_run = TRUE,
      output_dir = target_dir,
      elapsed_sec = round(proc.time()[["elapsed"]] - t_start, 4),
      steps = step_reports,
      report_path = NA_character_
    ))
  }

  if (!dir.exists(target_dir)) dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(m$steps)) {
    st <- m$steps[[i]]
    if (!isTRUE(st$enabled)) {
      step_reports[[i]] <- list(id = st$id, type = st$type, status = "skipped", elapsed_sec = 0)
      next
    }
    ts0 <- proc.time()[["elapsed"]]
    step_dir <- file.path(target_dir, st$id)
    res <- tryCatch(
      .ts_batch_exec_step(st, step_dir, base_dir = base_dir, helper_dir = helper_dir),
      error = function(e) e
    )
    elapsed <- round(proc.time()[["elapsed"]] - ts0, 4)
    if (inherits(res, "error")) {
      overall_ok <- FALSE
      step_reports[[i]] <- list(
        id = st$id,
        type = st$type,
        status = "error",
        elapsed_sec = elapsed,
        error = conditionMessage(res)
      )
    } else {
      step_reports[[i]] <- list(
        id = st$id,
        type = st$type,
        status = "ok",
        elapsed_sec = elapsed,
        summary = res$summary,
        artifacts = res$checksums
      )
    }
  }

  report <- list(
    ok = overall_ok,
    schema = TS_BATCH_MANIFEST_SCHEMA,
    run_id = m$run_id,
    dry_run = FALSE,
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    r_version = R.version.string,
    output_dir = target_dir,
    elapsed_sec = round(proc.time()[["elapsed"]] - t_start, 4),
    steps = step_reports
  )
  report_path <- file.path(target_dir, "batch_report.json")
  jsonlite::write_json(report, report_path, auto_unbox = TRUE, pretty = TRUE)
  report$report_path <- normalizePath(report_path, mustWork = FALSE)
  report
}

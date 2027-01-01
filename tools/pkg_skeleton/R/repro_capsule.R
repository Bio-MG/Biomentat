# ==============================================================================
# tools/pkg_skeleton/R/repro_capsule.R
# OUT-4 #20 + A-AI-04 (ClawBio Reproducibility Pack):
#   Zero-Copy Study Lakehouse (study.duckdb + Parquet) & ReproCapsule.zip
#   with standalone report.md, commands.sh, SHA256SUMS.txt, and verifier.
# Pure R (no Shiny calls, no set.seed()). Uses duckdb, nanoparquet, jsonlite, zip.
# ==============================================================================

.ts_capsule_stop <- function(msg) {
  errorCondition(msg, class = "repro_capsule_error")
}

.ts_capsule_confine_path <- function(path, allowed_roots = NULL, label = "path") {
  if (!is.character(path) || length(path) != 1L || !nzchar(trimws(path)))
    stop(.ts_capsule_stop(sprintf("%s must be a single non-empty path.", label)))
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path))
    stop(.ts_capsule_stop(sprintf("%s must not contain '..' path traversal segments.", label)))
  p_norm <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || !length(allowed_roots))
      stop(.ts_capsule_stop("allowed_roots must be a non-empty character vector when supplied."))
    roots <- vapply(allowed_roots, function(r) sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE)), character(1))
    cmp <- if (identical(.Platform$OS.type, "windows")) tolower else identity
    if (!any(vapply(cmp(roots), function(r) nzchar(r) && (identical(cmp(p_norm), r) || startsWith(cmp(p_norm), paste0(r, "/"))), logical(1))))
      stop(.ts_capsule_stop(sprintf("%s escapes allowed_roots confinement.", label)))
  }
  p_norm
}

.ts_capsule_md_escape <- function(x) {
  s <- as.character(x)
  s[is.na(s)] <- "NA"
  s <- gsub("[\r\n]+", " ", s)
  gsub("\\|", "\\\\|", s)
}

.ts_capsule_df_to_md <- function(df, max_rows = 5L, max_cols = 8L) {
  if (!is.data.frame(df) || nrow(df) == 0L || ncol(df) == 0L) {
    return("_Empty table._")
  }
  df_sub <- utils::head(df, as.integer(max_rows))
  if (ncol(df_sub) > as.integer(max_cols)) {
    df_sub <- df_sub[, seq_len(as.integer(max_cols)), drop = FALSE]
  }
  hdr <- paste0("| ", paste(.ts_capsule_md_escape(colnames(df_sub)), collapse = " | "), " |")
  sep <- paste0("| ", paste(rep("---", ncol(df_sub)), collapse = " | "), " |")
  rows <- vapply(seq_len(nrow(df_sub)), function(i) {
    vals <- vapply(seq_len(ncol(df_sub)), function(j) {
      .ts_capsule_md_escape(df_sub[i, j])
    }, character(1))
    paste0("| ", paste(vals, collapse = " | "), " |")
  }, character(1))
  c(hdr, sep, rows)
}

.ts_capsule_build_report_md <- function(prov, lh, tables = list()) {
  prov_fields <- c("timestamp_utc", "biomentat_version", "r_version",
                   "active_palette", "language", "active_bulk_de_method")
  prov_df <- data.frame(
    field = prov_fields,
    value = vapply(prov_fields, function(k) {
      val <- prov[[k]]
      if (is.null(val) || length(val) == 0L) "" else as.character(val)[1L]
    }, character(1)),
    stringsAsFactors = FALSE
  )

  lines <- c(
    "# Biomentat Reproducibility Pack (`biomentat-repro-capsule/v2`)",
    "",
    "Standalone zero-render summary (readable without Quarto/R).",
    "",
    "## Session Provenance",
    "",
    .ts_capsule_df_to_md(prov_df, max_rows = nrow(prov_df), max_cols = 2L),
    "",
    "## Exported Lakehouse Tables",
    ""
  )

  if (length(lh$table_names) > 0L) {
    inv_df <- data.frame(
      table = lh$table_names,
      n_rows = as.integer(lh$row_counts),
      parquet_file = paste0("data/", lh$table_names, ".parquet"),
      stringsAsFactors = FALSE
    )
    lines <- c(lines, .ts_capsule_df_to_md(inv_df, max_rows = nrow(inv_df), max_cols = 3L), "")

    # Previews (up to 5 rows per exported table)
    raw_names <- names(tables)
    if (is.null(raw_names)) raw_names <- paste0("table_", seq_along(tables))
    used_names <- character(0)
    for (i in seq_along(tables)) {
      obj <- tables[[i]]
      if (is.null(obj)) next
      df <- tryCatch(as.data.frame(obj, stringsAsFactors = FALSE, check.names = FALSE),
                     error = function(e) NULL)
      if (is.null(df) || nrow(df) == 0L || ncol(df) == 0L) next
      nm <- tolower(gsub("[^A-Za-z0-9_]+", "_", raw_names[i]))
      nm <- gsub("^_+|_+$", "", nm)
      if (!nzchar(nm)) nm <- sprintf("table_%d", i)
      if (grepl("^[0-9]", nm)) nm <- paste0("t_", nm)
      nm <- make.unique(c(used_names, nm), sep = "_")[length(used_names) + 1L]
      used_names <- c(used_names, nm)
      lines <- c(
        lines,
        sprintf("### Preview: `%s` (%d rows)", nm, nrow(df)),
        "",
        .ts_capsule_df_to_md(df, max_rows = 5L, max_cols = 8L),
        ""
      )
    }
  } else {
    lines <- c(lines, "_No analysis tables exported._", "")
  }

  lines <- c(
    lines,
    "## Verification & Replay",
    "",
    "```bash",
    "# 1. Verify SHA-256 checksums + replay script",
    "bash commands.sh",
    "",
    "# Or verify checksums directly:",
    "sha256sum -c SHA256SUMS.txt",
    "```",
    "",
    "From R (cross-platform offline verifier): `ts_verify_repro_capsule('ReproCapsule.zip')`."
  )
  lines
}

.ts_capsule_build_commands_sh <- function(table_names = character(0)) {
  c(
    "#!/usr/bin/env bash",
    "# Biomentat Reproducibility Pack (A-AI-04 / ClawBio-grade replay & checksum script)",
    "set -euo pipefail",
    "",
    "echo '[1/3] Verifying SHA-256 integrity manifest (SHA256SUMS.txt)...'",
    "if command -v sha256sum >/dev/null 2>&1; then",
    "  sha256sum -c SHA256SUMS.txt",
    "elif command -v shasum >/dev/null 2>&1; then",
    "  shasum -a 256 -c SHA256SUMS.txt",
    "else",
    "  echo 'WARNING: neither sha256sum nor shasum found on PATH; use ts_verify_repro_capsule() in R.' >&2",
    "fi",
    "",
    "echo '[2/3] Replaying reproducible_session.R...'",
    "if command -v Rscript >/dev/null 2>&1; then",
    "  Rscript --vanilla reproducible_session.R",
    "else",
    "  echo 'ERROR: Rscript not found on PATH.' >&2",
    "  exit 127",
    "fi",
    "",
    "echo '[3/3] Rendering verification report (optional Quarto)...'",
    "if command -v quarto >/dev/null 2>&1; then",
    "  quarto render report.qmd",
    "else",
    "  echo 'Quarto not installed; standalone summary is available in report.md.'",
    "fi",
    sprintf("echo 'Done. Exported lakehouse tables: %d.'", length(table_names))
  )
}

#' Build a local Study Lakehouse (`study.duckdb` + `data/*.parquet`).
#'
#' @param out_dir Directory where `study.duckdb` and `data/` will be written.
#' @param tables Named list of non-empty data.frames.
#' @param provenance Optional named list stored in `session_provenance`.
#' @param db_name DuckDB filename (default `"study.duckdb"`).
#' @param allowed_roots Optional character vector of permitted parent directories
#'   (strict path-confinement guard).
#' @return Named list with `db_path`, `parquet_files`, `table_names`, `row_counts`.
ts_build_study_lakehouse <- function(out_dir,
                                     tables = list(),
                                     provenance = NULL,
                                     db_name = "study.duckdb",
                                     allowed_roots = NULL) {
  if (!requireNamespace("duckdb", quietly = TRUE) || !requireNamespace("DBI", quietly = TRUE)) {
    stop(.ts_capsule_stop("duckdb and DBI are required for ts_build_study_lakehouse()."))
  }
  if (!requireNamespace("nanoparquet", quietly = TRUE)) {
    stop(.ts_capsule_stop("nanoparquet is required for ts_build_study_lakehouse()."))
  }
  out_dir <- .ts_capsule_confine_path(out_dir, allowed_roots = allowed_roots, label = "out_dir")
  if (!is.character(db_name) || length(db_name) != 1L || !nzchar(db_name) ||
      grepl("[/\\\\]|\\.\\.", db_name)) {
    stop(.ts_capsule_stop("db_name must be a single safe filename without path separators."))
  }
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  data_dir <- file.path(out_dir, "data")
  if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

  db_path <- file.path(out_dir, db_name)
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = db_path)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  parquet_files <- character(0)
  table_names <- character(0)
  row_counts <- integer(0)

  raw_names <- names(tables)
  if (length(tables) > 0L) {
    if (is.null(raw_names)) raw_names <- paste0("table_", seq_along(tables))
    used_names <- character(0)
    for (i in seq_along(tables)) {
      obj <- tables[[i]]
      if (is.null(obj)) next
      df <- tryCatch(as.data.frame(obj, stringsAsFactors = FALSE, check.names = FALSE),
                     error = function(e) NULL)
      if (is.null(df) || nrow(df) == 0L || ncol(df) == 0L) next

      nm <- tolower(gsub("[^A-Za-z0-9_]+", "_", raw_names[i]))
      nm <- gsub("^_+|_+$", "", nm)
      if (!nzchar(nm)) nm <- sprintf("table_%d", i)
      if (grepl("^[0-9]", nm)) nm <- paste0("t_", nm)
      nm <- make.unique(c(used_names, nm), sep = "_")[length(used_names) + 1L]
      used_names <- c(used_names, nm)

      pq_path <- file.path(data_dir, paste0(nm, ".parquet"))
      nanoparquet::write_parquet(df, pq_path)
      DBI::dbWriteTable(con, nm, df, overwrite = TRUE)

      parquet_files <- c(parquet_files, pq_path)
      table_names <- c(table_names, nm)
      row_counts <- c(row_counts, nrow(df))
    }
    names(row_counts) <- table_names
  }

  prov <- provenance %||% list(
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    biomentat_version = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.5",
    r_version = R.version.string
  )
  prov_fields <- c("timestamp_utc", "biomentat_version", "r_version",
                   "active_palette", "language", "active_bulk_de_method")
  prov_vals <- vapply(prov_fields, function(k) {
    val <- prov[[k]]
    if (is.null(val)) "" else as.character(val)[1L]
  }, character(1))
  prov_df <- data.frame(field = prov_fields, value = prov_vals, stringsAsFactors = FALSE)
  DBI::dbWriteTable(con, "session_provenance", prov_df, overwrite = TRUE)

  list(
    db_path       = normalizePath(db_path, mustWork = FALSE),
    parquet_files = normalizePath(parquet_files, mustWork = FALSE),
    table_names   = table_names,
    row_counts    = row_counts
  )
}

#' Extract `renv_slice.json` for core delivery, scientific, and loaded packages (REP-02).
#' @keywords internal
.ts_capsule_renv_slice <- function(renv_lock_path = NULL) {
  core_pkgs <- c(
    "openxlsx", "duckdb", "nanoparquet", "ggplot2", "ggiraph",
    "rmarkdown", "jsonlite", "shiny", "zip",
    "DESeq2", "edgeR", "limma", "Seurat", "SeuratObject",
    "clusterProfiler", "fgsea", "glmnet", "survival",
    "miloR", "WGCNA", "BPCells", "SingleR", "CellChat", "harmony"
  )
  loaded_pkgs <- tryCatch(sort(unique(loadedNamespaces())), error = function(e) character(0))
  base_pkgs <- c("base", "compiler", "datasets", "graphics", "grDevices",
                 "grid", "methods", "parallel", "splines", "stats",
                 "stats4", "tcltk", "tools", "utils")
  all_pkgs <- sort(unique(c(core_pkgs, setdiff(loaded_pkgs, base_pkgs))))
  lock_pkgs <- list()
  if (!is.null(renv_lock_path) && file.exists(renv_lock_path) &&
      requireNamespace("jsonlite", quietly = TRUE)) {
    lock <- tryCatch(jsonlite::fromJSON(renv_lock_path, simplifyVector = FALSE),
                     error = function(e) NULL)
    if (is.list(lock) && is.list(lock$Packages)) lock_pkgs <- lock$Packages
  }
  versions <- vapply(all_pkgs, function(p) {
    if (is.list(lock_pkgs[[p]]) && !is.null(lock_pkgs[[p]]$Version)) {
      as.character(lock_pkgs[[p]]$Version)[1L]
    } else {
      NA_character_
    }
  }, character(1L))
  missing_pkgs <- all_pkgs[is.na(versions)]
  if (length(missing_pkgs) > 0L) {
    has_pkg <- vapply(missing_pkgs, requireNamespace, logical(1L), quietly = TRUE)
    present <- missing_pkgs[has_pkg]
    if (length(present) > 0L) {
      versions[present] <- vapply(present, function(p) {
        as.character(utils::packageVersion(p))
      }, character(1L))
    }
  }
  # Keep NA only for core packages (explicitly report missing); drop unloaded non-core NAs
  keep <- (!is.na(versions)) | (all_pkgs %in% core_pkgs)
  list(
    r_version = R.version.string,
    packages = as.list(versions[keep])
  )
}

#' Compute SHA-256 hex digest of a file (reuse helper if available).
#' @keywords internal
.ts_capsule_sha256_file <- function(path) {
  if (exists(".ts_s1_sha256_file", mode = "function")) {
    return(.ts_s1_sha256_file(path))
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    return(unname(digest::digest(file = path, algo = "sha256", serialize = FALSE)))
  }
  paste0("md5:", unname(tools::md5sum(path)))
}

#' Export a deterministic `ReproCapsule.zip` containing `study.duckdb`,
#' `data/*.parquet`, `report.qmd`, `report.md`, `commands.sh`,
#' `reproducible_session.R`, `provenance.json`, `renv_slice.json`,
#' `agent_audit.jsonl`, and `SHA256SUMS.txt` (OUT-4 #20 + A-AI-04).
#'
#' @param zip_path Destination `.zip` file path.
#' @param tables Named list of data.frames.
#' @param global_data Optional ReactiveValues or plain list for provenance/script.
#' @param provenance Optional provenance list.
#' @param r_script Optional reproducible R script string.
#' @param r_history Optional `ts_r_command_history` object (A-PM-18; exported as `Rhistory.R`).
#' @param audit_log_path Optional path to an existing `agent_audit.jsonl`.
#' @param renv_lock_path Optional path to `renv.lock`.
#' @param allowed_roots Optional character vector of permitted destination parent
#'   directories (strict path-confinement guard).
#' @return Invisible list with `zip_path`, `files`, `sha256_manifest`, `table_names`.
ts_export_repro_capsule <- function(zip_path,
                                    tables = list(),
                                    global_data = NULL,
                                    provenance = NULL,
                                    r_script = NULL,
                                    r_history = NULL,
                                    audit_log_path = NULL,
                                    renv_lock_path = NULL,
                                    allowed_roots = NULL) {
  if (!requireNamespace("zip", quietly = TRUE)) {
    stop(.ts_capsule_stop("zip package is required for ts_export_repro_capsule()."))
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(.ts_capsule_stop("jsonlite package is required for ts_export_repro_capsule()."))
  }
  zip_abs <- .ts_capsule_confine_path(zip_path, allowed_roots = allowed_roots, label = "zip_path")

  parent <- dirname(zip_abs)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)

  stage_dir <- tempfile("biomentat_repro_capsule_")
  dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(stage_dir, recursive = TRUE), add = TRUE)

  prov <- provenance %||% (
    if (exists("ts_collect_session_provenance", mode = "function")) {
      ts_collect_session_provenance(global_data)
    } else {
      list(
        timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
        biomentat_version = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.5",
        r_version = R.version.string,
        active_palette = "default",
        language = "en"
      )
    }
  )

  # 1. study.duckdb + data/*.parquet
  lh <- ts_build_study_lakehouse(stage_dir, tables = tables, provenance = prov)

  # 2. report.qmd (REP-02: provenance table, session summary & result previews)
  qmd_lines <- c(
    "---",
    "title: \"Biomentat ReproCapsule Verification Report\"",
    "format: html",
    "execute:",
    "  echo: true",
    "---",
    "",
    "## Session Provenance",
    "",
    "```{r}",
    "con <- DBI::dbConnect(duckdb::duckdb(), dbdir = 'study.duckdb', read_only = TRUE)",
    "on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)",
    "prov <- DBI::dbReadTable(con, 'session_provenance')",
    "knitr::kable(prov)",
    "```",
    "",
    "## Exported Tables Summary",
    "",
    "```{r}",
    "tbls <- setdiff(DBI::dbListTables(con), 'session_provenance')",
    "if (length(tbls) > 0L) {",
    "  info <- data.frame(",
    "    table = tbls,",
    "    n_rows = vapply(tbls, function(t) DBI::dbGetQuery(con, sprintf('SELECT COUNT(*) AS n FROM \"%s\"', t))$n[1L], integer(1L)),",
    "    stringsAsFactors = FALSE",
    "  )",
    "  knitr::kable(info)",
    "} else {",
    "  cat('No analysis tables exported.\\n')",
    "}",
    "```",
    "",
    "## Result Previews (first 10 rows per table)",
    "",
    "```{r}",
    "for (t in tbls) {",
    "  cat('\\n### ', t, '\\n', sep = '')",
    "  df <- DBI::dbGetQuery(con, sprintf('SELECT * FROM \"%s\" LIMIT 10', t))",
    "  print(knitr::kable(df))",
    "}",
    "```",
    "",
    "## Parquet Files",
    "",
    "```{r}",
    "list.files('data', pattern = '\\\\.parquet$', full.names = TRUE)",
    "```"
  )
  writeLines(qmd_lines, file.path(stage_dir, "report.qmd"), useBytes = TRUE)

  # 2b. report.md (A-AI-04 ClawBio standalone Markdown summary — zero-render)
  md_lines <- .ts_capsule_build_report_md(prov = prov, lh = lh, tables = tables)
  writeBin(charToRaw(paste0(paste(md_lines, collapse = "\n"), "\n")),
           file.path(stage_dir, "report.md"))

  # 3. reproducible_session.R
  script_txt <- r_script %||% (
    if (exists("ts_generate_live_r_script", mode = "function")) {
      ts_generate_live_r_script(global_data)
    } else {
      "# Biomentat ReproCapsule script\n"
    }
  )
  writeLines(as.character(script_txt), file.path(stage_dir, "reproducible_session.R"), useBytes = TRUE)

  # 3b. commands.sh (A-AI-04 ClawBio POSIX verification & replay script, LF endings)
  sh_lines <- .ts_capsule_build_commands_sh(table_names = lh$table_names)
  writeBin(charToRaw(paste0(paste(sh_lines, collapse = "\n"), "\n")),
           file.path(stage_dir, "commands.sh"))

  # 3c. Rhistory.R (A-PM-18 MetaboAnalyst-style ordered R command history script)
  if (exists("ts_r_history_render_script", mode = "function")) {
    hist_obj <- if (inherits(r_history, "ts_r_command_history")) {
      r_history
    } else if (exists("ts_r_history_from_session", mode = "function")) {
      tryCatch(ts_r_history_from_session(global_data), error = function(e) NULL)
    } else {
      NULL
    }
    if (!is.null(hist_obj)) {
      rh_txt <- tryCatch(ts_r_history_render_script(hist_obj), error = function(e) NULL)
      if (!is.null(rh_txt)) {
        writeBin(charToRaw(paste0(rh_txt, "\n")), file.path(stage_dir, "Rhistory.R"))
      }
    }
  }

  # 4. provenance.json
  writeLines(jsonlite::toJSON(prov, auto_unbox = TRUE, pretty = TRUE),
             file.path(stage_dir, "provenance.json"), useBytes = TRUE)

  # 5. renv_slice.json
  if (is.null(renv_lock_path)) {
    cand_lock <- file.path(getwd(), "renv.lock")
    if (file.exists(cand_lock)) renv_lock_path <- cand_lock
  }
  rslice <- .ts_capsule_renv_slice(renv_lock_path)
  writeLines(jsonlite::toJSON(rslice, auto_unbox = TRUE, pretty = TRUE),
             file.path(stage_dir, "renv_slice.json"), useBytes = TRUE)

  # 6. agent_audit.jsonl
  audit_dest <- file.path(stage_dir, "agent_audit.jsonl")
  if (!is.null(audit_log_path) && is.character(audit_log_path) &&
      length(audit_log_path) == 1L && file.exists(audit_log_path)) {
    file.copy(audit_log_path, audit_dest, overwrite = TRUE)
  } else {
    evt <- list(
      timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      event = "repro_capsule_created",
      tables = as.list(lh$table_names)
    )
    writeLines(jsonlite::toJSON(evt, auto_unbox = TRUE), audit_dest, useBytes = TRUE)
  }

  # 7. SHA256SUMS.txt (sorted relative paths, excluding SHA256SUMS.txt)
  all_rel <- sort(list.files(stage_dir, recursive = TRUE, all.files = FALSE))
  all_rel <- all_rel[all_rel != "SHA256SUMS.txt"]
  hashes <- vapply(file.path(stage_dir, all_rel), .ts_capsule_sha256_file, character(1))
  manifest_lines <- sprintf("%s  %s", unname(hashes), all_rel)
  writeLines(manifest_lines, file.path(stage_dir, "SHA256SUMS.txt"), useBytes = TRUE)

  top_entries <- list.files(stage_dir, full.names = TRUE, all.files = FALSE)
  if (file.exists(zip_abs)) unlink(zip_abs)
  zip::zipr(zipfile = zip_abs, files = top_entries, mode = "cherry-pick")

  invisible(list(
    zip_path        = zip_abs,
    files           = c(all_rel, "SHA256SUMS.txt"),
    sha256_manifest = manifest_lines,
    table_names     = lh$table_names
  ))
}

#' Verify a `ReproCapsule.zip` archive offline against its `SHA256SUMS.txt` (A-AI-04)
#'
#' Checks archive path confinement, refuses zip-slip entries (`..` or absolute
#' paths), confirms required Reproducibility Pack files exist (`report.md`,
#' `commands.sh`, `reproducible_session.R`, `provenance.json`, `SHA256SUMS.txt`),
#' and verifies every SHA-256 checksum listed in `SHA256SUMS.txt`.
#'
#' @param zip_path Path to a `.zip` file produced by [ts_export_repro_capsule()].
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Named list with `ok`, `zip_path`, `n_verified`, `missing_required`,
#'   `missing_files`, `mismatches`, and `errors`.
ts_verify_repro_capsule <- function(zip_path, allowed_roots = NULL) {
  if (!requireNamespace("zip", quietly = TRUE)) {
    stop(.ts_capsule_stop("zip package is required for ts_verify_repro_capsule()."))
  }
  zip_abs <- .ts_capsule_confine_path(zip_path, allowed_roots = allowed_roots, label = "zip_path")
  if (!file.exists(zip_abs)) {
    stop(.ts_capsule_stop(sprintf("ReproCapsule archive not found: %s", zip_abs)))
  }

  entries <- tryCatch(zip::zip_list(zip_abs)$filename, error = function(e) NULL)
  if (is.null(entries) || length(entries) == 0L) {
    stop(.ts_capsule_stop("ReproCapsule archive is unreadable or empty."))
  }
  unsafe <- entries[grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)|^[/\\\\]|^[A-Za-z]:", entries)]
  if (length(unsafe) > 0L) {
    stop(.ts_capsule_stop(sprintf(
      "Refusing archive with unsafe path entries (zip-slip): %s",
      paste(utils::head(unsafe, 5L), collapse = ", ")
    )))
  }

  tmp_dir <- tempfile("biomentat_repro_verify_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
  zip::unzip(zip_abs, exdir = tmp_dir)

  req_files <- c("SHA256SUMS.txt", "report.md", "commands.sh",
                 "reproducible_session.R", "provenance.json")
  missing_req <- req_files[!file.exists(file.path(tmp_dir, req_files))]

  missing_files <- character(0)
  mismatches <- character(0)
  errors <- character(0)
  n_verified <- 0L

  sums_path <- file.path(tmp_dir, "SHA256SUMS.txt")
  if (!file.exists(sums_path)) {
    errors <- c(errors, "SHA256SUMS.txt is missing from archive.")
  } else {
    sums <- readLines(sums_path, warn = FALSE)
    sums <- sums[nzchar(trimws(sums))]
    for (line in sums) {
      parts <- strsplit(line, "  ", fixed = TRUE)[[1L]]
      if (length(parts) != 2L || !nzchar(parts[1L]) || !nzchar(parts[2L])) {
        errors <- c(errors, sprintf("Malformed SHA256SUMS line: %s", line))
        next
      }
      rel <- parts[2L]
      if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)|^[/\\\\]|^[A-Za-z]:", rel)) {
        errors <- c(errors, sprintf("Unsafe relative path in SHA256SUMS.txt: %s", rel))
        next
      }
      f_abs <- file.path(tmp_dir, rel)
      if (!file.exists(f_abs)) {
        missing_files <- c(missing_files, rel)
        next
      }
      actual <- unname(.ts_capsule_sha256_file(f_abs))
      if (!identical(actual, parts[1L])) {
        mismatches <- c(mismatches, rel)
      } else {
        n_verified <- n_verified + 1L
      }
    }
  }

  ok <- (length(missing_req) == 0L) && (length(missing_files) == 0L) &&
    (length(mismatches) == 0L) && (length(errors) == 0L) && (n_verified > 0L)

  list(
    ok               = ok,
    zip_path         = zip_abs,
    n_verified       = as.integer(n_verified),
    missing_required = missing_req,
    missing_files    = missing_files,
    mismatches       = mismatches,
    errors           = errors
  )
}

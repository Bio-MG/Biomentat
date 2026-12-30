# ==============================================================================
# tools/pkg_skeleton/R/repro_capsule.R
# OUT-4 #20 : Zero-Copy Study Lakehouse (study.duckdb + Parquet) & ReproCapsule.zip
# Pure R (no Shiny calls, no set.seed()). Uses duckdb, nanoparquet, jsonlite, zip.
# ==============================================================================

#' Build a local Study Lakehouse (`study.duckdb` + `data/*.parquet`).
#'
#' @param out_dir Directory where `study.duckdb` and `data/` will be written.
#' @param tables Named list of non-empty data.frames.
#' @param provenance Optional named list stored in `session_provenance`.
#' @param db_name DuckDB filename (default `"study.duckdb"`).
#' @return Named list with `db_path`, `parquet_files`, `table_names`, `row_counts`.
ts_build_study_lakehouse <- function(out_dir,
                                     tables = list(),
                                     provenance = NULL,
                                     db_name = "study.duckdb") {
  if (!requireNamespace("duckdb", quietly = TRUE) || !requireNamespace("DBI", quietly = TRUE)) {
    stop("duckdb and DBI are required for ts_build_study_lakehouse().", call. = FALSE)
  }
  if (!requireNamespace("nanoparquet", quietly = TRUE)) {
    stop("nanoparquet is required for ts_build_study_lakehouse().", call. = FALSE)
  }
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  data_dir <- file.path(out_dir, "data")
  if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

  db_path <- file.path(out_dir, db_name)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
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
#' `data/*.parquet`, `report.qmd`, `reproducible_session.R`, `provenance.json`,
#' `renv_slice.json`, `agent_audit.jsonl`, and `SHA256SUMS.txt`.
#'
#' @param zip_path Destination `.zip` file path.
#' @param tables Named list of data.frames.
#' @param global_data Optional ReactiveValues or plain list for provenance/script.
#' @param provenance Optional provenance list.
#' @param r_script Optional reproducible R script string.
#' @param audit_log_path Optional path to an existing `agent_audit.jsonl`.
#' @param renv_lock_path Optional path to `renv.lock`.
#' @return Invisible list with `zip_path`, `files`, `sha256_manifest`, `table_names`.
ts_export_repro_capsule <- function(zip_path,
                                    tables = list(),
                                    global_data = NULL,
                                    provenance = NULL,
                                    r_script = NULL,
                                    audit_log_path = NULL,
                                    renv_lock_path = NULL) {
  if (!requireNamespace("zip", quietly = TRUE)) {
    stop("zip package is required for ts_export_repro_capsule().", call. = FALSE)
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("jsonlite package is required for ts_export_repro_capsule().", call. = FALSE)
  }
  if (!is.character(zip_path) || length(zip_path) != 1L || !nzchar(zip_path)) {
    stop("zip_path must be a single non-empty path.", call. = FALSE)
  }

  parent <- dirname(zip_path)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  zip_abs <- normalizePath(zip_path, mustWork = FALSE)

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

  # 3. reproducible_session.R
  script_txt <- r_script %||% (
    if (exists("ts_generate_live_r_script", mode = "function")) {
      ts_generate_live_r_script(global_data)
    } else {
      "# Biomentat ReproCapsule script\n"
    }
  )
  writeLines(as.character(script_txt), file.path(stage_dir, "reproducible_session.R"), useBytes = TRUE)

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

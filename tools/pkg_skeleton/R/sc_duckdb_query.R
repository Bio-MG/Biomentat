# =============================================================================
# tools/pkg_skeleton/R/sc_duckdb_query.R — F-07 DuckDB 2.0.1 & Lazy AnnData
# =============================================================================
# Pure R functions (zero Shiny dependency) for column-pruned, disk-backed
# Parquet SQL queries via DuckDB 2.0.1 and lazy backed .h5ad / .zarr inspection
# via anndataR 1.4.0.
# =============================================================================

#' Check whether DuckDB and DBI are available
#'
#' @return Logical scalar.
ts_duckdb_available <- function() {
  requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("DBI", quietly = TRUE)
}

.ts_duckdb_quote_ident <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop("Identifiant SQL invalide.", call. = FALSE)
  }
  paste0('"', gsub('"', '""', x, fixed = TRUE), '"')
}

.ts_duckdb_quote_str <- function(x) {
  if (is.na(x)) return("NULL")
  paste0("'", gsub("'", "''", as.character(x), fixed = TRUE), "'")
}

.ts_duckdb_norm_path <- function(path) {
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

.ts_duckdb_describe_parquet <- function(con, pq_path) {
  sql <- sprintf("DESCRIBE SELECT * FROM read_parquet(%s)", .ts_duckdb_quote_str(pq_path))
  desc <- DBI::dbGetQuery(con, sql)
  as.data.frame(desc, stringsAsFactors = FALSE)
}

#' Query a Parquet file on disk using DuckDB column pruning and SQL pushdown
#'
#' @param parquet_path Path to a `.parquet` file.
#' @param columns Optional character vector of column names to project (`NULL` = all).
#' @param where_col Optional column name to filter on.
#' @param where_values Optional vector of allowed values for `where_col`.
#' @param group_by Optional column name to aggregate counts (`COUNT(*) AS n_cells`).
#' @param limit Optional positive integer row limit.
#' @return A `data.frame` of query results.
ts_duckdb_query_parquet <- function(parquet_path,
                                    columns = NULL,
                                    where_col = NULL,
                                    where_values = NULL,
                                    group_by = NULL,
                                    limit = NULL) {
  if (!is.character(parquet_path) || length(parquet_path) != 1L ||
      !nzchar(parquet_path) || !file.exists(parquet_path)) {
    stop(sprintf("Fichier Parquet introuvable : %s", as.character(parquet_path)[1L]), call. = FALSE)
  }
  if (!ts_duckdb_available()) {
    stop("Les paquets 'duckdb' et 'DBI' sont requis pour la requete disque.", call. = FALSE)
  }

  pq_norm <- .ts_duckdb_norm_path(parquet_path)
  con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  desc <- .ts_duckdb_describe_parquet(con, pq_norm)
  avail_cols <- as.character(desc$column_name)

  where_sql <- ""
  if (!is.null(where_col) && nzchar(where_col)) {
    if (!(where_col %in% avail_cols)) {
      stop(sprintf("Colonne WHERE introuvable dans Parquet : '%s'.", where_col), call. = FALSE)
    }
    if (!is.null(where_values) && length(where_values) > 0L) {
      vals <- as.character(where_values)
      vals <- vals[!is.na(vals)]
      if (length(vals) > 0L) {
        in_list <- paste(vapply(vals, .ts_duckdb_quote_str, character(1L)), collapse = ", ")
        where_sql <- sprintf(" WHERE CAST(%s AS VARCHAR) IN (%s)",
                             .ts_duckdb_quote_ident(where_col), in_list)
      }
    }
  }

  if (!is.null(group_by) && nzchar(group_by)) {
    if (!(group_by %in% avail_cols)) {
      stop(sprintf("Colonne GROUP BY introuvable dans Parquet : '%s'.", group_by), call. = FALSE)
    }
    g_ident <- .ts_duckdb_quote_ident(group_by)
    select_sql <- sprintf("SELECT %s, COUNT(*) AS n_cells FROM read_parquet(%s)%s GROUP BY %s ORDER BY n_cells DESC",
                          g_ident, .ts_duckdb_quote_str(pq_norm), where_sql, g_ident)
  } else {
    sel_cols <- if (is.null(columns) || length(columns) == 0L) {
      avail_cols
    } else {
      bad <- setdiff(as.character(columns), avail_cols)
      if (length(bad) > 0L) {
        stop(sprintf("Colonne(s) introuvable(s) dans Parquet : %s", paste(bad, collapse = ", ")),
             call. = FALSE)
      }
      unique(as.character(columns))
    }
    proj <- paste(vapply(sel_cols, .ts_duckdb_quote_ident, character(1L)), collapse = ", ")
    select_sql <- sprintf("SELECT %s FROM read_parquet(%s)%s",
                          proj, .ts_duckdb_quote_str(pq_norm), where_sql)
  }

  if (!is.null(limit)) {
    lim <- suppressWarnings(as.integer(limit[1L]))
    if (is.na(lim) || lim < 1L) {
      stop("Le parametre 'limit' doit etre un entier positif.", call. = FALSE)
    }
    select_sql <- paste0(select_sql, sprintf(" LIMIT %d", lim))
  }

  res <- DBI::dbGetQuery(con, select_sql)
  as.data.frame(res, stringsAsFactors = FALSE)
}

#' Summarize cell metadata (obs) on disk via DuckDB SQL pushdown
#'
#' @param path Path to a `.parquet` file, an S3 store directory, `.zarr`, or `.h5ad`.
#' @param group_col Optional categorical column for SQL `GROUP BY` counts.
#' @param numeric_cols Optional numeric columns for SQL `AVG`/`MEDIAN` summaries.
#' @return Named list with `ok`, `backend`, `n_cells`, `columns`, `group_counts`, `numeric_summary`.
ts_duckdb_summarize_obs <- function(path, group_col = NULL, numeric_cols = NULL) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path) || !file.exists(path)) {
    return(list(ok = FALSE, error = sprintf("Chemin introuvable : %s", as.character(path)[1L])))
  }

  pq_path <- NULL
  resolved <- NULL
  if (!dir.exists(path) && grepl("\\.parquet$", path, ignore.case = TRUE)) {
    pq_path <- .ts_duckdb_norm_path(path)
  } else if (exists(".ts_s3_resolve_target", mode = "function")) {
    resolved <- .ts_s3_resolve_target(path)
    if (!isTRUE(resolved$ok)) {
      return(list(ok = FALSE, error = resolved$error))
    }
    pq_path <- resolved$obs_parquet
  }

  if (!is.null(pq_path) && file.exists(pq_path) && ts_duckdb_available()) {
    pq_norm <- .ts_duckdb_norm_path(pq_path)
    con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
    on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

    desc <- .ts_duckdb_describe_parquet(con, pq_norm)
    avail_cols <- as.character(desc$column_name)
    n_row_df <- DBI::dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM read_parquet(%s)",
                                             .ts_duckdb_quote_str(pq_norm)))
    n_cells <- as.integer(n_row_df$n[1L])

    if (is.null(group_col)) {
      cand <- intersect(c("seurat_clusters", "cluster", "cell_type", "celltype"), avail_cols)
      if (length(cand) > 0L) group_col <- cand[1L]
    }

    group_counts <- NULL
    if (!is.null(group_col) && nzchar(group_col) && group_col %in% avail_cols) {
      g_ident <- .ts_duckdb_quote_ident(group_col)
      group_counts <- as.data.frame(
        DBI::dbGetQuery(
          con,
          sprintf("SELECT CAST(%s AS VARCHAR) AS group_value, COUNT(*) AS n_cells FROM read_parquet(%s) GROUP BY %s ORDER BY n_cells DESC LIMIT 25",
                  g_ident, .ts_duckdb_quote_str(pq_norm), g_ident)
        ),
        stringsAsFactors = FALSE
      )
    }

    num_types <- grepl("INT|DOUBLE|FLOAT|DECIMAL|REAL|BIGINT|HUGEINT",
                       toupper(as.character(desc$column_type)))
    avail_num <- avail_cols[num_types]
    target_num <- if (is.null(numeric_cols)) head(avail_num, 5L) else intersect(numeric_cols, avail_num)
    numeric_summary <- NULL
    if (length(target_num) > 0L) {
      rows <- lapply(target_num, function(cn) {
        c_ident <- .ts_duckdb_quote_ident(cn)
        q <- sprintf(
          "SELECT %s AS column, COUNT(%s) AS n_valid, AVG(CAST(%s AS DOUBLE)) AS mean_val, MEDIAN(CAST(%s AS DOUBLE)) AS median_val FROM read_parquet(%s)",
          .ts_duckdb_quote_str(cn), c_ident, c_ident, c_ident, .ts_duckdb_quote_str(pq_norm)
        )
        DBI::dbGetQuery(con, q)
      })
      numeric_summary <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
    }

    return(list(
      ok = TRUE,
      backend = "duckdb",
      duckdb_version = as.character(utils::packageVersion("duckdb")),
      n_cells = n_cells,
      columns = setdiff(avail_cols, "cell_id"),
      group_col = group_col,
      group_counts = group_counts,
      numeric_summary = numeric_summary,
      error = NULL
    ))
  }

  # Fallback via anndataR::read_elem("obs") when no Parquet file is available
  target <- if (!is.null(resolved)) resolved$zarr_path %||% resolved$h5ad_path else path
  if (!is.null(target) && requireNamespace("anndataR", quietly = TRUE)) {
    obs_df <- tryCatch(anndataR::read_elem(target, "obs"), error = function(e) NULL)
    if (is.data.frame(obs_df)) {
      avail_cols <- colnames(obs_df)
      if (is.null(group_col)) {
        cand <- intersect(c("seurat_clusters", "cluster", "cell_type", "celltype"), avail_cols)
        if (length(cand) > 0L) group_col <- cand[1L]
      }
      group_counts <- NULL
      if (!is.null(group_col) && nzchar(group_col) && group_col %in% avail_cols) {
        tbl <- sort(table(as.character(obs_df[[group_col]]), useNA = "ifany"), decreasing = TRUE)
        tbl <- utils::head(tbl, 25L)
        group_counts <- data.frame(
          group_value = names(tbl),
          n_cells = as.integer(tbl),
          stringsAsFactors = FALSE
        )
      }
      return(list(
        ok = TRUE,
        backend = "anndataR",
        duckdb_version = if (ts_duckdb_available()) as.character(utils::packageVersion("duckdb")) else NA_character_,
        n_cells = as.integer(nrow(obs_df)),
        columns = avail_cols,
        group_col = group_col,
        group_counts = group_counts,
        numeric_summary = NULL,
        error = NULL
      ))
    }
  }

  list(ok = FALSE, error = "Aucune source obs Parquet/AnnData exploitable.")
}

#' Open an .h5ad or .zarr store lazily via anndataR 1.4.0 (backed = TRUE)
#'
#' @param path Path to an `.h5ad` file or `.zarr` directory.
#' @param group Optional HDF5 group path for MuData `.h5mu` / nested `.h5ad`.
#' @return Named list with store dimensions, keys, and `backed` status.
ts_anndata_open_lazy <- function(path, group = NULL) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path) || !file.exists(path)) {
    return(list(ok = FALSE, error = sprintf("Chemin introuvable : %s", as.character(path)[1L])))
  }
  if (!requireNamespace("anndataR", quietly = TRUE)) {
    return(list(ok = FALSE, error = "Le paquet 'anndataR' est requis."))
  }
  norm_path <- .ts_duckdb_norm_path(path)
  is_zarr <- dir.exists(norm_path) &&
    (file.exists(file.path(norm_path, ".zgroup")) || file.exists(file.path(norm_path, "zarr.json")))
  fmt <- if (is_zarr) "zarr" else "h5ad"
  h5_group <- if (is.null(group) || !nzchar(group)) "/" else as.character(group)[1L]

  backed_used <- TRUE
  ad <- tryCatch(
    if (is_zarr) {
      anndataR::read_zarr(norm_path, backed = TRUE)
    } else {
      anndataR::read_h5ad(norm_path, backed = TRUE, group = h5_group)
    },
    error = function(e) NULL
  )
  if (is.null(ad)) {
    backed_used <- FALSE
    ad <- tryCatch(
      if (is_zarr) {
        anndataR::read_zarr(norm_path, backed = FALSE)
      } else {
        anndataR::read_h5ad(norm_path, backed = FALSE, group = h5_group)
      },
      error = function(e) e
    )
  }
  if (inherits(ad, "error") || is.null(ad)) {
    msg <- if (inherits(ad, "error")) conditionMessage(ad) else "Echec ouverture AnnData."
    return(list(ok = FALSE, error = msg))
  }

  obs_df <- tryCatch(ad$obs, error = function(e) NULL)
  var_df <- tryCatch(ad$var, error = function(e) NULL)
  obsm_ls <- tryCatch(ad$obsm, error = function(e) NULL)
  layers_ls <- tryCatch(ad$layers, error = function(e) NULL)

  list(
    ok = TRUE,
    path = norm_path,
    format = fmt,
    backed = isTRUE(backed_used),
    n_obs = if (is.data.frame(obs_df)) as.integer(nrow(obs_df)) else NA_integer_,
    n_vars = if (is.data.frame(var_df)) as.integer(nrow(var_df)) else NA_integer_,
    obs_cols = if (is.data.frame(obs_df)) colnames(obs_df) else character(0),
    var_cols = if (is.data.frame(var_df)) colnames(var_df) else character(0),
    obsm_keys = if (is.list(obsm_ls)) names(obsm_ls) else character(0),
    layers_keys = if (is.list(layers_ls)) names(layers_ls) else character(0),
    error = NULL
  )
}

#' Query S3 store obs metadata via DuckDB SQL pushdown with AnnData fallback
#'
#' @param store_path Path to S3 store directory, `.parquet` file, `.zarr`, or `.h5ad`.
#' @param columns Optional character vector of columns to project.
#' @param filter_col Optional column to filter on.
#' @param filter_values Optional vector of values to keep in `filter_col`.
#' @param group_by Optional column to group and count cells.
#' @param limit Maximum rows to return (default 100L).
#' @return Named list with `ok`, `backend`, `n_rows`, `columns`, `rows`.
ts_duckdb_query_s3_obs <- function(store_path,
                                   columns = NULL,
                                   filter_col = NULL,
                                   filter_values = NULL,
                                   group_by = NULL,
                                   limit = 100L) {
  if (!is.character(store_path) || length(store_path) != 1L || !nzchar(store_path) || !file.exists(store_path)) {
    return(list(ok = FALSE, error = sprintf("Chemin S3 introuvable : %s", as.character(store_path)[1L])))
  }

  pq_path <- NULL
  resolved <- NULL
  if (!dir.exists(store_path) && grepl("\\.parquet$", store_path, ignore.case = TRUE)) {
    pq_path <- .ts_duckdb_norm_path(store_path)
  } else if (exists(".ts_s3_resolve_target", mode = "function")) {
    resolved <- .ts_s3_resolve_target(store_path)
    if (!isTRUE(resolved$ok)) {
      return(list(ok = FALSE, error = resolved$error))
    }
    pq_path <- resolved$obs_parquet
  }

  if (!is.null(pq_path) && file.exists(pq_path) && ts_duckdb_available()) {
    df <- tryCatch(
      ts_duckdb_query_parquet(
        parquet_path = pq_path,
        columns = columns,
        where_col = filter_col,
        where_values = filter_values,
        group_by = group_by,
        limit = limit
      ),
      error = function(e) e
    )
    if (inherits(df, "error")) {
      return(list(ok = FALSE, error = conditionMessage(df)))
    }
    return(list(
      ok = TRUE,
      backend = "duckdb",
      n_rows = as.integer(nrow(df)),
      columns = colnames(df),
      rows = df,
      error = NULL
    ))
  }

  target <- if (!is.null(resolved)) resolved$zarr_path %||% resolved$h5ad_path else store_path
  if (!is.null(target) && requireNamespace("anndataR", quietly = TRUE)) {
    df <- tryCatch(anndataR::read_elem(target, "obs"), error = function(e) e)
    if (inherits(df, "error") || !is.data.frame(df)) {
      msg <- if (inherits(df, "error")) conditionMessage(df) else "Echec lecture obs."
      return(list(ok = FALSE, error = msg))
    }
    if (!is.null(filter_col) && nzchar(filter_col)) {
      if (!(filter_col %in% colnames(df))) {
        return(list(ok = FALSE, error = sprintf("Colonne filtre introuvable : '%s'.", filter_col)))
      }
      if (!is.null(filter_values) && length(filter_values) > 0L) {
        keep <- as.character(df[[filter_col]]) %in% as.character(filter_values)
        df <- df[keep, , drop = FALSE]
      }
    }
    if (!is.null(group_by) && nzchar(group_by)) {
      if (!(group_by %in% colnames(df))) {
        return(list(ok = FALSE, error = sprintf("Colonne GROUP BY introuvable : '%s'.", group_by)))
      }
      tbl <- sort(table(as.character(df[[group_by]]), useNA = "ifany"), decreasing = TRUE)
      df <- data.frame(group_col = names(tbl), n_cells = as.integer(tbl), stringsAsFactors = FALSE)
      colnames(df)[1L] <- group_by
    } else if (!is.null(columns) && length(columns) > 0L) {
      bad <- setdiff(as.character(columns), colnames(df))
      if (length(bad) > 0L) {
        return(list(ok = FALSE, error = sprintf("Colonne(s) introuvable(s) : %s", paste(bad, collapse = ", "))))
      }
      df <- df[, unique(as.character(columns)), drop = FALSE]
    }
    if (!is.null(limit)) {
      lim <- max(1L, as.integer(limit[1L]))
      if (nrow(df) > lim) df <- df[seq_len(lim), , drop = FALSE]
    }
    return(list(
      ok = TRUE,
      backend = "anndataR",
      n_rows = as.integer(nrow(df)),
      columns = colnames(df),
      rows = df,
      error = NULL
    ))
  }

  list(ok = FALSE, error = "Aucun backend disponible pour interroger obs.")
}

# =============================================================================
# AM-BE-02 — anndata_info() pre-load structural inspector (AnnData DuckDB)
# =============================================================================

.ts_ad_info_empty <- function(format, path = NA_character_, warnings = character(0),
                              size_bytes = NA_real_, ok = FALSE) {
  list(
    ok = isTRUE(ok),
    path = path,
    format = as.character(format)[1L],
    n_obs = NA_integer_,
    n_vars = NA_integer_,
    obs_cols = character(0),
    var_cols = character(0),
    layers = character(0),
    obsm_keys = character(0),
    size_bytes = as.numeric(size_bytes)[1L],
    estimated_ram_mb = NA_real_,
    warnings = as.character(warnings)
  )
}

.ts_ad_estimate_ram_mb <- function(n_obs, n_vars, n_layers = 0L, size_bytes = NA_real_) {
  if (is.finite(n_obs) && is.finite(n_vars) && n_obs >= 0 && n_vars >= 0) {
    dense_bytes <- as.numeric(n_obs) * as.numeric(n_vars) * 8 * (1 + max(0L, as.integer(n_layers)))
    return(round(dense_bytes / (1024^2), 4))
  }
  if (is.finite(size_bytes) && size_bytes >= 0) {
    return(round(as.numeric(size_bytes) / (1024^2), 4))
  }
  NA_real_
}

.ts_ad_info_from_list <- function(bundle, format = "list_bundle", path = NA_character_,
                                  size_bytes = NULL, warnings = character(0)) {
  obs_obj <- bundle$obs
  var_obj <- bundle$var
  x_obj <- bundle$X
  obsm_obj <- bundle$obsm
  layers_obj <- bundle$layers

  obs_cols <- if (is.data.frame(obs_obj)) colnames(obs_obj) else character(0)
  var_cols <- if (is.data.frame(var_obj)) colnames(var_obj) else character(0)
  layers_keys <- if (is.list(layers_obj) && !is.null(names(layers_obj))) {
    names(layers_obj)
  } else if (is.list(layers_obj) && length(layers_obj) > 0L) {
    paste0("layer_", seq_along(layers_obj))
  } else {
    character(0)
  }
  obsm_keys <- if (is.list(obsm_obj) && !is.null(names(obsm_obj))) {
    names(obsm_obj)
  } else if (is.list(obsm_obj) && length(obsm_obj) > 0L) {
    paste0("obsm_", seq_along(obsm_obj))
  } else {
    character(0)
  }

  x_dim <- if (!is.null(x_obj)) dim(x_obj) else NULL
  n_obs_x <- if (!is.null(x_dim) && length(x_dim) >= 2L) as.integer(x_dim[1L]) else NA_integer_
  n_vars_x <- if (!is.null(x_dim) && length(x_dim) >= 2L) as.integer(x_dim[2L]) else NA_integer_
  n_obs_df <- if (is.data.frame(obs_obj)) as.integer(nrow(obs_obj)) else NA_integer_
  n_vars_df <- if (is.data.frame(var_obj)) as.integer(nrow(var_obj)) else NA_integer_

  if (is.finite(n_obs_x) && is.finite(n_obs_df) && n_obs_x != n_obs_df) {
    warnings <- c(warnings, sprintf("Dimension mismatch: nrow(X)=%d vs nrow(obs)=%d.", n_obs_x, n_obs_df))
  }
  if (is.finite(n_vars_x) && is.finite(n_vars_df) && n_vars_x != n_vars_df) {
    warnings <- c(warnings, sprintf("Dimension mismatch: ncol(X)=%d vs nrow(var)=%d.", n_vars_x, n_vars_df))
  }

  n_obs <- if (is.finite(n_obs_df)) n_obs_df else n_obs_x
  n_vars <- if (is.finite(n_vars_df)) n_vars_df else n_vars_x
  sz <- if (is.null(size_bytes)) as.numeric(utils::object.size(bundle)) else as.numeric(size_bytes)[1L]

  list(
    ok = TRUE,
    path = path,
    format = as.character(format)[1L],
    n_obs = n_obs,
    n_vars = n_vars,
    obs_cols = as.character(obs_cols),
    var_cols = as.character(var_cols),
    layers = as.character(layers_keys),
    obsm_keys = as.character(obsm_keys),
    size_bytes = sz,
    estimated_ram_mb = .ts_ad_estimate_ram_mb(n_obs, n_vars, length(layers_keys), sz),
    warnings = as.character(warnings)
  )
}

.ts_ad_dir_size <- function(dir_path) {
  files <- list.files(dir_path, recursive = TRUE, all.files = TRUE, full.names = TRUE, no.. = TRUE)
  if (length(files) == 0L) return(0)
  info <- file.info(files)
  sz <- info$size[!is.na(info$isdir) & !info$isdir & is.finite(info$size)]
  as.numeric(sum(sz, na.rm = TRUE))
}

.ts_ad_read_json_safe <- function(json_path) {
  if (!file.exists(json_path) || !requireNamespace("jsonlite", quietly = TRUE)) {
    return(NULL)
  }
  tryCatch(jsonlite::fromJSON(json_path, simplifyVector = TRUE), error = function(e) NULL)
}

#' Inspect AnnData/Parquet/Zarr/RDS structure prior to full load (AM-BE-02)
#'
#' Pure-R structural inspector that reports dimensions, metadata columns,
#' layers, `obsm` keys, on-disk or in-memory size, and estimated dense RAM
#' footprint without loading full Zarr/Parquet/H5AD matrices into memory.
#'
#' @param path_or_list Either a list-like AnnData bundle (`X`, `obs`, `var`,
#'   `obsm`, `layers`, `uns`) or a single path to an `.rds`, `.parquet`,
#'   `.h5ad` file, or `.zarr` directory.
#' @return Named list containing `format`, `n_obs`, `n_vars`, `obs_cols`,
#'   `var_cols`, `layers`, `obsm_keys`, `size_bytes`, `estimated_ram_mb`,
#'   and `warnings`.
ts_anndata_info <- function(path_or_list) {
  if (is.list(path_or_list) && !is.data.frame(path_or_list)) {
    return(.ts_ad_info_from_list(path_or_list, format = "list_bundle", path = NA_character_))
  }
  if (!is.character(path_or_list) || length(path_or_list) != 1L ||
      is.na(path_or_list) || !nzchar(trimws(path_or_list))) {
    return(.ts_ad_info_empty(
      format = "invalid",
      warnings = "'path_or_list' must be a single file/directory path or a list-like bundle."
    ))
  }

  raw_path <- path_or_list
  if (!file.exists(raw_path)) {
    return(.ts_ad_info_empty(
      format = "missing",
      path = raw_path,
      warnings = sprintf("Path not found: %s", raw_path)
    ))
  }

  norm_path <- .ts_duckdb_norm_path(raw_path)

  # --- Directory (Zarr store) ---
  if (dir.exists(norm_path)) {
    is_zarr <- file.exists(file.path(norm_path, ".zgroup")) ||
      file.exists(file.path(norm_path, "zarr.json")) ||
      grepl("\\.zarr$", norm_path, ignore.case = TRUE)
    sz <- .ts_ad_dir_size(norm_path)
    warns <- character(0)
    if (!is_zarr) {
      warns <- c(warns, "Directory lacks .zgroup/zarr.json markers; inspected layout heuristically.")
    }

    layers_dir <- file.path(norm_path, "layers")
    layers_keys <- if (dir.exists(layers_dir)) {
      list.dirs(layers_dir, full.names = FALSE, recursive = FALSE)
    } else {
      character(0)
    }
    obsm_dir <- file.path(norm_path, "obsm")
    obsm_keys <- if (dir.exists(obsm_dir)) {
      list.dirs(obsm_dir, full.names = FALSE, recursive = FALSE)
    } else {
      character(0)
    }

    n_obs <- NA_integer_
    n_vars <- NA_integer_
    obs_cols <- character(0)
    var_cols <- character(0)

    # Read lightweight Zarr metadata JSON only (never loads X array chunks).
    x_zarr_v3 <- .ts_ad_read_json_safe(file.path(norm_path, "X", "zarr.json"))
    x_zarr_v2 <- .ts_ad_read_json_safe(file.path(norm_path, "X", ".zarray"))
    x_shape <- x_zarr_v3$shape
    if (is.null(x_shape)) x_shape <- x_zarr_v2$shape
    if (is.numeric(x_shape) && length(x_shape) >= 2L) {
      n_obs <- as.integer(x_shape[1L])
      n_vars <- as.integer(x_shape[2L])
    }

    obs_meta <- .ts_ad_read_json_safe(file.path(norm_path, "obs", ".zattrs"))
    if (is.null(obs_meta)) obs_meta <- .ts_ad_read_json_safe(file.path(norm_path, "obs", "zarr.json"))$attributes
    if (!is.null(obs_meta$`column-order`)) {
      obs_cols <- as.character(obs_meta$`column-order`)
    } else if (dir.exists(file.path(norm_path, "obs"))) {
      obs_entries <- list.dirs(file.path(norm_path, "obs"), full.names = FALSE, recursive = FALSE)
      obs_cols <- setdiff(obs_entries, c("_index", "__categories"))
    }

    var_meta <- .ts_ad_read_json_safe(file.path(norm_path, "var", ".zattrs"))
    if (is.null(var_meta)) var_meta <- .ts_ad_read_json_safe(file.path(norm_path, "var", "zarr.json"))$attributes
    if (!is.null(var_meta$`column-order`)) {
      var_cols <- as.character(var_meta$`column-order`)
    } else if (dir.exists(file.path(norm_path, "var"))) {
      var_entries <- list.dirs(file.path(norm_path, "var"), full.names = FALSE, recursive = FALSE)
      var_cols <- setdiff(var_entries, c("_index", "__categories"))
    }

    if (!requireNamespace("jsonlite", quietly = TRUE) &&
        (file.exists(file.path(norm_path, "X", ".zarray")) ||
         file.exists(file.path(norm_path, "X", "zarr.json")))) {
      warns <- c(warns, "Optional package 'jsonlite' unavailable; Zarr shape metadata not parsed.")
    }

    return(list(
      ok = TRUE,
      path = norm_path,
      format = if (is_zarr) "zarr" else "directory",
      n_obs = n_obs,
      n_vars = n_vars,
      obs_cols = as.character(obs_cols),
      var_cols = as.character(var_cols),
      layers = as.character(sort(layers_keys)),
      obsm_keys = as.character(sort(obsm_keys)),
      size_bytes = sz,
      estimated_ram_mb = .ts_ad_estimate_ram_mb(n_obs, n_vars, length(layers_keys), sz),
      warnings = warns
    ))
  }

  ext <- tolower(tools::file_ext(norm_path))
  f_size <- as.numeric(file.info(norm_path)$size)

  # --- Parquet file (metadata / count pushdown only) ---
  if (identical(ext, "parquet")) {
    warns <- character(0)
    if (ts_duckdb_available()) {
      con <- tryCatch(
        DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE)),
        error = function(e) e
      )
      if (!inherits(con, "error")) {
        on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
        desc <- tryCatch(.ts_duckdb_describe_parquet(con, norm_path), error = function(e) e)
        if (!inherits(desc, "error") && is.data.frame(desc)) {
          cols <- as.character(desc$column_name)
          cnt <- tryCatch(
            DBI::dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM read_parquet(%s)",
                                         .ts_duckdb_quote_str(norm_path))),
            error = function(e) NULL
          )
          n_obs <- if (is.data.frame(cnt) && nrow(cnt) > 0L) as.integer(cnt$n[1L]) else NA_integer_
          return(list(
            ok = TRUE,
            path = norm_path,
            format = "parquet",
            n_obs = n_obs,
            n_vars = as.integer(length(cols)),
            obs_cols = cols,
            var_cols = character(0),
            layers = character(0),
            obsm_keys = character(0),
            size_bytes = f_size,
            estimated_ram_mb = .ts_ad_estimate_ram_mb(n_obs, length(cols), 0L, f_size),
            warnings = warns
          ))
        }
        warns <- c(warns, paste0("DuckDB metadata inspection failed: ", conditionMessage(desc)))
      } else {
        warns <- c(warns, paste0("DuckDB connection failed: ", conditionMessage(con)))
      }
    } else if (requireNamespace("arrow", quietly = TRUE)) {
      ds <- tryCatch(arrow::open_dataset(norm_path), error = function(e) e)
      if (!inherits(ds, "error")) {
        cols <- tryCatch(names(ds$schema), error = function(e) character(0))
        n_obs <- tryCatch(as.integer(ds$num_rows), error = function(e) NA_integer_)
        return(list(
          ok = TRUE,
          path = norm_path,
          format = "parquet",
          n_obs = n_obs,
          n_vars = as.integer(length(cols)),
          obs_cols = as.character(cols),
          var_cols = character(0),
          layers = character(0),
          obsm_keys = character(0),
          size_bytes = f_size,
          estimated_ram_mb = .ts_ad_estimate_ram_mb(n_obs, length(cols), 0L, f_size),
          warnings = warns
        ))
      }
      warns <- c(warns, paste0("arrow metadata inspection failed: ", conditionMessage(ds)))
    } else {
      warns <- c(warns, "Optional Parquet readers ('duckdb'/'DBI' or 'arrow') unavailable; file-level info only.")
    }
    return(.ts_ad_info_empty(
      format = "parquet", path = norm_path, warnings = warns,
      size_bytes = f_size, ok = TRUE
    ))
  }

  # --- H5AD file (lazy backed open via anndataR if installed) ---
  if (identical(ext, "h5ad")) {
    warns <- character(0)
    if (requireNamespace("anndataR", quietly = TRUE)) {
      lazy <- tryCatch(ts_anndata_open_lazy(norm_path), error = function(e) list(ok = FALSE, error = conditionMessage(e)))
      if (isTRUE(lazy$ok)) {
        return(list(
          ok = TRUE,
          path = norm_path,
          format = "h5ad",
          n_obs = lazy$n_obs,
          n_vars = lazy$n_vars,
          obs_cols = as.character(lazy$obs_cols),
          var_cols = as.character(lazy$var_cols),
          layers = as.character(lazy$layers_keys),
          obsm_keys = as.character(lazy$obsm_keys),
          size_bytes = f_size,
          estimated_ram_mb = .ts_ad_estimate_ram_mb(lazy$n_obs, lazy$n_vars, length(lazy$layers_keys), f_size),
          warnings = warns
        ))
      }
      warns <- c(warns, sprintf("Lazy H5AD inspection failed: %s", as.character(lazy$error)[1L]))
    } else {
      warns <- c(warns, "Optional reader 'anndataR' unavailable; file-level info only.")
    }
    out <- .ts_ad_info_empty(
      format = "h5ad", path = norm_path, warnings = warns,
      size_bytes = f_size, ok = TRUE
    )
    out$estimated_ram_mb <- .ts_ad_estimate_ram_mb(NA_integer_, NA_integer_, 0L, f_size)
    return(out)
  }

  # --- RDS file ---
  if (identical(ext, "rds")) {
    obj <- tryCatch(readRDS(norm_path), error = function(e) e)
    if (inherits(obj, "error")) {
      return(.ts_ad_info_empty(
        format = "rds", path = norm_path,
        warnings = sprintf("Failed to read RDS: %s", conditionMessage(obj)),
        size_bytes = f_size, ok = FALSE
      ))
    }
    if (is.list(obj) && !is.data.frame(obj)) {
      return(.ts_ad_info_from_list(obj, format = "rds", path = norm_path, size_bytes = f_size))
    }
    if (is.data.frame(obj)) {
      n_r <- as.integer(nrow(obj))
      n_c <- as.integer(ncol(obj))
      return(list(
        ok = TRUE, path = norm_path, format = "rds",
        n_obs = n_r, n_vars = n_c,
        obs_cols = colnames(obj), var_cols = character(0),
        layers = character(0), obsm_keys = character(0),
        size_bytes = f_size,
        estimated_ram_mb = round(as.numeric(utils::object.size(obj)) / (1024^2), 4),
        warnings = character(0)
      ))
    }
    if (is.matrix(obj) || length(dim(obj)) == 2L) {
      d <- dim(obj)
      n_r <- as.integer(d[1L])
      n_c <- as.integer(d[2L])
      return(list(
        ok = TRUE, path = norm_path, format = "rds",
        n_obs = n_r, n_vars = n_c,
        obs_cols = character(0), var_cols = character(0),
        layers = character(0), obsm_keys = character(0),
        size_bytes = f_size,
        estimated_ram_mb = .ts_ad_estimate_ram_mb(n_r, n_c, 0L, f_size),
        warnings = character(0)
      ))
    }
    return(.ts_ad_info_empty(
      format = "rds", path = norm_path,
      warnings = sprintf("RDS contains object of class '%s' without AnnData slots.", paste(class(obj), collapse = ", ")),
      size_bytes = f_size, ok = TRUE
    ))
  }

  fmt <- if (nzchar(ext)) ext else "unknown"
  out <- .ts_ad_info_empty(
    format = fmt, path = norm_path,
    warnings = sprintf("Unsupported format '%s' for structural inspection.", fmt),
    size_bytes = f_size, ok = TRUE
  )
  out$estimated_ram_mb <- .ts_ad_estimate_ram_mb(NA_integer_, NA_integer_, 0L, f_size)
  out
}

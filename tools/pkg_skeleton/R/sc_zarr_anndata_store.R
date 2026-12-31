# =============================================================================
# tools/pkg_skeleton/R/sc_zarr_anndata_store.R — S3 Chunked Zarr / AnnData / Parquet Store
# =============================================================================
# Pure R functions (zero Shiny dependency) implementing contract
# docs/contracts/S3_STORE_CONTRACT.md (`biomentat-s3-store/v1`).
# Three-tier data plane:
#   - Tier 1 (matrices > 150k cells): BPCells on-disk + gene-major companion
#   - Tier 2 (obs / obsm / tabular):  nanoparquet (primary) + duckdb (shared_home = FALSE)
#   - Tier 3 (internal checkpoints):  qs2 (handled by session_checkpoint.R)
# =============================================================================

TS_S3_BPCELLS_CELL_THRESHOLD <- 150000L

#' Frozen public API surface of the S3 store module
#' @return Character vector of public function names.
s3_store_public_api <- function() {
  c(
    "s3_store_public_api",
    "s3_store_error_states",
    "ts_export_s3_store",
    "ts_inspect_s3_store",
    "ts_read_s3_slice",
    "ts_import_s3_store"
  )
}

#' Frozen error state enum for `s3_store_error` conditions
#' @return Character vector of error state names.
s3_store_error_states <- function() {
  c(
    "invalid_input",
    "path_traversal",
    "path_outside_root",
    "not_found",
    "corrupt_manifest",
    "unsupported_format",
    "missing_dependency",
    "missing_element",
    "missing_matrix",
    "cell_mismatch",
    "capacity_exceeded"
  )
}

.ts_s3_stop <- function(msg, state = "invalid_input") {
  stop(errorCondition(msg, class = "s3_store_error", state = state))
}

.ts_s3_null_coalesce <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

.ts_s3_validate_safe_name <- function(name, label = "name") {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
    .ts_s3_stop(sprintf("Le parametre '%s' doit etre une chaine non vide.", label), state = "invalid_input")
  }
  if (grepl("\\.\\.", name, fixed = TRUE) ||
      grepl("[/\\\\]", name) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", name)) {
    .ts_s3_stop(
      sprintf("Nom %s non securise (path traversal refuse) : '%s'.", label, name),
      state = "path_traversal"
    )
  }
  name
}

.ts_s3_confine_path <- function(path, allowed_roots) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    return(list(ok = FALSE, path = NULL, state = "invalid_input",
                error = "Le chemin doit etre une chaine non vide."))
  }
  parts <- strsplit(path, "[/\\\\]+")[[1L]]
  if (any(parts == "..")) {
    return(list(ok = FALSE, path = NULL, state = "path_traversal",
                error = sprintf("Chemin refuse (composant '..' interdit) : %s", path)))
  }
  full <- tryCatch(normalizePath(path, winslash = "/", mustWork = FALSE), error = function(e) NULL)
  if (is.null(full) || is.na(full) || !nzchar(full)) {
    return(list(ok = FALSE, path = NULL, state = "invalid_input",
                error = sprintf("Impossible de normaliser le chemin : %s", path)))
  }
  full_trim <- sub("[/\\\\]+$", "", full)
  roots <- tryCatch(normalizePath(as.character(allowed_roots), winslash = "/", mustWork = FALSE),
                    error = function(e) character(0))
  roots <- sub("[/\\\\]+$", "", roots)
  roots <- roots[!is.na(roots) & nzchar(roots)]
  if (length(roots) == 0L) {
    return(list(ok = FALSE, path = NULL, state = "path_outside_root",
                error = "Aucune racine autorisee valide pour le confinement."))
  }
  inside <- any(vapply(roots, function(r) {
    identical(full_trim, r) || startsWith(full_trim, paste0(r, "/"))
  }, logical(1L)))
  if (!isTRUE(inside)) {
    return(list(
      ok = FALSE, path = NULL, state = "path_outside_root",
      error = sprintf("Chemin hors des racines autorisees : %s", full_trim)
    ))
  }
  list(ok = TRUE, path = full_trim, state = NULL, error = NULL)
}

.ts_s3_sanitize_df <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (col in colnames(df)) {
    v <- df[[col]]
    if (is.list(v) || (!is.atomic(v) && !is.factor(v))) {
      df[[col]] <- vapply(v, function(el) paste(as.character(el), collapse = ";"), character(1L))
    } else if (is.factor(v)) {
      df[[col]] <- as.character(v)
    }
  }
  df
}

.ts_s3_parquet_available <- function() {
  requireNamespace("nanoparquet", quietly = TRUE) || requireNamespace("arrow", quietly = TRUE)
}

.ts_s3_parquet_write <- function(df, path) {
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    nanoparquet::write_parquet(df, path, compression = "snappy")
    return(invisible("nanoparquet"))
  }
  if (requireNamespace("arrow", quietly = TRUE)) {
    arrow::write_parquet(df, path)
    return(invisible("arrow"))
  }
  .ts_s3_stop("Les paquets 'nanoparquet' ou 'arrow' sont requis pour ecrire du Parquet.",
              state = "missing_dependency")
}

.ts_s3_parquet_read <- function(path, col_select = NULL) {
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    df <- if (is.null(col_select)) {
      nanoparquet::read_parquet(path)
    } else {
      nanoparquet::read_parquet(path, col_select = as.character(col_select))
    }
    return(as.data.frame(df, stringsAsFactors = FALSE))
  }
  if (requireNamespace("arrow", quietly = TRUE)) {
    df <- if (is.null(col_select)) {
      arrow::read_parquet(path)
    } else {
      arrow::read_parquet(path, col_select = as.character(col_select))
    }
    return(as.data.frame(df, stringsAsFactors = FALSE))
  }
  .ts_s3_stop("Les paquets 'nanoparquet' ou 'arrow' sont requis pour lire du Parquet.",
              state = "missing_dependency")
}

.ts_s3_parquet_meta <- function(path) {
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    res <- tryCatch({
      info <- nanoparquet::read_parquet_info(path)
      sch  <- nanoparquet::read_parquet_schema(path)
      cols <- as.character(sch$name[!is.na(sch$r_col)])
      list(ok = TRUE, n_rows = as.integer(info$num_rows[1L]), columns = cols, backend = "nanoparquet")
    }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    if (isTRUE(res$ok)) return(res)
  }
  if (requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)) {
    res <- tryCatch({
      con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
      on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
      pq_norm <- gsub("'", "''", normalizePath(path, winslash = "/", mustWork = TRUE))
      desc <- DBI::dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM read_parquet('%s')", pq_norm))
      cnt  <- DBI::dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM read_parquet('%s')", pq_norm))
      list(
        ok = TRUE,
        n_rows = as.integer(cnt$n[1L]),
        columns = as.character(desc$column_name),
        backend = "duckdb"
      )
    }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    if (isTRUE(res$ok)) return(res)
  }
  list(ok = FALSE, error = "Impossible d'inspecter les metadonnees Parquet.")
}

.ts_s3_duckdb_query <- function(pq_path, columns = NULL, where_col = NULL,
                                where_values = NULL, limit = NULL) {
  if (exists("ts_duckdb_query_parquet", mode = "function")) {
    return(ts_duckdb_query_parquet(
      parquet_path = pq_path,
      columns = columns,
      where_col = where_col,
      where_values = where_values,
      limit = limit
    ))
  }
  con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
  q_ident <- function(x) paste0('"', gsub('"', '""', x, fixed = TRUE), '"')
  q_str   <- function(x) paste0("'", gsub("'", "''", as.character(x), fixed = TRUE), "'")
  pq_norm <- normalizePath(pq_path, winslash = "/", mustWork = TRUE)
  proj <- if (is.null(columns) || length(columns) == 0L) "*" else paste(vapply(columns, q_ident, character(1L)), collapse = ", ")
  sql <- sprintf("SELECT %s FROM read_parquet(%s)", proj, q_str(pq_norm))
  if (!is.null(where_col) && nzchar(where_col) && !is.null(where_values) && length(where_values) > 0L) {
    vals <- as.character(where_values)
    vals <- vals[!is.na(vals)]
    if (length(vals) > 0L) {
      in_sql <- paste(vapply(vals, q_str, character(1L)), collapse = ", ")
      sql <- sprintf("%s WHERE CAST(%s AS VARCHAR) IN (%s)", sql, q_ident(where_col), in_sql)
    }
  }
  if (!is.null(limit)) {
    sql <- paste0(sql, sprintf(" LIMIT %d", as.integer(limit[1L])))
  }
  as.data.frame(DBI::dbGetQuery(con, sql), stringsAsFactors = FALSE)
}

.ts_s3_lazy_anndata_keys <- function(target, store_type) {
  out <- list(
    obsm_keys = character(0),
    layers = character(0),
    has_spatial = FALSE,
    n_cells = NA_integer_,
    n_genes = NA_integer_,
    obs_cols = character(0),
    backend = "none"
  )
  if (is.null(target) || !file.exists(target)) return(out)

  if (identical(store_type, "zarr") || dir.exists(target)) {
    out$backend <- "zarr_dir"
    obsm_path <- file.path(target, "obsm")
    if (dir.exists(obsm_path)) {
      d <- list.dirs(obsm_path, full.names = FALSE, recursive = FALSE)
      out$obsm_keys <- d[!startsWith(d, ".")]
    }
    lyrs_path <- file.path(target, "layers")
    if (dir.exists(lyrs_path)) {
      d <- list.dirs(lyrs_path, full.names = FALSE, recursive = FALSE)
      out$layers <- d[!startsWith(d, ".")]
    }
    out$has_spatial <- dir.exists(file.path(target, "uns", "spatial")) ||
      ("spatial" %in% out$obsm_keys)
    return(out)
  }

  if (requireNamespace("hdf5r", quietly = TRUE)) {
    h5_res <- tryCatch({
      f <- hdf5r::H5File$new(target, mode = "r")
      on.exit(try(f$close_all(), silent = TRUE), add = TRUE)
      obsm_k <- if (f$exists("obsm") && inherits(f[["obsm"]], "H5Group")) names(f[["obsm"]]) else character(0)
      lyrs_k <- if (f$exists("layers") && inherits(f[["layers"]], "H5Group")) names(f[["layers"]]) else character(0)
      has_sp <- (f$exists("uns") && inherits(f[["uns"]], "H5Group") && f[["uns"]]$exists("spatial")) ||
        ("spatial" %in% obsm_k)

      n_c <- NA_integer_
      obs_c <- character(0)
      if (f$exists("obs") && inherits(f[["obs"]], "H5Group")) {
        og <- f[["obs"]]
        nm_o <- names(og)
        idx_nm <- intersect(c("_index", "index", "id"), nm_o)
        if (length(idx_nm) > 0L && inherits(og[[idx_nm[1L]]], "H5D")) {
          n_c <- as.integer(og[[idx_nm[1L]]]$dims[1L])
        }
        obs_c <- setdiff(nm_o, c("_index", "index", "__categories"))
      }

      n_g <- NA_integer_
      if (f$exists("var") && inherits(f[["var"]], "H5Group")) {
        vg <- f[["var"]]
        idx_nm <- intersect(c("_index", "index", "id"), names(vg))
        if (length(idx_nm) > 0L && inherits(vg[[idx_nm[1L]]], "H5D")) {
          n_g <- as.integer(vg[[idx_nm[1L]]]$dims[1L])
        }
      }
      list(obsm_keys = obsm_k, layers = lyrs_k, has_spatial = isTRUE(has_sp),
           n_cells = n_c, n_genes = n_g, obs_cols = obs_c, backend = "hdf5r")
    }, error = function(e) NULL)
    if (!is.null(h5_res)) return(h5_res)
  }
  out
}

.ts_s3_read_obs_names <- function(resolved, target) {
  if (!is.null(resolved$obs_parquet) && file.exists(resolved$obs_parquet) && .ts_s3_parquet_available()) {
    meta <- .ts_s3_parquet_meta(resolved$obs_parquet)
    if (isTRUE(meta$ok) && "cell_id" %in% meta$columns) {
      cid_df <- tryCatch(.ts_s3_parquet_read(resolved$obs_parquet, col_select = "cell_id"),
                         error = function(e) NULL)
      if (is.data.frame(cid_df) && "cell_id" %in% colnames(cid_df)) {
        return(as.character(cid_df$cell_id))
      }
    }
  }
  if (!is.null(target) && !dir.exists(target) && requireNamespace("hdf5r", quietly = TRUE)) {
    ids <- tryCatch({
      f <- hdf5r::H5File$new(target, mode = "r")
      on.exit(try(f$close_all(), silent = TRUE), add = TRUE)
      if (f$exists("obs") && inherits(f[["obs"]], "H5Group")) {
        og <- f[["obs"]]
        idx_nm <- intersect(c("_index", "index", "id"), names(og))
        if (length(idx_nm) > 0L && inherits(og[[idx_nm[1L]]], "H5D")) {
          return(as.character(og[[idx_nm[1L]]]$read()))
        }
      }
      NULL
    }, error = function(e) NULL)
    if (!is.null(ids) && length(ids) > 0L) return(ids)
  }
  if (!is.null(target) && requireNamespace("anndataR", quietly = TRUE)) {
    obs_df <- tryCatch(anndataR::read_elem(target, "obs"), error = function(e) NULL)
    if (is.data.frame(obs_df)) return(rownames(obs_df))
  }
  NULL
}

.ts_s3_prepare_seurat_for_anndata <- function(obj, assay) {
  work <- obj
  SeuratObject::DefaultAssay(work) <- assay
  assay_obj <- work[[assay]]
  layer_names <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))
  for (lyr in layer_names) {
    mat <- tryCatch(SeuratObject::LayerData(assay_obj, layer = lyr), error = function(e) NULL)
    if (!is.null(mat) && inherits(mat, "IterableMatrix")) {
      SeuratObject::LayerData(assay_obj, layer = lyr) <- methods::as(mat, "dgCMatrix")
    }
  }
  work[[assay]] <- assay_obj
  work
}

.ts_s3_drop_duplicate_x_layer <- function(seu) {
  def_assay <- tryCatch(SeuratObject::DefaultAssay(seu), error = function(e) NULL)
  if (is.null(def_assay) || !(def_assay %in% SeuratObject::Assays(seu))) return(seu)
  assay_obj <- seu[[def_assay]]
  lyrs <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))
  if (!("X" %in% lyrs)) return(seu)
  ref_lyr <- if ("data" %in% lyrs) "data" else if ("counts" %in% lyrs) "counts" else NULL
  if (is.null(ref_lyr)) return(seu)

  is_dup <- tryCatch({
    x_mat <- SeuratObject::LayerData(assay_obj, layer = "X")
    r_mat <- SeuratObject::LayerData(assay_obj, layer = ref_lyr)
    if (!identical(dim(x_mat), dim(r_mat)) ||
        !identical(rownames(x_mat), rownames(r_mat)) ||
        !identical(colnames(x_mat), colnames(r_mat))) {
      FALSE
    } else if (identical(x_mat, r_mat)) {
      TRUE
    } else {
      diff_m <- x_mat - r_mat
      max_d <- if (inherits(diff_m, "sparseMatrix")) {
        if (length(diff_m@x) == 0L) 0 else max(abs(diff_m@x))
      } else {
        max(abs(as.numeric(diff_m)))
      }
      is.finite(max_d) && max_d <= 1e-12
    }
  }, error = function(e) FALSE)

  if (isTRUE(is_dup)) {
    tryCatch({
      SeuratObject::LayerData(assay_obj, layer = "X") <- NULL
      seu[[def_assay]] <- assay_obj
    }, error = function(e) NULL)
  }
  seu
}

.ts_s3_resolve_target <- function(path, allowed_roots = NULL) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    return(list(ok = FALSE, state = "invalid_input",
                error = "Chemin S3 invalide (chaine non vide requise)."))
  }
  if (!is.null(allowed_roots)) {
    conf <- .ts_s3_confine_path(path, allowed_roots)
    if (!isTRUE(conf$ok)) {
      return(list(ok = FALSE, state = conf$state, error = conf$error))
    }
  }
  if (!file.exists(path)) {
    return(list(ok = FALSE, state = "not_found",
                error = paste0("Chemin introuvable : ", as.character(path)[1L])))
  }
  norm_path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  is_dir <- dir.exists(norm_path)
  if (!is_dir && grepl("\\.h5ad$", norm_path, ignore.case = TRUE)) {
    return(list(
      ok = TRUE,
      store_type = "h5ad",
      path = norm_path,
      h5ad_path = norm_path,
      zarr_path = NULL,
      obs_parquet = NULL,
      obsm_dir = NULL,
      bpcells_gene_major_dir = NULL,
      manifest = NULL
    ))
  }
  if (is_dir && (file.exists(file.path(norm_path, ".zgroup")) ||
                 file.exists(file.path(norm_path, "zarr.json")))) {
    return(list(
      ok = TRUE,
      store_type = "zarr",
      path = norm_path,
      h5ad_path = NULL,
      zarr_path = norm_path,
      obs_parquet = NULL,
      obsm_dir = NULL,
      bpcells_gene_major_dir = NULL,
      manifest = NULL
    ))
  }
  if (is_dir && file.exists(file.path(norm_path, "store_manifest.json"))) {
    man_path <- file.path(norm_path, "store_manifest.json")
    man <- tryCatch(
      jsonlite::read_json(man_path, simplifyVector = TRUE),
      error = function(e) e
    )
    if (inherits(man, "error") || !is.list(man) || length(man) == 0L) {
      err_detail <- if (inherits(man, "error")) conditionMessage(man) else "structure JSON invalide"
      return(list(
        ok = FALSE,
        state = "corrupt_manifest",
        error = sprintf("Manifest S3 corrompu ou illisible (%s) : %s", man_path, err_detail)
      ))
    }
    h5_p <- file.path(norm_path, "adata.h5ad")
    zr_p <- file.path(norm_path, "adata.zarr")
    ob_p <- file.path(norm_path, "obs.parquet")
    om_d <- file.path(norm_path, "obsm")
    gm_d <- file.path(norm_path, "bpcells_gene_major")
    if (!dir.exists(gm_d) && is.character(man$bpcells_gene_major_dir) &&
        length(man$bpcells_gene_major_dir) == 1L && nzchar(man$bpcells_gene_major_dir)) {
      cand_gm <- file.path(norm_path, man$bpcells_gene_major_dir)
      conf_gm <- .ts_s3_confine_path(cand_gm, allowed_roots = norm_path)
      if (isTRUE(conf_gm$ok) && dir.exists(conf_gm$path)) {
        gm_d <- conf_gm$path
      }
    }
    return(list(
      ok = TRUE,
      store_type = "s3_dir",
      path = norm_path,
      h5ad_path = if (file.exists(h5_p)) h5_p else NULL,
      zarr_path = if (dir.exists(zr_p)) zr_p else NULL,
      obs_parquet = if (file.exists(ob_p)) ob_p else NULL,
      obsm_dir = if (dir.exists(om_d)) om_d else NULL,
      bpcells_gene_major_dir = if (dir.exists(gm_d)) gm_d else NULL,
      manifest = man
    ))
  }
  list(ok = FALSE, state = "unsupported_format",
       error = paste0("Format S3 non reconnu : ", norm_path))
}

#' Export a Seurat object to an S3 AnnData / Chunked Zarr / Parquet store
#'
#' @param obj Seurat object.
#' @param out_dir Output directory for the S3 store.
#' @param format One of `"both"`, `"h5ad"`, `"zarr"`.
#' @param assay Assay name (defaults to `DefaultAssay(obj)`).
#' @param include_parquet Logical; export `obs.parquet` and `obsm/*.parquet`.
#' @return Named list describing exported artifacts and dimensions.
ts_export_s3_store <- function(obj,
                               out_dir = tempfile("biomentat_s3_"),
                               format = c("both", "h5ad", "zarr"),
                               assay = NULL,
                               include_parquet = TRUE) {
  if (!inherits(obj, "Seurat")) {
    .ts_s3_stop("ts_export_s3_store() requiert un objet Seurat.", state = "invalid_input")
  }
  if (!requireNamespace("anndataR", quietly = TRUE)) {
    .ts_s3_stop("Le paquet 'anndataR' est requis pour l'export S3.", state = "missing_dependency")
  }
  format <- match.arg(format)
  assay <- .ts_s3_null_coalesce(assay, SeuratObject::DefaultAssay(obj))
  if (!(assay %in% SeuratObject::Assays(obj))) {
    .ts_s3_stop(sprintf("Assay '%s' absent de l'objet Seurat.", assay), state = "missing_element")
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir, winslash = "/", mustWork = FALSE)

  work_obj <- .ts_s3_prepare_seurat_for_anndata(obj, assay)
  avail_layers <- tryCatch(SeuratObject::Layers(work_obj[[assay]]), error = function(e) character(0))
  x_layer <- if ("data" %in% avail_layers) {
    "data"
  } else if ("counts" %in% avail_layers) {
    "counts"
  } else if (length(avail_layers) > 0L) {
    avail_layers[1L]
  } else {
    NULL
  }
  ad <- anndataR::as_AnnData(work_obj, x_mapping = x_layer, assay_name = assay)

  h5ad_path <- NULL
  zarr_path <- NULL
  written_formats <- character(0)
  rel_files <- character(0)

  if (format %in% c("h5ad", "both")) {
    h5ad_path <- file.path(out_dir, "adata.h5ad")
    anndataR::write_h5ad(ad, h5ad_path, mode = "w")
    written_formats <- c(written_formats, "h5ad")
    rel_files <- c(rel_files, "adata.h5ad")
  }
  if (format %in% c("zarr", "both")) {
    zarr_path <- file.path(out_dir, "adata.zarr")
    anndataR::write_zarr(ad, zarr_path, mode = "w")
    written_formats <- c(written_formats, "zarr")
    rel_files <- c(rel_files, "adata.zarr")
  }

  obs_parquet <- NULL
  obsm_parquets <- character(0)
  has_parquet <- FALSE
  reds <- SeuratObject::Reductions(obj)

  if (isTRUE(include_parquet) && .ts_s3_parquet_available()) {
    has_parquet <- TRUE
    meta_df <- .ts_s3_sanitize_df(obj@meta.data)
    obs_df <- cbind(data.frame(cell_id = rownames(obj@meta.data), stringsAsFactors = FALSE), meta_df)
    obs_parquet <- file.path(out_dir, "obs.parquet")
    .ts_s3_parquet_write(obs_df, obs_parquet)
    rel_files <- c(rel_files, "obs.parquet")

    if (length(reds) > 0L) {
      obsm_dir <- file.path(out_dir, "obsm")
      dir.create(obsm_dir, recursive = TRUE, showWarnings = FALSE)
      for (red in reds) {
        if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", red)) next
        emb <- tryCatch(SeuratObject::Embeddings(obj, reduction = red), error = function(e) NULL)
        if (!is.null(emb) && nrow(emb) > 0L && ncol(emb) > 0L) {
          emb_df <- as.data.frame(emb, stringsAsFactors = FALSE)
          emb_df <- cbind(data.frame(cell_id = rownames(emb), stringsAsFactors = FALSE), emb_df)
          pq_file <- file.path(obsm_dir, paste0(red, ".parquet"))
          .ts_s3_parquet_write(emb_df, pq_file)
          obsm_parquets <- c(obsm_parquets, pq_file)
          rel_files <- c(rel_files, file.path("obsm", paste0(red, ".parquet")))
        }
      }
    }
  }

  manifest <- list(
    contract = "biomentat-s3-store/v1",
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    assay = assay,
    n_cells = as.integer(ncol(obj)),
    n_genes = as.integer(nrow(obj[[assay]])),
    formats = as.list(written_formats),
    reductions = as.list(reds),
    has_parquet = isTRUE(has_parquet),
    files = as.list(rel_files)
  )
  manifest_path <- file.path(out_dir, "store_manifest.json")
  jsonlite::write_json(manifest, manifest_path, auto_unbox = TRUE, pretty = TRUE)

  list(
    ok = TRUE,
    out_dir = out_dir,
    manifest_path = manifest_path,
    h5ad_path = h5ad_path,
    zarr_path = zarr_path,
    obs_parquet = obs_parquet,
    obsm_parquets = obsm_parquets,
    n_cells = as.integer(ncol(obj)),
    n_genes = as.integer(nrow(obj[[assay]])),
    reductions = reds,
    formats = written_formats
  )
}

#' Inspect an S3 store (.h5ad, .zarr, or store directory) lazily without loading X or obsm
#'
#' @param path Path to an S3 store directory, `.zarr` directory, or `.h5ad` file.
#' @param allowed_roots Optional character vector of allowlisted roots for path confinement.
#' @return Named list with `ok`, `store_type`, `n_cells`, `n_genes`, `obs_cols`,
#'   `reductions`, `formats`, `layers`, `has_spatial`, `has_bpcells_gene_major`, `backend`.
ts_inspect_s3_store <- function(path, allowed_roots = NULL) {
  resolved <- .ts_s3_resolve_target(path, allowed_roots = allowed_roots)
  if (!isTRUE(resolved$ok)) {
    return(list(ok = FALSE, error = resolved$error, state = resolved$state))
  }
  target <- resolved$zarr_path %||% resolved$h5ad_path
  lazy_target_type <- if (!is.null(resolved$zarr_path)) "zarr" else "h5ad"
  lazy_keys <- .ts_s3_lazy_anndata_keys(target, lazy_target_type)

  obs_cols <- character(0)
  n_cells <- NA_integer_
  backend <- lazy_keys$backend

  if (!is.null(resolved$obs_parquet) && file.exists(resolved$obs_parquet)) {
    pm <- .ts_s3_parquet_meta(resolved$obs_parquet)
    if (isTRUE(pm$ok)) {
      n_cells <- pm$n_rows
      obs_cols <- setdiff(pm$columns, "cell_id")
      backend <- pm$backend
    }
  }
  if (is.na(n_cells) && !is.na(lazy_keys$n_cells)) {
    n_cells <- lazy_keys$n_cells
  }
  if (length(obs_cols) == 0L && length(lazy_keys$obs_cols) > 0L) {
    obs_cols <- setdiff(lazy_keys$obs_cols, "cell_id")
  }
  if ((is.na(n_cells) || length(obs_cols) == 0L) && !is.null(target) &&
      requireNamespace("anndataR", quietly = TRUE)) {
    obs_df <- tryCatch(anndataR::read_elem(target, "obs"), error = function(e) NULL)
    if (is.data.frame(obs_df)) {
      if (is.na(n_cells)) n_cells <- as.integer(nrow(obs_df))
      if (length(obs_cols) == 0L) obs_cols <- setdiff(colnames(obs_df), "cell_id")
      if (identical(backend, "none")) backend <- "anndataR"
    }
  }
  if (is.na(n_cells) && !is.null(resolved$manifest$n_cells)) {
    n_cells <- as.integer(resolved$manifest$n_cells)
  }

  n_genes <- if (!is.null(resolved$manifest$n_genes)) as.integer(resolved$manifest$n_genes) else NA_integer_
  if (is.na(n_genes) && !is.na(lazy_keys$n_genes)) {
    n_genes <- lazy_keys$n_genes
  }
  if (is.na(n_genes) && !is.null(target) && requireNamespace("anndataR", quietly = TRUE)) {
    var_df <- tryCatch(anndataR::read_elem(target, "var"), error = function(e) NULL)
    if (is.data.frame(var_df)) n_genes <- as.integer(nrow(var_df))
  }

  reds <- character(0)
  if (!is.null(resolved$obsm_dir)) {
    pq <- list.files(resolved$obsm_dir, pattern = "\\.parquet$", full.names = FALSE)
    reds <- sub("\\.parquet$", "", pq)
  }
  if (length(reds) == 0L && !is.null(resolved$manifest$reductions)) {
    reds <- as.character(unlist(resolved$manifest$reductions))
  }
  if (length(reds) == 0L && length(lazy_keys$obsm_keys) > 0L) {
    reds <- lazy_keys$obsm_keys
  }

  fmts <- character(0)
  if (!is.null(resolved$zarr_path)) fmts <- c(fmts, "zarr")
  if (!is.null(resolved$h5ad_path)) fmts <- c(fmts, "h5ad")
  if (!is.null(resolved$obs_parquet)) fmts <- c(fmts, "parquet")
  if (!is.null(resolved$bpcells_gene_major_dir)) fmts <- c(fmts, "bpcells_gene_major")

  list(
    ok = TRUE,
    store_type = resolved$store_type,
    path = resolved$path,
    n_cells = as.integer(n_cells),
    n_genes = as.integer(n_genes),
    obs_cols = obs_cols,
    reductions = reds,
    layers = lazy_keys$layers,
    has_spatial = isTRUE(lazy_keys$has_spatial),
    has_bpcells_gene_major = !is.null(resolved$bpcells_gene_major_dir),
    formats = fmts,
    backend = backend,
    manifest = resolved$manifest,
    error = NULL
  )
}

#' Read a selective slice (obs, embedding, or single gene) from an S3 store
#'
#' @param path Path to an S3 store directory, `.zarr` directory, or `.h5ad` file.
#' @param what One of `"obs"`, `"embedding"`, `"gene"`.
#' @param name Reduction name (for `"embedding"`) or gene symbol (for `"gene"`).
#' @param columns Optional character vector of `obs` columns to project.
#' @param limit Optional positive integer row limit for `obs`.
#' @param where_col Optional column name for equality/IN filtering on `obs`.
#' @param where_values Optional vector of allowed values for `where_col`.
#' @param max_cells_in_memory Maximum cells allowed for unbacked AnnData `what = "gene"` slice (default `150000L`).
#' @param allowed_roots Optional character vector of allowlisted roots for path confinement.
#' @return Data frame (`obs`), numeric matrix (`embedding`), or named numeric vector (`gene`).
ts_read_s3_slice <- function(path,
                             what = c("obs", "embedding", "gene"),
                             name = NULL,
                             columns = NULL,
                             limit = NULL,
                             where_col = NULL,
                             where_values = NULL,
                             max_cells_in_memory = TS_S3_BPCELLS_CELL_THRESHOLD,
                             allowed_roots = NULL) {
  what <- match.arg(what)
  resolved <- .ts_s3_resolve_target(path, allowed_roots = allowed_roots)
  if (!isTRUE(resolved$ok)) {
    .ts_s3_stop(resolved$error, state = resolved$state %||% "invalid_input")
  }
  target <- resolved$zarr_path %||% resolved$h5ad_path

  lim_val <- NULL
  if (!is.null(limit)) {
    if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) ||
        !is.finite(limit) || limit < 1 || limit != floor(limit)) {
      .ts_s3_stop("Le parametre 'limit' doit etre un entier positif (>= 1).", state = "invalid_input")
    }
    lim_val <- as.integer(limit)
  }

  if (identical(what, "obs")) {
    if (!is.null(resolved$obs_parquet) && file.exists(resolved$obs_parquet)) {
      pm <- .ts_s3_parquet_meta(resolved$obs_parquet)
      avail_cols <- if (isTRUE(pm$ok)) pm$columns else NULL
      if (!is.null(avail_cols)) {
        if (!is.null(columns) && length(columns) > 0L) {
          bad <- setdiff(as.character(columns), avail_cols)
          if (length(bad) > 0L) {
            .ts_s3_stop(sprintf("Colonne(s) introuvable(s) dans obs.parquet : %s", paste(bad, collapse = ", ")),
                        state = "missing_element")
          }
        }
        if (!is.null(where_col) && nzchar(where_col) && !(where_col %in% avail_cols)) {
          .ts_s3_stop(sprintf("Colonne WHERE introuvable dans obs.parquet : '%s'.", where_col),
                      state = "missing_element")
        }
      }
      has_cell_id <- is.null(avail_cols) || ("cell_id" %in% avail_cols)
      req_cols <- if (!is.null(columns) && length(columns) > 0L) {
        unique(c(if (has_cell_id) "cell_id" else character(0), as.character(columns)))
      } else {
        NULL
      }

      use_duckdb <- (!is.null(where_col) && nzchar(where_col)) || !is.null(lim_val)
      if (isTRUE(use_duckdb) &&
          requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)) {
        df <- .ts_s3_duckdb_query(
          resolved$obs_parquet,
          columns = req_cols,
          where_col = where_col,
          where_values = where_values,
          limit = lim_val
        )
      } else if (.ts_s3_parquet_available()) {
        read_cols <- req_cols
        if (!is.null(read_cols) && !is.null(where_col) && nzchar(where_col)) {
          read_cols <- unique(c(read_cols, where_col))
        }
        df <- .ts_s3_parquet_read(resolved$obs_parquet, col_select = read_cols)
        if (!is.null(where_col) && nzchar(where_col) && !is.null(where_values) && length(where_values) > 0L) {
          keep <- as.character(df[[where_col]]) %in% as.character(where_values)
          df <- df[keep, , drop = FALSE]
        }
        if (!is.null(lim_val) && nrow(df) > lim_val) {
          df <- df[seq_len(lim_val), , drop = FALSE]
        }
        if (!is.null(req_cols)) {
          df <- df[, intersect(req_cols, colnames(df)), drop = FALSE]
        }
      } else {
        .ts_s3_stop("Aucun lecteur Parquet (nanoparquet/arrow/duckdb) disponible.",
                    state = "missing_dependency")
      }

      if ("cell_id" %in% colnames(df)) {
        rownames(df) <- as.character(df$cell_id)
        if (is.null(columns) || !("cell_id" %in% as.character(columns))) {
          df$cell_id <- NULL
        }
      }
      return(df)
    }

    if (is.null(target) || !requireNamespace("anndataR", quietly = TRUE)) {
      .ts_s3_stop("Aucune source obs exploitable dans le store S3.", state = "missing_element")
    }
    df <- as.data.frame(anndataR::read_elem(target, "obs"), stringsAsFactors = FALSE)
    if (!is.null(where_col) && nzchar(where_col)) {
      if (!(where_col %in% colnames(df))) {
        .ts_s3_stop(sprintf("Colonne WHERE introuvable dans obs : '%s'.", where_col),
                    state = "missing_element")
      }
      if (!is.null(where_values) && length(where_values) > 0L) {
        df <- df[as.character(df[[where_col]]) %in% as.character(where_values), , drop = FALSE]
      }
    }
    if (!is.null(columns) && length(columns) > 0L) {
      bad <- setdiff(as.character(columns), colnames(df))
      if (length(bad) > 0L) {
        .ts_s3_stop(sprintf("Colonne(s) introuvable(s) dans obs : %s", paste(bad, collapse = ", ")),
                    state = "missing_element")
      }
      df <- df[, unique(as.character(columns)), drop = FALSE]
    }
    if (!is.null(lim_val) && nrow(df) > lim_val) {
      df <- df[seq_len(lim_val), , drop = FALSE]
    }
    return(df)
  }

  if (is.null(name) || !is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
    .ts_s3_stop("Le parametre 'name' est requis pour what = 'embedding' ou 'gene'.",
                state = "invalid_input")
  }

  if (identical(what, "embedding")) {
    safe_name <- .ts_s3_validate_safe_name(name, label = "de reduction")
    if (!is.null(resolved$obsm_dir) && dir.exists(resolved$obsm_dir)) {
      pq_path <- file.path(resolved$obsm_dir, paste0(safe_name, ".parquet"))
      conf_pq <- .ts_s3_confine_path(pq_path, allowed_roots = resolved$obsm_dir)
      if (!isTRUE(conf_pq$ok)) {
        .ts_s3_stop(conf_pq$error, state = "path_traversal")
      }
      if (file.exists(conf_pq$path) && .ts_s3_parquet_available()) {
        df <- .ts_s3_parquet_read(conf_pq$path)
        rn <- if ("cell_id" %in% colnames(df)) as.character(df$cell_id) else NULL
        if ("cell_id" %in% colnames(df)) df$cell_id <- NULL
        mat <- as.matrix(df)
        storage.mode(mat) <- "double"
        if (!is.null(rn)) rownames(mat) <- rn
        return(mat)
      }
    }
    if (is.null(target) || !requireNamespace("anndataR", quietly = TRUE)) {
      .ts_s3_stop(sprintf("Reduction '%s' introuvable dans le store S3.", safe_name),
                  state = "missing_element")
    }
    emb <- tryCatch(anndataR::read_elem(target, paste0("obsm/", safe_name)), error = function(e) NULL)
    if (is.null(emb)) {
      obsm_all <- tryCatch(anndataR::read_elem(target, "obsm"), error = function(e) NULL)
      if (is.list(obsm_all) && safe_name %in% names(obsm_all)) {
        emb <- obsm_all[[safe_name]]
      }
    }
    if (is.null(emb)) {
      .ts_s3_stop(sprintf("Reduction '%s' introuvable dans le store S3.", safe_name),
                  state = "missing_element")
    }
    mat <- as.matrix(emb)
    storage.mode(mat) <- "double"
    if (is.null(rownames(mat))) {
      cids <- .ts_s3_read_obs_names(resolved, target)
      if (!is.null(cids) && length(cids) == nrow(mat)) {
        rownames(mat) <- cids
      }
    }
    return(mat)
  }

  # what == "gene"
  # Fast O(1) disk path when a BPCells gene-major companion directory exists
  if (!is.null(resolved$bpcells_gene_major_dir) &&
      dir.exists(resolved$bpcells_gene_major_dir) &&
      requireNamespace("BPCells", quietly = TRUE)) {
    gm <- BPCells::open_matrix_dir(resolved$bpcells_gene_major_dir)
    if (!(name %in% rownames(gm))) {
      .ts_s3_stop(sprintf("Gene '%s' introuvable dans le store BPCells gene-major.", name),
                  state = "missing_element")
    }
    vec <- as.numeric(as.matrix(gm[name, , drop = FALSE])[1L, ])
    names(vec) <- colnames(gm)
    return(vec)
  }

  if (is.null(target)) {
    .ts_s3_stop("Aucune matrice AnnData (.zarr ou .h5ad) disponible pour lire un gene.",
                state = "missing_matrix")
  }
  if (!requireNamespace("anndataR", quietly = TRUE)) {
    .ts_s3_stop("Le paquet 'anndataR' est requis pour lire un gene depuis AnnData.",
                state = "missing_dependency")
  }

  insp <- ts_inspect_s3_store(path, allowed_roots = allowed_roots)
  if (!is.na(insp$n_cells) && is.numeric(max_cells_in_memory) &&
      is.finite(max_cells_in_memory) && insp$n_cells > max_cells_in_memory) {
    .ts_s3_stop(
      sprintf(
        "Extraction gene '%s' refusee : %d cellules depassent le plafond memoire (%d) sans compagnon BPCells gene-major.",
        name, insp$n_cells, as.integer(max_cells_in_memory)
      ),
      state = "capacity_exceeded"
    )
  }

  var_df <- anndataR::read_elem(target, "var")
  gene_idx <- match(name, rownames(var_df))
  if (is.na(gene_idx)) {
    .ts_s3_stop(sprintf("Gene '%s' introuvable dans le store S3.", name), state = "missing_element")
  }
  cell_names <- .ts_s3_read_obs_names(resolved, target)

  ad_obj <- if (!is.null(resolved$zarr_path)) {
    anndataR::read_zarr(resolved$zarr_path)
  } else {
    anndataR::read_h5ad(resolved$h5ad_path)
  }
  x_mat <- ad_obj$X
  if (is.null(x_mat) && length(ad_obj$layers) > 0L) {
    x_mat <- ad_obj$layers[["data"]] %||% ad_obj$layers[["counts"]] %||% ad_obj$layers[[1L]]
  }
  if (is.null(x_mat)) {
    .ts_s3_stop("Aucune matrice X ou layer disponible dans le store S3.", state = "missing_matrix")
  }
  vec <- as.numeric(x_mat[, gene_idx])
  if (!is.null(cell_names) && length(cell_names) == length(vec)) {
    names(vec) <- cell_names
  }
  vec
}

.ts_s3_attach_parquet_embeddings <- function(seu, resolved, allowed_roots = NULL) {
  if (is.null(resolved$obsm_dir) || !dir.exists(resolved$obsm_dir) || !.ts_s3_parquet_available()) {
    return(seu)
  }
  pq_files <- list.files(resolved$obsm_dir, pattern = "\\.parquet$", full.names = TRUE)
  existing_reds <- SeuratObject::Reductions(seu)
  seu_cells <- colnames(seu)
  for (pq in pq_files) {
    red_name <- sub("\\.parquet$", "", basename(pq))
    if (red_name %in% existing_reds) next
    if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", red_name)) next
    mat <- ts_read_s3_slice(resolved$path, what = "embedding", name = red_name,
                            allowed_roots = allowed_roots)
    if (nrow(mat) != length(seu_cells)) {
      .ts_s3_stop(
        sprintf("Nombre de cellules incompatible pour la reduction '%s' (%d vs %d dans Seurat).",
                red_name, nrow(mat), length(seu_cells)),
        state = "cell_mismatch"
      )
    }
    if (!is.null(rownames(mat))) {
      if (!identical(rownames(mat), seu_cells)) {
        if (setequal(rownames(mat), seu_cells)) {
          mat <- mat[seu_cells, , drop = FALSE]
        } else {
          .ts_s3_stop(
            sprintf("Codes-barres incompatibles pour la reduction '%s' (cell_mismatch).", red_name),
            state = "cell_mismatch"
          )
        }
      }
    } else {
      rownames(mat) <- seu_cells
    }
    key_prefix <- paste0(toupper(gsub("[^A-Za-z0-9]", "", red_name)), "_")
    seu[[red_name]] <- SeuratObject::CreateDimReducObject(
      embeddings = mat,
      key = key_prefix,
      assay = SeuratObject::DefaultAssay(seu)
    )
  }
  seu
}

#' Import an S3 store (.zarr, .h5ad, or S3 directory) back into a Seurat object
#'
#' @param path Path to an S3 store directory, `.zarr` directory, or `.h5ad` file.
#' @param prefer Preferred format when both `.zarr` and `.h5ad` exist (`"zarr"` or `"h5ad"`).
#' @param max_cells_in_memory S4 threshold above which import routes to BPCells on-disk (default `150000L`).
#' @param allow_large_in_memory Logical; allow full in-memory import above `max_cells_in_memory` (default `FALSE`).
#' @param allowed_roots Optional character vector of allowlisted roots for path confinement.
#' @return A `Seurat` object with `@misc$s3_store_path` and `@misc$s3_store_contract` set.
ts_import_s3_store <- function(path,
                               prefer = c("zarr", "h5ad"),
                               max_cells_in_memory = TS_S3_BPCELLS_CELL_THRESHOLD,
                               allow_large_in_memory = FALSE,
                               allowed_roots = NULL) {
  prefer <- match.arg(prefer)
  resolved <- .ts_s3_resolve_target(path, allowed_roots = allowed_roots)
  if (!isTRUE(resolved$ok)) {
    .ts_s3_stop(resolved$error, state = resolved$state %||% "invalid_input")
  }
  if (is.null(resolved$zarr_path) && is.null(resolved$h5ad_path)) {
    .ts_s3_stop(
      "Store S3 sans matrice AnnData (adata.zarr ou adata.h5ad introuvable — store Parquet-only non importable en Seurat).",
      state = "missing_matrix"
    )
  }

  insp <- ts_inspect_s3_store(path, allowed_roots = allowed_roots)
  if (!isTRUE(allow_large_in_memory) && !is.na(insp$n_cells) &&
      is.numeric(max_cells_in_memory) && is.finite(max_cells_in_memory) &&
      insp$n_cells > max_cells_in_memory) {
    if (!is.null(resolved$h5ad_path) && requireNamespace("BPCells", quietly = TRUE)) {
      mat <- BPCells::open_matrix_anndata_hdf5(resolved$h5ad_path)
      bp_dir <- tempfile(pattern = "biomentat_s3_bpcells_")
      BPCells::write_matrix_dir(mat = mat, dir = bp_dir, overwrite = TRUE)
      disk_mat <- BPCells::open_matrix_dir(dir = bp_dir)
      seu <- SeuratObject::CreateSeuratObject(counts = disk_mat)
      if (!is.null(resolved$obs_parquet) && file.exists(resolved$obs_parquet) && .ts_s3_parquet_available()) {
        obs_df <- ts_read_s3_slice(resolved$path, what = "obs", allowed_roots = allowed_roots)
        if (is.data.frame(obs_df) && nrow(obs_df) == ncol(seu) && setequal(rownames(obs_df), colnames(seu))) {
          obs_df <- obs_df[colnames(seu), , drop = FALSE]
          seu <- SeuratObject::AddMetaData(seu, metadata = obs_df)
        }
      }
      seu <- .ts_s3_attach_parquet_embeddings(seu, resolved, allowed_roots = allowed_roots)
      seu@misc$s3_bpcells_routed <- TRUE
      seu@misc$s3_bpcells_dir <- bp_dir
      seu@misc$s3_store_path <- resolved$path
      seu@misc$s3_store_contract <- "biomentat-s3-store/v1"
      return(seu)
    }
    .ts_s3_stop(
      sprintf(
        "Import S3 refuse en memoire : %d cellules > seuil S4 (%d) et aucun backing BPCells .h5ad disponible (passez allow_large_in_memory = TRUE pour forcer).",
        insp$n_cells, as.integer(max_cells_in_memory)
      ),
      state = "capacity_exceeded"
    )
  }

  if (!requireNamespace("anndataR", quietly = TRUE)) {
    .ts_s3_stop("Le paquet 'anndataR' est requis pour l'import S3.", state = "missing_dependency")
  }

  use_zarr <- if (identical(prefer, "zarr")) !is.null(resolved$zarr_path) else is.null(resolved$h5ad_path)
  seu <- if (use_zarr) {
    anndataR::read_zarr(resolved$zarr_path, as = "Seurat")
  } else {
    anndataR::read_h5ad(resolved$h5ad_path, as = "Seurat")
  }

  seu <- .ts_s3_drop_duplicate_x_layer(seu)
  seu <- .ts_s3_attach_parquet_embeddings(seu, resolved, allowed_roots = allowed_roots)
  seu@misc$s3_store_path <- resolved$path
  seu@misc$s3_store_contract <- "biomentat-s3-store/v1"
  seu
}

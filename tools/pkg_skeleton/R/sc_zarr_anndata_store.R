# =============================================================================
# tools/pkg_skeleton/R/sc_zarr_anndata_store.R — S3 Chunked Zarr / AnnData / Parquet Store
# =============================================================================
# Pure R functions (zero Shiny dependency) for bidirectional Seurat <->
# AnnData (.h5ad) / Chunked Zarr (.zarr) / Parquet interchange and selective
# slice inspection without loading full count matrices when metadata/embeddings
# are requested.
# =============================================================================

.ts_s3_null_coalesce <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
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

.ts_s3_resolve_target <- function(path) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path) || !file.exists(path)) {
    return(list(ok = FALSE, error = paste0("Chemin introuvable : ", as.character(path)[1L])))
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
      manifest = NULL
    ))
  }
  if (is_dir && file.exists(file.path(norm_path, "store_manifest.json"))) {
    man <- tryCatch(
      jsonlite::read_json(file.path(norm_path, "store_manifest.json"), simplifyVector = TRUE),
      error = function(e) NULL
    )
    h5_p <- file.path(norm_path, "adata.h5ad")
    zr_p <- file.path(norm_path, "adata.zarr")
    ob_p <- file.path(norm_path, "obs.parquet")
    om_d <- file.path(norm_path, "obsm")
    return(list(
      ok = TRUE,
      store_type = "s3_dir",
      path = norm_path,
      h5ad_path = if (file.exists(h5_p)) h5_p else NULL,
      zarr_path = if (dir.exists(zr_p)) zr_p else NULL,
      obs_parquet = if (file.exists(ob_p)) ob_p else NULL,
      obsm_dir = if (dir.exists(om_d)) om_d else NULL,
      manifest = man
    ))
  }
  list(ok = FALSE, error = paste0("Format S3 non reconnu : ", norm_path))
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
    stop("ts_export_s3_store() requiert un objet Seurat.", call. = FALSE)
  }
  if (!requireNamespace("anndataR", quietly = TRUE)) {
    stop("Le paquet 'anndataR' est requis pour l'export S3.", call. = FALSE)
  }
  format <- match.arg(format)
  assay <- .ts_s3_null_coalesce(assay, SeuratObject::DefaultAssay(obj))
  if (!(assay %in% SeuratObject::Assays(obj))) {
    stop(sprintf("Assay '%s' absent de l'objet Seurat.", assay), call. = FALSE)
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

  if (isTRUE(include_parquet) && requireNamespace("arrow", quietly = TRUE)) {
    has_parquet <- TRUE
    meta_df <- .ts_s3_sanitize_df(obj@meta.data)
    obs_df <- cbind(data.frame(cell_id = rownames(obj@meta.data), stringsAsFactors = FALSE), meta_df)
    obs_parquet <- file.path(out_dir, "obs.parquet")
    arrow::write_parquet(obs_df, obs_parquet)
    rel_files <- c(rel_files, "obs.parquet")

    if (length(reds) > 0L) {
      obsm_dir <- file.path(out_dir, "obsm")
      dir.create(obsm_dir, recursive = TRUE, showWarnings = FALSE)
      for (red in reds) {
        emb <- tryCatch(SeuratObject::Embeddings(obj, reduction = red), error = function(e) NULL)
        if (!is.null(emb) && nrow(emb) > 0L && ncol(emb) > 0L) {
          emb_df <- as.data.frame(emb, stringsAsFactors = FALSE)
          emb_df <- cbind(data.frame(cell_id = rownames(emb), stringsAsFactors = FALSE), emb_df)
          pq_file <- file.path(obsm_dir, paste0(red, ".parquet"))
          arrow::write_parquet(emb_df, pq_file)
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

#' Inspect an S3 store (.h5ad, .zarr, or store directory) without loading X
#'
#' @param path Path to an S3 store directory, `.zarr` directory, or `.h5ad` file.
#' @return Named list with `ok`, `store_type`, `n_cells`, `n_genes`, `obs_cols`, `reductions`, `formats`.
ts_inspect_s3_store <- function(path) {
  resolved <- .ts_s3_resolve_target(path)
  if (!isTRUE(resolved$ok)) {
    return(list(ok = FALSE, error = resolved$error))
  }
  target <- resolved$zarr_path %||% resolved$h5ad_path
  obs_df <- NULL
  if (!is.null(resolved$obs_parquet) && requireNamespace("arrow", quietly = TRUE)) {
    obs_df <- tryCatch(as.data.frame(arrow::read_parquet(resolved$obs_parquet)), error = function(e) NULL)
  }
  if (is.null(obs_df) && !is.null(target) && requireNamespace("anndataR", quietly = TRUE)) {
    obs_df <- tryCatch(anndataR::read_elem(target, "obs"), error = function(e) NULL)
  }
  obs_cols <- if (is.data.frame(obs_df)) setdiff(colnames(obs_df), "cell_id") else character(0)
  n_cells <- if (is.data.frame(obs_df)) nrow(obs_df) else resolved$manifest$n_cells %||% NA_integer_

  n_genes <- resolved$manifest$n_genes %||% NA_integer_
  if (is.na(n_genes) && !is.null(target) && requireNamespace("anndataR", quietly = TRUE)) {
    var_df <- tryCatch(anndataR::read_elem(target, "var"), error = function(e) NULL)
    if (is.data.frame(var_df)) n_genes <- nrow(var_df)
  }

  reds <- character(0)
  if (!is.null(resolved$obsm_dir)) {
    pq <- list.files(resolved$obsm_dir, pattern = "\\.parquet$", full.names = FALSE)
    reds <- sub("\\.parquet$", "", pq)
  }
  if (length(reds) == 0L && !is.null(resolved$manifest$reductions)) {
    reds <- as.character(unlist(resolved$manifest$reductions))
  }
  if (length(reds) == 0L && !is.null(target) && requireNamespace("anndataR", quietly = TRUE)) {
    obsm <- tryCatch(anndataR::read_elem(target, "obsm"), error = function(e) NULL)
    if (is.list(obsm)) reds <- names(obsm)
  }

  fmts <- character(0)
  if (!is.null(resolved$zarr_path)) fmts <- c(fmts, "zarr")
  if (!is.null(resolved$h5ad_path)) fmts <- c(fmts, "h5ad")
  if (!is.null(resolved$obs_parquet)) fmts <- c(fmts, "parquet")

  list(
    ok = TRUE,
    store_type = resolved$store_type,
    path = resolved$path,
    n_cells = as.integer(n_cells),
    n_genes = as.integer(n_genes),
    obs_cols = obs_cols,
    reductions = reds,
    formats = fmts,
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
#' @return Data frame (`obs`), numeric matrix (`embedding`), or named numeric vector (`gene`).
ts_read_s3_slice <- function(path, what = c("obs", "embedding", "gene"), name = NULL,
                             columns = NULL, limit = NULL) {
  what <- match.arg(what)
  resolved <- .ts_s3_resolve_target(path)
  if (!isTRUE(resolved$ok)) {
    stop(resolved$error, call. = FALSE)
  }
  target <- resolved$zarr_path %||% resolved$h5ad_path

  if (identical(what, "obs")) {
    if (!is.null(resolved$obs_parquet) && (!is.null(columns) || !is.null(limit)) &&
        exists("ts_duckdb_available", mode = "function") && ts_duckdb_available()) {
      req_cols <- if (!is.null(columns)) unique(c("cell_id", as.character(columns))) else NULL
      df <- ts_duckdb_query_parquet(resolved$obs_parquet, columns = req_cols, limit = limit)
      if ("cell_id" %in% colnames(df)) {
        rownames(df) <- df$cell_id
        if (is.null(columns) || !("cell_id" %in% columns)) df$cell_id <- NULL
      }
      return(df)
    }
    if (!is.null(resolved$obs_parquet) && requireNamespace("arrow", quietly = TRUE)) {
      df <- as.data.frame(arrow::read_parquet(resolved$obs_parquet), stringsAsFactors = FALSE)
      if ("cell_id" %in% colnames(df)) {
        rownames(df) <- df$cell_id
        df$cell_id <- NULL
      }
      if (!is.null(columns)) df <- df[, intersect(columns, colnames(df)), drop = FALSE]
      if (!is.null(limit)) df <- df[seq_len(min(nrow(df), as.integer(limit[1L]))), , drop = FALSE]
      return(df)
    }
    df <- anndataR::read_elem(target, "obs")
    if (!is.null(columns) && is.data.frame(df)) df <- df[, intersect(columns, colnames(df)), drop = FALSE]
    if (!is.null(limit) && is.data.frame(df)) df <- df[seq_len(min(nrow(df), as.integer(limit[1L]))), , drop = FALSE]
    return(df)
  }

  if (is.null(name) || !is.character(name) || length(name) != 1L || !nzchar(name)) {
    stop("Le parametre 'name' est requis pour what = 'embedding' ou 'gene'.", call. = FALSE)
  }

  if (identical(what, "embedding")) {
    if (!is.null(resolved$obsm_dir)) {
      pq_path <- file.path(resolved$obsm_dir, paste0(name, ".parquet"))
      if (file.exists(pq_path) && requireNamespace("arrow", quietly = TRUE)) {
        df <- as.data.frame(arrow::read_parquet(pq_path), stringsAsFactors = FALSE)
        rn <- if ("cell_id" %in% colnames(df)) df$cell_id else NULL
        df$cell_id <- NULL
        mat <- as.matrix(df)
        storage.mode(mat) <- "double"
        if (!is.null(rn)) rownames(mat) <- rn
        return(mat)
      }
    }
    emb <- tryCatch(anndataR::read_elem(target, paste0("obsm/", name)), error = function(e) NULL)
    if (is.null(emb)) {
      obsm_all <- tryCatch(anndataR::read_elem(target, "obsm"), error = function(e) NULL)
      if (is.list(obsm_all) && name %in% names(obsm_all)) {
        emb <- obsm_all[[name]]
      }
    }
    if (is.null(emb)) {
      stop(sprintf("Reduction '%s' introuvable dans le store S3.", name), call. = FALSE)
    }
    return(as.matrix(emb))
  }

  # what == "gene"
  var_df <- anndataR::read_elem(target, "var")
  gene_idx <- match(name, rownames(var_df))
  if (is.na(gene_idx)) {
    stop(sprintf("Gene '%s' introuvable dans le store S3.", name), call. = FALSE)
  }
  obs_df <- ts_read_s3_slice(path, what = "obs")
  cell_names <- rownames(obs_df)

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
    stop("Aucune matrice X ou layer disponible dans le store S3.", call. = FALSE)
  }
  vec <- as.numeric(x_mat[, gene_idx])
  names(vec) <- cell_names
  vec
}

#' Import an S3 store (.zarr or .h5ad) back into a Seurat object
#'
#' @param path Path to an S3 store directory, `.zarr` directory, or `.h5ad` file.
#' @param prefer Preferred format when both `.zarr` and `.h5ad` exist (`"zarr"` or `"h5ad"`).
#' @return A `Seurat` object with `@misc$s3_store_path` set.
ts_import_s3_store <- function(path, prefer = c("zarr", "h5ad")) {
  prefer <- match.arg(prefer)
  if (!requireNamespace("anndataR", quietly = TRUE)) {
    stop("Le paquet 'anndataR' est requis pour l'import S3.", call. = FALSE)
  }
  resolved <- .ts_s3_resolve_target(path)
  if (!isTRUE(resolved$ok)) {
    stop(resolved$error, call. = FALSE)
  }

  use_zarr <- if (identical(prefer, "zarr")) !is.null(resolved$zarr_path) else is.null(resolved$h5ad_path)
  seu <- if (use_zarr) {
    anndataR::read_zarr(resolved$zarr_path, as = "Seurat")
  } else {
    anndataR::read_h5ad(resolved$h5ad_path, as = "Seurat")
  }

  if (!is.null(resolved$obsm_dir) && requireNamespace("arrow", quietly = TRUE)) {
    pq_files <- list.files(resolved$obsm_dir, pattern = "\\.parquet$", full.names = TRUE)
    existing_reds <- SeuratObject::Reductions(seu)
    for (pq in pq_files) {
      red_name <- sub("\\.parquet$", "", basename(pq))
      if (!(red_name %in% existing_reds)) {
        mat <- ts_read_s3_slice(resolved$path, what = "embedding", name = red_name)
        key_prefix <- paste0(toupper(gsub("[^A-Za-z0-9]", "", red_name)), "_")
        seu[[red_name]] <- SeuratObject::CreateDimReducObject(
          embeddings = mat,
          key = key_prefix,
          assay = SeuratObject::DefaultAssay(seu)
        )
      }
    }
  }

  seu@misc$s3_store_path <- resolved$path
  seu
}

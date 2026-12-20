# =============================================================================
# helpers_sc_bpcells.R — Disk-backed (BPCells) pipeline support (Step-3.7A)
# =============================================================================
# "Intelligent" BPCells integration for the FULL SC pipeline (not just import):
#   - Large objects get their raw counts converted to an on-disk BPCells
#     matrix BEFORE Normalisation/PCA, so the pipeline never has to hold the
#     full genes x cells matrix in RAM.
#   - ScaleData() is redirected through smart_scale_data(), which restricts
#     scaling to VariableFeatures by default -- Seurat's own ScaleData()
#     default (features=NULL) scales EVERY gene, which is the single biggest
#     RAM trap in a routine pipeline, independent of whether counts are
#     disk-backed or not (a dense 30-40k-gene x N-cell matrix is the actual
#     memory blow-up, not the sparse raw counts).
#   - ensure_genes_scaled() extends scale.data coverage on demand for
#     DoHeatmap() calls on arbitrary marker genes that fall outside
#     VariableFeatures, without ever re-scaling the whole assay.
#
# Depends on: Seurat (v5, Assay5), BPCells (optional -- checked at call time,
# app degrades gracefully to the standard in-memory pipeline if absent).
# =============================================================================

#' Is the BPCells package installed?
.bpcells_available <- function() requireNamespace("BPCells", quietly = TRUE)

#' Current storage backend of a Seurat object's RNA counts layer.
#' @param obj Seurat object.
#' @return "disk" (BPCells/DelayedArray-backed) or "memory" (dense/dgCMatrix).
sc_backend_status <- function(obj) {
  if (is.null(obj) || !"RNA" %in% names(obj@assays)) return("memory")
  mat <- tryCatch(
    GetAssayData(obj, assay = "RNA", layer = "counts"),
    error = function(e) tryCatch(GetAssayData(obj, assay = "RNA", slot = "counts"),
                                 error = function(e2) NULL)
  )
  if (is.null(mat)) return("memory")
  if (inherits(mat, "IterableMatrix") || inherits(mat, "DelayedMatrix")) "disk" else "memory"
}

#' Convert a Seurat object's raw counts to an on-disk BPCells matrix.
#'
#' Writes counts to `dir` (a fresh tempdir() subdirectory by default) and
#' rebuilds a lean Seurat object pointing at that on-disk matrix, carrying
#' over the COMPLETE cell metadata (`obj@meta.data`, design columns included).
#' Any existing normalization/PCA/UMAP/clusters is
#' lost -- same constraint as ID mapping (mod_sc_mapping.R): this MUST run
#' BEFORE Normalisation, right after QC.
#'
#' No-op (returns obj unchanged, `already_disk=TRUE`) if the object is
#' already disk-backed, so callers can call this unconditionally.
#'
#' @param obj Seurat object (raw counts in the RNA assay).
#' @param dir Target directory. NULL (default, recommended) uses a fresh
#'   tempfile() path -- callers should register it for cleanup via
#'   `session$onSessionEnded(function() unlink(dir, recursive=TRUE))`, since
#' @param dir Target directory for the BPCells cell-major matrix. NULL creates a
#'   fresh tempfile("bpcells_pipeline_").
#' @param create_gene_major Logical (default FALSE): when TRUE, also persists a
#'   companion gene-major (row-major) BPCells directory (`<dir>_genemajor`) and
#'   records its path in `object@misc$bpcells_gene_major_dir` (Track 1 S2).
#' @return list(object, dir, gene_major_dir, n_cells, n_genes, already_disk).
convert_seurat_to_bpcells <- function(obj, dir = NULL, create_gene_major = FALSE) {
  if (!.bpcells_available())
    stop(errorCondition("Package 'BPCells' non installé. Installez-le via remotes::install_github('bnprks/BPCells/r').", class = "sc_bpcells_error"))

  if (sc_backend_status(obj) == "disk") {
    gm_dir <- obj@misc$bpcells_gene_major_dir %||% NULL
    if (isTRUE(create_gene_major) && (is.null(gm_dir) || !dir.exists(gm_dir))) {
      gm_res <- ensure_bpcells_gene_major(obj)
      obj <- gm_res$object
      gm_dir <- gm_res$dir
    }
    return(list(object = obj, dir = NULL, gene_major_dir = gm_dir,
                n_cells = ncol(obj), n_genes = nrow(obj), already_disk = TRUE))
  }

  if (is.null(dir)) dir <- tempfile(pattern = "bpcells_pipeline_")

  counts <- tryCatch(
    GetAssayData(obj, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts")
  )
  if (!inherits(counts, "dgCMatrix")) counts <- methods::as(counts, "CsparseMatrix")

  BPCells::write_matrix_dir(mat = counts, dir = dir, overwrite = TRUE)
  disk_mat <- BPCells::open_matrix_dir(dir = dir)

  new_obj <- CreateSeuratObject(counts = disk_mat, meta.data = obj@meta.data,
                                project = Project(obj))
  new_obj@misc$bpcells_cell_major_dir <- dir
  gm_dir <- NULL
  if (isTRUE(create_gene_major)) {
    gm_res <- ensure_bpcells_gene_major(new_obj, dir = paste0(dir, "_genemajor"))
    new_obj <- gm_res$object
    gm_dir <- gm_res$dir
  }

  list(object = new_obj, dir = dir, gene_major_dir = gm_dir,
       n_cells = ncol(new_obj), n_genes = nrow(new_obj), already_disk = FALSE)
}

#' ScaleData() restricted to a RAM-safe gene set (Step-3.7A default).
#'
#' Seurat's `ScaleData(features=NULL)` scales EVERY gene by default -- for a
#' 30-40k-gene assay this densifies the full genes x cells matrix into RAM
#' even though only the ~2000 variable features are ever used downstream
#' (PCA). This wrapper scales VariableFeatures(obj) plus any `extra_features`
#' the caller explicitly needs (e.g. marker genes about to be Heatmap'd),
#' and nothing else -- works identically for in-memory and disk-backed assays.
#'
#' @param obj Seurat object with NormalizeData()+FindVariableFeatures() already run.
#' @param extra_features Additional gene symbols to include.
#' @param vars.to.regress Optionnel (jalon SF, 2026-11-09) : colonnes metadata
#'   passées à `ScaleData(vars.to.regress = ...)` — ex. "CC.Difference"
#'   (S − G2M, défaut fiche §3-SF) ou c("S.Score","G2M.Score") (option
#'   complète). NULL (défaut) = comportement historique strict. L'appelant
#'   NE doit PAS l'utiliser sur un objet BPCells on-disk (régression ScaleData
#'   non garantie disk-backed — garde côté pipeline).
#' @return Seurat object with scale.data covering VariableFeatures ∪ extra_features.
smart_scale_data <- function(obj, extra_features = character(0),
                             vars.to.regress = NULL) {
  var_feat <- tryCatch(VariableFeatures(obj), error = function(e) character(0))
  if (length(var_feat) == 0) {
    # FIX P1.1 Lead G (audit externe #4 §4, 2026-11-12) : le repli silencieux
    # historique `var_feat <- rownames(obj)` scalait TOUS les gènes — précisé-
    # ment quand la sélection HVG amont est absente ou a échoué — sous une
    # étiquette « RAM-safe ». Politique bornée explicite : sélection HVG vst
    # (plafond Seurat 2000) exécutée ICI et TRACÉE par un warning ; si elle ne
    # produit rien, erreur actionable — jamais de scaling du génome entier
    # silencieux.
    warning("smart_scale_data() : VariableFeatures vide (FindVariableFeatures non exécuté en amont ?) — sélection HVG bornée explicite (vst, nfeatures=2000) au lieu du scaling du génome entier.",
            call. = FALSE)
    obj <- tryCatch(
      Seurat::FindVariableFeatures(obj, selection.method = "vst",
                                   nfeatures = 2000L, verbose = FALSE),
      error = function(e) obj)
    var_feat <- tryCatch(VariableFeatures(obj), error = function(e) character(0))
    if (length(var_feat) == 0) {
      stop(errorCondition(
        paste0("smart_scale_data() : aucune feature variable sélectionnable ",
               "(HVG vst vide) — refus de scaler tout le génome. Exécutez ",
               "FindVariableFeatures() en amont ou vérifiez l'objet (gènes ",
               "constants / objet dégénéré)."),
        class = "sc_bpcells_error"))
    }
  }
  feats <- unique(c(var_feat, intersect(extra_features, rownames(obj))))
  if (is.null(vars.to.regress)) {
    ScaleData(obj, features = feats, verbose = FALSE)
  } else {
    ScaleData(obj, features = feats, vars.to.regress = vars.to.regress,
              verbose = FALSE)
  }
}

#' Ensure a set of genes are covered by scale.data before a DoHeatmap() call,
#' extending coverage (VariableFeatures ∪ already-scaled ∪ requested genes)
#' rather than ever re-scaling the FULL assay just to plot a handful of
#' marker genes that happen to fall outside VariableFeatures.
#'
#' Note: Seurat's ScaleData() replaces (not merges) the scale.data slot for
#' the `features=` it's given, so this recomputes the small combined set each
#' time it's called rather than being a true incremental cache -- still cheap
#' (a few thousand genes at most, never the full 30-40k-gene assay), which is
#' the actual RAM-safety property being preserved here.
#'
#' @param obj Seurat object (NormalizeData() already run).
#' @param genes Gene symbols the caller is about to plot.
#' @return Seurat object, scale.data extended to cover `genes` if needed.
ensure_genes_scaled <- function(obj, genes) {
  genes <- intersect(genes, rownames(obj))
  if (!length(genes)) return(obj)
  scaled_now <- tryCatch(rownames(GetAssayData(obj, layer = "scale.data")),
                         error = function(e) character(0))
  if (all(genes %in% scaled_now)) return(obj)
  ScaleData(obj, features = unique(c(scaled_now, genes)), verbose = FALSE)
}

#' Re-orient a disk-backed (BPCells) object's counts to row-major (gene-major)
#' storage before FindAllMarkers()/find_correlated_genes() (Step-3.8).
#'
#' Seurat/BPCells warns: "Column-major order detected; FindMarkers requires
#' row-major order. Consider first running BPCells::transpose_storage_order()
#' to avoid repeated transpositions." -- BPCells' default write orientation
#' (from convert_seurat_to_bpcells()) is cell-major (column-major), matching
#' how counts are read during import/QC/normalization; marker tests instead
#' scan gene-by-gene (row-major), so without this step every FindAllMarkers
#' call silently re-transposes internally, repeatedly, which is the actual
#' reason marker/correlation calculations can crawl on a disk-backed dataset
#' even after RAM-safety cell subsampling.
#'
#' Deliberately meant to be called AFTER subsample_seurat_for_analysis() by
#' its callers (mod_sc_markers.R, mod_sc_corr.R, mod_sc.R auto-pipeline) --
#' transposing the FULL multi-million-cell matrix would itself be a slow full
#' disk rewrite; transposing the already-capped subsample (typically a few
#' hundred thousand cells at most) is comparatively cheap and one-time.
#'
#' Fully defensive: no-op (returns `obj` unchanged) if the object isn't
#' disk-backed, if BPCells is unavailable, or if the transpose call itself
#' fails for any reason (API surface not guaranteed stable across BPCells
#' versions) -- callers never need their own tryCatch around this.
#'
#' @param obj Seurat object, ideally already cell-count-capped.
#' @param dir Target directory for the transposed copy. NULL uses tempfile().
#' @return list(object, dir, transposed). `dir` is NULL when transposed==FALSE
#'   (nothing written, nothing to clean up); when TRUE, caller should schedule
#'   `unlink(dir, recursive=TRUE)` (e.g. via session$onSessionEnded()).
optimize_bpcells_for_markers <- function(obj, dir = NULL) {
  no_op <- list(object = obj, dir = NULL, transposed = FALSE)
  if (!.bpcells_available() || sc_backend_status(obj) != "disk") return(no_op)

  mat <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"), error = function(e) NULL)
  if (is.null(mat) || !inherits(mat, "IterableMatrix")) return(no_op)

  if (is.null(dir)) dir <- tempfile(pattern = "bpcells_rowmajor_")

  result <- tryCatch({
    row_major <- BPCells::transpose_storage_order(mat)
    BPCells::write_matrix_dir(mat = row_major, dir = dir, overwrite = TRUE)
    disk_mat  <- BPCells::open_matrix_dir(dir = dir)

    meta_keep <- obj@meta.data
    new_obj   <- CreateSeuratObject(counts = disk_mat, meta.data = meta_keep, project = Project(obj))
    new_obj   <- tryCatch(
      Seurat::NormalizeData(new_obj, verbose = FALSE),
      error = function(e) new_obj
    )
    list(object = new_obj, dir = dir, transposed = TRUE)
  }, error = function(e) NULL)

  if (is.null(result)) return(no_op)
  result
}

#' Detect and normalize legacy AnnData `.h5ad` sparse layout & orientation.
#'
#' Modern AnnData (>= 0.8) records `encoding-type` (`"csr_matrix"`,
#' `"csc_matrix"`, or `"array"`) on `/X` and layers, whereas legacy `.h5ad`
#' files often omit `encoding-type` and store sparse `(indptr, indices, data)`
#' groups in CSR (or CSC) orientation with `(n_obs, n_vars)` shape. R/Seurat
#' and BPCells expect `(n_vars, n_obs)` (genes x cells) orientation.
#'
#' @param encoding_type Character scalar from HDF5 `encoding-type` attribute,
#'   or `NULL`/`NA`/`""` when absent (legacy `.h5ad`).
#' @param dims Optional numeric/integer vector of length 2 (`c(nrow, ncol)`).
#' @param n_obs Optional non-negative integer count of observations (cells).
#' @param n_vars Optional non-negative integer count of variables (genes).
#' @return A list with elements `layout` (`"csr"`, `"csc"`, or `"dense"`),
#'   `needs_transpose` (logical), `legacy_fallback` (logical), and `note`
#'   (character scalar).
sc_normalize_h5ad_sparse_layout <- function(encoding_type = NULL,
                                            dims = NULL,
                                            n_obs = NULL,
                                            n_vars = NULL) {
  .stop_layout <- function(msg) {
    stop(errorCondition(msg, class = "sc_bpcells_error"))
  }

  .validate_count <- function(val, label) {
    if (is.null(val)) return(NULL)
    if (!is.numeric(val) || length(val) != 1L || is.na(val) || !is.finite(val) || val < 0) {
      .stop_layout(sprintf("sc_normalize_h5ad_sparse_layout() : '%s' invalide.", label))
    }
    as.integer(val)
  }

  missing_enc <- is.null(encoding_type) ||
    length(encoding_type) == 0L ||
    (length(encoding_type) == 1L && (is.na(encoding_type) || !nzchar(trimws(as.character(encoding_type)))))

  if (missing_enc) {
    legacy_fallback <- TRUE
    layout <- "csr"
  } else {
    if (!is.character(encoding_type) || length(encoding_type) != 1L) {
      .stop_layout("sc_normalize_h5ad_sparse_layout() : 'encoding_type' doit être une chaîne scalaire ou NULL.")
    }
    legacy_fallback <- FALSE
    enc_norm <- tolower(trimws(encoding_type))
    layout <- switch(
      enc_norm,
      csr_matrix = "csr",
      csr = "csr",
      csc_matrix = "csc",
      csc = "csc",
      array = "dense",
      dense = "dense",
      .stop_layout(sprintf("sc_normalize_h5ad_sparse_layout() : encoding_type non supporté : '%s'.", encoding_type))
    )
  }

  if (!is.null(dims)) {
    if (!is.numeric(dims) || length(dims) != 2L || anyNA(dims) || any(!is.finite(dims)) || any(dims < 0)) {
      .stop_layout("sc_normalize_h5ad_sparse_layout() : 'dims' doit être un vecteur numérique de longueur 2 (>= 0).")
    }
    dims <- as.integer(dims)
  }
  n_obs <- .validate_count(n_obs, "n_obs")
  n_vars <- .validate_count(n_vars, "n_vars")

  needs_transpose <- TRUE
  orientation_note <- "default AnnData (obs x var) orientation assumed; transpose to (genes x cells)"

  if (!is.null(dims) && !is.null(n_obs) && !is.null(n_vars)) {
    if (n_obs != n_vars && identical(dims, c(n_vars, n_obs))) {
      needs_transpose <- FALSE
      orientation_note <- "already in (genes x cells) orientation; no transpose needed"
    } else if (identical(dims, c(n_obs, n_vars))) {
      needs_transpose <- TRUE
      orientation_note <- if (n_obs == n_vars) {
        "square matrix (n_obs == n_vars); assuming AnnData (obs x var) orientation"
      } else {
        "AnnData (obs x var) orientation detected; transpose to (genes x cells)"
      }
    } else {
      .stop_layout(sprintf(
        "sc_normalize_h5ad_sparse_layout() : dims (%d, %d) incompatible avec n_obs=%d, n_vars=%d.",
        dims[1L], dims[2L], n_obs, n_vars
      ))
    }
  }

  prefix <- if (legacy_fallback) {
    sprintf("legacy .h5ad fallback (missing encoding-type -> '%s')", layout)
  } else {
    sprintf("layout '%s'", layout)
  }

  list(
    layout = layout,
    needs_transpose = needs_transpose,
    legacy_fallback = legacy_fallback,
    note = paste0(prefix, ": ", orientation_note, ".")
  )
}

#' Ensure a companion gene-major (row-major) BPCells store exists (Track 1 S2).
#'
#' Persists a transposed `BPCells` directory alongside cell-major counts and
#' attaches its path to `obj@misc$bpcells_gene_major_dir` for O(1)-gene FeaturePlot
#' and marker lookups without scanning all cells.
#'
#' @param obj Seurat object with a disk-backed BPCells `counts` layer.
#' @param dir Optional directory path; defaults to `tempfile("bpcells_genemajor_")`.
#' @return Named list `(object, dir, created)`.
ensure_bpcells_gene_major <- function(obj, dir = NULL) {
  existing <- tryCatch(obj@misc$bpcells_gene_major_dir, error = function(e) NULL)
  if (!is.null(existing) && nzchar(existing) && dir.exists(existing)) {
    return(list(object = obj, dir = existing, created = FALSE))
  }
  if (!.bpcells_available() || sc_backend_status(obj) != "disk") {
    return(list(object = obj, dir = NULL, created = FALSE))
  }
  mat <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"), error = function(e) NULL)
  if (is.null(mat) || !inherits(mat, "IterableMatrix")) {
    return(list(object = obj, dir = NULL, created = FALSE))
  }
  if (is.null(dir)) dir <- tempfile(pattern = "bpcells_genemajor_")
  res <- tryCatch({
    rm_mat <- BPCells::transpose_storage_order(mat)
    BPCells::write_matrix_dir(mat = rm_mat, dir = dir, overwrite = TRUE)
    obj@misc$bpcells_gene_major_dir <- dir
    list(object = obj, dir = dir, created = TRUE)
  }, error = function(e) list(object = obj, dir = NULL, created = FALSE))
  res
}

#' Fetch a single gene expression vector using the gene-major BPCells store if available (S2).
#'
#' @param obj Seurat object.
#' @param gene Single gene symbol present in `rownames(obj)`.
#' @param layer Layer name for fallback (`"data"` or `"counts"`).
#' @return Numeric vector of length `ncol(obj)` named by cell barcodes.
bpcells_fetch_gene_vector <- function(obj, gene, layer = "data") {
  if (!is.character(gene) || length(gene) != 1L || !nzchar(gene)) {
    stop(errorCondition("gene doit être une chaîne non vide de longueur 1.", class = "sc_bpcells_error"))
  }
  if (!gene %in% rownames(obj)) {
    stop(errorCondition(sprintf("Gène introuvable dans l'objet : '%s'.", gene), class = "sc_bpcells_error"))
  }
  assay <- SeuratObject::DefaultAssay(obj)
  avail_layers <- tryCatch(SeuratObject::Layers(obj[[assay]]), error = function(e) character(0))
  layers_to_try <- unique(c(layer, if (identical(layer, "data")) "counts" else character(0)))
  layers_to_try <- layers_to_try[!is.na(layers_to_try) & nzchar(layers_to_try)]

  for (lyr in layers_to_try) {
    if (length(avail_layers) > 0L && !lyr %in% avail_layers) next
    if (identical(lyr, "counts")) {
      gm_dir <- tryCatch(obj@misc$bpcells_gene_major_dir, error = function(e) NULL)
      if (!is.null(gm_dir) && dir.exists(gm_dir) && .bpcells_available()) {
        vec <- tryCatch({
          gm <- BPCells::open_matrix_dir(gm_dir)
          as.numeric(as.matrix(gm[gene, , drop = FALSE])[1L, ])
        }, error = function(e) NULL)
        if (!is.null(vec) && length(vec) == ncol(obj)) {
          names(vec) <- colnames(obj)
          return(vec)
        }
      }
    }
    vec <- tryCatch({
      mat <- suppressWarnings(SeuratObject::GetAssayData(obj, assay = assay, layer = lyr))
      if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L || !gene %in% rownames(mat)) {
        NULL
      } else {
        v <- as.numeric(as.matrix(mat[gene, , drop = FALSE])[1L, ])
        if (length(v) == ncol(obj)) v else NULL
      }
    }, error = function(e) NULL)
    if (!is.null(vec)) {
      names(vec) <- colnames(obj)
      return(vec)
    }
  }

  warning(sprintf("Couche '%s' (et repli 'counts') vide pour le gène '%s'; vecteur nul renvoyé.", layer, gene))
  stats::setNames(numeric(ncol(obj)), colnames(obj))
}

#' Run on-disk PCA via native BPCells::svds() without dense scale.data (Track 1 C1).
#'
#' Computes row-wise mean and standard deviation on the HVG submatrix in C++
#' (`BPCells::matrix_stats`), builds a lazy centered/scaled `IterableMatrix`,
#' and runs `BPCells::svds()` directly on disk.
#'
#' @param obj Seurat object with a BPCells `IterableMatrix` layer.
#' @param features Character vector of features (defaults to `VariableFeatures(obj)`).
#' @param npcs Integer number of principal components (default 50L).
#' @param assay Assay name (defaults to `DefaultAssay(obj)`).
#' @param layer Layer name (default `"data"`).
#' @param reduction_name Reduction name to store (default `"pca"`).
#' @param reduction_key Reduction key prefix (default `"PC_"`).
#' @return Seurat object with `reduction_name` populated.
run_bpcells_svds_pca <- function(obj,
                                 features = NULL,
                                 npcs = 50L,
                                 assay = NULL,
                                 layer = "data",
                                 reduction_name = "pca",
                                 reduction_key = "PC_") {
  if (!.bpcells_available()) {
    stop(errorCondition("Package 'BPCells' requis pour run_bpcells_svds_pca().", class = "sc_bpcells_error"))
  }
  if (is.null(assay)) assay <- SeuratObject::DefaultAssay(obj)
  if (is.null(features) || length(features) == 0L) {
    features <- tryCatch(SeuratObject::VariableFeatures(obj, assay = assay), error = function(e) character(0))
  }
  features <- intersect(as.character(features), rownames(obj[[assay]]))
  if (length(features) < 2L) {
    stop(errorCondition("Au moins 2 VariableFeatures valides sont requises pour run_bpcells_svds_pca().", class = "sc_bpcells_error"))
  }
  mat <- SeuratObject::GetAssayData(obj, assay = assay, layer = layer)
  if (!inherits(mat, "IterableMatrix")) {
    return(Seurat::RunPCA(obj, assay = assay, features = features, npcs = npcs,
                          reduction.name = reduction_name, reduction.key = reduction_key, verbose = FALSE))
  }

  sub_mat <- mat[features, , drop = FALSE]
  k <- min(as.integer(npcs), nrow(sub_mat) - 1L, ncol(sub_mat) - 1L)
  if (k < 1L) {
    stop(errorCondition("Dimensions insuffisantes pour calculer la SVD.", class = "sc_bpcells_error"))
  }

  stats <- BPCells::matrix_stats(sub_mat, row_stats = "variance")
  row_means <- as.numeric(stats$row_stats["mean", ])
  row_sds <- sqrt(pmax(0, as.numeric(stats$row_stats["variance", ])))
  keep <- is.finite(row_sds) & row_sds > 0
  if (sum(keep) < 2L) {
    stop(errorCondition("Aucun gène avec variance non nulle pour run_bpcells_svds_pca().", class = "sc_bpcells_error"))
  }
  if (!all(keep)) {
    sub_mat <- sub_mat[keep, , drop = FALSE]
    features <- features[keep]
    row_means <- row_means[keep]
    row_sds <- row_sds[keep]
  }
  k <- min(k, nrow(sub_mat) - 1L, ncol(sub_mat) - 1L)
  scaled_mat <- (sub_mat - row_means) / row_sds

  svd_res <- BPCells::svds(scaled_mat, k = k)
  cell_emb <- sweep(svd_res$v, 2L, svd_res$d, "*")
  rownames(cell_emb) <- colnames(sub_mat)
  colnames(cell_emb) <- paste0(reduction_key, seq_len(k))

  loadings <- svd_res$u
  rownames(loadings) <- features
  colnames(loadings) <- paste0(reduction_key, seq_len(k))

  stdev <- as.numeric(svd_res$d) / sqrt(max(1, ncol(sub_mat) - 1))
  obj[[reduction_name]] <- SeuratObject::CreateDimReducObject(
    embeddings = cell_emb,
    loadings = loadings,
    stdev = stdev,
    key = reduction_key,
    assay = assay
  )
  obj
}

#' Out-of-core differential markers via BPCells::marker_features() (Track 4 C4)
#'
#' Computes Wilcoxon (or other supported) differential markers across all cells
#' directly on disk without subsampling or densifying the expression matrix.
#'
#' @param obj Seurat object with a BPCells `IterableMatrix` layer.
#' @param group_by Metadata column defining cell groups/clusters.
#' @param assay Assay name (default `"RNA"`).
#' @param layer Layer name (default `"data"`).
#' @param method Method passed to `BPCells::marker_features()` (default `"wilcoxon"`).
#' @param min_log2fc Minimum absolute log2 fold-change filter (default `0.25`).
#' @param max_padj Maximum BH-adjusted p-value filter (default `0.05`).
#' @return data.frame of marker statistics sorted by `foreground` and `p_val_adj`.
run_bpcells_markers <- function(obj, group_by = "seurat_clusters",
                                assay = "RNA", layer = "data",
                                method = "wilcoxon",
                                min_log2fc = 0.25, max_padj = 0.05) {
  if (!.bpcells_available()) {
    stop(errorCondition("BPCells requis pour run_bpcells_markers().", class = "sc_bpcells_error"))
  }
  if (!group_by %in% colnames(obj@meta.data)) {
    stop(errorCondition(sprintf("Colonne metadata absente : '%s'.", group_by), class = "sc_bpcells_error"))
  }
  mat <- SeuratObject::GetAssayData(obj, assay = assay, layer = layer)
  if (!inherits(mat, "IterableMatrix")) {
    mat <- methods::as(mat, "IterableMatrix")
  }
  groups <- as.factor(as.character(obj@meta.data[[group_by]]))
  if (nlevels(groups) < 2L) {
    stop(errorCondition("Au moins 2 groupes requis pour calculer des marqueurs.", class = "sc_bpcells_error"))
  }

  raw <- BPCells::marker_features(mat, groups = groups, method = method)
  df <- as.data.frame(raw, stringsAsFactors = FALSE)
  df$p_val_adj <- stats::p.adjust(df$p_val_raw, method = "BH")
  df$log2fc <- log2((df$foreground_mean + 1e-6) / (df$background_mean + 1e-6))

  keep <- is.finite(df$p_val_adj) & df$p_val_adj <= max_padj &
          is.finite(df$log2fc) & abs(df$log2fc) >= min_log2fc
  out <- df[keep, , drop = FALSE]
  if (nrow(out) > 0L) {
    ord <- order(out$foreground, out$p_val_adj, -abs(out$log2fc))
    out <- out[ord, , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

#' Streaming out-of-core pseudobulk aggregation on BPCells (Track 4 C5)
#'
#' Aggregates raw counts per `(sample_col, cluster_col)` group directly from a
#' BPCells `IterableMatrix` without densifying the full cell matrix.
#'
#' @param obj Seurat object with `counts` layer.
#' @param sample_col Metadata column identifying donor/sample.
#' @param cluster_col Optional metadata column identifying cell cluster/type.
#' @param assay Assay name (default `"RNA"`).
#' @param layer Layer name (default `"counts"`).
#' @return list(counts_mat, col_data, n_groups, n_cells)
sc_bpcells_pseudobulk <- function(obj, sample_col, cluster_col = NULL,
                                  assay = "RNA", layer = "counts") {
  if (!sample_col %in% colnames(obj@meta.data)) {
    stop(errorCondition(sprintf("Colonne sample_col absente : '%s'.", sample_col), class = "sc_bpcells_error"))
  }
  if (!is.null(cluster_col) && !cluster_col %in% colnames(obj@meta.data)) {
    stop(errorCondition(sprintf("Colonne cluster_col absente : '%s'.", cluster_col), class = "sc_bpcells_error"))
  }

  mat <- SeuratObject::GetAssayData(obj, assay = assay, layer = layer)
  samples <- as.character(obj@meta.data[[sample_col]])
  if (!is.null(cluster_col)) {
    clusters <- as.character(obj@meta.data[[cluster_col]])
    grp_keys <- paste(samples, clusters, sep = "__")
  } else {
    clusters <- rep("all", ncol(mat))
    grp_keys <- samples
  }

  uniq_keys <- unique(grp_keys)
  pb_cols <- lapply(uniq_keys, function(k) {
    idx <- which(grp_keys == k)
    sub_m <- mat[, idx, drop = FALSE]
    if (inherits(sub_m, "IterableMatrix") && .bpcells_available()) {
      as.numeric(BPCells::rowSums(sub_m))
    } else {
      as.numeric(Matrix::rowSums(sub_m))
    }
  })
  pb_mat <- do.call(cbind, pb_cols)
  rownames(pb_mat) <- rownames(mat)
  colnames(pb_mat) <- uniq_keys

  first_idx <- match(uniq_keys, grp_keys)
  col_data <- data.frame(
    group_id = uniq_keys,
    sample = samples[first_idx],
    cluster = clusters[first_idx],
    n_cells = as.integer(tabulate(match(grp_keys, uniq_keys))),
    row.names = uniq_keys,
    stringsAsFactors = FALSE
  )

  list(
    counts_mat = pb_mat,
    col_data = col_data,
    n_groups = length(uniq_keys),
    n_cells = ncol(mat)
  )
}

#' Fast HNSW k-NN + igraph Leiden clustering on PCA embeddings (Track 4 C2)
#'
#' @param pca_mat Numeric matrix (cells x PCs) with rownames = cell IDs.
#' @param k Number of nearest neighbors (default `20L`).
#' @param resolution Leiden resolution parameter (default `0.8`).
#' @param ef HNSW search parameter (default `200L`).
#' @param n_threads Number of threads for HNSW (default auto).
#' @return list(clusters, n_clusters, k, resolution, method)
run_fast_hnsw_leiden <- function(pca_mat, k = 20L, resolution = 0.8,
                                 ef = 200L, n_threads = NULL) {
  if (!is.matrix(pca_mat) || nrow(pca_mat) < 3L) {
    stop(errorCondition("pca_mat doit etre une matrice avec >= 3 cellules.", class = "sc_bpcells_error"))
  }
  if (!requireNamespace("RcppHNSW", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE)) {
    stop(errorCondition("RcppHNSW et igraph sont requis pour run_fast_hnsw_leiden().", class = "sc_bpcells_error"))
  }
  k_eff <- min(as.integer(k), nrow(pca_mat) - 1L)
  if (is.null(n_threads)) {
    n_threads <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
  }
  nn <- RcppHNSW::hnsw_knn(pca_mat, k = k_eff + 1L, distance = "l2",
                           ef = as.integer(ef), n_threads = as.integer(n_threads))
  # Exclude self-neighbor in column 1 when present
  n_cells <- nrow(pca_mat)
  src <- rep(seq_len(n_cells), times = k_eff)
  dst <- as.integer(nn$idx[, seq_len(k_eff) + 1L, drop = TRUE])
  edges <- cbind(src, dst)
  g <- igraph::graph_from_edgelist(edges, directed = FALSE)
  g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

  cl <- tryCatch(
    igraph::cluster_leiden(g, resolution = resolution, objective_function = "modularity"),
    error = function(e) igraph::cluster_louvain(g, resolution = resolution)
  )
  memb <- as.factor(igraph::membership(cl))
  if (!is.null(rownames(pca_mat))) names(memb) <- rownames(pca_mat)

  list(
    clusters = memb,
    n_clusters = nlevels(memb),
    k = k_eff,
    resolution = resolution,
    method = "hnsw_leiden"
  )
}

#' Multi-Threaded / Tuned CPU UMAP (Track 4 C3)
#'
#' Runs `uwot::umap()` with multi-threading, `fast_sgd = TRUE`, and
#' `approx_pow = TRUE` for scalable CPU embeddings without GPU hardware.
#'
#' @param pca_mat Numeric matrix (cells x PCs).
#' @param n_neighbors Number of nearest neighbors (default `30L`).
#' @param n_components Target embedding dimensions (default `2L`).
#' @param min_dist UMAP `min_dist` parameter (default `0.3`).
#' @param n_threads Number of CPU threads (default `max(1L, detectCores() - 1L)`).
#' @param n_sgd_threads Number of SGD threads (default `n_threads`).
#' @param fast_sgd Logical; use fast stochastic gradient descent (default `TRUE`).
#' @param approx_pow Logical; use approximate power function (default `TRUE`).
#' @param seed Optional RNG seed (default `42L`).
#' @return list(embedding, n_cells, n_dims, n_neighbors, n_threads, fast_sgd, method)
run_fast_cpu_umap <- function(pca_mat, n_neighbors = 30L, n_components = 2L,
                              min_dist = 0.3, n_threads = NULL,
                              n_sgd_threads = NULL, fast_sgd = TRUE,
                              approx_pow = TRUE, seed = 42L) {
  if (!is.matrix(pca_mat) || nrow(pca_mat) < 5L) {
    stop(errorCondition("pca_mat doit etre une matrice avec >= 5 cellules.", class = "sc_bpcells_error"))
  }
  if (!requireNamespace("uwot", quietly = TRUE)) {
    stop(errorCondition("uwot est requis pour run_fast_cpu_umap().", class = "sc_bpcells_error"))
  }
  if (is.null(n_threads)) {
    n_threads <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
  }
  n_threads <- max(1L, as.integer(n_threads))
  n_sgd <- if (is.null(n_sgd_threads)) n_threads else max(1L, as.integer(n_sgd_threads))
  k_eff <- max(2L, min(as.integer(n_neighbors), nrow(pca_mat) - 1L))
  n_comp <- max(2L, as.integer(n_components))

  if (!is.null(seed)) set.seed(as.integer(seed))
  emb <- uwot::umap(
    pca_mat,
    n_neighbors = k_eff,
    n_components = n_comp,
    min_dist = as.numeric(min_dist),
    n_threads = n_threads,
    n_sgd_threads = n_sgd,
    fast_sgd = isTRUE(fast_sgd),
    approx_pow = isTRUE(approx_pow),
    verbose = FALSE
  )
  emb <- as.matrix(emb)
  if (!is.null(rownames(pca_mat))) rownames(emb) <- rownames(pca_mat)
  colnames(emb) <- paste0("UMAP_", seq_len(ncol(emb)))

  list(
    embedding = emb,
    n_cells = nrow(emb),
    n_dims = ncol(emb),
    n_neighbors = k_eff,
    n_threads = n_threads,
    fast_sgd = isTRUE(fast_sgd),
    method = "uwot_fast_cpu"
  )
}

# ── Track 4 U3: Cancelable Stage Checkpoints & Live Progress ────────────────

.ts_sc_write_progress <- function(job_dir, state) {
  dir.create(job_dir, recursive = TRUE, showWarnings = FALSE)
  target <- file.path(job_dir, "progress.json")
  tmp <- paste0(target, ".tmp.", Sys.getpid())
  jsonlite::write_json(state, tmp, auto_unbox = TRUE, pretty = TRUE)
  file.rename(tmp, target)
  invisible(target)
}

#' Initialize stage-checkpoint directory for long 1M-cell jobs (Track 4 U3)
#'
#' @param job_dir Directory path storing `progress.json` and `<stage>.rds`.
#' @param stages Character vector of expected stage names.
#' @return Initial progress state list.
ts_sc_checkpoint_init <- function(job_dir, stages = c("pca", "knn", "leiden", "umap")) {
  if (!is.character(job_dir) || length(job_dir) != 1L || !nzchar(job_dir)) {
    stop(errorCondition("job_dir invalide.", class = "sc_bpcells_error"))
  }
  state <- list(
    status = "running",
    stages = as.list(as.character(stages)),
    completed_stages = list(),
    current_stage = NULL,
    message = "Initialized",
    cancel_requested = FALSE,
    updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  .ts_sc_write_progress(job_dir, state)
  state
}

#' Read live checkpoint progress state (Track 4 U3)
#'
#' @param job_dir Directory path initialized by `ts_sc_checkpoint_init()`.
#' @return List with `status`, `stages`, `completed_stages`, `cancel_requested`, etc.
ts_sc_checkpoint_status <- function(job_dir) {
  p <- file.path(job_dir, "progress.json")
  if (!file.exists(p)) {
    return(list(status = "missing", completed_stages = list(), cancel_requested = FALSE))
  }
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

#' Save a stage checkpoint and update live progress (Track 4 U3)
#'
#' @param job_dir Checkpoint directory.
#' @param stage Stage name (e.g. `"pca"`).
#' @param data Optional R object to persist to `<stage>.rds`.
#' @param message Optional progress message.
#' @return Updated progress state.
ts_sc_checkpoint_save <- function(job_dir, stage, data = NULL, message = NULL) {
  state <- ts_sc_checkpoint_status(job_dir)
  if (identical(state$status, "missing")) {
    state <- ts_sc_checkpoint_init(job_dir, stages = stage)
  }
  if (!is.null(data)) {
    saveRDS(data, file.path(job_dir, paste0(stage, ".rds")))
  }
  done <- as.character(unlist(if (is.null(state$completed_stages)) list() else state$completed_stages))
  if (!stage %in% done) done <- c(done, stage)
  state$completed_stages <- as.list(done)
  state$current_stage <- stage
  if (!is.null(message)) state$message <- as.character(message)
  state$updated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  .ts_sc_write_progress(job_dir, state)
  state
}

#' Load a previously saved stage checkpoint (Track 4 U3)
#'
#' @param job_dir Checkpoint directory.
#' @param stage Stage name.
#' @return Deserialized R object or `NULL` if absent.
ts_sc_checkpoint_load <- function(job_dir, stage) {
  p <- file.path(job_dir, paste0(stage, ".rds"))
  if (!file.exists(p)) return(NULL)
  readRDS(p)
}

#' Request cooperative cancellation of a checkpointed job (Track 4 U3)
#'
#' @param job_dir Checkpoint directory.
#' @return Updated progress state with `cancel_requested = TRUE`.
ts_sc_checkpoint_cancel <- function(job_dir) {
  state <- ts_sc_checkpoint_status(job_dir)
  if (identical(state$status, "missing")) {
    state <- ts_sc_checkpoint_init(job_dir, stages = character(0))
  }
  state$cancel_requested <- TRUE
  state$status <- "cancelled"
  state$message <- "Cancelled by user"
  state$updated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  .ts_sc_write_progress(job_dir, state)
  state
}

#' Execute a multi-stage pipeline with checkpoint resume & cancellation (Track 4 U3)
#'
#' @param job_dir Checkpoint directory.
#' @param stage_fns Named list of functions `fn(prev_results)`.
#' @param resume Logical; if `TRUE`, reuses existing `<stage>.rds` checkpoints.
#' @param handle Optional `ts_async_handle_new()` environment for `mirai` cancellation.
#' @return list(status, completed_stages, results)
ts_sc_run_with_checkpoints <- function(job_dir, stage_fns, resume = TRUE, handle = NULL) {
  if (!is.list(stage_fns) || length(stage_fns) == 0L || is.null(names(stage_fns))) {
    stop(errorCondition("stage_fns doit etre une liste nommee non vide.", class = "sc_bpcells_error"))
  }
  st_names <- names(stage_fns)
  state <- ts_sc_checkpoint_status(job_dir)
  if (identical(state$status, "missing")) {
    ts_sc_checkpoint_init(job_dir, stages = st_names)
  } else {
    state$status <- "running"
    state$cancel_requested <- FALSE
    .ts_sc_write_progress(job_dir, state)
  }

  results <- list()
  completed <- character(0)
  for (st in st_names) {
    cur <- ts_sc_checkpoint_status(job_dir)
    is_hl_cancelled <- !is.null(handle) &&
      exists("ts_async_handle_is_cancelled", mode = "function") &&
      isTRUE(ts_async_handle_is_cancelled(handle))
    if (isTRUE(cur$cancel_requested) || is_hl_cancelled) {
      ts_sc_checkpoint_cancel(job_dir)
      return(list(status = "cancelled", completed_stages = completed, results = results))
    }

    cached <- if (isTRUE(resume)) ts_sc_checkpoint_load(job_dir, st) else NULL
    if (!is.null(cached)) {
      results[[st]] <- cached
      completed <- c(completed, st)
      next
    }

    res <- stage_fns[[st]](results)
    results[[st]] <- res
    ts_sc_checkpoint_save(job_dir, st, data = res, message = paste("Completed", st))
    completed <- c(completed, st)
  }

  final_state <- ts_sc_checkpoint_status(job_dir)
  final_state$status <- "completed"
  final_state$message <- "All stages completed"
  final_state$updated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  .ts_sc_write_progress(job_dir, final_state)

  list(status = "completed", completed_stages = completed, results = results)
}

#' Import 2D/ND embeddings from an AnnData `.h5ad` `obsm` group into Seurat
#'
#' Reads `obsm/*` numeric datasets (e.g. `X_umap`, `X_umap_*`, `X_pca`,
#' `X_tsne`) via `hdf5r` without loading the full expression matrix, and
#' attaches them as `DimReduc` objects on `seu`. Guarantees a `"umap"` reduction
#' when any `X_umap*` embedding is present.
#'
#' @param seu A `Seurat` object.
#' @param h5ad_path Path to the source `.h5ad` file.
#' @return Updated `Seurat` object with imported reductions (unchanged if none).
ts_import_h5ad_obsm <- function(seu, h5ad_path) {
  if (!inherits(seu, "Seurat") || !is.character(h5ad_path) ||
      length(h5ad_path) != 1L || !file.exists(h5ad_path)) {
    return(seu)
  }
  if (!requireNamespace("hdf5r", quietly = TRUE) ||
      !requireNamespace("SeuratObject", quietly = TRUE)) {
    return(seu)
  }

  h <- tryCatch(hdf5r::H5File$new(h5ad_path, mode = "r"), error = function(e) NULL)
  if (is.null(h)) return(seu)
  on.exit(try(h$close_all(), silent = TRUE), add = TRUE)

  if (!"obsm" %in% names(h)) return(seu)
  obsm_grp <- tryCatch(h[["obsm"]], error = function(e) NULL)
  if (is.null(obsm_grp)) return(seu)

  n_cells <- ncol(seu)
  cell_names <- colnames(seu)
  assay_nm <- SeuratObject::DefaultAssay(seu)
  umap_candidates <- character(0)

  for (nm in names(obsm_grp)) {
    ds <- tryCatch(obsm_grp[[nm]], error = function(e) NULL)
    if (is.null(ds) || !inherits(ds, "H5D")) next
    dims <- tryCatch(ds$dims, error = function(e) NULL)
    if (length(dims) != 2L || !(n_cells %in% dims)) next

    mat <- tryCatch(ds$read(), error = function(e) NULL)
    if (is.null(mat) || !is.numeric(mat)) next
    if (!is.matrix(mat)) mat <- as.matrix(mat)
    if (ncol(mat) == n_cells && nrow(mat) != n_cells) {
      mat <- t(mat)
    }
    if (nrow(mat) != n_cells || ncol(mat) < 2L) next

    storage.mode(mat) <- "double"
    rname <- tolower(sub("^X_", "", nm))
    rname <- gsub("[^a-z0-9_]", "_", rname)
    if (rname %in% SeuratObject::Reductions(seu)) next

    rownames(mat) <- cell_names
    key_prefix <- paste0(gsub("[^A-Za-z0-9]", "", rname), "_")
    colnames(mat) <- paste0(key_prefix, seq_len(ncol(mat)))
    seu[[rname]] <- tryCatch(
      SeuratObject::CreateDimReducObject(embeddings = mat, key = key_prefix, assay = assay_nm),
      error = function(e) NULL
    )
    if (!is.null(seu[[rname]]) && grepl("^umap", rname)) {
      umap_candidates <- c(umap_candidates, rname)
    }
  }

  # Alias the best UMAP candidate to "umap" so downstream modules find it directly
  if (!"umap" %in% SeuratObject::Reductions(seu) && length(umap_candidates) > 0L) {
    pref <- grep("rna|after|wnn", umap_candidates, value = TRUE)
    pick <- if (length(pref) > 0L) pref[1L] else umap_candidates[1L]
    emb <- SeuratObject::Embeddings(seu, pick)
    colnames(emb) <- paste0("UMAP_", seq_len(ncol(emb)))
    seu[["umap"]] <- SeuratObject::CreateDimReducObject(
      embeddings = emb, key = "UMAP_", assay = assay_nm
    )
  }

  seu
}

#' Relink a Seurat object's on-disk BPCells matrix layer to a relocated directory
#' after verifying its deterministic content checksum (Gate #20).
#'
#' @param obj Seurat object.
#' @param new_dir Relocated BPCells matrix directory.
#' @param expected_checksum Optional expected SHA-256 manifest checksum from
#'   [ts_session_asset_checksum()]. When supplied, mismatches abort with
#'   `sc_bpcells_error`.
#' @param assay Assay name (default `"RNA"`).
#' @param layer Layer name (default `"counts"`).
#' @return list(object, dir, checksum, relinked = TRUE).
sc_bpcells_relink_matrix_dir <- function(obj, new_dir, expected_checksum = NULL,
                                         assay = "RNA", layer = "counts") {
  if (!.bpcells_available()) {
    stop(errorCondition(
      "Package 'BPCells' non installé : impossible de relier le dossier matrice.",
      class = "sc_bpcells_error"
    ))
  }
  if (is.null(new_dir) || !is.character(new_dir) || length(new_dir) != 1L || !dir.exists(new_dir)) {
    stop(errorCondition(
      sprintf("Dossier BPCells introuvable pour relink : '%s'.", as.character(new_dir)[1]),
      class = "sc_bpcells_error"
    ))
  }
  if (is.null(obj) || !assay %in% names(obj@assays)) {
    stop(errorCondition(
      sprintf("Assay '%s' absent de l'objet Seurat pour relink BPCells.", assay),
      class = "sc_bpcells_error"
    ))
  }
  actual_cs <- if (exists("ts_session_asset_checksum", mode = "function")) {
    ts_session_asset_checksum(new_dir, kind = "dir")
  } else {
    NULL
  }
  if (!is.null(expected_checksum) && nzchar(expected_checksum) &&
      !identical(actual_cs, expected_checksum)) {
    stop(errorCondition(
      sprintf("BPCells relink refused: checksum mismatch for '%s' (expected %s, got %s).",
              new_dir, expected_checksum, ifelse(is.null(actual_cs), "NULL", actual_cs)),
      class = "sc_bpcells_error"
    ))
  }
  disk_mat <- BPCells::open_matrix_dir(dir = new_dir)
  SeuratObject::LayerData(obj, assay = assay, layer = layer) <- disk_mat
  norm_dir <- normalizePath(new_dir, winslash = "/", mustWork = FALSE)
  obj@misc$bpcells_cell_major_dir <- norm_dir
  list(object = obj, dir = norm_dir, checksum = actual_cs, relinked = TRUE)
}



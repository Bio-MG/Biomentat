# =============================================================================
# sc_scrapper_fast.R — F-13: scrapper 1.8.0 C++ Fast Markers & Fast RNA QC
# =============================================================================
# Uses `scrapper` (Bioconductor C++ backend already locked in renv.lock) for
# fast multi-threaded marker scoring and RNA QC metrics. Zero new dependencies.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' Check whether `scrapper` is available.
#'
#' @return Logical scalar (`TRUE` if `scrapper` can be loaded).
ts_scrapper_available <- function() {
  isTRUE(requireNamespace("scrapper", quietly = TRUE))
}

#' Fast C++ marker scoring via `scrapper::scoreMarkers()`.
#'
#' Produces a Biomentat-compatible marker `data.frame` (`gene`, `cluster`,
#' `avg_log2FC`, `pct.1`, `pct.2`, `auc`, `cohens_d`, `p_val`, `p_val_adj`).
#'
#' @param obj A `Seurat` object (or `SingleCellExperiment` / matrix with `groups`).
#' @param group_col Optional metadata column name (defaults to `Idents(obj)`).
#' @param min_pct Minimum fraction of expressing cells in target cluster (`pct.1`).
#' @param logfc_threshold Minimum log2 fold-change threshold.
#' @param only_pos Logical; keep only positive markers (`avg_log2FC >= logfc_threshold`).
#' @param num_threads Integer number of C++ threads (default `1L`).
#' @return A `data.frame` of scored markers ordered by `cluster` and `-avg_log2FC`.
ts_sc_scrapper_markers <- function(obj,
                                   group_col = NULL,
                                   min_pct = 0.10,
                                   logfc_threshold = 0.25,
                                   only_pos = TRUE,
                                   num_threads = 1L) {
  if (!ts_scrapper_available()) {
    stop(errorCondition("Package 'scrapper' is required for C++ marker scoring.",
                        class = "sc_scrapper_error"))
  }

  if (inherits(obj, "Seurat")) {
    assay_nm <- tryCatch(SeuratObject::DefaultAssay(obj), error = function(e) "RNA")
    mat <- tryCatch(
      SeuratObject::LayerData(obj, assay = assay_nm, layer = "data"),
      error = function(e) NULL
    )
    if (is.null(mat) || nrow(mat) == 0L) {
      raw_c <- SeuratObject::LayerData(obj, assay = assay_nm, layer = "counts")
      mat <- log1p(raw_c)
    }
    groups <- if (!is.null(group_col) && group_col %in% colnames(obj@meta.data)) {
      as.character(obj@meta.data[[group_col]])
    } else {
      as.character(Seurat::Idents(obj))
    }
  } else if (inherits(obj, "SingleCellExperiment")) {
    anames <- SummarizedExperiment::assayNames(obj)
    mat <- if ("logcounts" %in% anames) {
      SummarizedExperiment::assay(obj, "logcounts")
    } else {
      log1p(SummarizedExperiment::assay(obj, anames[1L]))
    }
    cd <- as.data.frame(SummarizedExperiment::colData(obj))
    groups <- if (!is.null(group_col) && group_col %in% names(cd)) {
      as.character(cd[[group_col]])
    } else {
      stop(errorCondition("group_col is required for SingleCellExperiment input.",
                          class = "sc_scrapper_error"))
    }
  } else if (is.matrix(obj) || inherits(obj, "Matrix")) {
    mat <- obj
    groups <- as.character(group_col)
  } else {
    stop(errorCondition("Unsupported object type for ts_sc_scrapper_markers().",
                        class = "sc_scrapper_error"))
  }

  if (length(groups) != ncol(mat)) {
    stop(errorCondition("At least 2 groups matching columns are required.",
                        class = "sc_scrapper_error"))
  }

  keep_cells <- !is.na(groups) & nzchar(trimws(groups))
  if (!all(keep_cells)) {
    mat <- mat[, keep_cells, drop = FALSE]
    groups <- groups[keep_cells]
  }
  if (length(unique(groups)) < 2L) {
    stop(errorCondition("At least 2 groups matching columns are required.",
                        class = "sc_scrapper_error"))
  }

  if (inherits(mat, "IterableMatrix")) {
    mat <- methods::as(mat, "dgCMatrix")
  }

  res <- tryCatch(
    scrapper::scoreMarkers(
      mat,
      groups = groups,
      num.threads = max(1L, as.integer(num_threads)[1L])
    ),
    error = function(e) {
      stop(errorCondition(
        sprintf("scrapper::scoreMarkers() failed on %s (%d x %d): %s",
                class(mat)[1L], nrow(mat), ncol(mat), conditionMessage(e)),
        class = "sc_scrapper_error"
      ))
    }
  )

  genes <- as.character(res$row.names %||% rownames(mat))
  gids <- as.character(res$group.ids %||% colnames(res$detected))
  det_mat <- res$detected
  grp_counts <- table(groups)

  rows <- lapply(gids, function(cl) {
    d_mean <- as.numeric(res$delta.mean[[cl]][["mean"]])
    lfc2 <- d_mean / log(2)
    pct1 <- as.numeric(det_mat[, cl])
    other_cols <- setdiff(colnames(det_mat), cl)
    pct2 <- if (length(other_cols) > 0L) {
      rowMeans(det_mat[, other_cols, drop = FALSE], na.rm = TRUE)
    } else {
      rep(NA_real_, length(genes))
    }
    auc_v <- as.numeric(res$auc[[cl]][["mean"]])
    cd_v <- as.numeric(res$cohens.d[[cl]][["mean"]])

    n1 <- as.numeric(grp_counts[[cl]])
    n2 <- as.numeric(length(groups) - n1)
    p_v <- if (is.finite(n1) && is.finite(n2) && n1 > 0 && n2 > 0) {
      se_d <- sqrt(1 / n1 + 1 / n2 + (cd_v^2) / (2 * (n1 + n2)))
      raw_p <- 2 * stats::pnorm(-abs(cd_v / se_d))
      pmin(1, pmax(0, ifelse(is.finite(raw_p), raw_p, 1)))
    } else {
      rep(1, length(genes))
    }
    padj_v <- stats::p.adjust(p_v, method = "BH")

    keep <- is.finite(lfc2) & is.finite(pct1) & (pct1 >= min_pct)
    if (isTRUE(only_pos)) {
      keep <- keep & (lfc2 >= logfc_threshold)
    } else {
      keep <- keep & (abs(lfc2) >= logfc_threshold)
    }
    if (!any(keep)) return(NULL)

    data.frame(
      gene = genes[keep],
      cluster = rep(cl, sum(keep)),
      avg_log2FC = round(lfc2[keep], 4L),
      pct.1 = round(pct1[keep], 4L),
      pct.2 = round(pct2[keep], 4L),
      auc = round(auc_v[keep], 4L),
      cohens_d = round(cd_v[keep], 4L),
      p_val = p_v[keep],
      p_val_adj = padj_v[keep],
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  if (is.null(out) || nrow(out) == 0L) {
    return(data.frame(
      gene = character(0), cluster = character(0),
      avg_log2FC = numeric(0), pct.1 = numeric(0), pct.2 = numeric(0),
      auc = numeric(0), cohens_d = numeric(0),
      p_val = numeric(0), p_val_adj = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  out <- out[order(-out$avg_log2FC, -out$auc, out$gene), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Fast C++ RNA QC metrics via `scrapper::quickRnaQc.se()`.
#'
#' @param counts_mat Sparse or dense raw count matrix (genes x cells).
#' @param mito_pattern Regex matching mitochondrial gene names.
#' @param num_threads Integer number of C++ threads (default `1L`).
#' @return Data frame with `cell`, `sum`, `detected`, `mito_pct`, and `keep`.
ts_sc_scrapper_qc <- function(counts_mat,
                              mito_pattern = "^MT-|^mt-",
                              num_threads = 1L) {
  if (!ts_scrapper_available()) {
    stop(errorCondition("Package 'scrapper' is required for C++ RNA QC.",
                        class = "sc_scrapper_error"))
  }
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop(errorCondition("Package 'SingleCellExperiment' is required for quickRnaQc.se().",
                        class = "sc_scrapper_error"))
  }
  if (is.null(counts_mat) || nrow(counts_mat) == 0L || ncol(counts_mat) == 0L) {
    stop(errorCondition("counts_mat must be a non-empty matrix.",
                        class = "sc_scrapper_error"))
  }

  rnames <- rownames(counts_mat) %||% paste0("G", seq_len(nrow(counts_mat)))
  cnames <- colnames(counts_mat) %||% paste0("Cell", seq_len(ncol(counts_mat)))
  mito_idx <- grep(mito_pattern, rnames)
  subsets <- if (length(mito_idx) > 0L) list(mito = mito_idx) else list()

  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts_mat))
  qc_sce <- scrapper::quickRnaQc.se(
    sce,
    subsets = subsets,
    num.threads = max(1L, as.integer(num_threads)[1L])
  )
  cd <- as.data.frame(SummarizedExperiment::colData(qc_sce))
  mito_prop <- if ("subset.proportion.mito" %in% names(cd)) {
    as.numeric(cd$subset.proportion.mito) * 100
  } else {
    rep(0, nrow(cd))
  }

  data.frame(
    cell = cnames,
    sum = as.numeric(cd$sum),
    detected = as.numeric(cd$detected),
    mito_pct = round(mito_prop, 2L),
    keep = as.logical(cd$keep),
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# tools/pkg_skeleton/R/cross_omics_bridge.R
# BK-86: Cross-Omics Signature Bridge (Bulk DE / DIABLO-NEMO -> SC & Spatial)
# =============================================================================

#' Extract a standardized gene signature from Bulk DE or Multi-Block results (BK-86).
#'
#' Accepts either a Bulk DE data.frame (`gene`, `log2FoldChange`/`logFC`,
#' `padj`/`FDR`/`adj.P.Val`) or a DIABLO/NEMO multi-block result containing
#' `selected_features` / `top_genes`.
#'
#' @param bulk_res Data frame or list from Bulk DE / `mod_bulk_multi.R`.
#' @param top_n Maximum number of genes to retain (default `50L`).
#' @param direction One of `"up"`, `"down"`, or `"both"`.
#' @param p_cutoff Adjusted p-value cutoff (default `0.05`).
#' @param lfc_cutoff Absolute log2 fold-change cutoff (default `0.5`).
#' @param source_label Descriptive label for provenance (default `"Bulk_Signature"`).
#' @return Named list `(genes, weights, direction, source_label, n_genes)`.
ts_extract_bulk_signature <- function(bulk_res,
                                      top_n = 50L,
                                      direction = c("both", "up", "down"),
                                      p_cutoff = 0.05,
                                      lfc_cutoff = 0.5,
                                      source_label = "Bulk_Signature") {
  direction <- match.arg(direction)
  top_n <- max(1L, as.integer(top_n)[1L])

  if (is.null(bulk_res)) {
    stop(errorCondition("bulk_res ne peut pas être NULL.", class = "cross_omics_error"))
  }

  if (is.list(bulk_res) && !is.data.frame(bulk_res)) {
    cand <- bulk_res$genes %||% bulk_res$selected_features %||% bulk_res$top_genes %||% NULL
    if (!is.null(cand)) {
      genes <- unique(as.character(cand[!is.na(cand) & nzchar(as.character(cand))]))
      genes <- utils::head(genes, top_n)
      w <- stats::setNames(rep(1, length(genes)), genes)
      return(list(
        genes        = genes,
        weights      = w,
        direction    = direction,
        source_label = as.character(source_label)[1L],
        n_genes      = length(genes)
      ))
    }
    if (!is.null(bulk_res$de_table) && is.data.frame(bulk_res$de_table)) {
      bulk_res <- bulk_res$de_table
    }
  }

  if (!is.data.frame(bulk_res) || nrow(bulk_res) == 0L) {
    stop(errorCondition("bulk_res doit être un data.frame DE non vide ou une liste de features.",
                        class = "cross_omics_error"))
  }

  gene_col <- intersect(c("gene", "Gene", "symbol", "SYMBOL", "feature"), colnames(bulk_res))[1L]
  genes_all <- if (!is.na(gene_col)) as.character(bulk_res[[gene_col]]) else rownames(bulk_res)
  lfc_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC", "lfc"), colnames(bulk_res))[1L]
  p_col   <- intersect(c("padj", "FDR", "adj.P.Val", "p_val_adj"), colnames(bulk_res))[1L]

  lfc <- if (!is.na(lfc_col)) suppressWarnings(as.numeric(bulk_res[[lfc_col]])) else rep(1, nrow(bulk_res))
  pval <- if (!is.na(p_col)) suppressWarnings(as.numeric(bulk_res[[p_col]])) else rep(0, nrow(bulk_res))

  keep <- !is.na(genes_all) & nzchar(genes_all) & is.finite(lfc) & is.finite(pval) &
    pval <= p_cutoff & abs(lfc) >= lfc_cutoff
  if (identical(direction, "up"))   keep <- keep & lfc > 0
  if (identical(direction, "down")) keep <- keep & lfc < 0

  sub_idx <- which(keep)
  if (length(sub_idx) == 0L) {
    # Fallback to top_n by |lfc| when strict cutoffs yield empty set
    valid <- which(!is.na(genes_all) & nzchar(genes_all) & is.finite(lfc))
    if (identical(direction, "up"))   valid <- valid[lfc[valid] > 0]
    if (identical(direction, "down")) valid <- valid[lfc[valid] < 0]
    sub_idx <- valid
  }

  ord <- sub_idx[order(abs(lfc[sub_idx]), decreasing = TRUE)]
  ord <- utils::head(ord, top_n)
  genes <- make.unique(genes_all[ord])
  weights <- stats::setNames(lfc[ord], genes)

  list(
    genes        = genes,
    weights      = weights,
    direction    = direction,
    source_label = as.character(source_label)[1L],
    n_genes      = length(genes)
  )
}

#' Project a Bulk/Multi-Omics signature onto a Seurat SC or Spatial object (BK-86).
#'
#' Uses `Seurat::AddModuleScore()` when feasible and falls back safely to
#' mean-z-score projection on small/sparse test objects so it never crashes.
#'
#' @param obj Seurat object (SC or Spatial).
#' @param genes Character vector of signature gene symbols.
#' @param score_name Metadata column name for the projected score (default `"CrossOmics_Sig"`).
#' @param assay Assay name (defaults to `DefaultAssay(obj)`).
#' @param nbin Number of expression bins for `AddModuleScore` (default `24L`).
#' @param ctrl Control genes per bin (default `100L`).
#' @return Named list `(object, score_name, matched_genes, n_matched, method)`.
ts_project_signature_to_seurat <- function(obj,
                                           genes,
                                           score_name = "CrossOmics_Sig",
                                           assay = NULL,
                                           nbin = 24L,
                                           ctrl = 100L) {
  if (is.null(obj) || !inherits(obj, "Seurat")) {
    stop(errorCondition("obj doit être un objet Seurat valide.", class = "cross_omics_error"))
  }
  if (is.null(assay)) assay <- SeuratObject::DefaultAssay(obj)
  matched <- intersect(unique(as.character(genes)), rownames(obj[[assay]]))
  if (length(matched) == 0L) {
    stop(errorCondition("Aucun gène de la signature n'est présent dans l'objet cible.",
                        class = "cross_omics_error"))
  }

  method_used <- "AddModuleScore"
  tmp_col <- paste0(score_name, "_tmp_")
  scored <- tryCatch({
    if (nrow(obj[[assay]]) < max(50L, nbin * 2L)) stop("too_few_features_for_binning")
    res_obj <- Seurat::AddModuleScore(
      obj,
      features = list(matched),
      assay = assay,
      nbin = nbin,
      ctrl = min(ctrl, max(5L, floor(nrow(obj[[assay]]) / nbin))),
      name = tmp_col
    )
    res_obj@meta.data[[score_name]] <- as.numeric(res_obj@meta.data[[paste0(tmp_col, "1")]])
    res_obj@meta.data[[paste0(tmp_col, "1")]] <- NULL
    res_obj
  }, error = function(e) {
    method_used <<- "mean_expr_fallback"
    layer_name <- if ("data" %in% SeuratObject::Layers(obj[[assay]])) "data" else "counts"
    mat <- SeuratObject::GetAssayData(obj, assay = assay, layer = layer_name)
    sub <- as.matrix(mat[matched, , drop = FALSE])
    obj@meta.data[[score_name]] <- as.numeric(colMeans(sub, na.rm = TRUE))
    obj
  })

  list(
    object        = scored,
    score_name    = score_name,
    matched_genes = matched,
    n_matched     = length(matched),
    method        = method_used
  )
}

#' Summarize cross-omics projected scores across SC and Spatial clusters for 4F report (BK-86).
#'
#' @param sc_obj Optional Seurat SC object containing `score_name` in metadata.
#' @param spatial_obj Optional Seurat Spatial object containing `score_name` in metadata.
#' @param score_name Metadata column name (default `"CrossOmics_Sig"`).
#' @param sc_group_col Grouping column in `sc_obj` (default `"seurat_clusters"`).
#' @param sp_group_col Grouping column in `spatial_obj` (default `"seurat_clusters"`).
#' @return Data frame summarizing modality, group, cell/spot count, mean, and median score.
ts_summarize_cross_omics_bridge <- function(sc_obj = NULL,
                                            spatial_obj = NULL,
                                            score_name = "CrossOmics_Sig",
                                            sc_group_col = "seurat_clusters",
                                            sp_group_col = "seurat_clusters") {
  summarize_one <- function(obj, modality, gcol) {
    if (is.null(obj) || !inherits(obj, "Seurat")) return(NULL)
    meta <- obj@meta.data
    if (!score_name %in% colnames(meta)) return(NULL)
    grp <- if (gcol %in% colnames(meta)) as.character(meta[[gcol]]) else rep("all", nrow(meta))
    sc_val <- suppressWarnings(as.numeric(meta[[score_name]]))
    uniq_g <- unique(grp)
    do.call(rbind, lapply(uniq_g, function(g) {
      idx <- which(grp == g)
      data.frame(
        modality = modality,
        group    = g,
        n        = length(idx),
        mean_score   = round(mean(sc_val[idx], na.rm = TRUE), 4),
        median_score = round(stats::median(sc_val[idx], na.rm = TRUE), 4),
        stringsAsFactors = FALSE
      )
    }))
  }

  parts <- Filter(Negate(is.null), list(
    summarize_one(sc_obj, "Single-Cell", sc_group_col),
    summarize_one(spatial_obj, "Spatial", sp_group_col)
  ))
  if (length(parts) == 0L) {
    return(data.frame(
      modality = character(0), group = character(0), n = integer(0),
      mean_score = numeric(0), median_score = numeric(0), stringsAsFactors = FALSE
    ))
  }
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

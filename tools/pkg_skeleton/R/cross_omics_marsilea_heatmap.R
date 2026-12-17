# ==============================================================================
# tools/pkg_skeleton/R/cross_omics_marsilea_heatmap.R
# F-05 : Composable Cross-Layout Multi-Omics Heatmap (Marsilea pattern over
#        ComplexHeatmap 2.30.0 — zero new dependencies).
# ==============================================================================

.marsilea_row_zscore <- function(mat, clamp = 2.5) {
  if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) return(mat)
  out <- matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat),
                dimnames = dimnames(mat))
  for (i in seq_len(nrow(mat))) {
    v <- as.numeric(mat[i, ])
    fin <- is.finite(v)
    if (sum(fin) >= 2L) {
      sd_v <- stats::sd(v[fin])
      mu_v <- mean(v[fin])
      z <- if (is.finite(sd_v) && sd_v > 1e-8) (v - mu_v) / sd_v else (v - mu_v)
      out[i, ] <- pmax(-clamp, pmin(clamp, z))
    } else if (sum(fin) == 1L) {
      out[i, fin] <- 0
    }
  }
  out
}

.marsilea_extract_seurat_groups <- function(obj, target_genes_upper, prefix,
                                            max_groups = 6L) {
  if (is.null(obj) || !inherits(obj, "Seurat")) return(NULL)
  feats <- rownames(obj)
  if (length(feats) == 0L) return(NULL)
  feats_up <- toupper(feats)
  m_idx <- match(target_genes_upper, feats_up)
  keep <- !is.na(m_idx)
  if (!any(keep)) return(NULL)

  matched_feats <- unique(feats[m_idx[keep]])
  lyr <- tryCatch({
    lyrs <- SeuratObject::Layers(obj)
    if ("data" %in% lyrs) "data" else if ("counts" %in% lyrs) "counts" else lyrs[1L]
  }, error = function(e) "data")

  sub_mat <- tryCatch(
    SeuratObject::LayerData(obj, layer = lyr)[matched_feats, , drop = FALSE],
    error = function(e) NULL
  )
  if (is.null(sub_mat) || ncol(sub_mat) == 0L) return(NULL)

  grp <- tryCatch({
    md <- obj[[]]
    if ("seurat_clusters" %in% colnames(md)) {
      as.character(md$seurat_clusters)
    } else {
      as.character(SeuratObject::Idents(obj))
    }
  }, error = function(e) rep("All", ncol(sub_mat)))
  grp[is.na(grp) | !nzchar(grp)] <- "Unassigned"

  tab <- sort(table(grp), decreasing = TRUE)
  top_grps <- utils::head(names(tab), max_groups)
  grp_mat <- matrix(NA_real_, nrow = length(target_genes_upper),
                    ncol = length(top_grps),
                    dimnames = list(target_genes_upper, paste0(prefix, ":", top_grps)))

  row_map <- match(toupper(matched_feats), target_genes_upper)
  for (j in seq_along(top_grps)) {
    cols_j <- which(grp == top_grps[j])
    if (length(cols_j) > 0L) {
      means_j <- Matrix::rowMeans(sub_mat[, cols_j, drop = FALSE], na.rm = TRUE)
      grp_mat[row_map, j] <- as.numeric(means_j)
    }
  }

  pct_vec <- rep(NA_real_, length(target_genes_upper))
  mean_vec <- rep(NA_real_, length(target_genes_upper))
  pct_vals <- 100 * Matrix::rowMeans(sub_mat > 0, na.rm = TRUE)
  mean_vals <- Matrix::rowMeans(sub_mat, na.rm = TRUE)
  pct_vec[row_map] <- as.numeric(pct_vals)
  mean_vec[row_map] <- as.numeric(mean_vals)

  list(
    mat = .marsilea_row_zscore(grp_mat),
    pct_expr = pct_vec,
    overall_mean = mean_vec
  )
}

.marsilea_pick_candidate_genes <- function(sc_obj, spatial_obj, bulk_de_df,
                                           bulk_vst, max_genes = 25L) {
  pool <- character(0)
  if (is.data.frame(bulk_de_df) && nrow(bulk_de_df) > 0L) {
    g_col <- intersect(c("gene", "Gene", "symbol", "Symbol", "gene_id"), colnames(bulk_de_df))[1L]
    g_vec <- if (!is.na(g_col)) as.character(bulk_de_df[[g_col]]) else rownames(bulk_de_df)
    p_col <- intersect(c("padj", "FDR", "adj.P.Val", "PValue", "pvalue"), colnames(bulk_de_df))[1L]
    if (!is.na(p_col)) {
      ord <- order(suppressWarnings(as.numeric(bulk_de_df[[p_col]])), na.last = TRUE)
      g_vec <- g_vec[ord]
    }
    pool <- c(pool, utils::head(g_vec[!is.na(g_vec) & nzchar(g_vec)], max_genes * 3L))
  }
  if (!is.null(bulk_vst) && (is.matrix(bulk_vst) || is.data.frame(bulk_vst))) {
    pool <- c(pool, utils::head(rownames(bulk_vst), max_genes * 2L))
  }
  if (!is.null(sc_obj) && inherits(sc_obj, "Seurat")) {
    pool <- c(pool, utils::head(rownames(sc_obj), max_genes * 2L))
  }
  sp_o <- if (is.list(spatial_obj) && !is.null(spatial_obj$sketch)) spatial_obj$sketch else spatial_obj
  if (!is.null(sp_o) && inherits(sp_o, "Seurat")) {
    pool <- c(pool, utils::head(rownames(sp_o), max_genes * 2L))
  }

  pool <- unique(toupper(trimws(pool)))
  pool <- pool[nzchar(pool)]
  if (length(pool) == 0L) return(character(0))

  # Prioritize genes present across multiple modalities
  in_bulk <- if (is.data.frame(bulk_de_df)) {
    g_col <- intersect(c("gene", "Gene", "symbol", "Symbol", "gene_id"), colnames(bulk_de_df))[1L]
    toupper(if (!is.na(g_col)) as.character(bulk_de_df[[g_col]]) else rownames(bulk_de_df))
  } else if (!is.null(bulk_vst)) {
    toupper(rownames(bulk_vst))
  } else character(0)
  in_sc <- if (!is.null(sc_obj) && inherits(sc_obj, "Seurat")) toupper(rownames(sc_obj)) else character(0)
  in_sp <- if (!is.null(sp_o) && inherits(sp_o, "Seurat")) toupper(rownames(sp_o)) else character(0)

  score <- (pool %in% in_bulk) + (pool %in% in_sc) + (pool %in% in_sp)
  pool <- pool[order(-score, seq_along(pool))]
  utils::head(pool, max_genes)
}

#' Build a composable cross-omics heatmap matrix & Marsilea track bundle (F-05)
#'
#' @param sc_obj Optional Seurat single-cell object.
#' @param spatial_obj Optional spatial object list (`sketch`, ...) or Seurat object.
#' @param bulk_de_df Optional Bulk DE results data.frame.
#' @param bulk_vst Optional Bulk normalized matrix/data.frame (genes x samples).
#' @param genes Optional character vector of target genes.
#' @param max_genes Maximum number of genes to include (clamped 4..60).
#' @return List `(mat, col_modality, row_tracks, genes, modalities_used, n_genes, n_cols)` or `NULL`.
build_cross_omics_marsilea_matrix <- function(sc_obj = NULL,
                                              spatial_obj = NULL,
                                              bulk_de_df = NULL,
                                              bulk_vst = NULL,
                                              genes = NULL,
                                              max_genes = 25L) {
  max_genes <- max(4L, min(60L, as.integer(max_genes %||% 25L)))

  target_genes <- if (!is.null(genes) && length(genes) > 0L) {
    g <- unique(toupper(trimws(as.character(genes))))
    utils::head(g[nzchar(g)], max_genes)
  } else {
    .marsilea_pick_candidate_genes(sc_obj, spatial_obj, bulk_de_df, bulk_vst, max_genes = max_genes)
  }
  if (length(target_genes) == 0L) return(NULL)

  blocks <- list()
  col_mods <- character(0)
  modalities_used <- character(0)

  # 1) Bulk RNA block + DE row tracks
  bulk_lfc <- rep(NA_real_, length(target_genes))
  bulk_neglog10p <- rep(NA_real_, length(target_genes))
  if (is.data.frame(bulk_de_df) && nrow(bulk_de_df) > 0L) {
    g_col <- intersect(c("gene", "Gene", "symbol", "Symbol", "gene_id"), colnames(bulk_de_df))[1L]
    de_genes <- toupper(if (!is.na(g_col)) as.character(bulk_de_df[[g_col]]) else rownames(bulk_de_df))
    m_de <- match(target_genes, de_genes)
    lfc_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC"), colnames(bulk_de_df))[1L]
    p_col <- intersect(c("padj", "FDR", "adj.P.Val", "PValue", "pvalue"), colnames(bulk_de_df))[1L]
    if (!is.na(lfc_col)) {
      bulk_lfc[!is.na(m_de)] <- suppressWarnings(as.numeric(bulk_de_df[[lfc_col]][m_de[!is.na(m_de)]]))
    }
    if (!is.na(p_col)) {
      pv <- suppressWarnings(as.numeric(bulk_de_df[[p_col]][m_de[!is.na(m_de)]]))
      pv <- pmax(pv, 1e-300)
      bulk_neglog10p[!is.na(m_de)] <- -log10(pv)
    }
  }

  if (!is.null(bulk_vst) && (is.matrix(bulk_vst) || is.data.frame(bulk_vst)) && ncol(bulk_vst) > 0L) {
    vst_m <- as.matrix(bulk_vst)
    m_v <- match(target_genes, toupper(rownames(vst_m)))
    if (any(!is.na(m_v))) {
      n_keep_cols <- min(6L, ncol(vst_m))
      sub_v <- matrix(NA_real_, nrow = length(target_genes), ncol = n_keep_cols,
                      dimnames = list(target_genes, paste0("Bulk:", colnames(vst_m)[seq_len(n_keep_cols)])))
      sub_v[!is.na(m_v), ] <- suppressWarnings(as.numeric(vst_m[m_v[!is.na(m_v)], seq_len(n_keep_cols), drop = FALSE]))
      blocks[["Bulk"]] <- .marsilea_row_zscore(sub_v)
      col_mods <- c(col_mods, rep("Bulk", ncol(sub_v)))
      modalities_used <- c(modalities_used, "Bulk")
    }
  } else if (any(is.finite(bulk_lfc))) {
    lfc_mat <- matrix(pmax(-2.5, pmin(2.5, bulk_lfc)), ncol = 1L,
                      dimnames = list(target_genes, "Bulk:log2FC"))
    blocks[["Bulk"]] <- lfc_mat
    col_mods <- c(col_mods, "Bulk")
    modalities_used <- c(modalities_used, "Bulk")
  }

  # 2) Single-Cell block
  sc_res <- .marsilea_extract_seurat_groups(sc_obj, target_genes, prefix = "SC", max_groups = 6L)
  sc_pct_expr <- if (!is.null(sc_res)) sc_res$pct_expr else rep(NA_real_, length(target_genes))
  if (!is.null(sc_res)) {
    blocks[["Single-Cell"]] <- sc_res$mat
    col_mods <- c(col_mods, rep("Single-Cell", ncol(sc_res$mat)))
    modalities_used <- c(modalities_used, "Single-Cell")
  }

  # 3) Spatial block
  sp_o <- if (is.list(spatial_obj) && !is.null(spatial_obj$sketch)) spatial_obj$sketch else spatial_obj
  sp_res <- .marsilea_extract_seurat_groups(sp_o, target_genes, prefix = "Spatial", max_groups = 6L)
  spatial_mean <- if (!is.null(sp_res)) sp_res$overall_mean else rep(NA_real_, length(target_genes))
  if (!is.null(sp_res)) {
    blocks[["Spatial"]] <- sp_res$mat
    col_mods <- c(col_mods, rep("Spatial", ncol(sp_res$mat)))
    modalities_used <- c(modalities_used, "Spatial")
  }

  if (length(blocks) == 0L) return(NULL)
  mat <- do.call(cbind, blocks)
  keep_rows <- apply(mat, 1L, function(r) any(is.finite(r)))
  keep_cols <- apply(mat, 2L, function(c) any(is.finite(c)))
  if (!any(keep_rows) || !any(keep_cols)) return(NULL)

  mat <- mat[keep_rows, keep_cols, drop = FALSE]
  col_mods <- factor(col_mods[keep_cols], levels = unique(col_mods[keep_cols]))

  row_tracks <- data.frame(
    gene = rownames(mat),
    bulk_lfc = bulk_lfc[keep_rows],
    bulk_neglog10p = bulk_neglog10p[keep_rows],
    sc_pct_expr = sc_pct_expr[keep_rows],
    spatial_mean = spatial_mean[keep_rows],
    stringsAsFactors = FALSE
  )

  list(
    mat = mat,
    col_modality = col_mods,
    row_tracks = row_tracks,
    genes = rownames(mat),
    modalities_used = unique(modalities_used),
    n_genes = nrow(mat),
    n_cols = ncol(mat)
  )
}

#' Render composable Marsilea-style ComplexHeatmap for cross-omics bundle (F-05)
#'
#' @param bundle Output from `build_cross_omics_marsilea_matrix()`.
#' @param tracks Character vector of right-hand row tracks to include.
#' @param cluster_rows Logical; whether to hierarchically cluster rows.
#' @param split_by_modality Logical; whether to split columns by modality.
#' @param palette Active Biomentat palette name.
#' @param title Optional heatmap title.
#' @return A `ComplexHeatmap::Heatmap` object (or `NULL` if invalid).
plot_cross_omics_marsilea_heatmap <- function(bundle,
                                              tracks = c("bulk_lfc", "sc_pct", "spatial_mean"),
                                              cluster_rows = TRUE,
                                              split_by_modality = TRUE,
                                              palette = "default",
                                              title = NULL) {
  if (is.null(bundle) || !is.matrix(bundle$mat) ||
      nrow(bundle$mat) == 0L || ncol(bundle$mat) == 0L) {
    return(NULL)
  }

  mat <- bundle$mat
  rt <- bundle$row_tracks
  col_mods <- bundle$col_modality
  tracks <- as.character(tracks %||% character(0))

  pal_cols <- if (exists("sc_discrete_colors", mode = "function")) {
    sc_discrete_colors(seq_len(3L), palette = palette)
  } else {
    c("#0072B2", "#009E73", "#E69F00")
  }
  mod_levels <- levels(col_mods)
  mod_pal <- stats::setNames(pal_cols[seq_along(mod_levels)], mod_levels)

  col_means <- apply(mat, 2L, function(v) {
    fin <- is.finite(v)
    if (any(fin)) mean(v[fin]) else 0
  })

  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    Modality = as.character(col_mods),
    MeanZ = ComplexHeatmap::anno_barplot(
      col_means,
      gp = grid::gpar(fill = "#475569", col = NA),
      border = FALSE,
      height = grid::unit(14, "mm")
    ),
    col = list(Modality = mod_pal),
    annotation_name_side = "left",
    simple_anno_size = grid::unit(4, "mm")
  )

  # Composable right-side Marsilea tracks (only include finite tracks)
  anno_args <- list()
  if ("bulk_lfc" %in% tracks && any(is.finite(rt$bulk_lfc))) {
    vals <- ifelse(is.finite(rt$bulk_lfc), rt$bulk_lfc, 0)
    cols <- ifelse(vals >= 0, "#DC2626", "#2563EB")
    anno_args$Bulk_log2FC <- ComplexHeatmap::anno_barplot(
      vals,
      gp = grid::gpar(fill = cols, col = NA),
      baseline = 0,
      border = FALSE,
      which = "row",
      width = grid::unit(18, "mm")
    )
  }
  if ("bulk_padj" %in% tracks && any(is.finite(rt$bulk_neglog10p))) {
    vals <- ifelse(is.finite(rt$bulk_neglog10p), rt$bulk_neglog10p, 0)
    anno_args$`-log10(padj)` <- ComplexHeatmap::anno_points(
      vals,
      pch = 16,
      size = grid::unit(2.2, "mm"),
      gp = grid::gpar(col = "#7C3AED"),
      which = "row",
      width = grid::unit(16, "mm")
    )
  }
  if ("sc_pct" %in% tracks && any(is.finite(rt$sc_pct_expr))) {
    vals <- ifelse(is.finite(rt$sc_pct_expr), rt$sc_pct_expr, 0)
    anno_args$`SC_%Expr` <- ComplexHeatmap::anno_barplot(
      vals,
      gp = grid::gpar(fill = "#0D9488", col = NA),
      ylim = c(0, 100),
      border = FALSE,
      which = "row",
      width = grid::unit(16, "mm")
    )
  }
  if ("spatial_mean" %in% tracks && any(is.finite(rt$spatial_mean))) {
    vals <- ifelse(is.finite(rt$spatial_mean), rt$spatial_mean, 0)
    anno_args$Spatial_Mean <- ComplexHeatmap::anno_barplot(
      vals,
      gp = grid::gpar(fill = "#D97706", col = NA),
      border = FALSE,
      which = "row",
      width = grid::unit(16, "mm")
    )
  }

  right_ha <- if (length(anno_args) > 0L) {
    do.call(ComplexHeatmap::rowAnnotation, c(anno_args, list(gap = grid::unit(2, "mm"))))
  } else {
    NULL
  }

  # ComplexHeatmap fails hclust if any two rows have all-NA distance
  can_cluster_rows <- isTRUE(cluster_rows) && nrow(mat) >= 2L &&
    !any(apply(mat, 1L, function(r) all(!is.finite(r))))
  mat_for_clust <- mat
  if (can_cluster_rows && any(!is.finite(mat_for_clust))) {
    # Impute NAs with 0 only if distance matrix would otherwise have NA pairs
    mat_for_clust[!is.finite(mat_for_clust)] <- 0
  }

  col_fun <- circlize::colorRamp2(c(-2.5, 0, 2.5), c("#2166AC", "#F7F7F7", "#B2182B"))
  col_split <- if (isTRUE(split_by_modality) && length(unique(col_mods)) > 1L) col_mods else NULL

  ComplexHeatmap::Heatmap(
    mat_for_clust,
    name = "Row Z",
    col = col_fun,
    na_col = "#E5E7EB",
    top_annotation = top_ha,
    right_annotation = right_ha,
    column_split = col_split,
    cluster_columns = FALSE,
    cluster_rows = can_cluster_rows,
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_gp = grid::gpar(fontsize = 9),
    column_names_gp = grid::gpar(fontsize = 8.5),
    column_names_rot = 45,
    column_title = title %||% sprintf("Marsilea Cross-Omics (%d genes)", nrow(mat)),
    column_title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
    border = TRUE
  )
}

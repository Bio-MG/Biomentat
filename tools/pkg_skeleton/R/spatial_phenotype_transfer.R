# =============================================================================
# spatial_phenotype_transfer.R — F-04 SpacePhenotyper & spaTransfer NMF
# =============================================================================
# Pure-R engines for:
#   1. SpacePhenotyper (Bulk -> Spatial clinical/DE phenotype transfer)
#   2. spaTransfer     (SC/Bulk -> Spatial NMF latent factor transfer via RcppML)
# Zero new dependencies (uses Matrix, stats, ggplot2, RcppML already in renv.lock).
# =============================================================================

#' Normalize spatial coordinates data.frame and align to spot IDs.
#'
#' @param coords Data frame with spatial coordinates (`x`/`y`, `imagecol`/`imagerow`,
#'   or `col`/`row`, plus optional `id` column or rownames).
#' @param spot_ids Character vector of target spot/cell IDs.
#' @return Data frame with columns `id`, `x`, `y` aligned to `spot_ids` (or subset).
.normalize_spatial_transfer_coords <- function(coords, spot_ids) {
  if (is.null(coords) || !is.data.frame(coords) || nrow(coords) == 0L) {
    stop(errorCondition("Coordonnées spatiales manquantes ou vides.", class = "spatial_transfer_error"))
  }
  df <- as.data.frame(coords, stringsAsFactors = FALSE)
  cn <- tolower(colnames(df))

  x_col <- colnames(df)[which(cn %in% c("x", "imagecol", "pxl_col_in_fullres", "col", "sdimx"))[1L]]
  y_col <- colnames(df)[which(cn %in% c("y", "imagerow", "pxl_row_in_fullres", "row", "sdimy"))[1L]]
  if (is.na(x_col) || is.na(y_col)) {
    num_cols <- colnames(df)[vapply(df, is.numeric, logical(1L))]
    if (length(num_cols) < 2L) {
      stop(errorCondition("Colonnes x/y introuvables dans coords.", class = "spatial_transfer_error"))
    }
    x_col <- num_cols[1L]
    y_col <- num_cols[2L]
  }

  id_col <- colnames(df)[which(cn %in% c("id", "barcode", "spot_id", "cell_id"))[1L]]
  ids <- if (!is.na(id_col)) as.character(df[[id_col]]) else rownames(df)
  if (is.null(ids) || length(ids) != nrow(df) || any(!nzchar(ids))) {
    if (length(spot_ids) == nrow(df)) {
      ids <- as.character(spot_ids)
    } else {
      stop(errorCondition("Impossible d'aligner les identifiants de spots dans coords.", class = "spatial_transfer_error"))
    }
  }

  out <- data.frame(
    id = ids,
    x = as.numeric(df[[x_col]]),
    y = as.numeric(df[[y_col]]),
    stringsAsFactors = FALSE
  )
  out <- out[!duplicated(out$id) & is.finite(out$x) & is.finite(out$y), , drop = FALSE]
  common <- intersect(as.character(spot_ids), out$id)
  if (length(common) == 0L) {
    stop(errorCondition("Aucun spot commun entre la matrice d'expression et coords.", class = "spatial_transfer_error"))
  }
  out <- out[match(common, out$id), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Match gene symbols between source and target matrices with case-insensitive fallback.
#'
#' @param source_genes Character vector of source gene symbols.
#' @param target_genes Character vector of target gene symbols.
#' @param min_overlap Minimum exact matches before triggering case-insensitive fallback.
#' @return List `(source_idx, target_idx, matched_target, case_matched)`.
.match_transfer_genes <- function(source_genes, target_genes, min_overlap = 5L) {
  src <- as.character(source_genes)
  tgt <- as.character(target_genes)

  exact_hits <- intersect(src, tgt)
  if (length(exact_hits) >= as.integer(min_overlap)) {
    return(list(
      source_idx = match(exact_hits, src),
      target_idx = match(exact_hits, tgt),
      matched_target = exact_hits,
      case_matched = FALSE
    ))
  }

  src_up <- toupper(trimws(src))
  tgt_up <- toupper(trimws(tgt))
  keep_src <- !duplicated(src_up) & nzchar(src_up)
  keep_tgt <- !duplicated(tgt_up) & nzchar(tgt_up)

  src_map <- which(keep_src)
  tgt_map <- which(keep_tgt)
  common_up <- intersect(src_up[src_map], tgt_up[tgt_map])
  if (length(common_up) == 0L) {
    return(list(
      source_idx = integer(0L),
      target_idx = integer(0L),
      matched_target = character(0L),
      case_matched = length(exact_hits) == 0L
    ))
  }

  s_idx <- src_map[match(common_up, src_up[src_map])]
  t_idx <- tgt_map[match(common_up, tgt_up[tgt_map])]
  list(
    source_idx = s_idx,
    target_idx = t_idx,
    matched_target = tgt[t_idx],
    case_matched = !identical(exact_hits, tgt[t_idx])
  )
}

#' Transfer a Bulk RNA DE / Cox / Cart weighted gene signature onto spatial spots (SpacePhenotyper).
#'
#' @param expr_mat Spatial expression matrix (genes x spots; matrix, dgCMatrix, or IterableMatrix).
#' @param coords Data frame of spatial spot coordinates.
#' @param weights_df Data frame with columns `gene` and `weight` (e.g., log2FC or log(HR)).
#' @param method Scoring method: `"weighted_z"` (default) or `"ridge_corr"`.
#' @param top_n Maximum number of overlapping signature genes ordered by `abs(weight)`.
#' @param min_overlap Minimum required overlapping genes (default `5L`).
#' @param cluster_labels Optional vector/factor of spatial cluster or niche labels.
#' @return List `(spot_scores, gene_contributions, niche_summary, meta)`.
spatial_transfer_bulk_phenotype <- function(expr_mat,
                                            coords,
                                            weights_df,
                                            method = c("weighted_z", "ridge_corr"),
                                            top_n = 100L,
                                            min_overlap = 5L,
                                            cluster_labels = NULL) {
  method <- match.arg(method)
  if (is.null(expr_mat) || nrow(expr_mat) == 0L || ncol(expr_mat) == 0L) {
    stop(errorCondition("Matrice spatiale vide.", class = "spatial_transfer_error"))
  }
  if (is.null(weights_df) || !is.data.frame(weights_df) ||
      !all(c("gene", "weight") %in% colnames(weights_df))) {
    stop(errorCondition("weights_df doit contenir les colonnes 'gene' et 'weight'.", class = "spatial_transfer_error"))
  }

  w_df <- data.frame(
    gene = trimws(as.character(weights_df$gene)),
    weight = as.numeric(weights_df$weight),
    stringsAsFactors = FALSE
  )
  w_df <- w_df[nzchar(w_df$gene) & is.finite(w_df$weight) & w_df$weight != 0, , drop = FALSE]
  w_df <- w_df[!duplicated(w_df$gene), , drop = FALSE]
  if (nrow(w_df) == 0L) {
    stop(errorCondition("Aucun gène avec poids fini non nul dans la signature.", class = "spatial_transfer_error"))
  }

  coord_df <- .normalize_spatial_transfer_coords(coords, colnames(expr_mat))
  matched <- .match_transfer_genes(w_df$gene, rownames(expr_mat), min_overlap = min_overlap)
  if (length(matched$target_idx) < as.integer(min_overlap)) {
    stop(errorCondition(
      sprintf("Chevauchement insuffisant (%d gènes communs, minimum requis : %d).",
              length(matched$target_idx), as.integer(min_overlap)),
      class = "spatial_transfer_error"
    ))
  }

  ov_df <- data.frame(
    target_gene = matched$matched_target,
    weight = w_df$weight[matched$source_idx],
    stringsAsFactors = FALSE
  )
  ov_df <- ov_df[order(-abs(ov_df$weight)), , drop = FALSE]
  top_n_eff <- max(as.integer(min_overlap), as.integer(top_n))
  if (nrow(ov_df) > top_n_eff) {
    ov_df <- ov_df[seq_len(top_n_eff), , drop = FALSE]
  }

  # Coerce ONLY the intersected signature submatrix (RAM-safe for disk-backed / sparse matrices)
  sub_mat <- as.matrix(expr_mat[ov_df$target_gene, coord_df$id, drop = FALSE])
  storage.mode(sub_mat) <- "double"

  row_means <- rowMeans(sub_mat, na.rm = TRUE)
  row_sds <- apply(sub_mat, 1L, stats::sd, na.rm = TRUE)
  keep <- is.finite(row_sds) & row_sds > 0
  if (sum(keep) < as.integer(min_overlap)) {
    stop(errorCondition(
      sprintf("Trop peu de gènes variables dans les spots (%d/%d).", sum(keep), as.integer(min_overlap)),
      class = "spatial_transfer_error"
    ))
  }

  sub_mat <- sub_mat[keep, , drop = FALSE]
  ov_df <- ov_df[keep, , drop = FALSE]
  row_means <- row_means[keep]
  row_sds <- row_sds[keep]

  z_mat <- sweep(sub_mat, 1L, row_means, "-")
  z_mat <- sweep(z_mat, 1L, row_sds, "/")

  w_vec <- ov_df$weight
  if (identical(method, "weighted_z")) {
    w_norm <- w_vec / sum(abs(w_vec))
    scores <- as.numeric(crossprod(w_norm, z_mat))
  } else {
    w_unit <- w_vec / sqrt(sum(w_vec^2))
    spot_norms <- sqrt(colSums(z_mat^2))
    spot_norms[!is.finite(spot_norms) | spot_norms == 0] <- 1
    scores <- as.numeric(crossprod(w_unit, z_mat)) / spot_norms
  }
  scores[!is.finite(scores)] <- 0

  q25 <- as.numeric(stats::quantile(scores, 0.25, na.rm = TRUE))
  q75 <- as.numeric(stats::quantile(scores, 0.75, na.rm = TRUE))
  risk_tier <- ifelse(scores >= q75, "High", ifelse(scores <= q25, "Low", "Intermediate"))

  spot_scores <- data.frame(
    id = coord_df$id,
    x = coord_df$x,
    y = coord_df$y,
    phenotype_score = round(scores, 4),
    risk_tier = factor(risk_tier, levels = c("Low", "Intermediate", "High")),
    stringsAsFactors = FALSE
  )

  niche_summary <- NULL
  kruskal_p <- NA_real_
  if (!is.null(cluster_labels)) {
    cl_vec <- if (!is.null(names(cluster_labels))) {
      as.character(cluster_labels[coord_df$id])
    } else if (length(cluster_labels) == ncol(expr_mat)) {
      idx_sp <- match(coord_df$id, colnames(expr_mat))
      as.character(cluster_labels[idx_sp])
    } else {
      NULL
    }
    if (!is.null(cl_vec) && sum(!is.na(cl_vec)) == nrow(spot_scores)) {
      spot_scores$cluster <- as.factor(cl_vec)
      if (nlevels(spot_scores$cluster) >= 2L) {
        kruskal_p <- tryCatch(
          stats::kruskal.test(phenotype_score ~ cluster, data = spot_scores)$p.value,
          error = function(e) NA_real_
        )
      }
      cl_levels <- levels(spot_scores$cluster)
      niche_rows <- lapply(cl_levels, function(cl) {
        sub_s <- spot_scores[spot_scores$cluster == cl, , drop = FALSE]
        data.frame(
          cluster = cl,
          n_spots = nrow(sub_s),
          mean_score = round(mean(sub_s$phenotype_score, na.rm = TRUE), 4),
          median_score = round(stats::median(sub_s$phenotype_score, na.rm = TRUE), 4),
          pct_high = round(100 * mean(sub_s$risk_tier == "High", na.rm = TRUE), 1),
          stringsAsFactors = FALSE
        )
      })
      niche_summary <- do.call(rbind, niche_rows)
      niche_summary <- niche_summary[order(-niche_summary$mean_score), , drop = FALSE]
      rownames(niche_summary) <- NULL
    }
  }

  gene_contributions <- data.frame(
    gene = ov_df$target_gene,
    weight = round(w_vec, 4),
    mean_expr = round(row_means, 4),
    spot_sd = round(row_sds, 4),
    contribution = round(abs(w_vec) * row_sds, 4),
    stringsAsFactors = FALSE
  )
  gene_contributions <- gene_contributions[order(-gene_contributions$contribution), , drop = FALSE]
  rownames(gene_contributions) <- NULL

  list(
    spot_scores = spot_scores,
    gene_contributions = gene_contributions,
    niche_summary = niche_summary,
    meta = list(
      method = method,
      n_input_genes = nrow(w_df),
      n_overlap = nrow(gene_contributions),
      case_matched = matched$case_matched,
      kruskal_p = kruskal_p
    )
  )
}

#' Transfer latent NMF factors from a reference (SC/Bulk/Spatial) onto Spatial spots (spaTransfer).
#'
#' @param ref_mat Reference expression matrix (genes x cells/samples).
#' @param spatial_mat Spatial expression matrix (genes x spots).
#' @param coords Spatial coordinates data.frame.
#' @param k Integer number of latent NMF factors (default `6L`).
#' @param max_features Maximum shared highly variable genes used for NMF (default `500L`).
#' @param seed RNG seed for reproducible NMF (default `42L`).
#' @return List `(factor_scores, W, factor_summary, meta)`.
spatial_transfer_nmf <- function(ref_mat,
                                 spatial_mat,
                                 coords,
                                 k = 6L,
                                 max_features = 500L,
                                 seed = 42L) {
  if (!requireNamespace("RcppML", quietly = TRUE)) {
    stop(errorCondition("Package 'RcppML' requis pour spatial_transfer_nmf().", class = "spatial_transfer_error"))
  }
  if (!"package:Matrix" %in% search()) {
    suppressPackageStartupMessages(library(Matrix))
  }
  if (is.null(ref_mat) || is.null(spatial_mat) || nrow(ref_mat) == 0L || nrow(spatial_mat) == 0L) {
    stop(errorCondition("Matrices de référence ou spatiale vides.", class = "spatial_transfer_error"))
  }

  coord_df <- .normalize_spatial_transfer_coords(coords, colnames(spatial_mat))
  k_req <- max(2L, as.integer(k))
  min_shared <- max(10L, k_req + 2L)
  matched <- .match_transfer_genes(rownames(ref_mat), rownames(spatial_mat), min_overlap = min_shared)
  if (length(matched$target_idx) < min_shared) {
    stop(errorCondition(
      sprintf("Pas assez de gènes partagés (%d, minimum : %d) pour spaTransfer NMF.",
              length(matched$target_idx), min_shared),
      class = "spatial_transfer_error"
    ))
  }

  ref_genes <- rownames(ref_mat)[matched$source_idx]
  sp_genes <- matched$matched_target

  # Deterministic column subsample on large SC references to keep interactive latency low
  max_ref_cols <- 3000L
  ref_cols <- seq_len(ncol(ref_mat))
  if (length(ref_cols) > max_ref_cols) {
    set.seed(as.integer(seed))
    ref_cols <- sort(sample(ref_cols, max_ref_cols))
  }

  ref_sub <- as.matrix(ref_mat[ref_genes, ref_cols, drop = FALSE])
  storage.mode(ref_sub) <- "double"
  ref_vars <- apply(ref_sub, 1L, stats::var, na.rm = TRUE)
  valid_var <- is.finite(ref_vars) & ref_vars > 0
  if (sum(valid_var) < min_shared) {
    stop(errorCondition("Variance insuffisante sur les gènes partagés pour la NMF.", class = "spatial_transfer_error"))
  }

  ord_var <- order(-ref_vars[valid_var])
  keep_idx <- which(valid_var)[ord_var]
  max_feat_eff <- max(min_shared, as.integer(max_features))
  if (length(keep_idx) > max_feat_eff) {
    keep_idx <- keep_idx[seq_len(max_feat_eff)]
  }

  ref_sub <- ref_sub[keep_idx, , drop = FALSE]
  sp_genes_sel <- sp_genes[keep_idx]
  sp_sub <- as.matrix(spatial_mat[sp_genes_sel, coord_df$id, drop = FALSE])
  storage.mode(sp_sub) <- "double"

  # Ensure strict non-negativity (e.g. if VST / centered values are passed)
  min_ref <- suppressWarnings(min(ref_sub, na.rm = TRUE))
  if (is.finite(min_ref) && min_ref < 0) ref_sub <- ref_sub - min_ref
  ref_sub[!is.finite(ref_sub) | ref_sub < 0] <- 0

  min_sp <- suppressWarnings(min(sp_sub, na.rm = TRUE))
  if (is.finite(min_sp) && min_sp < 0) sp_sub <- sp_sub - min_sp
  sp_sub[!is.finite(sp_sub) | sp_sub < 0] <- 0
  rownames(ref_sub) <- sp_genes_sel
  rownames(sp_sub) <- sp_genes_sel

  k_eff <- min(k_req, nrow(ref_sub) - 1L, ncol(ref_sub) - 1L, ncol(sp_sub) - 1L)
  if (k_eff < 2L) {
    stop(errorCondition("Dimensions insuffisantes pour factoriser k >= 2.", class = "spatial_transfer_error"))
  }

  ref_sp <- methods::as(ref_sub, "dgCMatrix")
  sp_sp <- methods::as(sp_sub, "dgCMatrix")

  fit <- RcppML::nmf(ref_sp, k = k_eff, seed = as.integer(seed), verbose = FALSE)
  W <- fit[["w"]]
  rownames(W) <- sp_genes_sel
  colnames(W) <- paste0("NMF_", seq_len(ncol(W)))

  H_sp <- RcppML::project(sp_sp, w = W)
  H_mat <- t(as.matrix(H_sp))
  row_sums <- rowSums(H_mat)
  row_sums[!is.finite(row_sums) | row_sums <= 0] <- 1
  H_prop <- sweep(H_mat, 1L, row_sums, "/")
  colnames(H_prop) <- colnames(W)

  dom_idx <- max.col(H_prop, ties.method = "first")
  dom_factor <- factor(colnames(H_prop)[dom_idx], levels = colnames(H_prop))

  factor_scores <- cbind(
    coord_df,
    as.data.frame(round(H_prop, 4), stringsAsFactors = FALSE),
    data.frame(dominant_factor = dom_factor, stringsAsFactors = FALSE)
  )
  rownames(factor_scores) <- NULL

  summary_rows <- lapply(seq_len(ncol(W)), function(j) {
    fname <- colnames(W)[j]
    top_g <- rownames(W)[order(-W[, j])][seq_len(min(5L, nrow(W)))]
    n_dom <- sum(dom_factor == fname, na.rm = TRUE)
    data.frame(
      factor = fname,
      top_genes = paste(top_g, collapse = ", "),
      n_dominant_spots = n_dom,
      pct_spots = round(100 * n_dom / nrow(factor_scores), 1),
      mean_score = round(mean(H_prop[, j], na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    )
  })
  factor_summary <- do.call(rbind, summary_rows)
  rownames(factor_summary) <- NULL

  list(
    factor_scores = factor_scores,
    W = W,
    factor_summary = factor_summary,
    meta = list(
      k = ncol(W),
      n_shared_genes = nrow(W),
      case_matched = matched$case_matched,
      engine = "RcppML"
    )
  )
}

#' Plot SpacePhenotyper spatial phenotype score map.
#'
#' @param spot_scores Data frame from `spatial_transfer_bulk_phenotype()$spot_scores`.
#' @param title Plot title.
#' @param palette Optional palette name (unused for diverging score gradient; kept for uniform API).
#' @param theme_choice Biomentat theme name passed to `ts_theme()`.
#' @param base_size Base font size passed to `ts_theme()`.
#' @return A `ggplot` object.
plot_spatial_phenotype_map <- function(spot_scores,
                                       title = "SpacePhenotyper — Score phénotypique spatial",
                                       palette = NULL,
                                       theme_choice = TS_THEME_DEFAULT,
                                       base_size = TS_BASE_SIZE_DEFAULT) {
  ggplot2::ggplot(spot_scores, ggplot2::aes(x = x, y = y, color = phenotype_score)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.9) +
    ggplot2::scale_color_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, name = "Score"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::scale_y_reverse() +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ts_theme(theme_choice, base_size)
}

#' Plot SpacePhenotyper phenotype score distribution across spatial niches or risk tiers.
#'
#' @param spot_scores Data frame from `spatial_transfer_bulk_phenotype()$spot_scores`.
#' @param kruskal_p Optional Kruskal-Wallis p-value displayed in subtitle.
#' @param title Plot title.
#' @param palette Optional palette name.
#' @param theme_choice Biomentat theme name passed to `ts_theme()`.
#' @param base_size Base font size passed to `ts_theme()`.
#' @return A `ggplot` object.
plot_spatial_niche_risk_boxplot <- function(spot_scores,
                                            kruskal_p = NULL,
                                            title = "Distribution par niche / groupe de risque",
                                            palette = NULL,
                                            theme_choice = TS_THEME_DEFAULT,
                                            base_size = TS_BASE_SIZE_DEFAULT) {
  has_cluster <- "cluster" %in% colnames(spot_scores) &&
    length(unique(stats::na.omit(spot_scores$cluster))) >= 2L
  grp_col <- if (has_cluster) "cluster" else "risk_tier"
  sub_txt <- if (has_cluster && is.finite(kruskal_p)) {
    sprintf("Kruskal-Wallis p = %s", formatC(kruskal_p, format = "e", digits = 2))
  } else {
    NULL
  }

  ggplot2::ggplot(spot_scores, ggplot2::aes(x = .data[[grp_col]], y = phenotype_score, fill = .data[[grp_col]])) +
    ggplot2::geom_boxplot(alpha = 0.75, outlier.size = 0.8) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.4) +
    ggplot2::labs(title = title, subtitle = sub_txt, x = NULL, y = "Phenotype score", fill = NULL) +
    ts_theme(theme_choice, base_size) +
    ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
}

#' Plot spaTransfer NMF spatial factor map (dominant factor or continuous factor score).
#'
#' @param factor_scores Data frame from `spatial_transfer_nmf()$factor_scores`.
#' @param factor_col Column name to display (`"dominant_factor"` or `"NMF_1"`, ...).
#' @param title Plot title.
#' @param palette Optional palette name.
#' @param theme_choice Biomentat theme name passed to `ts_theme()`.
#' @param base_size Base font size passed to `ts_theme()`.
#' @return A `ggplot` object.
plot_spatial_nmf_map <- function(factor_scores,
                                 factor_col = "dominant_factor",
                                 title = "spaTransfer NMF — Carte spatiale des facteurs",
                                 palette = NULL,
                                 theme_choice = TS_THEME_DEFAULT,
                                 base_size = TS_BASE_SIZE_DEFAULT) {
  if (!factor_col %in% colnames(factor_scores)) {
    factor_col <- "dominant_factor"
  }
  p <- ggplot2::ggplot(factor_scores, ggplot2::aes(x = x, y = y, color = .data[[factor_col]])) +
    ggplot2::geom_point(size = 1.8, alpha = 0.9) +
    ggplot2::coord_fixed() +
    ggplot2::scale_y_reverse() +
    ggplot2::labs(title = title, subtitle = factor_col, x = NULL, y = NULL, color = factor_col) +
    ts_theme(theme_choice, base_size)

  if (!identical(factor_col, "dominant_factor")) {
    p <- p + ggplot2::scale_color_viridis_c(option = "magma")
  }
  p
}

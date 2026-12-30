# =============================================================================
# multiomics_enrichment.R — F-08: enrichit 0.2.7 + enrichplot 2.0.0 Meta-Enrichment
# =============================================================================
# Pure-R cross-omics signal extraction, rank/p-value aggregation via
# `enrichit::aggregate_omics()`, consensus visualization, and safe
# `enrichplot::volplot()` wrapper. Zero new dependencies.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' Check whether `enrichit` is available.
#'
#' @return Logical scalar (`TRUE` if `enrichit` can be loaded).
ts_enrichit_available <- function() {
  isTRUE(requireNamespace("enrichit", quietly = TRUE))
}

.mo_dedup_named_vec <- function(genes, vals, mode = "signed_score") {
  genes <- toupper(trimws(as.character(genes)))
  vals <- suppressWarnings(as.numeric(vals))
  keep <- nzchar(genes) & !is.na(genes) & is.finite(vals)
  if (!any(keep)) return(numeric(0))
  genes <- genes[keep]
  vals <- vals[keep]
  if (identical(mode, "pvalue")) {
    vals <- pmin(pmax(vals, .Machine$double.xmin), 1)
    ord <- order(vals, decreasing = FALSE)
  } else {
    ord <- order(abs(vals), decreasing = TRUE)
  }
  genes <- genes[ord]
  vals <- vals[ord]
  dup <- duplicated(genes)
  out <- vals[!dup]
  names(out) <- genes[!dup]
  out
}

.mo_spatial_expr_matrix <- function(spatial_obj) {
  if (is.null(spatial_obj)) return(NULL)
  obj <- if (is.list(spatial_obj) && !inherits(spatial_obj, "Seurat")) {
    spatial_obj$sketch %||% spatial_obj$full %||% spatial_obj$obj
  } else {
    spatial_obj
  }
  if (is.null(obj)) return(NULL)
  if (inherits(obj, "Seurat")) {
    assay_nm <- tryCatch(SeuratObject::DefaultAssay(obj), error = function(e) "Spatial")
    mat <- tryCatch(
      SeuratObject::LayerData(obj, assay = assay_nm, layer = "data"),
      error = function(e) NULL
    )
    if (is.null(mat) || nrow(mat) == 0L) {
      mat <- tryCatch(
        SeuratObject::LayerData(obj, assay = assay_nm, layer = "counts"),
        error = function(e) NULL
      )
    }
    return(mat)
  }
  if (is.matrix(obj) || inherits(obj, "Matrix")) return(obj)
  NULL
}

#' Extract per-modality gene signals for multi-omics aggregation.
#'
#' @param bulk_de Data frame of Bulk DE results (`gene`, `log2FoldChange`, `padj`).
#' @param sc_markers Data frame of Single-Cell markers (`gene`, `avg_log2FC`, `p_val_adj`).
#' @param spatial_obj Spatial Seurat object, list(`sketch`/`full`), or expression matrix.
#' @param input_mode One of `"signed_score"` or `"pvalue"`.
#' @return Named list of finite numeric vectors keyed by uppercase gene symbol.
ts_multiomics_extract_signals <- function(bulk_de = NULL,
                                          sc_markers = NULL,
                                          spatial_obj = NULL,
                                          input_mode = c("signed_score", "pvalue")) {
  input_mode <- match.arg(input_mode)
  signals <- list()

  if (is.data.frame(bulk_de) && nrow(bulk_de) > 0L) {
    g_col <- intersect(c("gene", "Gene", "feature"), names(bulk_de))[1L]
    genes <- if (!is.na(g_col)) bulk_de[[g_col]] else rownames(bulk_de)
    v_col <- if (identical(input_mode, "pvalue")) {
      intersect(c("pvalue", "PValue", "p_val", "padj", "p_val_adj"), names(bulk_de))[1L]
    } else {
      intersect(c("log2FoldChange", "logFC", "avg_log2FC"), names(bulk_de))[1L]
    }
    if (!is.na(v_col) && !is.null(genes)) {
      vec <- .mo_dedup_named_vec(genes, bulk_de[[v_col]], mode = input_mode)
      if (length(vec) > 0L) signals$Bulk <- vec
    }
  }

  if (is.data.frame(sc_markers) && nrow(sc_markers) > 0L) {
    g_col <- intersect(c("gene", "features", "Feature"), names(sc_markers))[1L]
    genes <- if (!is.na(g_col)) sc_markers[[g_col]] else rownames(sc_markers)
    v_col <- if (identical(input_mode, "pvalue")) {
      intersect(c("p_val", "pvalue", "PValue", "p_val_adj", "padj"), names(sc_markers))[1L]
    } else {
      intersect(c("avg_log2FC", "avg_logFC", "log2FC"), names(sc_markers))[1L]
    }
    if (!is.na(v_col) && !is.null(genes)) {
      vec <- .mo_dedup_named_vec(genes, sc_markers[[v_col]], mode = input_mode)
      if (length(vec) > 0L) signals$SingleCell <- vec
    }
  }

  sp_mat <- .mo_spatial_expr_matrix(spatial_obj)
  if (!is.null(sp_mat) && nrow(sp_mat) > 0L && ncol(sp_mat) > 0L) {
    rm_vals <- Matrix::rowMeans(sp_mat, na.rm = TRUE)
    genes <- rownames(sp_mat)
    if (!is.null(genes) && length(rm_vals) == length(genes)) {
      if (identical(input_mode, "pvalue")) {
        warning("ts_multiomics_extract_signals(): skipping Spatial in 'pvalue' mode — no genuine DE/SVG p-value table provided (raw mean expression is not a valid null p-value).",
                call. = FALSE)
        vec <- numeric(0)
      } else {
        sd_val <- stats::sd(rm_vals, na.rm = TRUE)
        z_vals <- if (is.finite(sd_val) && sd_val > 0) {
          (rm_vals - mean(rm_vals, na.rm = TRUE)) / sd_val
        } else {
          rep(0, length(rm_vals))
        }
        vec <- .mo_dedup_named_vec(genes, z_vals, mode = "signed_score")
      }
      if (length(vec) > 0L) signals$Spatial <- vec
    }
  }

  signals
}

#' Aggregate cross-omics gene signals using `enrichit::aggregate_omics()`.
#'
#' @param signals_list Named list of numeric vectors from `ts_multiomics_extract_signals()`.
#' @param method Aggregation method (`mean`, `weighted_mean`, `max_abs` for `signed_score`;
#'   `fisher`, `stouffer`, `brown` for `pvalue`). Auto-selected when `NULL`.
#' @param input_mode One of `"signed_score"` or `"pvalue"`.
#' @param conflict_policy One of `"keep_all"`, `"penalty"`, `"strict"`.
#' @return List with `table`, `modalities`, `method`, `input_mode`, and `raw`.
ts_multiomics_aggregate_omics <- function(signals_list,
                                          method = NULL,
                                          input_mode = c("signed_score", "pvalue"),
                                          conflict_policy = c("keep_all", "penalty", "strict")) {
  input_mode <- match.arg(input_mode)
  conflict_policy <- match.arg(conflict_policy)

  valid_methods <- if (identical(input_mode, "pvalue")) {
    c("fisher", "stouffer", "brown")
  } else {
    c("mean", "weighted_mean", "max_abs")
  }
  if (is.null(method) || !method %in% valid_methods) {
    method <- valid_methods[1L]
  }

  if (!is.list(signals_list) || length(signals_list) == 0L) {
    return(list(
      table = data.frame(
        gene = character(0), meta_score = numeric(0), meta_pvalue = numeric(0),
        meta_padj = numeric(0),
        n_modalities = integer(0), concordant = logical(0),
        stringsAsFactors = FALSE
      ),
      modalities = character(0),
      method = method,
      input_mode = input_mode,
      raw = NULL
    ))
  }

  if (!ts_enrichit_available()) {
    stop(errorCondition("Package 'enrichit' is required for multi-omics aggregation.",
                        class = "multiomics_enrichment_error"))
  }

  raw_agg <- enrichit::aggregate_omics(
    signals_list,
    method = method,
    input = input_mode,
    conflict_policy = conflict_policy
  )

  genes <- as.character(raw_agg$feature_id %||% names(raw_agg$score))
  if (length(genes) == 0L) {
    return(list(
      table = data.frame(
        gene = character(0), meta_score = numeric(0), meta_pvalue = numeric(0),
        meta_padj = numeric(0),
        n_modalities = integer(0), concordant = logical(0),
        stringsAsFactors = FALSE
      ),
      modalities = names(signals_list),
      method = method,
      input_mode = input_mode,
      raw = raw_agg
    ))
  }

  mod_names <- names(signals_list)
  mod_mat <- vapply(mod_names, function(m) {
    unname(signals_list[[m]][genes])
  }, numeric(length(genes)))
  if (is.null(dim(mod_mat))) {
    mod_mat <- matrix(mod_mat, ncol = length(mod_names))
    colnames(mod_mat) <- mod_names
  }

  n_mod <- rowSums(!is.na(mod_mat))
  concordant <- apply(mod_mat, 1L, function(vals) {
    vals <- vals[!is.na(vals)]
    if (length(vals) < 2L) return(FALSE)
    if (identical(input_mode, "pvalue")) return(TRUE)
    nz <- vals[vals != 0]
    length(nz) >= 2L && length(unique(sign(nz))) == 1L
  })

  meta_pv <- if (!is.null(raw_agg$pvalue)) as.numeric(raw_agg$pvalue) else rep(NA_real_, length(genes))
  meta_padj <- if (any(is.finite(meta_pv))) {
    stats::p.adjust(meta_pv, method = "BH")
  } else {
    rep(NA_real_, length(genes))
  }
  df <- data.frame(
    gene = genes,
    meta_score = round(as.numeric(raw_agg$score), 4L),
    meta_pvalue = if (!is.null(raw_agg$pvalue)) signif(meta_pv, 4L) else NA_real_,
    meta_padj = signif(meta_padj, 4L),
    n_modalities = as.integer(n_mod),
    concordant = as.logical(concordant),
    stringsAsFactors = FALSE
  )
  for (m in mod_names) {
    df[[m]] <- signif(as.numeric(mod_mat[, m]), 4L)
  }

  ord <- order(-df$n_modalities, -abs(df$meta_score), df$gene)
  df <- df[ord, , drop = FALSE]
  rownames(df) <- NULL

  list(
    table = df,
    modalities = mod_names,
    method = method,
    input_mode = input_mode,
    raw = raw_agg
  )
}

#' Plot top cross-omics consensus genes from `ts_multiomics_aggregate_omics()`.
#'
#' @param agg_res Result list from `ts_multiomics_aggregate_omics()`.
#' @param top_n Maximum number of genes to display (default `20L`).
#' @param palette Optional 2-color vector `c(positive, negative)`.
#' @return A `ggplot2` object styled with `theme_ts_base()`.
ts_multiomics_plot_consensus <- function(agg_res, top_n = 20L, palette = NULL) {
  df <- agg_res$table %||% data.frame()
  if (nrow(df) == 0L) {
    p <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "No multi-omics genes available.", size = 4) +
      ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1)
    if (exists("theme_ts_base", mode = "function")) {
      p <- p + theme_ts_base(base_size = 11)
    }
    return(p)
  }

  top_n <- max(1L, min(as.integer(top_n)[1L], nrow(df)))
  sub <- utils::head(df, top_n)
  sub$direction <- if (identical(agg_res$input_mode, "pvalue")) {
    "Significant (-log10 P)"
  } else {
    ifelse(sub$meta_score >= 0, "Up / Positive", "Down / Negative")
  }
  sub$gene <- factor(sub$gene, levels = rev(sub$gene))

  cols <- if (!is.null(palette) && length(palette) >= 2L) {
    c("Up / Positive" = palette[1L], "Down / Negative" = palette[2L],
      "Significant (-log10 P)" = palette[1L])
  } else {
    c("Up / Positive" = "#D55E00", "Down / Negative" = "#0072B2",
      "Significant (-log10 P)" = "#009E73")
  }

  p <- ggplot2::ggplot(sub, ggplot2::aes(x = .data$gene, y = .data$meta_score, color = .data$direction)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$gene, y = 0, yend = .data$meta_score), linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(size = .data$n_modalities)) +
    ggplot2::coord_flip() +
    ggplot2::scale_color_manual(values = cols) +
    ggplot2::scale_size_continuous(range = c(2.5, 5.5), breaks = seq_len(max(sub$n_modalities, 1L))) +
    ggplot2::labs(
      title = "Cross-Omics Meta-Enrichment Consensus (enrichit)",
      subtitle = sprintf("Method: %s (%s) | Modalities: %s",
                         agg_res$method, agg_res$input_mode,
                         paste(agg_res$modalities, collapse = " + ")),
      x = NULL,
      y = if (identical(agg_res$input_mode, "pvalue")) "-log10(Meta P-value)" else "Aggregated Signed Score",
      color = "Direction",
      size = "Modalities"
    )

  if (exists("theme_ts_base", mode = "function")) {
    p <- p + theme_ts_base(base_size = 11)
  }
  p
}

#' Safe wrapper around `enrichplot::volplot()` (enrichplot 2.0.0).
#'
#' @param enrich_res An `enrichResult` or `gseaResult` object.
#' @param show_category Number of top categories to label (default `8L`).
#' @return A `ggplot2` object.
ts_enrichplot_v2_volplot <- function(enrich_res, show_category = 8L) {
  if (!requireNamespace("enrichplot", quietly = TRUE)) {
    stop(errorCondition("Package 'enrichplot' is required.",
                        class = "multiomics_enrichment_error"))
  }
  if (is.null(enrich_res) || !methods::is(enrich_res, "enrichResult") && !methods::is(enrich_res, "gseaResult")) {
    stop(errorCondition("Expected an enrichResult or gseaResult object.",
                        class = "multiomics_enrichment_error"))
  }
  enrichplot::volplot(enrich_res, showCategory = as.integer(show_category)[1L])
}

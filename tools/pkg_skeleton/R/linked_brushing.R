# ==============================================================================
# tools/pkg_skeleton/R/linked_brushing.R
# OUT-4 #12 : Linked Multi-Panel ggiraph Brushing Studio
# Volcano <-> Effect Barplot <-> Expression Strip sharing data_id = gene.
# Pure R (no Shiny calls, no set.seed()).
# ==============================================================================

#' Build a linked multi-panel ggiraph brushing widget (Volcano + Top DE + optional Expression).
#'
#' @param bulk_de Bulk DE data.frame containing gene/symbol, log2FC, and padj/pvalue columns.
#' @param pathways Optional pathways data.frame (used to annotate tooltips when gene column exists).
#' @param expr_df Optional long-format data.frame with `gene`, `condition` (or `sample`), and `expression`.
#' @param top_genes Number of top DE genes shown in the effect panel (default 15L).
#' @param lfc_thresh Absolute log2FC threshold (default 1).
#' @param padj_thresh Adjusted p-value threshold (default 0.05).
#' @param width_svg SVG width in inches (default 11).
#' @param height_svg SVG height in inches (default 4.5).
#' @return A `girafe` htmlwidget object.
ts_linked_brushing_plot <- function(bulk_de,
                                    pathways = NULL,
                                    expr_df = NULL,
                                    top_genes = 15L,
                                    lfc_thresh = 1,
                                    padj_thresh = 0.05,
                                    width_svg = 11,
                                    height_svg = 4.5) {
  if (!requireNamespace("ggiraph", quietly = TRUE) ||
      !requireNamespace("patchwork", quietly = TRUE) ||
      !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggiraph, patchwork, and ggplot2 are required for ts_linked_brushing_plot().", call. = FALSE)
  }
  if (!is.data.frame(bulk_de) || nrow(bulk_de) == 0L) {
    stop("bulk_de must be a non-empty data.frame.", call. = FALSE)
  }

  lfc_col <- grep("(?i)^(log2foldchange|log2fc|logfc|avg_log2fc|lfc)$", names(bulk_de), perl = TRUE, value = TRUE)[1L]
  p_col   <- grep("(?i)^(padj|p_val_adj|fdr|qvalue|adj\\.p\\.val|pvalue|p_val)$", names(bulk_de), perl = TRUE, value = TRUE)[1L]
  g_col   <- grep("(?i)^(gene|symbol|feature|gene_symbol|feature_id|id)$", names(bulk_de), perl = TRUE, value = TRUE)[1L]

  if (is.na(lfc_col) || is.na(p_col)) {
    stop("bulk_de must contain log2FC and padj/pvalue columns.", call. = FALSE)
  }

  df <- data.frame(
    .gene = if (!is.na(g_col)) as.character(bulk_de[[g_col]]) else rownames(bulk_de),
    .lfc  = suppressWarnings(as.numeric(bulk_de[[lfc_col]])),
    .p    = suppressWarnings(as.numeric(bulk_de[[p_col]])),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$.lfc) & is.finite(df$.p) & df$.p >= 0, , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("bulk_de has no finite rows after numeric coercion.", call. = FALSE)
  }

  # Optional pathway tooltip enrichment
  pw_map <- list()
  if (is.data.frame(pathways) && nrow(pathways) > 0L) {
    desc_col <- grep("(?i)^(description|term|pathway|name)$", names(pathways), perl = TRUE, value = TRUE)[1L]
    gid_col  <- grep("(?i)^(geneid|genes|gene_list|core_enrichment)$", names(pathways), perl = TRUE, value = TRUE)[1L]
    if (!is.na(desc_col) && !is.na(gid_col)) {
      for (i in seq_len(min(nrow(pathways), 50L))) {
        gs <- unlist(strsplit(as.character(pathways[[gid_col]][i]), "[/,; ]+"))
        gs <- gs[nzchar(gs)]
        lbl <- as.character(pathways[[desc_col]][i])
        for (gg in gs) pw_map[[gg]] <- unique(c(pw_map[[gg]], lbl))
      }
    }
  }

  df$.neglog10p <- -log10(pmax(df$.p, 1e-300))
  df$.status <- ifelse(df$.p < padj_thresh & df$.lfc >= lfc_thresh, "Up",
                       ifelse(df$.p < padj_thresh & df$.lfc <= -lfc_thresh, "Down", "NS"))
  df$.tip <- vapply(seq_len(nrow(df)), function(i) {
    pw <- pw_map[[df$.gene[i]]]
    pw_txt <- if (length(pw) > 0L) paste0("\nPathway: ", paste(utils::head(pw, 2L), collapse = "; ")) else ""
    sprintf("%s\nlog2FC: %.2f\npadj: %.2e%s", df$.gene[i], df$.lfc[i], df$.p[i], pw_txt)
  }, character(1))

  cols <- c(Up = "#B2182B", Down = "#2166AC", NS = "#999999")

  # Panel A: Volcano
  p_vol <- ggplot2::ggplot(df, ggplot2::aes(x = .lfc, y = .neglog10p, colour = .status)) +
    ggiraph::geom_point_interactive(
      ggplot2::aes(tooltip = .tip, data_id = .gene),
      size = 2.4, alpha = 0.82
    ) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed", colour = "#666666") +
    ggplot2::geom_hline(yintercept = -log10(padj_thresh), linetype = "dashed", colour = "#666666") +
    ggplot2::labs(x = lfc_col, y = sprintf("-log10(%s)", p_col), colour = NULL, title = "Volcano") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")

  # Panel B: Top DE effect barplot sharing data_id
  ord <- order(df$.p, -abs(df$.lfc))
  top_n <- min(max(1L, as.integer(top_genes %||% 15L)), nrow(df))
  df_top <- df[ord[seq_len(top_n)], , drop = FALSE]
  df_top$.gene_f <- stats::reorder(df_top$.gene, df_top$.lfc)

  p_bar <- ggplot2::ggplot(df_top, ggplot2::aes(x = .lfc, y = .gene_f, fill = .status)) +
    ggiraph::geom_col_interactive(
      ggplot2::aes(tooltip = .tip, data_id = .gene),
      alpha = 0.88
    ) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::geom_vline(xintercept = 0, colour = "#333333", linewidth = 0.4) +
    ggplot2::labs(x = lfc_col, y = NULL, fill = NULL, title = sprintf("Top %d DEGs", top_n)) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "none")

  panels <- list(p_vol, p_bar)

  # Panel C (optional): Expression strip
  if (is.data.frame(expr_df) && nrow(expr_df) > 0L &&
      all(c("gene", "expression") %in% names(expr_df))) {
    edf <- expr_df
    edf$.gene <- as.character(edf$gene)
    edf$.grp <- if ("condition" %in% names(edf)) as.character(edf$condition) else if ("sample" %in% names(edf)) as.character(edf$sample) else "all"
    edf$.expr <- suppressWarnings(as.numeric(edf$expression))
    edf <- edf[is.finite(edf$.expr) & edf$.gene %in% df_top$.gene, , drop = FALSE]
    if (nrow(edf) > 0L) {
      edf$.tip <- sprintf("%s (%s)\nexpr: %.2f", edf$.gene, edf$.grp, edf$.expr)
      p_expr <- ggplot2::ggplot(edf, ggplot2::aes(x = .grp, y = .expr, colour = .grp)) +
        ggiraph::geom_point_interactive(
          ggplot2::aes(tooltip = .tip, data_id = .gene),
          size = 2.4, alpha = 0.85,
          position = ggplot2::position_jitter(width = 0.15, height = 0)
        ) +
        ggplot2::labs(x = NULL, y = "Expression", colour = NULL, title = "Expression Strip") +
        ggplot2::theme_minimal(base_size = 10) +
        ggplot2::theme(legend.position = "bottom")
      panels[[3L]] <- p_expr
    }
  }

  composed <- patchwork::wrap_plots(panels, nrow = 1L)
  ggiraph::girafe(
    ggobj = composed,
    width_svg = width_svg,
    height_svg = height_svg,
    options = list(
      ggiraph::opts_hover(css = "fill-opacity:1;stroke:#111111;stroke-width:1.4px;"),
      ggiraph::opts_hover_inv(css = "opacity:0.2;"),
      ggiraph::opts_selection(type = "multiple", css = "stroke:#000000;stroke-width:1.6px;"),
      ggiraph::opts_tooltip(opacity = 0.92)
    )
  )
}

#' Export a linked brushing girafe object to an offline HTML widget.
#'
#' @param girafe_obj A `girafe` htmlwidget from `ts_linked_brushing_plot()`.
#' @param file Output `.html` path.
#' @param selfcontained Logical; defaults to TRUE (falls back to FALSE only if pandoc is absent).
#' @return Invisible list with `path`, `selfcontained`, `size_bytes`.
ts_export_linked_brushing_html <- function(girafe_obj, file, selfcontained = TRUE) {
  if (!requireNamespace("htmlwidgets", quietly = TRUE)) {
    stop("htmlwidgets is required for ts_export_linked_brushing_html().", call. = FALSE)
  }
  sc <- isTRUE(selfcontained)
  if (sc && requireNamespace("rmarkdown", quietly = TRUE) && !isTRUE(rmarkdown::pandoc_available())) {
    sc <- FALSE
  }
  parent <- dirname(file)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  out_abs <- normalizePath(file, mustWork = FALSE)

  htmlwidgets::saveWidget(girafe_obj, file = out_abs, selfcontained = sc)

  invisible(list(
    path          = out_abs,
    selfcontained = sc,
    size_bytes    = as.numeric(file.info(out_abs)$size)
  ))
}

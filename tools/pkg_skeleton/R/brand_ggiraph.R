# =============================================================================
# tools/pkg_skeleton/R/brand_ggiraph.R — F-12 Interactive SVG (ggiraph) +
# Unified Brand Theming (brand.yml), zero new dependencies, offline-strict.
# =============================================================================

#' Check whether `ggiraph` is installed and loadable.
#'
#' @return Logical scalar.
ts_ggiraph_available <- function() {
  requireNamespace("ggiraph", quietly = TRUE)
}

#' Check whether `brand.yml` is installed and loadable.
#'
#' @return Logical scalar.
ts_brand_yml_available <- function() {
  requireNamespace("brand.yml", quietly = TRUE)
}

#' Build or load Biomentat's offline-safe `brand.yml` configuration.
#'
#' @param path Optional path to a `_brand.yml` file. When `NULL` or missing,
#'   returns Biomentat's built-in offline brand definition (system fonts only).
#' @return A `brand_yml` object (or plain list fallback).
ts_brand_config <- function(path = NULL) {
  spec <- list(
    meta = list(name = "Biomentat"),
    color = list(
      palette = list(
        primary = "#0F4C81",
        accent = "#0D9488",
        fg = "#0F172A",
        bg = "#FFFFFF",
        muted = "#64748B",
        danger = "#DC2626"
      ),
      foreground = "fg",
      background = "bg",
      primary = "primary",
      secondary = "accent",
      danger = "danger"
    ),
    typography = list(
      base = list(family = "sans"),
      headings = list(family = "sans"),
      monospace = list(family = "mono")
    )
  )
  if (!ts_brand_yml_available()) {
    return(spec)
  }
  if (!is.null(path) && length(path) == 1L && nzchar(path) && file.exists(path)) {
    loaded <- tryCatch(brand.yml::read_brand_yml(path), error = function(e) NULL)
    if (!is.null(loaded)) return(loaded)
  }
  tryCatch(brand.yml::as_brand_yml(spec), error = function(e) spec)
}

#' Resolve a named color from a `brand.yml` configuration.
#'
#' @param key Color key (`"primary"`, `"secondary"`, `"accent"`, `"foreground"`,
#'   `"background"`, `"danger"`, `"muted"`, etc.).
#' @param brand Optional `brand_yml` object from `ts_brand_config()`.
#' @param fallback Hex fallback returned if lookup fails.
#' @return Character hex color string.
ts_brand_color <- function(key = "primary", brand = NULL, fallback = "#0F4C81") {
  if (is.null(brand)) brand <- ts_brand_config()
  if (ts_brand_yml_available() && inherits(brand, "brand_yml")) {
    col <- tryCatch(brand.yml::brand_color_pluck(brand, key), error = function(e) NULL)
    if (is.character(col) && length(col) == 1L && nzchar(col)) {
      return(col)
    }
  }
  pal <- brand$color$palette
  if (is.list(pal) && !is.null(pal[[key]]) && nzchar(as.character(pal[[key]]))) {
    return(as.character(pal[[key]]))
  }
  fallback
}

#' Build a `ggplot2` theme combining `ts_theme()` and `brand.yml` tokens.
#'
#' @param base_size Base font size in points (default `11`).
#' @param brand Optional `brand_yml` object from `ts_brand_config()`.
#' @param theme_choice Theme name passed to `ts_theme()` (default `"minimal"`).
#' @return A `ggplot2` theme object.
ts_brand_theme_ggplot <- function(base_size = 11, brand = NULL, theme_choice = "minimal") {
  if (is.null(brand)) brand <- ts_brand_config()
  th <- if (exists("ts_theme", mode = "function")) {
    ts_theme(theme_choice = theme_choice, base_size = base_size)
  } else {
    ggplot2::theme(text = ggplot2::element_text(size = base_size))
  }

  # brand.yml::theme_brand_ggplot2() requires optional 'prismatic'; try it first,
  # then always apply deterministic brand color tokens with zero extra deps.
  if (ts_brand_yml_available() && inherits(brand, "brand_yml")) {
    branded <- tryCatch(brand.yml::theme_brand_ggplot2(brand), error = function(e) NULL)
    if (inherits(branded, "theme")) {
      return(th + branded)
    }
  }

  fg <- ts_brand_color("foreground", brand = brand, fallback = "#0F172A")
  bg <- ts_brand_color("background", brand = brand, fallback = "#FFFFFF")
  primary <- ts_brand_color("primary", brand = brand, fallback = "#0F4C81")
  muted <- ts_brand_color("muted", brand = brand, fallback = "#64748B")

  th + ggplot2::theme(
    text = ggplot2::element_text(color = fg),
    plot.title = ggplot2::element_text(color = primary, face = "bold"),
    plot.subtitle = ggplot2::element_text(color = muted),
    plot.background = ggplot2::element_rect(fill = bg, color = NA),
    panel.background = ggplot2::element_rect(fill = bg, color = NA),
    axis.text = ggplot2::element_text(color = fg)
  )
}

#' Generate `:root` CSS custom properties from `brand.yml` for HTML reports.
#'
#' @param brand Optional `brand_yml` object from `ts_brand_config()`.
#' @return Character scalar containing a `:root { ... }` CSS rule.
ts_brand_css_block <- function(brand = NULL) {
  if (is.null(brand)) brand <- ts_brand_config()
  sprintf(
    ":root{--bm-brand-primary:%s;--bm-brand-accent:%s;--bm-brand-fg:%s;--bm-brand-bg:%s;--bm-brand-muted:%s;--bm-brand-danger:%s;}",
    ts_brand_color("primary", brand = brand, fallback = "#0F4C81"),
    ts_brand_color("secondary", brand = brand, fallback = "#0D9488"),
    ts_brand_color("foreground", brand = brand, fallback = "#0F172A"),
    ts_brand_color("background", brand = brand, fallback = "#FFFFFF"),
    ts_brand_color("muted", brand = brand, fallback = "#64748B"),
    ts_brand_color("danger", brand = brand, fallback = "#DC2626")
  )
}

#' Wrap a `ggplot2` object with interactive `ggiraph::girafe()` options.
#'
#' @param ggobj A `ggplot2` object containing `*_interactive` layers.
#' @param width_svg SVG canvas width in inches (default `7.5`).
#' @param height_svg SVG canvas height in inches (default `4.6`).
#' @param pngscale Export PNG scale factor for the toolbar (default `2L`).
#' @param brand Optional `brand_yml` object from `ts_brand_config()`.
#' @return A `girafe` `htmlwidget`.
ts_girafe_wrap <- function(ggobj, width_svg = 7.5, height_svg = 4.6,
                           pngscale = 2L, brand = NULL) {
  if (!ts_ggiraph_available()) {
    stop(errorCondition("Package 'ggiraph' is required.",
                        class = "brand_ggiraph_error"))
  }
  if (is.null(brand)) brand <- ts_brand_config()
  primary <- ts_brand_color("primary", brand = brand, fallback = "#0F4C81")
  fg <- ts_brand_color("foreground", brand = brand, fallback = "#0F172A")
  bg <- ts_brand_color("background", brand = brand, fallback = "#FFFFFF")

  tooltip_css <- sprintf(
    "background-color:%s;color:%s;border:1px solid %s;padding:6px 10px;border-radius:6px;font-size:12px;box-shadow:0 2px 8px rgba(15,23,42,0.14);",
    bg, fg, primary
  )
  hover_css <- sprintf(
    "stroke:%s;stroke-width:2px;fill-opacity:0.95;cursor:pointer;",
    primary
  )

  ggiraph::girafe(
    ggobj = ggobj,
    width_svg = width_svg,
    height_svg = height_svg,
    options = list(
      ggiraph::opts_hover(css = hover_css),
      ggiraph::opts_tooltip(css = tooltip_css),
      ggiraph::opts_toolbar(saveaspng = TRUE, pngscale = as.integer(pngscale)[1L]),
      ggiraph::opts_sizing(rescale = TRUE)
    )
  )
}

#' Build an interactive `ggiraph` consensus chart from `ts_multiomics_aggregate_omics()`.
#'
#' @param agg_res Result list from `ts_multiomics_aggregate_omics()`.
#' @param top_n Maximum number of genes to display (default `20L`).
#' @param palette Optional 2-color vector `c(positive, negative)`.
#' @param brand Optional `brand_yml` object from `ts_brand_config()`.
#' @return A `girafe` `htmlwidget`.
ts_girafe_consensus_plot <- function(agg_res, top_n = 20L, palette = NULL, brand = NULL) {
  if (is.null(brand)) brand <- ts_brand_config()
  df <- if (is.list(agg_res) && is.data.frame(agg_res$table)) agg_res$table else data.frame()

  if (nrow(df) == 0L) {
    p_empty <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "No multi-omics genes available.", size = 4) +
      ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
      ts_brand_theme_ggplot(base_size = 11, brand = brand)
    return(ts_girafe_wrap(p_empty, width_svg = 7.0, height_svg = 3.8, brand = brand))
  }

  top_n <- max(1L, min(as.integer(top_n)[1L], nrow(df)))
  sub <- utils::head(df, top_n)
  input_mode <- if (!is.null(agg_res$input_mode)) agg_res$input_mode else "signed"
  sub$direction <- if (identical(input_mode, "pvalue")) {
    "Significant (-log10 P)"
  } else {
    ifelse(sub$meta_score >= 0, "Up / Positive", "Down / Negative")
  }
  sub$gene <- factor(sub$gene, levels = rev(sub$gene))
  n_mod <- if ("n_modalities" %in% colnames(sub)) sub$n_modalities else rep(1L, nrow(sub))
  sub$tooltip <- sprintf(
    "%s | Score: %.3f | Modalities: %s",
    as.character(sub$gene),
    as.numeric(sub$meta_score),
    as.character(n_mod)
  )

  pos_col <- if (!is.null(palette) && length(palette) >= 1L) palette[1L] else ts_brand_color("primary", brand = brand, fallback = "#0F4C81")
  neg_col <- if (!is.null(palette) && length(palette) >= 2L) palette[2L] else ts_brand_color("secondary", brand = brand, fallback = "#0D9488")
  cols <- c(
    "Up / Positive" = pos_col,
    "Down / Negative" = neg_col,
    "Significant (-log10 P)" = pos_col
  )

  method_lbl <- if (!is.null(agg_res$method)) agg_res$method else "mean"
  mods_lbl <- if (!is.null(agg_res$modalities)) paste(agg_res$modalities, collapse = " + ") else "Multi-Omics"

  p <- ggplot2::ggplot(
    sub,
    ggplot2::aes(
      x = .data$gene,
      y = .data$meta_score,
      fill = .data$direction,
      tooltip = .data$tooltip,
      data_id = as.character(.data$gene)
    )
  ) +
    ggiraph::geom_col_interactive(width = 0.72) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::labs(
      title = "Cross-Omics Meta-Enrichment Consensus (Interactive SVG)",
      subtitle = sprintf("Method: %s (%s) | Modalities: %s", method_lbl, input_mode, mods_lbl),
      x = NULL,
      y = if (identical(input_mode, "pvalue")) "-log10(Meta P-value)" else "Aggregated Signed Score",
      fill = "Direction"
    ) +
    ts_brand_theme_ggplot(base_size = 11, brand = brand)

  ts_girafe_wrap(p, width_svg = 7.5, height_svg = 4.6, brand = brand)
}

#' Build an interactive `ggiraph` volcano plot with point-count capping.
#'
#' @param de_df Differential expression `data.frame`.
#' @param lfc_col Optional log2 fold-change column name.
#' @param pval_col Optional p-value / adjusted p-value column name.
#' @param gene_col Optional gene symbol column name (falls back to `rownames`).
#' @param fdr_thresh Significance threshold (default `0.05`).
#' @param lfc_thresh Absolute log2FC threshold (default `1`).
#' @param max_points Maximum SVG points rendered (prioritizes lowest p-values).
#' @param brand Optional `brand_yml` object from `ts_brand_config()`.
#' @return A `girafe` `htmlwidget`.
ts_girafe_volcano <- function(de_df, lfc_col = NULL, pval_col = NULL, gene_col = NULL,
                              fdr_thresh = 0.05, lfc_thresh = 1, max_points = 5000L,
                              brand = NULL) {
  if (is.null(brand)) brand <- ts_brand_config()
  if (!is.data.frame(de_df) || nrow(de_df) == 0L) {
    p_empty <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "No differential expression rows available.", size = 4) +
      ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
      ts_brand_theme_ggplot(base_size = 11, brand = brand)
    return(ts_girafe_wrap(p_empty, width_svg = 7.0, height_svg = 4.2, brand = brand))
  }

  cn <- colnames(de_df)
  if (is.null(lfc_col)) lfc_col <- intersect(c("log2FoldChange", "log2fc", "avg_log2FC", "logFC", "LFC"), cn)[1L]
  if (is.null(pval_col)) pval_col <- intersect(c("padj", "p_val_adj", "FDR", "adj.P.Val", "pvalue", "p_val"), cn)[1L]
  if (is.null(gene_col)) gene_col <- intersect(c("gene", "Gene", "symbol", "Symbol", "feature"), cn)[1L]

  genes <- if (!is.na(gene_col) && nzchar(gene_col)) as.character(de_df[[gene_col]]) else rownames(de_df)
  if (is.null(genes) || length(genes) == 0L) genes <- paste0("Gene_", seq_len(nrow(de_df)))

  lfc <- if (!is.na(lfc_col)) suppressWarnings(as.numeric(de_df[[lfc_col]])) else rep(0, nrow(de_df))
  pval <- if (!is.na(pval_col)) suppressWarnings(as.numeric(de_df[[pval_col]])) else rep(1, nrow(de_df))
  keep <- !is.na(lfc) & !is.na(pval) & is.finite(lfc) & is.finite(pval)
  df <- data.frame(
    gene = genes[keep],
    lfc = lfc[keep],
    pval = pmax(pval[keep], 1e-300),
    stringsAsFactors = FALSE
  )
  if (nrow(df) > as.integer(max_points)[1L]) {
    ord <- order(df$pval, decreasing = FALSE)
    df <- df[utils::head(ord, as.integer(max_points)[1L]), , drop = FALSE]
  }
  df$neg_log10_p <- -log10(df$pval)
  df$status <- ifelse(
    df$pval <= fdr_thresh & df$lfc >= lfc_thresh, "Up",
    ifelse(df$pval <= fdr_thresh & df$lfc <= -lfc_thresh, "Down", "NS")
  )
  df$tooltip <- sprintf("%s | log2FC: %.2f | P: %.2e", df$gene, df$lfc, df$pval)

  cols <- c(
    "Up" = ts_brand_color("danger", brand = brand, fallback = "#DC2626"),
    "Down" = ts_brand_color("primary", brand = brand, fallback = "#0F4C81"),
    "NS" = ts_brand_color("muted", brand = brand, fallback = "#64748B")
  )

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$lfc,
      y = .data$neg_log10_p,
      color = .data$status,
      tooltip = .data$tooltip,
      data_id = .data$gene
    )
  ) +
    ggiraph::geom_point_interactive(alpha = 0.78, size = 1.9) +
    ggplot2::scale_color_manual(values = cols) +
    ggplot2::geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed", color = "#94A3B8") +
    ggplot2::geom_hline(yintercept = -log10(fdr_thresh), linetype = "dashed", color = "#94A3B8") +
    ggplot2::labs(
      title = "Interactive Volcano (ggiraph + brand.yml)",
      x = "log2 Fold Change",
      y = "-log10(P-value)",
      color = NULL
    ) +
    ts_brand_theme_ggplot(base_size = 11, brand = brand)

  ts_girafe_wrap(p, width_svg = 7.5, height_svg = 4.6, brand = brand)
}

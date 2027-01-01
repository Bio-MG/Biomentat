# ==============================================================================
# tools/pkg_skeleton/R/figure_studio.R
# OUT-4 #11 : Publication Figure Studio (patchwork + ggrastr + ggsci + svglite)
# Pure R (no Shiny calls, no set.seed()).
# ==============================================================================

#' Journal physical dimension presets (width x height in millimetres).
#' @return Named list of `list(label, width_mm, height_mm)`.
ts_figure_studio_presets <- function() {
  list(
    nature_single  = list(label = "Nature single column (89 x 89 mm)", width_mm = 89, height_mm = 89),
    nature_double  = list(label = "Nature double column (183 x 120 mm)", width_mm = 183, height_mm = 120),
    cell_single    = list(label = "Cell single column (85 x 85 mm)", width_mm = 85, height_mm = 85),
    cell_double    = list(label = "Cell double column (174 x 120 mm)", width_mm = 174, height_mm = 120),
    science_single = list(label = "Science single column (55 x 55 mm)", width_mm = 55, height_mm = 55),
    science_double = list(label = "Science double column (120 x 90 mm)", width_mm = 120, height_mm = 90)
  )
}

#' Return a discrete hex palette from ggsci (recycled cleanly if n > base).
#' @param name Palette name: "npg", "aaas", "nejm", "lancet", "jco", or "d3".
#' @param n Number of colors requested.
#' @return Character vector of hex colors of length `n`.
ts_figure_studio_palette <- function(name = "npg", n = 8L) {
  n_int <- max(1L, as.integer(n %||% 8L))
  nm <- tolower(as.character(name %||% "npg")[1L])
  fallback <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488",
                "#F39B7F", "#8491B4", "#91D1C2", "#DC0000")
  if (!requireNamespace("ggsci", quietly = TRUE)) {
    return(rep_len(fallback, n_int))
  }
  pal_fn <- switch(
    nm,
    npg    = ggsci::pal_npg(),
    aaas   = ggsci::pal_aaas(),
    nejm   = ggsci::pal_nejm(),
    lancet = ggsci::pal_lancet(),
    jco    = ggsci::pal_jco(),
    d3     = ggsci::pal_d3(),
    ggsci::pal_npg()
  )
  cols <- tryCatch(suppressWarnings(pal_fn(min(n_int, 10L))), error = function(e) fallback)
  cols <- cols[!is.na(cols)]
  if (length(cols) == 0L) cols <- fallback
  rep_len(cols, n_int)
}

#' Rasterize point layers of a ggplot using ggrastr (hybrid vector + raster).
#' @param p A ggplot object.
#' @param dpi Raster resolution in DPI (default 300L).
#' @return ggplot object with rasterized point layer, or original `p` on fallback.
ts_figure_studio_rasterize_layer <- function(p, dpi = 300L) {
  if (!inherits(p, "ggplot")) return(p)
  if (!requireNamespace("ggrastr", quietly = TRUE)) return(p)
  dpi_val <- max(72L, as.integer(dpi %||% 300L))
  has_point <- any(vapply(p$layers, function(ly) {
    inherits(ly$geom, "GeomPoint")
  }, logical(1)))
  if (!has_point) return(p)
  tryCatch(
    ggrastr::rasterise(p, layers = "Point", dpi = dpi_val, dev = "cairo"),
    error = function(e) {
      tryCatch(ggrastr::rasterise(p, layers = "Point", dpi = dpi_val),
               error = function(e2) p)
    }
  )
}

.ts_fs_disc_scale_n <- function(pl, aes_name) {
  built <- tryCatch(ggplot2::ggplot_build(pl), error = function(e) NULL)
  if (is.null(built)) return(0L)
  sc <- built$plot$scales$get_scales(aes_name)
  if (is.null(sc)) return(0L)
  if (inherits(sc, "ScaleContinuous")) return(-1L)
  lim <- tryCatch(sc$get_limits(), error = function(e) NULL)
  if (is.null(lim)) 0L else length(lim)
}

#' Compose 1 or more ggplot panels into a journal-ready multi-panel figure.
#' @param plots List of ggplot objects (or single ggplot).
#' @param ncol Optional number of columns.
#' @param nrow Optional number of rows.
#' @param tag_levels Patchwork tag levels (default "A").
#' @param title Optional overall title.
#' @param subtitle Optional overall subtitle.
#' @param palette Optional ggsci palette name applied to discrete color/fill scales.
#' @param rasterize_points Logical; if TRUE rasterize point layers via ggrastr.
#' @param dpi DPI used when `rasterize_points = TRUE`.
#' @return A `patchwork` / `ggplot` object.
ts_figure_studio_compose <- function(plots,
                                     ncol = NULL,
                                     nrow = NULL,
                                     tag_levels = "A",
                                     title = NULL,
                                     subtitle = NULL,
                                     palette = NULL,
                                     rasterize_points = FALSE,
                                     dpi = 300L) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("patchwork is required for ts_figure_studio_compose().", call. = FALSE)
  }
  if (inherits(plots, "ggplot")) plots <- list(plots)
  plots <- Filter(function(x) inherits(x, "ggplot"), plots)
  if (length(plots) == 0L) {
    stop("At least one ggplot object is required.", call. = FALSE)
  }

  if (!is.null(palette) && nzchar(as.character(palette)[1L])) {
    plots <- lapply(plots, function(p) {
      n_col <- .ts_fs_disc_scale_n(p, "colour")
      n_fil <- .ts_fs_disc_scale_n(p, "fill")
      n_need <- max(10L, max(0L, n_col), max(0L, n_fil))
      pal_cols <- ts_figure_studio_palette(palette, n = n_need)
      tryCatch({
        out <- p
        if (n_col > 0L) out <- out + ggplot2::scale_color_manual(values = pal_cols, aesthetics = "colour")
        if (n_fil > 0L) out <- out + ggplot2::scale_fill_manual(values = pal_cols, aesthetics = "fill")
        out
      }, error = function(e) p)
    })
  }

  if (isTRUE(rasterize_points)) {
    plots <- lapply(plots, ts_figure_studio_rasterize_layer, dpi = dpi)
  }

  composed <- patchwork::wrap_plots(plots, ncol = ncol, nrow = nrow)
  composed <- composed + patchwork::plot_annotation(
    tag_levels = tag_levels,
    title = title,
    subtitle = subtitle
  )
  composed
}

#' Export a composed figure at exact journal physical dimensions (mm).
#' @param composed_plot A ggplot or patchwork object.
#' @param file Output path (`.svg`, `.pdf`, or `.png`).
#' @param preset Preset key from `ts_figure_studio_presets()`.
#' @param width_mm Optional width override in mm.
#' @param height_mm Optional height override in mm.
#' @param dpi Resolution in DPI (default 300L).
#' @return Invisible list with `path`, `preset`, `width_mm`, `height_mm`, `dpi`, `size_bytes`.
ts_figure_studio_export <- function(composed_plot,
                                    file,
                                    preset = "nature_double",
                                    width_mm = NULL,
                                    height_mm = NULL,
                                    dpi = 300L) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for ts_figure_studio_export().", call. = FALSE)
  }
  presets <- ts_figure_studio_presets()
  pr <- presets[[preset]] %||% presets$nature_double
  w_mm <- as.numeric(width_mm %||% pr$width_mm)
  h_mm <- as.numeric(height_mm %||% pr$height_mm)
  dpi_val <- max(72L, as.integer(dpi %||% 300L))

  parent <- dirname(file)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  out_abs <- normalizePath(file, mustWork = FALSE)

  ext <- tolower(tools::file_ext(out_abs))
  device <- NULL
  if (identical(ext, "svg")) {
    if (!requireNamespace("svglite", quietly = TRUE)) {
      stop("svglite is required for SVG export in ts_figure_studio_export().", call. = FALSE)
    }
    device <- svglite::svglite
  }

  ggplot2::ggsave(
    filename = out_abs,
    plot = composed_plot,
    device = device,
    width = w_mm,
    height = h_mm,
    units = "mm",
    dpi = dpi_val,
    bg = "white"
  )

  invisible(list(
    path       = out_abs,
    preset     = preset,
    width_mm   = w_mm,
    height_mm  = h_mm,
    dpi        = dpi_val,
    size_bytes = as.numeric(file.info(out_abs)$size)
  ))
}

# ==============================================================================
# A-AI-08 (Pluto Bio) : Multi-Panel Experiment Canvas / Storyboard Engine
# Pure R (no Shiny calls, no set.seed(), zero new dependencies).
# ==============================================================================

.ts_storyboard_confine_path <- function(path, allowed_roots = NULL) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(trimws(path))) {
    stop(errorCondition("Le chemin de fichier Storyboard doit etre une chaine non vide.",
                        class = "storyboard_error"))
  }
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path)) {
    stop(errorCondition("Le chemin Storyboard ne doit pas contenir de segment '..'.",
                        class = "storyboard_error"))
  }
  p_norm <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || length(allowed_roots) == 0L) {
      stop(errorCondition("allowed_roots doit etre un vecteur de caracteres non vide.",
                          class = "storyboard_error"))
    }
    r_norm <- vapply(
      allowed_roots,
      function(r) sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE)),
      character(1)
    )
    cmp <- if (identical(.Platform$OS.type, "windows")) tolower else identity
    ok <- any(nzchar(cmp(r_norm)) &
                (cmp(p_norm) == cmp(r_norm) |
                   startsWith(cmp(p_norm), paste0(cmp(r_norm), "/"))))
    if (!ok) {
      stop(errorCondition("Le chemin Storyboard sort du perimetre allowed_roots.",
                          class = "storyboard_error"))
    }
  }
  p_norm
}

.ts_storyboard_validate_obj <- function(sb) {
  if (!is.list(sb) || !identical(sb$schema, "biomentat-storyboard/v1") || !is.list(sb$panels)) {
    stop(errorCondition("Objet Storyboard invalide (schema 'biomentat-storyboard/v1' requis).",
                        class = "storyboard_error"))
  }
  invisible(sb)
}

.ts_storyboard_panel_types <- function() {
  c("volcano_de", "ma_de", "sc_umap", "sc_qc_funnel",
    "spatial_map", "pathway_grid", "snapshot_metric", "narrative_note")
}

.ts_storyboard_layouts <- function() {
  c("1x1", "1x2", "2x1", "2x2", "2x3", "3x2", "1x3", "3x1", "auto")
}

.ts_storyboard_palettes <- function() {
  c("npg", "aaas", "nejm", "lancet", "jco", "d3")
}

.ts_storyboard_default_panel_title <- function(panel_type) {
  switch(
    panel_type,
    volcano_de      = "Bulk DE Volcano",
    ma_de           = "Bulk DE MA Plot",
    sc_umap         = "Single-Cell UMAP",
    sc_qc_funnel    = "Single-Cell QC Funnel",
    spatial_map     = "Spatial Tissue Map",
    pathway_grid    = "Pathway Enrichment Grid",
    snapshot_metric = "Session Snapshot Metrics",
    narrative_note  = "Narrative Note",
    panel_type
  )
}

.ts_storyboard_placeholder_plot <- function(title, subtitle_msg, accent_col = "#3C5488") {
  ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                      fill = "#F8FAFC", colour = "#CBD5E1", linewidth = 0.6) +
    ggplot2::annotate("text", x = 0.5, y = 0.56, label = as.character(title %||% "Panel"),
                      fontface = "bold", size = 3.6, colour = accent_col) +
    ggplot2::annotate("text", x = 0.5, y = 0.38, label = as.character(subtitle_msg),
                      size = 3.0, colour = "#64748B") +
    ggplot2::xlim(0, 1) +
    ggplot2::ylim(0, 1) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void(base_size = 9) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 9.5, hjust = 0.5))
}

.ts_storyboard_build_panel_plot <- function(panel, data_bundle = list(), palette = "npg") {
  ptype <- as.character(panel$panel_type %||% "narrative_note")[1L]
  ttl <- as.character(panel$title %||% .ts_storyboard_default_panel_title(ptype))[1L]
  cap <- as.character(panel$caption %||% "")[1L]
  cfg <- if (is.list(panel$config)) panel$config else list()
  pal_cols <- ts_figure_studio_palette(palette, n = 8L)
  base_th <- ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 9.5),
      plot.subtitle = ggplot2::element_text(size = 7.5, colour = "#475569"),
      legend.position = "right"
    )
  sub_txt <- if (nzchar(trimws(cap))) {
    if (nchar(cap) > 72L) paste0(substr(cap, 1L, 69L), "...") else cap
  } else NULL

  if (identical(ptype, "narrative_note")) {
    body <- if (nzchar(trimws(cap))) trimws(cap) else "Add scientific notes or figure interpretation in panel caption."
    wrapped <- paste(strwrap(body, width = 44L), collapse = "\n")
    dom <- as.character(panel$source_domain %||% "Cross-Omics")[1L]
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                          fill = "#FFFBEB", colour = "#F59E0B", linewidth = 0.7) +
        ggplot2::annotate("text", x = 0.06, y = 0.88, hjust = 0, vjust = 1,
                          label = paste0("[", dom, "] ", ttl),
                          fontface = "bold", size = 3.3, colour = "#92400E") +
        ggplot2::annotate("text", x = 0.06, y = 0.73, hjust = 0, vjust = 1,
                          label = wrapped, size = 2.85, colour = "#1E293B") +
        ggplot2::xlim(0, 1) +
        ggplot2::ylim(0, 1) +
        ggplot2::labs(title = ttl) +
        ggplot2::theme_void(base_size = 9) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 9.5))
    )
  }

  if (identical(ptype, "volcano_de") || identical(ptype, "ma_de")) {
    de <- data_bundle$bulk_de
    if (!is.data.frame(de) || nrow(de) == 0L) {
      return(.ts_storyboard_placeholder_plot(
        ttl, "Bulk DE table not loaded in current session", pal_cols[1L]
      ))
    }
    lfc_col <- intersect(c("log2FoldChange", "log2FC", "logFC"), names(de))[1L]
    p_col   <- intersect(c("padj", "p_val_adj", "FDR", "pvalue"), names(de))[1L]
    if (is.na(lfc_col) || is.na(p_col)) {
      return(.ts_storyboard_placeholder_plot(
        ttl, "Bulk DE columns (log2FoldChange / padj) unavailable", pal_cols[1L]
      ))
    }
    lfc_th  <- as.numeric(cfg$lfc_thresh %||% 1)
    padj_th <- as.numeric(cfg$padj_thresh %||% 0.05)
    lfc_v <- suppressWarnings(as.numeric(de[[lfc_col]]))
    p_v   <- suppressWarnings(as.numeric(de[[p_col]]))
    keep <- is.finite(lfc_v) & is.finite(p_v)
    if (!any(keep)) {
      return(.ts_storyboard_placeholder_plot(ttl, "No finite DE rows to display", pal_cols[1L]))
    }
    status_v <- ifelse(p_v[keep] <= padj_th & lfc_v[keep] >= lfc_th, "Up",
                  ifelse(p_v[keep] <= padj_th & lfc_v[keep] <= -lfc_th, "Down", "NS"))
    status_f <- factor(status_v, levels = c("Up", "Down", "NS"))

    if (identical(ptype, "volcano_de")) {
      df_v <- data.frame(
        lfc = lfc_v[keep],
        nlp = -log10(pmax(p_v[keep], 1e-300)),
        status = status_f,
        stringsAsFactors = FALSE
      )
      return(
        ggplot2::ggplot(df_v, ggplot2::aes(x = .data$lfc, y = .data$nlp, colour = .data$status)) +
          ggplot2::geom_point(alpha = 0.72, size = 1.4) +
          ggplot2::geom_vline(xintercept = c(-lfc_th, lfc_th), linetype = "dashed", colour = "#64748B", linewidth = 0.4) +
          ggplot2::geom_hline(yintercept = -log10(padj_th), linetype = "dashed", colour = "#64748B", linewidth = 0.4) +
          ggplot2::scale_colour_manual(values = c(Up = pal_cols[1L], Down = pal_cols[2L], NS = "#94A3B8")) +
          ggplot2::labs(title = ttl, subtitle = sub_txt, x = lfc_col, y = sprintf("-log10(%s)", p_col), colour = NULL) +
          base_th
      )
    } else {
      mean_col <- intersect(c("baseMean", "AveExpr", "mean_expr"), names(de))[1L]
      mean_v <- if (!is.na(mean_col)) {
        log10(pmax(suppressWarnings(as.numeric(de[[mean_col]])[keep]), 1e-3) + 1)
      } else {
        seq_len(sum(keep))
      }
      df_m <- data.frame(
        mean_x = mean_v,
        lfc = lfc_v[keep],
        status = status_f,
        stringsAsFactors = FALSE
      )
      return(
        ggplot2::ggplot(df_m, ggplot2::aes(x = .data$mean_x, y = .data$lfc, colour = .data$status)) +
          ggplot2::geom_point(alpha = 0.72, size = 1.4) +
          ggplot2::geom_hline(yintercept = c(-lfc_th, 0, lfc_th), linetype = c("dashed", "solid", "dashed"),
                              colour = "#64748B", linewidth = 0.4) +
          ggplot2::scale_colour_manual(values = c(Up = pal_cols[1L], Down = pal_cols[2L], NS = "#94A3B8")) +
          ggplot2::labs(title = ttl, subtitle = sub_txt,
                        x = if (!is.na(mean_col)) sprintf("log10(%s + 1)", mean_col) else "Feature Rank",
                        y = lfc_col, colour = NULL) +
          base_th
      )
    }
  }

  if (identical(ptype, "sc_umap")) {
    um <- data_bundle$sc_umap
    if (!is.data.frame(um) && !is.null(data_bundle$sc_obj)) {
      um <- tryCatch({
        sc <- data_bundle$sc_obj
        red <- intersect(c("umap", "UMAP", "pca", "PCA"), SeuratObject::Reductions(sc))[1L]
        if (is.na(red)) return(NULL)
        emb <- as.data.frame(SeuratObject::Embeddings(sc, reduction = red))
        if (ncol(emb) < 2L) return(NULL)
        cl <- if ("seurat_clusters" %in% colnames(sc@meta.data)) {
          as.character(sc@meta.data$seurat_clusters)
        } else {
          as.character(SeuratObject::Idents(sc))
        }
        data.frame(x = emb[[1L]], y = emb[[2L]], cluster = cl, stringsAsFactors = FALSE)
      }, error = function(e) NULL)
    }
    if (!is.data.frame(um) || nrow(um) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "Single-Cell UMAP not loaded", pal_cols[2L]))
    }
    xc <- intersect(c("x", "UMAP_1", "umap_1", "PC_1"), names(um))[1L] %||% names(um)[1L]
    yc <- intersect(c("y", "UMAP_2", "umap_2", "PC_2"), names(um))[1L] %||% names(um)[2L]
    cc <- intersect(c("cluster", "cell_type", "seurat_clusters", "group"), names(um))[1L]
    df_u <- data.frame(
      x = suppressWarnings(as.numeric(um[[xc]])),
      y = suppressWarnings(as.numeric(um[[yc]])),
      cluster = if (!is.na(cc)) as.character(um[[cc]]) else "All",
      stringsAsFactors = FALSE
    )
    df_u <- df_u[is.finite(df_u$x) & is.finite(df_u$y), , drop = FALSE]
    if (nrow(df_u) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "No finite UMAP coordinates", pal_cols[2L]))
    }
    n_cl <- length(unique(df_u$cluster))
    cols_u <- ts_figure_studio_palette(palette, n = max(2L, n_cl))[seq_len(n_cl)]
    return(
      ggplot2::ggplot(df_u, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$cluster)) +
        ggplot2::geom_point(size = 1.0, alpha = 0.78) +
        ggplot2::scale_colour_manual(values = cols_u) +
        ggplot2::labs(title = ttl, subtitle = sub_txt, x = xc, y = yc, colour = "Cluster") +
        base_th
    )
  }

  if (identical(ptype, "sc_qc_funnel")) {
    fn_df <- data_bundle$sc_qc_funnel
    if (!is.data.frame(fn_df) && !is.null(data_bundle$sc_obj)) {
      fn_df <- tryCatch({
        md <- data_bundle$sc_obj@meta.data
        n0 <- nrow(md)
        n1 <- if ("nFeature_RNA" %in% names(md)) sum(md$nFeature_RNA >= 200, na.rm = TRUE) else n0
        n2 <- if ("percent.mt" %in% names(md)) sum(md$percent.mt <= 20 & (if ("nFeature_RNA" %in% names(md)) md$nFeature_RNA >= 200 else TRUE), na.rm = TRUE) else n1
        data.frame(
          step = c("Raw Cells", "Genes >= 200", "Mito <= 20%"),
          n_cells = c(n0, n1, n2),
          stringsAsFactors = FALSE
        )
      }, error = function(e) NULL)
    }
    if (!is.data.frame(fn_df) || nrow(fn_df) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "Single-Cell QC funnel data not loaded", pal_cols[3L]))
    }
    st_c <- intersect(c("step", "step_id", "label"), names(fn_df))[1L] %||% names(fn_df)[1L]
    ct_c <- intersect(c("n_cells", "n_cells_remaining", "count", "cells"), names(fn_df))[1L] %||% names(fn_df)[2L]
    df_q <- data.frame(
      step = factor(as.character(fn_df[[st_c]]), levels = rev(unique(as.character(fn_df[[st_c]])))),
      n_cells = suppressWarnings(as.numeric(fn_df[[ct_c]])),
      stringsAsFactors = FALSE
    )
    df_q <- df_q[is.finite(df_q$n_cells), , drop = FALSE]
    if (nrow(df_q) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "No valid QC funnel counts", pal_cols[3L]))
    }
    return(
      ggplot2::ggplot(df_q, ggplot2::aes(x = .data$step, y = .data$n_cells, fill = .data$step)) +
        ggplot2::geom_col(width = 0.62, alpha = 0.9) +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = ts_figure_studio_palette(palette, n = max(2L, nrow(df_q)))[seq_len(nrow(df_q))]) +
        ggplot2::labs(title = ttl, subtitle = sub_txt, x = NULL, y = "Cells") +
        base_th +
        ggplot2::theme(legend.position = "none")
    )
  }

  if (identical(ptype, "spatial_map")) {
    sp <- data_bundle$spatial_coords
    if (!is.data.frame(sp) && is.list(data_bundle$spatial_obj)) {
      sp <- tryCatch({
        so <- data_bundle$spatial_obj
        if (is.data.frame(so$coords)) {
          so$coords
        } else if (!is.null(so$sketch) && is.data.frame(so$sketch@meta.data)) {
          md <- so$sketch@meta.data
          xc <- intersect(c("x", "imagerow", "pxl_row_in_fullres"), names(md))[1L]
          yc <- intersect(c("y", "imagecol", "pxl_col_in_fullres"), names(md))[1L]
          if (!is.na(xc) && !is.na(yc)) md else NULL
        } else NULL
      }, error = function(e) NULL)
    }
    if (!is.data.frame(sp) || nrow(sp) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "Spatial coordinates not loaded", pal_cols[4L]))
    }
    xc <- intersect(c("x", "imagecol", "pxl_col_in_fullres", "imagerow"), names(sp))[1L] %||% names(sp)[1L]
    yc <- intersect(c("y", "imagerow", "pxl_row_in_fullres", "imagecol"), names(sp))[1L] %||% names(sp)[2L]
    vc <- intersect(c("cluster", "niche", "region", "expr", "value"), names(sp))[1L]
    df_s <- data.frame(
      x = suppressWarnings(as.numeric(sp[[xc]])),
      y = suppressWarnings(as.numeric(sp[[yc]])),
      val = if (!is.na(vc)) sp[[vc]] else "Spot",
      stringsAsFactors = FALSE
    )
    df_s <- df_s[is.finite(df_s$x) & is.finite(df_s$y), , drop = FALSE]
    if (nrow(df_s) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "No finite spatial spots", pal_cols[4L]))
    }
    if (is.numeric(df_s$val)) {
      return(
        ggplot2::ggplot(df_s, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$val)) +
          ggplot2::geom_point(size = 1.2, alpha = 0.85) +
          ggplot2::scale_colour_gradient(low = "#CBD5E1", high = pal_cols[1L]) +
          ggplot2::coord_fixed() +
          ggplot2::labs(title = ttl, subtitle = sub_txt, x = xc, y = yc, colour = vc) +
          base_th
      )
    }
    df_s$val <- as.character(df_s$val)
    n_sp <- length(unique(df_s$val))
    return(
      ggplot2::ggplot(df_s, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$val)) +
        ggplot2::geom_point(size = 1.2, alpha = 0.85) +
        ggplot2::scale_colour_manual(values = ts_figure_studio_palette(palette, n = max(2L, n_sp))[seq_len(n_sp)]) +
        ggplot2::coord_fixed() +
        ggplot2::labs(title = ttl, subtitle = sub_txt, x = xc, y = yc, colour = vc %||% "Region") +
        base_th
    )
  }

  if (identical(ptype, "pathway_grid")) {
    pw <- data_bundle$pathways
    if (!is.data.frame(pw) || nrow(pw) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "Pathway enrichment table not loaded", pal_cols[3L]))
    }
    tc <- intersect(c("Description", "pathway", "term", "ID"), names(pw))[1L] %||% names(pw)[1L]
    sc <- intersect(c("NES", "score", "log10_padj", "p.adjust", "padj", "pvalue"), names(pw))[1L]
    if (is.na(sc)) {
      return(.ts_storyboard_placeholder_plot(ttl, "Pathway score / p.adjust column missing", pal_cols[3L]))
    }
    raw_sc <- suppressWarnings(as.numeric(pw[[sc]]))
    score_v <- if (sc %in% c("p.adjust", "padj", "pvalue")) -log10(pmax(raw_sc, 1e-300)) else raw_sc
    df_p <- data.frame(
      term = as.character(pw[[tc]]),
      score = score_v,
      stringsAsFactors = FALSE
    )
    df_p <- df_p[is.finite(df_p$score) & nzchar(df_p$term), , drop = FALSE]
    if (nrow(df_p) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "No valid pathway rows", pal_cols[3L]))
    }
    df_p <- utils::head(df_p[order(-abs(df_p$score)), , drop = FALSE], 12L)
    df_p$term <- factor(make.unique(substr(df_p$term, 1L, 38L)),
                        levels = rev(make.unique(substr(df_p$term, 1L, 38L))))
    df_p$dir <- ifelse(df_p$score >= 0, "Pos", "Neg")
    return(
      ggplot2::ggplot(df_p, ggplot2::aes(x = .data$term, y = .data$score, fill = .data$dir)) +
        ggplot2::geom_col(width = 0.65, alpha = 0.9) +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = c(Pos = pal_cols[1L], Neg = pal_cols[2L])) +
        ggplot2::labs(title = ttl, subtitle = sub_txt, x = NULL,
                      y = if (sc %in% c("p.adjust", "padj", "pvalue")) sprintf("-log10(%s)", sc) else sc) +
        base_th +
        ggplot2::theme(legend.position = "none")
    )
  }

  if (identical(ptype, "snapshot_metric")) {
    sm <- data_bundle$snapshot_metrics
    if (is.null(sm) || length(sm) == 0L) {
      auto_m <- list()
      if (is.data.frame(data_bundle$bulk_de)) auto_m$Bulk_Features <- nrow(data_bundle$bulk_de)
      if (is.data.frame(data_bundle$sc_umap)) auto_m$SC_Cells <- nrow(data_bundle$sc_umap)
      if (!is.null(data_bundle$sc_obj)) auto_m$SC_Cells <- tryCatch(ncol(data_bundle$sc_obj), error = function(e) 0L)
      if (is.data.frame(data_bundle$spatial_coords)) auto_m$Spatial_Spots <- nrow(data_bundle$spatial_coords)
      if (is.data.frame(data_bundle$pathways)) auto_m$Pathways <- nrow(data_bundle$pathways)
      sm <- auto_m
    }
    if (is.data.frame(sm) && nrow(sm) > 0L && ncol(sm) >= 2L) {
      df_sm <- data.frame(
        metric = as.character(sm[[1L]]),
        value = suppressWarnings(as.numeric(sm[[2L]])),
        stringsAsFactors = FALSE
      )
    } else if (is.list(sm) || is.numeric(sm)) {
      u <- unlist(sm)
      if (length(u) == 0L) {
        df_sm <- data.frame(metric = character(0), value = numeric(0))
      } else {
        vals <- suppressWarnings(as.numeric(u))
        nms <- names(u) %||% paste0("M", seq_along(vals))
        df_sm <- data.frame(metric = nms, value = vals, stringsAsFactors = FALSE)
      }
    } else {
      df_sm <- data.frame(metric = character(0), value = numeric(0))
    }
    df_sm <- df_sm[is.finite(df_sm$value), , drop = FALSE]
    if (nrow(df_sm) == 0L) {
      return(.ts_storyboard_placeholder_plot(ttl, "No session snapshot metrics available", pal_cols[4L]))
    }
    df_sm$metric <- factor(df_sm$metric, levels = df_sm$metric)
    cols_m <- ts_figure_studio_palette(palette, n = max(2L, nrow(df_sm)))[seq_len(nrow(df_sm))]
    return(
      ggplot2::ggplot(df_sm, ggplot2::aes(x = .data$metric, y = .data$value, fill = .data$metric)) +
        ggplot2::geom_col(width = 0.62, alpha = 0.9) +
        ggplot2::geom_text(ggplot2::aes(label = .data$value), vjust = -0.3, size = 2.8) +
        ggplot2::scale_fill_manual(values = cols_m) +
        ggplot2::labs(title = ttl, subtitle = sub_txt, x = NULL, y = "Count / Value") +
        base_th +
        ggplot2::theme(legend.position = "none",
                       axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
    )
  }

  .ts_storyboard_placeholder_plot(ttl, paste0("Unsupported panel type: ", ptype), pal_cols[1L])
}

#' Create a new Biomentat Experiment Canvas / Storyboard (A-AI-08, Pluto Bio).
#' @param title Storyboard title.
#' @param layout Grid layout (`"2x2"`, `"1x2"`, `"2x1"`, `"2x3"`, `"3x2"`, `"1x3"`, `"3x1"`, `"1x1"`, `"auto"`).
#' @param journal_preset Journal physical preset from `ts_figure_studio_presets()`.
#' @param palette Discrete ggsci palette name (`"npg"`, `"aaas"`, `"nejm"`, `"lancet"`, `"jco"`, `"d3"`).
#' @return Storyboard list (`schema = "biomentat-storyboard/v1"`).
ts_storyboard_new <- function(title = "Biomentat Experiment Storyboard",
                              layout = "2x2",
                              journal_preset = "nature_double",
                              palette = "npg") {
  if (!is.character(title) || length(title) != 1L || is.na(title)) {
    stop(errorCondition("Le titre du Storyboard doit etre une chaine de caracteres.",
                        class = "storyboard_error"))
  }
  ttl <- trimws(title)
  if (!nzchar(ttl)) ttl <- "Biomentat Experiment Storyboard"

  lay <- as.character(layout %||% "2x2")[1L]
  if (is.na(lay) || !(lay %in% .ts_storyboard_layouts())) {
    stop(errorCondition(paste0("Mise en page Storyboard invalide : '", lay, "'."),
                        class = "storyboard_error"))
  }

  pr <- as.character(journal_preset %||% "nature_double")[1L]
  if (is.na(pr) || !(pr %in% names(ts_figure_studio_presets()))) {
    stop(errorCondition(paste0("Format journal Storyboard invalide : '", pr, "'."),
                        class = "storyboard_error"))
  }

  pal <- tolower(as.character(palette %||% "npg")[1L])
  if (is.na(pal) || !(pal %in% .ts_storyboard_palettes())) {
    stop(errorCondition(paste0("Palette Storyboard invalide : '", pal, "'."),
                        class = "storyboard_error"))
  }

  ts_now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  structure(
    list(
      schema         = "biomentat-storyboard/v1",
      title          = ttl,
      layout         = lay,
      journal_preset = pr,
      palette        = pal,
      created_utc    = ts_now,
      updated_utc    = ts_now,
      panels         = list()
    ),
    class = c("ts_storyboard", "list")
  )
}

#' Add a panel to an Experiment Storyboard (A-AI-08).
#' @param sb Storyboard object from `ts_storyboard_new()`.
#' @param panel_type One of `"volcano_de"`, `"ma_de"`, `"sc_umap"`, `"sc_qc_funnel"`, `"spatial_map"`, `"pathway_grid"`, `"snapshot_metric"`, `"narrative_note"`.
#' @param title Optional panel title (defaults by `panel_type`).
#' @param caption Optional scientific caption / narrative note.
#' @param source_domain Source modality badge (default `"Cross-Omics"`).
#' @param config Optional named list of panel parameters (e.g. `lfc_thresh`, `padj_thresh`).
#' @return Updated Storyboard object.
ts_storyboard_add_panel <- function(sb,
                                    panel_type,
                                    title = NULL,
                                    caption = "",
                                    source_domain = "Cross-Omics",
                                    config = list()) {
  .ts_storyboard_validate_obj(sb)
  if (!is.character(panel_type) || length(panel_type) != 1L || is.na(panel_type) ||
      !(panel_type %in% .ts_storyboard_panel_types())) {
    stop(errorCondition(paste0("Type de panneau Storyboard invalide : '",
                               as.character(panel_type)[1L], "'."),
                        class = "storyboard_error"))
  }
  ttl <- if (is.null(title) || length(title) == 0L || is.na(title[1L]) || !nzchar(trimws(as.character(title)[1L]))) {
    .ts_storyboard_default_panel_title(panel_type)
  } else {
    trimws(as.character(title)[1L])
  }
  cap <- if (is.null(caption) || length(caption) == 0L || is.na(caption[1L])) {
    ""
  } else {
    as.character(caption)[1L]
  }
  dom <- if (is.null(source_domain) || length(source_domain) == 0L || is.na(source_domain[1L]) ||
             !nzchar(trimws(as.character(source_domain)[1L]))) {
    "Cross-Omics"
  } else {
    trimws(as.character(source_domain)[1L])
  }
  cfg <- if (is.null(config)) list() else config
  if (!is.list(cfg)) {
    stop(errorCondition("'config' doit etre une liste.", class = "storyboard_error"))
  }

  existing_ids <- vapply(sb$panels, function(p) as.character(p$panel_id %||% "")[1L], character(1))
  idx <- length(existing_ids) + 1L
  pid <- sprintf("panel_%03d", idx)
  while (pid %in% existing_ids) {
    idx <- idx + 1L
    pid <- sprintf("panel_%03d", idx)
  }

  ts_now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  entry <- list(
    panel_id      = pid,
    panel_type    = panel_type,
    title         = ttl,
    caption       = cap,
    source_domain = dom,
    config        = cfg,
    created_utc   = ts_now
  )
  sb$panels[[length(sb$panels) + 1L]] <- entry
  names(sb$panels) <- vapply(sb$panels, function(p) p$panel_id, character(1))
  sb$updated_utc <- ts_now
  sb
}

#' Update title, caption, or config of an existing Storyboard panel (A-AI-08).
#' @param sb Storyboard object.
#' @param panel_id Target `panel_id`.
#' @param title Optional new title.
#' @param caption Optional new caption.
#' @param config Optional named list merged into existing `config`.
#' @return Updated Storyboard object.
ts_storyboard_update_panel <- function(sb,
                                       panel_id,
                                       title = NULL,
                                       caption = NULL,
                                       config = NULL) {
  .ts_storyboard_validate_obj(sb)
  if (!is.character(panel_id) || length(panel_id) != 1L || is.na(panel_id) || !nzchar(panel_id)) {
    stop(errorCondition("panel_id invalide.", class = "storyboard_error"))
  }
  ids <- vapply(sb$panels, function(p) as.character(p$panel_id %||% "")[1L], character(1))
  idx <- match(panel_id, ids)
  if (is.na(idx)) {
    stop(errorCondition(paste0("Panneau Storyboard introuvable : '", panel_id, "'."),
                        class = "storyboard_error"))
  }
  if (!is.null(title)) {
    ttl <- trimws(as.character(title)[1L])
    if (!is.na(ttl) && nzchar(ttl)) sb$panels[[idx]]$title <- ttl
  }
  if (!is.null(caption)) {
    sb$panels[[idx]]$caption <- if (is.na(caption[1L])) "" else as.character(caption)[1L]
  }
  if (!is.null(config)) {
    if (!is.list(config)) {
      stop(errorCondition("'config' doit etre une liste.", class = "storyboard_error"))
    }
    cur_cfg <- if (is.list(sb$panels[[idx]]$config)) sb$panels[[idx]]$config else list()
    sb$panels[[idx]]$config <- utils::modifyList(cur_cfg, config)
  }
  sb$updated_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  sb
}

#' Remove a panel from an Experiment Storyboard by ID (A-AI-08).
#' @param sb Storyboard object.
#' @param panel_id Target `panel_id`.
#' @return Updated Storyboard object.
ts_storyboard_remove_panel <- function(sb, panel_id) {
  .ts_storyboard_validate_obj(sb)
  if (!is.character(panel_id) || length(panel_id) != 1L || is.na(panel_id) || !nzchar(panel_id)) {
    stop(errorCondition("panel_id invalide.", class = "storyboard_error"))
  }
  ids <- vapply(sb$panels, function(p) as.character(p$panel_id %||% "")[1L], character(1))
  idx <- match(panel_id, ids)
  if (is.na(idx)) {
    stop(errorCondition(paste0("Panneau Storyboard introuvable : '", panel_id, "'."),
                        class = "storyboard_error"))
  }
  sb$panels <- sb$panels[-idx]
  if (length(sb$panels) > 0L) {
    names(sb$panels) <- vapply(sb$panels, function(p) p$panel_id, character(1))
  } else {
    sb$panels <- list()
  }
  sb$updated_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  sb
}

#' Reorder a Storyboard panel up or down (A-AI-08).
#' @param sb Storyboard object.
#' @param panel_id Target `panel_id`.
#' @param direction `"up"` or `"down"`.
#' @return Updated Storyboard object.
ts_storyboard_reorder_panels <- function(sb, panel_id, direction = c("up", "down")) {
  .ts_storyboard_validate_obj(sb)
  if (!is.character(panel_id) || length(panel_id) != 1L || is.na(panel_id) || !nzchar(panel_id)) {
    stop(errorCondition("panel_id invalide.", class = "storyboard_error"))
  }
  if (!is.character(direction) || length(direction) == 0L || !(direction[1L] %in% c("up", "down"))) {
    stop(errorCondition("La direction doit etre 'up' ou 'down'.", class = "storyboard_error"))
  }
  dir_val <- direction[1L]
  ids <- vapply(sb$panels, function(p) as.character(p$panel_id %||% "")[1L], character(1))
  idx <- match(panel_id, ids)
  if (is.na(idx)) {
    stop(errorCondition(paste0("Panneau Storyboard introuvable : '", panel_id, "'."),
                        class = "storyboard_error"))
  }
  n <- length(sb$panels)
  if (identical(dir_val, "up") && idx > 1L) {
    tmp <- sb$panels[[idx - 1L]]
    sb$panels[[idx - 1L]] <- sb$panels[[idx]]
    sb$panels[[idx]] <- tmp
  } else if (identical(dir_val, "down") && idx < n) {
    tmp <- sb$panels[[idx + 1L]]
    sb$panels[[idx + 1L]] <- sb$panels[[idx]]
    sb$panels[[idx]] <- tmp
  }
  names(sb$panels) <- vapply(sb$panels, function(p) p$panel_id, character(1))
  sb$updated_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  sb
}

#' Compose all panels of a Storyboard into a multi-panel patchwork figure (A-AI-08).
#' @param sb Storyboard object with >= 1 panel.
#' @param data_bundle Named list of modality objects (`bulk_de`, `sc_umap`, `sc_obj`, `sc_qc_funnel`, `spatial_coords`, `spatial_obj`, `pathways`, `snapshot_metrics`).
#' @param ncol Optional explicit column count (overrides `sb$layout`).
#' @param tag_levels Patchwork panel tag levels (default `"A"`).
#' @return A `patchwork` / `ggplot` object.
ts_storyboard_compose_figure <- function(sb,
                                         data_bundle = list(),
                                         ncol = NULL,
                                         tag_levels = "A") {
  .ts_storyboard_validate_obj(sb)
  if (length(sb$panels) == 0L) {
    stop(errorCondition("Le Storyboard ne contient aucun panneau a composer.",
                        class = "storyboard_error"))
  }
  if (is.null(data_bundle)) data_bundle <- list()
  if (!is.list(data_bundle)) {
    stop(errorCondition("'data_bundle' doit etre une liste.", class = "storyboard_error"))
  }

  plots <- lapply(sb$panels, function(p) {
    .ts_storyboard_build_panel_plot(p, data_bundle = data_bundle, palette = sb$palette)
  })

  resolved_ncol <- if (!is.null(ncol)) {
    as.integer(ncol)[1L]
  } else {
    switch(
      sb$layout,
      "1x1" = 1L,
      "1x2" = 2L,
      "2x1" = 1L,
      "2x2" = 2L,
      "2x3" = 3L,
      "3x2" = 2L,
      "1x3" = 3L,
      "3x1" = 1L,
      NULL
    )
  }

  ts_figure_studio_compose(
    plots      = plots,
    ncol       = resolved_ncol,
    tag_levels = tag_levels,
    title      = sb$title,
    palette    = sb$palette
  )
}

.ts_storyboard_encode_png_uri <- function(plot_obj, width_mm, height_mm, dpi = 150L) {
  tmp_png <- tempfile(fileext = ".png")
  on.exit(unlink(tmp_png), add = TRUE)
  ggplot2::ggsave(
    filename = tmp_png,
    plot = plot_obj,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = dpi,
    bg = "white"
  )
  raw_bytes <- readBin(tmp_png, what = "raw", n = file.info(tmp_png)$size)
  paste0("data:image/png;base64,", gsub("[\r\n]", "", jsonlite::base64_enc(raw_bytes)))
}

#' Export an Experiment Storyboard as a self-contained offline HTML5 report (A-AI-08).
#' @param sb Storyboard object.
#' @param file Output `.html` file path.
#' @param data_bundle Optional named list of modality data for rendering panels.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Invisible list with `path`, `n_panels`, `size_bytes`, `sha256`.
ts_storyboard_export_html <- function(sb,
                                      file,
                                      data_bundle = list(),
                                      allowed_roots = NULL) {
  .ts_storyboard_validate_obj(sb)
  if (!requireNamespace("htmltools", quietly = TRUE) ||
      !requireNamespace("jsonlite", quietly = TRUE) ||
      !requireNamespace("ggplot2", quietly = TRUE)) {
    stop(errorCondition("htmltools, jsonlite et ggplot2 sont requis pour ts_storyboard_export_html().",
                        class = "storyboard_error"))
  }
  p_abs <- .ts_storyboard_confine_path(file, allowed_roots = allowed_roots)
  parent <- dirname(p_abs)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  if (is.null(data_bundle)) data_bundle <- list()

  pr <- ts_figure_studio_presets()[[sb$journal_preset]] %||% ts_figure_studio_presets()$nature_double
  composed_section <- ""
  if (length(sb$panels) > 0L) {
    comp_plot <- ts_storyboard_compose_figure(sb, data_bundle = data_bundle)
    comp_uri <- .ts_storyboard_encode_png_uri(comp_plot, width_mm = pr$width_mm, height_mm = pr$height_mm, dpi = 160L)
    composed_section <- sprintf(
      '<section class="composed-card"><h2>Composed Figure (%s)</h2><img src="%s" alt="%s" class="composed-img"></section>',
      htmltools::htmlEscape(sb$journal_preset),
      comp_uri,
      htmltools::htmlEscape(sb$title, attribute = TRUE)
    )
  }

  panel_cards <- if (length(sb$panels) == 0L) {
    '<p class="empty-msg">No panels added to this storyboard yet.</p>'
  } else {
    vapply(seq_along(sb$panels), function(i) {
      p <- sb$panels[[i]]
      pl <- .ts_storyboard_build_panel_plot(p, data_bundle = data_bundle, palette = sb$palette)
      uri <- .ts_storyboard_encode_png_uri(pl, width_mm = 135, height_mm = 95, dpi = 145L)
      pid_attr <- htmltools::htmlEscape(as.character(p$panel_id %||% ""), attribute = TRUE)
      pid_txt  <- htmltools::htmlEscape(as.character(p$panel_id %||% ""))
      dom_txt  <- htmltools::htmlEscape(as.character(p$source_domain %||% "Cross-Omics"))
      typ_txt  <- htmltools::htmlEscape(as.character(p$panel_type %||% ""))
      ttl_txt  <- htmltools::htmlEscape(as.character(p$title %||% ""))
      cap_txt  <- htmltools::htmlEscape(as.character(p$caption %||% ""))
      cap_html <- if (nzchar(cap_txt)) sprintf('<p class="panel-cap">%s</p>', cap_txt) else ""
      sprintf(
        '<article class="panel-card" data-panel-id="%s"><header class="panel-hd"><span class="badge id-badge">%s</span><span class="badge dom-badge">%s</span><span class="badge typ-badge">%s</span></header><h3>%s</h3><img src="%s" alt="%s" class="panel-img">%s</article>',
        pid_attr, pid_txt, dom_txt, typ_txt, ttl_txt, uri,
        htmltools::htmlEscape(as.character(p$title %||% ""), attribute = TRUE),
        cap_html
      )
    }, character(1))
  }

  sb_sha <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(sb, algo = "sha256"))
  } else {
    "unavailable"
  }
  gen_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

  html_doc <- paste0(
    '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n',
    '<meta name="viewport" content="width=device-width, initial-scale=1">\n',
    '<title>', htmltools::htmlEscape(sb$title), '</title>\n',
    '<style>\n',
    'body{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;margin:0;padding:24px;background:#f8fafc;color:#0f172a;}\n',
    '.wrap{max-width:1180px;margin:0 auto;}\n',
    '.hero{background:#ffffff;border:1px solid #e2e8f0;border-radius:10px;padding:18px 22px;margin-bottom:18px;}\n',
    '.hero h1{margin:0 0 8px 0;font-size:1.45rem;}\n',
    '.meta-row{display:flex;flex-wrap:wrap;gap:8px;font-size:0.82rem;}\n',
    '.badge{display:inline-block;padding:3px 9px;border-radius:999px;background:#e2e8f0;color:#1e293b;font-weight:600;font-size:0.75rem;}\n',
    '.dom-badge{background:#dbeafe;color:#1e40af;}\n',
    '.typ-badge{background:#dcfce7;color:#166534;}\n',
    '.composed-card{background:#ffffff;border:1px solid #e2e8f0;border-radius:10px;padding:16px;margin-bottom:18px;}\n',
    '.composed-card h2{margin:0 0 12px 0;font-size:1.1rem;}\n',
    '.composed-img{max-width:100%;height:auto;display:block;margin:0 auto;border:1px solid #f1f5f9;border-radius:6px;}\n',
    '.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:16px;margin-bottom:20px;}\n',
    '.panel-card{background:#ffffff;border:1px solid #e2e8f0;border-radius:10px;padding:14px;}\n',
    '.panel-hd{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:8px;}\n',
    '.panel-card h3{margin:0 0 10px 0;font-size:1rem;}\n',
    '.panel-img{width:100%;height:auto;border:1px solid #f1f5f9;border-radius:6px;}\n',
    '.panel-cap{margin:10px 0 0 0;font-size:0.86rem;color:#334155;line-height:1.45;white-space:pre-wrap;}\n',
    '.footer{font-size:0.78rem;color:#64748b;border-top:1px solid #cbd5e1;padding-top:12px;margin-top:12px;}\n',
    '</style>\n</head>\n<body>\n<div class="wrap">\n',
    '<header class="hero">\n<h1>', htmltools::htmlEscape(sb$title), '</h1>\n',
    '<div class="meta-row">',
    '<span class="badge">', htmltools::htmlEscape(sb$schema), '</span>',
    '<span class="badge">Layout: ', htmltools::htmlEscape(sb$layout), '</span>',
    '<span class="badge">Preset: ', htmltools::htmlEscape(sb$journal_preset), '</span>',
    '<span class="badge">Palette: ', htmltools::htmlEscape(sb$palette), '</span>',
    '<span class="badge">Panels: ', length(sb$panels), '</span>',
    '</div>\n</header>\n',
    composed_section, '\n',
    '<section class="grid">\n', paste(panel_cards, collapse = "\n"), '\n</section>\n',
    '<footer class="footer">',
    'Biomentat Offline Experiment Storyboard &middot; Schema: ', htmltools::htmlEscape(sb$schema),
    ' &middot; Generated UTC: ', htmltools::htmlEscape(gen_utc),
    ' &middot; SHA-256: ', htmltools::htmlEscape(sb_sha),
    ' &middot; ', htmltools::htmlEscape(R.version.string),
    '</footer>\n</div>\n</body>\n</html>\n'
  )

  writeBin(charToRaw(enc2utf8(html_doc)), p_abs)
  file_sha <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = p_abs, algo = "sha256", serialize = FALSE))
  } else {
    NA_character_
  }
  invisible(list(
    path       = p_abs,
    n_panels   = as.integer(length(sb$panels)),
    size_bytes = as.numeric(file.info(p_abs)$size),
    sha256     = file_sha
  ))
}

#' Save an Experiment Storyboard to a confined JSON file (A-AI-08).
#' @param sb Storyboard object.
#' @param file Destination `.json` file path.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Invisible list with `path`, `n_panels`, `sha256`.
ts_storyboard_save_json <- function(sb, file, allowed_roots = NULL) {
  .ts_storyboard_validate_obj(sb)
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(errorCondition("jsonlite est requis pour ts_storyboard_save_json().",
                        class = "storyboard_error"))
  }
  p_abs <- .ts_storyboard_confine_path(file, allowed_roots = allowed_roots)
  parent <- dirname(p_abs)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    schema         = "biomentat-storyboard/v1",
    title          = sb$title,
    layout         = sb$layout,
    journal_preset = sb$journal_preset,
    palette        = sb$palette,
    created_utc    = sb$created_utc,
    updated_utc    = sb$updated_utc,
    panels         = unname(sb$panels)
  )
  jsonlite::write_json(payload, path = p_abs, auto_unbox = TRUE, pretty = TRUE, null = "null")
  sha <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = p_abs, algo = "sha256", serialize = FALSE))
  } else {
    NA_character_
  }
  invisible(list(path = p_abs, n_panels = as.integer(length(sb$panels)), sha256 = sha))
}

#' Load and validate an Experiment Storyboard from a confined JSON file (A-AI-08).
#' @param file Path to a `.json` file written by `ts_storyboard_save_json()`.
#' @param max_bytes Maximum allowed JSON size in bytes (default `2097152L` = 2 MiB).
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Validated Storyboard object.
ts_storyboard_load_json <- function(file, max_bytes = 2097152L, allowed_roots = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(errorCondition("jsonlite est requis pour ts_storyboard_load_json().",
                        class = "storyboard_error"))
  }
  p_abs <- .ts_storyboard_confine_path(file, allowed_roots = allowed_roots)
  if (!file.exists(p_abs)) {
    stop(errorCondition(paste0("Fichier Storyboard JSON introuvable : ", p_abs),
                        class = "storyboard_error"))
  }
  sz <- file.info(p_abs)$size
  if (!is.finite(sz) || sz > as.numeric(max_bytes)) {
    stop(errorCondition("Le fichier Storyboard JSON depasse la taille maximale autorisee.",
                        class = "storyboard_error"))
  }
  raw <- tryCatch(jsonlite::fromJSON(p_abs, simplifyVector = FALSE), error = function(e) NULL)
  if (!is.list(raw) || !identical(raw$schema, "biomentat-storyboard/v1") || !is.list(raw$panels)) {
    stop(errorCondition("Schema Storyboard JSON invalide ou non supporte.",
                        class = "storyboard_error"))
  }
  sb <- ts_storyboard_new(
    title          = if (is.character(raw$title)) raw$title else "Biomentat Experiment Storyboard",
    layout         = if (is.character(raw$layout)) raw$layout else "2x2",
    journal_preset = if (is.character(raw$journal_preset)) raw$journal_preset else "nature_double",
    palette        = if (is.character(raw$palette)) raw$palette else "npg"
  )
  if (is.character(raw$created_utc) && length(raw$created_utc) == 1L && nzchar(raw$created_utc)) {
    sb$created_utc <- raw$created_utc
  }
  for (it in raw$panels) {
    if (!is.list(it) || is.null(it$panel_type)) next
    sb <- ts_storyboard_add_panel(
      sb            = sb,
      panel_type    = it$panel_type,
      title         = it$title,
      caption       = it$caption %||% "",
      source_domain = it$source_domain %||% "Cross-Omics",
      config        = if (is.list(it$config)) it$config else list()
    )
    if (is.character(it$panel_id) && length(it$panel_id) == 1L && nzchar(it$panel_id)) {
      last_i <- length(sb$panels)
      sb$panels[[last_i]]$panel_id <- it$panel_id
      names(sb$panels)[last_i] <- it$panel_id
    }
  }
  if (is.character(raw$updated_utc) && length(raw$updated_utc) == 1L && nzchar(raw$updated_utc)) {
    sb$updated_utc <- raw$updated_utc
  }
  sb
}

# ==============================================================================
# AM-PM-06 (AlphaPeptStats) : Programmatic .plotting_data tidy data access
# Pure R, zero new dependencies, preserves plotly/ggplot rendering safely.
# ==============================================================================

#' Attach a validated tidy data.frame and metadata to a plot object (AM-PM-06)
#'
#' Inspired by AlphaPeptStats `.plotting_data`: stores a clean base
#' `data.frame` and provenance metadata as R attributes (`"plotting_data"` and
#' `"plotting_data_meta"`) without mutating internal `plotly` or `ggplot`
#' rendering slots.
#'
#' @param fig A `plotly`, `ggplot`, `patchwork`, or list plot object.
#' @param data A tidy `data.frame` backing the figure.
#' @param meta Optional named list of additional metadata (title, source, params).
#' @return The input `fig` with `"plotting_data"` and `"plotting_data_meta"` attributes attached.
ts_attach_plotting_data <- function(fig, data, meta = list()) {
  if (!is.data.frame(data)) {
    stop(errorCondition("data must be a data.frame.", class = "plotting_data_error"))
  }
  if (is.null(meta)) meta <- list()
  if (!is.list(meta)) {
    stop(errorCondition("meta must be a list or NULL.", class = "plotting_data_error"))
  }
  tidy_df <- as.data.frame(data, stringsAsFactors = FALSE)
  meta_out <- utils::modifyList(
    list(
      attached_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      nrow = as.integer(nrow(tidy_df)),
      ncol = as.integer(ncol(tidy_df)),
      colnames = colnames(tidy_df)
    ),
    meta
  )
  attr(fig, "plotting_data") <- tidy_df
  attr(fig, "plotting_data_meta") <- meta_out
  fig
}

#' Extract tidy plotting data from a figure object (AM-PM-06)
#'
#' Returns the attached `plotting_data` attribute when present (preserving its
#' `plotting_data_meta` attribute). Otherwise falls back to best-effort
#' extraction of `x`, `y`, `text` from raw plotly `fig$x$data` traces, or
#' `fig$data` for `ggplot` objects.
#'
#' @param fig A `plotly`, `ggplot`, or list figure object.
#' @return A tidy `data.frame`, or `NULL` if no plotting data can be extracted.
ts_get_plotting_data <- function(fig) {
  if (is.null(fig)) return(NULL)

  att <- attr(fig, "plotting_data", exact = TRUE)
  if (is.data.frame(att)) {
    meta <- attr(fig, "plotting_data_meta", exact = TRUE)
    if (!is.null(meta)) attr(att, "plotting_data_meta") <- meta
    return(att)
  }

  if (is.list(fig) && is.data.frame(fig$plotting_data)) {
    return(as.data.frame(fig$plotting_data, stringsAsFactors = FALSE))
  }

  # Best-effort extraction from raw plotly structure (fig$x$data)
  if (is.list(fig) && is.list(fig$x) && is.list(fig$x$data) && length(fig$x$data) > 0L) {
    rows <- list()
    for (i in seq_along(fig$x$data)) {
      tr <- fig$x$data[[i]]
      if (!is.list(tr)) next
      tr_x <- if (!is.null(tr$x)) unlist(tr$x, use.names = FALSE) else NULL
      tr_y <- if (!is.null(tr$y)) unlist(tr$y, use.names = FALSE) else NULL
      tr_t <- if (!is.null(tr$text)) as.character(unlist(tr$text, use.names = FALSE)) else NULL
      n_x <- length(tr_x)
      n_y <- length(tr_y)
      n_t <- length(tr_t)
      n_max <- max(n_x, n_y)
      if (n_max == 0L) next

      tr_name <- as.character(tr$name %||% paste0("trace_", i))[1L]
      tr_type <- as.character(tr$type %||% "scatter")[1L]

      pad_vec <- function(v, n, fill = NA) {
        if (length(v) == 0L) return(rep(fill, n))
        if (length(v) == n) return(v)
        if (length(v) == 1L) return(rep(v, n))
        c(utils::head(v, n), rep(fill, max(0L, n - length(v))))
      }
      x_col <- pad_vec(tr_x, n_max, fill = NA)
      y_col <- pad_vec(tr_y, n_max, fill = NA)
      t_col <- if (n_t > 0L) pad_vec(tr_t, n_max, fill = NA_character_) else rep(NA_character_, n_max)

      rows[[length(rows) + 1L]] <- data.frame(
        trace = rep(tr_name, n_max),
        trace_type = rep(tr_type, n_max),
        x = x_col,
        y = y_col,
        text = t_col,
        stringsAsFactors = FALSE
      )
    }
    if (length(rows) > 0L) {
      out <- do.call(rbind, rows)
      rownames(out) <- NULL
      return(out)
    }
  }

  if (inherits(fig, "ggplot") && is.data.frame(fig$data)) {
    return(as.data.frame(fig$data, stringsAsFactors = FALSE))
  }

  NULL
}

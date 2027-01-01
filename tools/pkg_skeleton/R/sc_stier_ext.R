# =============================================================================
# tools/pkg_skeleton/R/sc_stier_ext.R — Single-Cell S-Tier Views (Extension)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SC-02 (Scanpy): TracksPlot — cluster-ordered filled area expression strips
#   - SC-05 (Seurat): DimHeatmap — top positive/negative driver genes per PC
#   - SC-07 (Seurat): CellScatter — direct expression scatter w/ Pearson r
#   - SC-15 (Seurat): DarkTheme & LabelClusters — dark theme & median centroids
#   - A-SC-14 (ShinyCell2): Editable metadata config builder (scConf table)
#
# Zero Shiny symbols. Zero new package dependencies
# (base R, stats, utils, grDevices, ggplot2, jsonlite).
# =============================================================================

.sc_se_stop <- function(msg) {
  errorCondition(msg, class = "sc_stier_ext_error")
}

.sc_se_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

# =============================================================================
# SC-02 — TracksPlot (Scanpy)
# =============================================================================

#' Plot cluster-ordered filled area expression tracks per gene (SC-02)
#'
#' Clean-room `scanpy.pl.tracksplot`-style figure showing per-cell expression
#' strips ordered by cluster and faceted vertically by gene.
#'
#' @param expr_mat Numeric matrix (genes x cells) with rownames.
#' @param genes Character vector of gene names to display.
#' @param clusters Vector (character, factor, or integer) of length `ncol(expr_mat)`.
#' @param max_cells Integer maximum number of cells to display (default `300L`).
#'   When `ncol(expr_mat) > max_cells`, cells are deterministically subsampled
#'   in cluster order.
#' @return A `ggplot` object.
ts_plot_sc_tracks <- function(expr_mat, genes, clusters, max_cells = 300L) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || is.null(rownames(expr_mat)) || ncol(expr_mat) < 1L) {
    stop(.sc_se_stop("'expr_mat' must be a numeric matrix with rownames and at least 1 column."))
  }
  if (!is.character(genes) || length(genes) < 1L) {
    stop(.sc_se_stop("'genes' must be a non-empty character vector."))
  }
  if (length(clusters) != ncol(expr_mat)) {
    stop(.sc_se_stop("length(clusters) must equal ncol(expr_mat)."))
  }

  genes_ok <- unique(genes[genes %in% rownames(expr_mat)])
  if (length(genes_ok) < 1L) {
    stop(.sc_se_stop("None of the requested 'genes' were found in rownames(expr_mat)."))
  }

  max_cells <- max(1L, as.integer(max_cells)[1L])
  cl_raw <- if (is.factor(clusters)) {
    clusters
  } else {
    cl_chr <- as.character(clusters)
    cl_chr[is.na(cl_chr)] <- "NA"
    factor(cl_chr, levels = sort(unique(cl_chr)))
  }

  # Order cells by cluster level.
  ord <- order(as.integer(cl_raw), seq_along(cl_raw))
  if (length(ord) > max_cells) {
    keep_pos <- unique(round(seq(1, length(ord), length.out = max_cells)))
    ord <- ord[keep_pos]
  }

  sub_mat <- expr_mat[genes_ok, ord, drop = FALSE]
  sub_mat[!is.finite(sub_mat)] <- 0
  cl_ord <- droplevels(cl_raw[ord])
  n_kept <- length(ord)
  n_genes <- length(genes_ok)

  long_df <- data.frame(
    cell_idx = rep(seq_len(n_kept), times = n_genes),
    cluster = rep(cl_ord, times = n_genes),
    gene = factor(rep(genes_ok, each = n_kept), levels = genes_ok),
    expr = as.numeric(t(sub_mat)),
    stringsAsFactors = FALSE
  )

  # Group by gene + cluster so ribbons never bridge across cluster boundaries.
  long_df$track_grp <- interaction(long_df$gene, long_df$cluster, drop = TRUE)

  ggplot2::ggplot(
    long_df,
    ggplot2::aes(
      x = .data$cell_idx,
      ymin = 0,
      ymax = .data$expr,
      fill = .data$cluster,
      group = .data$track_grp
    )
  ) +
    ggplot2::geom_ribbon(alpha = 0.88) +
    ggplot2::facet_grid(gene ~ ., scales = "free_y", switch = "y") +
    ggplot2::labs(
      title = sprintf("Expression tracks (%d genes, %d cells)", n_genes, n_kept),
      x = "Cells (ordered by cluster)",
      y = NULL,
      fill = "Cluster"
    ) +
    .sc_se_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1),
      strip.placement = "outside",
      panel.spacing.y = ggplot2::unit(0.15, "lines")
    )
}

# =============================================================================
# SC-05 — DimHeatmap (Seurat)
# =============================================================================

#' Plot heatmap of top positive and negative driver genes per PC (SC-05)
#'
#' Clean-room `Seurat::DimHeatmap`-style view displaying the top positive and
#' top negative loading genes across selected principal components.
#'
#' @param loadings_mat Numeric matrix (genes x PCs/dimensions) with rownames.
#' @param dims Integer indices or character column names of dimensions to plot
#'   (default `1:2`).
#' @param n_genes Integer number of top positive and top negative genes per PC
#'   (default `10L`).
#' @return A `ggplot` object.
ts_plot_sc_dim_heatmap <- function(loadings_mat, dims = 1:2, n_genes = 10L) {
  if (!is.matrix(loadings_mat) || !is.numeric(loadings_mat) ||
      is.null(rownames(loadings_mat)) || nrow(loadings_mat) < 1L || ncol(loadings_mat) < 1L) {
    stop(.sc_se_stop("'loadings_mat' must be a non-empty numeric matrix with rownames."))
  }
  if (is.null(colnames(loadings_mat))) {
    colnames(loadings_mat) <- paste0("PC", seq_len(ncol(loadings_mat)))
  }

  if (is.numeric(dims)) {
    dim_idx <- unique(as.integer(dims))
    dim_idx <- dim_idx[is.finite(dim_idx) & dim_idx >= 1L & dim_idx <= ncol(loadings_mat)]
  } else if (is.character(dims)) {
    dim_idx <- match(unique(dims), colnames(loadings_mat))
    dim_idx <- dim_idx[!is.na(dim_idx)]
  } else {
    stop(.sc_se_stop("'dims' must be an integer vector of indices or character vector of colnames."))
  }
  if (length(dim_idx) < 1L) {
    stop(.sc_se_stop("No valid dimensions found in 'loadings_mat'."))
  }

  n_genes <- max(1L, as.integer(n_genes)[1L])
  sub_load <- loadings_mat[, dim_idx, drop = FALSE]
  dim_names <- colnames(sub_load)

  selected_genes <- character(0)
  for (j in seq_len(ncol(sub_load))) {
    v <- sub_load[, j]
    ok <- which(is.finite(v))
    if (length(ok) == 0L) next
    k <- min(n_genes, length(ok))
    pos_ord <- ok[order(v[ok], decreasing = TRUE)][seq_len(k)]
    neg_ord <- ok[order(v[ok], decreasing = FALSE)][seq_len(k)]
    selected_genes <- unique(c(selected_genes, rownames(sub_load)[c(pos_ord, neg_ord)]))
  }
  if (length(selected_genes) < 1L) {
    stop(.sc_se_stop("No finite loading values found for the requested dimensions."))
  }

  mat_sel <- sub_load[selected_genes, , drop = FALSE]
  # Order genes vertically by loading on the first requested PC.
  g_ord <- order(mat_sel[, 1L], decreasing = FALSE, na.last = FALSE)
  gene_lvls <- rownames(mat_sel)[g_ord]

  long_df <- data.frame(
    gene = factor(rep(rownames(mat_sel), times = ncol(mat_sel)), levels = gene_lvls),
    dim = factor(rep(dim_names, each = nrow(mat_sel)), levels = dim_names),
    loading = as.numeric(mat_sel),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(long_df, ggplot2::aes(x = .data$dim, y = .data$gene, fill = .data$loading)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.25) +
    ggplot2::scale_fill_gradient2(
      low = "#2563EB",
      mid = "#F8FAFC",
      high = "#DC2626",
      midpoint = 0,
      na.value = "#CBD5E1"
    ) +
    ggplot2::labs(
      title = sprintf("Dimension Loadings Heatmap (%s)", paste(dim_names, collapse = ", ")),
      x = "Component",
      y = "Driver gene",
      fill = "Loading"
    ) +
    .sc_se_theme()
}

# =============================================================================
# SC-07 — CellScatter (Seurat)
# =============================================================================

#' Plot direct expression scatter comparing two cells or samples (SC-07)
#'
#' Clean-room `Seurat::CellScatter`-style diagnostic scatter with identity line
#' and Pearson correlation reported in the subtitle.
#'
#' @param expr_mat Numeric matrix (features x cells/samples) with colnames.
#' @param id_a Character name of the first cell/sample (x-axis).
#' @param id_b Character name of the second cell/sample (y-axis).
#' @param log_transform Logical; if `TRUE`, apply `log1p(pmax(x, 0))` before
#'   plotting and computing Pearson correlation (default `FALSE`).
#' @return A `ggplot` object.
ts_plot_sc_cell_scatter <- function(expr_mat, id_a, id_b, log_transform = FALSE) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || is.null(colnames(expr_mat)) || nrow(expr_mat) < 1L) {
    stop(.sc_se_stop("'expr_mat' must be a numeric matrix with colnames and at least 1 row."))
  }
  if (!is.character(id_a) || length(id_a) != 1L || !id_a %in% colnames(expr_mat)) {
    stop(.sc_se_stop("'id_a' must be a single column name present in colnames(expr_mat)."))
  }
  if (!is.character(id_b) || length(id_b) != 1L || !id_b %in% colnames(expr_mat)) {
    stop(.sc_se_stop("'id_b' must be a single column name present in colnames(expr_mat)."))
  }

  xa <- as.numeric(expr_mat[, id_a])
  xb <- as.numeric(expr_mat[, id_b])
  if (isTRUE(log_transform)) {
    xa <- log1p(pmax(xa, 0))
    xb <- log1p(pmax(xb, 0))
  }

  ok <- is.finite(xa) & is.finite(xb)
  if (!any(ok)) {
    stop(.sc_se_stop("No finite paired expression values found for the selected cells/samples."))
  }

  df <- data.frame(
    x = xa[ok],
    y = xb[ok],
    stringsAsFactors = FALSE
  )

  r_val <- if (nrow(df) >= 2L && stats::sd(df$x) > 0 && stats::sd(df$y) > 0) {
    suppressWarnings(stats::cor(df$x, df$y, method = "pearson"))
  } else {
    NA_real_
  }

  r_txt <- if (is.finite(r_val)) sprintf("%.3f", r_val) else "NA"
  suffix <- if (isTRUE(log_transform)) " (log1p)" else ""
  subtitle_txt <- sprintf("Pearson r = %s (n = %d features)%s", r_txt, nrow(df), if (isTRUE(log_transform)) " [log1p]" else "")

  ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
    ggplot2::geom_point(alpha = 0.65, size = 1.6, color = "#2563EB") +
    ggplot2::labs(
      title = sprintf("Cell scatter: %s vs %s", id_a, id_b),
      subtitle = subtitle_txt,
      x = paste0(id_a, suffix),
      y = paste0(id_b, suffix)
    ) +
    .sc_se_theme()
}

# =============================================================================
# SC-15 — DarkTheme & LabelClusters (Seurat)
# =============================================================================

#' Dark ggplot2 theme for high-contrast single-cell embeddings (SC-15)
#'
#' Clean-room `Seurat::DarkTheme`-style dark theme built on `ggplot2::theme_minimal()`.
#'
#' @param base_size Base font size in points (default `11`).
#' @return A `ggplot2` `theme` object.
ts_theme_dark <- function(base_size = 11) {
  base_size <- as.numeric(base_size)[1L]
  if (!is.finite(base_size) || base_size <= 0) {
    stop(.sc_se_stop("'base_size' must be a positive finite number."))
  }
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "#0F172A", color = NA),
      panel.background = ggplot2::element_rect(fill = "#0F172A", color = NA),
      panel.grid.major = ggplot2::element_line(color = "#334155", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      text = ggplot2::element_text(color = "#F1F5F9"),
      plot.title = ggplot2::element_text(color = "#F8FAFC", face = "bold"),
      plot.subtitle = ggplot2::element_text(color = "#CBD5E1"),
      axis.text = ggplot2::element_text(color = "#CBD5E1"),
      axis.title = ggplot2::element_text(color = "#E2E8F0"),
      legend.background = ggplot2::element_rect(fill = "#1E293B", color = NA),
      legend.key = ggplot2::element_rect(fill = "#1E293B", color = NA),
      legend.text = ggplot2::element_text(color = "#E2E8F0"),
      legend.title = ggplot2::element_text(color = "#F8FAFC"),
      strip.background = ggplot2::element_rect(fill = "#1E293B", color = NA),
      strip.text = ggplot2::element_text(color = "#F1F5F9", face = "bold")
    )
}

#' Compute median cluster label centroids for 2D embeddings (SC-15)
#'
#' Clean-room helper supporting `Seurat::LabelClusters`-style annotation layers.
#'
#' @param coords Data frame with 2D coordinates and a grouping column.
#' @param group_col Column name containing cluster/group labels.
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @return Data frame with columns `group_col`, `x_col`, `y_col`, and `n`
#'   holding median coordinates and observation counts per group.
ts_sc_label_centroids <- function(coords, group_col, x_col = "x", y_col = "y") {
  if (!is.data.frame(coords)) {
    stop(.sc_se_stop("'coords' must be a data.frame."))
  }
  req_cols <- c(group_col, x_col, y_col)
  if (!all(req_cols %in% names(coords))) {
    stop(.sc_se_stop(sprintf("'coords' must contain columns: %s.", paste(req_cols, collapse = ", "))))
  }

  gx <- as.character(coords[[group_col]])
  xv <- as.numeric(coords[[x_col]])
  yv <- as.numeric(coords[[y_col]])
  ok <- !is.na(gx) & is.finite(xv) & is.finite(yv)
  if (!any(ok)) {
    stop(.sc_se_stop("No valid rows with non-NA group and finite coordinates found."))
  }

  df <- data.frame(group = gx[ok], x = xv[ok], y = yv[ok], stringsAsFactors = FALSE)
  grps <- sort(unique(df$group))

  med_x <- vapply(grps, function(g) stats::median(df$x[df$group == g]), numeric(1L))
  med_y <- vapply(grps, function(g) stats::median(df$y[df$group == g]), numeric(1L))
  cnt_n <- vapply(grps, function(g) sum(df$group == g), integer(1L))

  out <- data.frame(
    group = grps,
    x = as.numeric(med_x),
    y = as.numeric(med_y),
    n = as.integer(cnt_n),
    stringsAsFactors = FALSE
  )
  names(out) <- c(group_col, x_col, y_col, "n")
  rownames(out) <- NULL
  out
}

# =============================================================================
# A-SC-14 — Editable Metadata Config Builder (ShinyCell2 scConf Table)
# =============================================================================

#' Build an editable ShinyCell2-style metadata configuration table (`scConf`)
#'
#' Inspects a `Seurat` object or `meta.data` `data.frame` and produces a
#' structured `ts_sc_conf` configuration table describing UI labels, factor
#' level orderings (`fID`), hex palettes (`fCL`), primary default grouping
#' (`default_grp`), and visibility (`show`).
#'
#' @param obj_or_meta A `Seurat` object or a non-empty `data.frame`.
#' @param max_levels Integer maximum unique levels for auto-showing categorical
#'   columns (default `50L`).
#' @param default_palette Palette name passed to `sc_discrete_colors()` when
#'   available, with an Okabe-Ito fallback (default `"default"`).
#' @return A `data.frame` of class `c("ts_sc_conf", "data.frame")`.
ts_sc_conf_build <- function(obj_or_meta, max_levels = 50L, default_palette = "default") {
  meta <- if (inherits(obj_or_meta, "Seurat")) {
    tryCatch(obj_or_meta@meta.data, error = function(e) NULL)
  } else if (is.data.frame(obj_or_meta)) {
    obj_or_meta
  } else {
    NULL
  }
  if (!is.data.frame(meta) || nrow(meta) < 1L || ncol(meta) < 1L) {
    stop(errorCondition(
      paste0("Un objet Seurat ou un data.frame de métadonnées non vide est requis pour ts_sc_conf_build()."),
      class = "sc_conf_error"
    ))
  }
  max_levels_int <- suppressWarnings(as.integer(max_levels)[1L])
  if (is.na(max_levels_int) || max_levels_int < 1L) {
    stop(errorCondition(
      paste0("Le paramètre max_levels doit être un entier >= 1."),
      class = "sc_conf_error"
    ))
  }

  okabe_base <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                  "#0072B2", "#D55E00", "#CC79A7", "#999999")

  cols <- colnames(meta)
  n_cols <- length(cols)
  is_cat <- logical(n_cols)
  n_lvls <- integer(n_cols)
  f_id <- character(n_cols)
  f_cl <- character(n_cols)
  show_vec <- logical(n_cols)
  high_card_cols <- character(0)

  for (i in seq_len(n_cols)) {
    col_nm <- cols[i]
    v <- meta[[col_nm]]
    is_qc_metric <- grepl("^(nCount_|nFeature_|percent\\.|pFeature|S\\.Score|G2M\\.Score)", col_nm)

    cat_flag <- FALSE
    if (is.character(v) || is.factor(v) || is.logical(v)) {
      cat_flag <- TRUE
    } else if (is.numeric(v)) {
      v_fin <- v[is.finite(v)]
      u_fin <- unique(v_fin)
      if (!is_qc_metric && length(u_fin) >= 1L && length(u_fin) <= 12L &&
          all(abs(u_fin - round(u_fin)) < 1e-9)) {
        cat_flag <- TRUE
      }
    }
    is_cat[i] <- cat_flag

    if (cat_flag) {
      v_chr <- as.character(v)
      v_ok <- v_chr[!is.na(v_chr) & nzchar(v_chr)]
      lvls <- if (is.factor(v)) {
        lv <- as.character(levels(v))
        lv[lv %in% v_ok]
      } else {
        sort(unique(v_ok))
      }
      nl <- length(lvls)
      n_lvls[i] <- nl
      if (nl > max_levels_int) {
        high_card_cols <- c(high_card_cols, col_nm)
        show_vec[i] <- FALSE
        f_id[i] <- ""
        f_cl[i] <- ""
      } else if (nl == 0L) {
        show_vec[i] <- FALSE
        f_id[i] <- ""
        f_cl[i] <- ""
      } else {
        pal_cols <- if (exists("sc_discrete_colors", mode = "function")) {
          tryCatch(sc_discrete_colors(lvls, palette = default_palette), error = function(e) NULL)
        } else {
          NULL
        }
        if (is.null(pal_cols) || length(pal_cols) != nl) {
          pal_cols <- if (nl <= length(okabe_base)) okabe_base[seq_len(nl)] else grDevices::colorRampPalette(okabe_base)(nl)
        }
        pal_cols <- substr(toupper(as.character(pal_cols)), 1L, 7L)
        bad_hex <- !grepl("^#[0-9A-F]{6}$", pal_cols)
        if (any(bad_hex)) {
          fb_cols <- if (nl <= length(okabe_base)) okabe_base[seq_len(nl)] else grDevices::colorRampPalette(okabe_base)(nl)
          pal_cols[bad_hex] <- toupper(fb_cols[bad_hex])
        }
        show_vec[i] <- nl > 1L
        f_id[i] <- paste(lvls, collapse = "|")
        f_cl[i] <- paste(pal_cols, collapse = "|")
      }
    } else {
      v_fin <- if (is.numeric(v)) v[is.finite(v)] else character(0)
      nl <- length(unique(v_fin))
      n_lvls[i] <- nl
      show_vec[i] <- nl > 1L
      f_id[i] <- ""
      f_cl[i] <- ""
    }
  }

  def_vec <- logical(n_cols)
  elig <- which(is_cat & show_vec & n_lvls >= 1L)
  if (length(elig) > 0L) {
    pref <- c("seurat_clusters", "cell_type", "celltype", "cluster", "orig.ident")
    hit <- intersect(pref, cols[elig])
    pick <- if (length(hit) > 0L) match(hit[1L], cols) else elig[1L]
    def_vec[pick] <- TRUE
  }

  out <- data.frame(
    ID = cols,
    UI_label = cols,
    is_categorical = is_cat,
    n_levels = as.integer(n_lvls),
    fID = f_id,
    fCL = f_cl,
    default_grp = def_vec,
    show = show_vec,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  if (length(high_card_cols) > 0L) {
    attr(out, "warnings") <- sprintf(
      "Colonne(s) catégorielle(s) masquée(s) car > %d niveaux : %s",
      max_levels_int, paste(high_card_cols, collapse = ", ")
    )
  }
  class(out) <- c("ts_sc_conf", "data.frame")
  out
}

#' Validate and normalize a ShinyCell2-style `scConf` table (A-SC-14)
#'
#' Checks required columns, unique IDs, optional alignment with `meta_cols`,
#' valid hex colors (`#RRGGBB`), matching `fID`/`fCL` token lengths, and at
#' most one `default_grp`.
#'
#' @param conf_df A `data.frame` conforming to the `scConf` schema.
#' @param meta_cols Optional character vector of valid metadata column names.
#' @return Normalized `data.frame` of class `c("ts_sc_conf", "data.frame")`.
ts_sc_conf_validate <- function(conf_df, meta_cols = NULL) {
  if (!is.data.frame(conf_df) || nrow(conf_df) < 1L) {
    stop(errorCondition(
      paste0("La table scConf doit être un data.frame non vide."),
      class = "sc_conf_error"
    ))
  }
  req_cols <- c("ID", "UI_label", "is_categorical", "n_levels",
                "fID", "fCL", "default_grp", "show")
  missing_cols <- setdiff(req_cols, colnames(conf_df))
  if (length(missing_cols) > 0L) {
    stop(errorCondition(
      paste0("Colonne(s) scConf manquante(s) : ", paste(missing_cols, collapse = ", ")),
      class = "sc_conf_error"
    ))
  }

  ids <- as.character(conf_df$ID)
  if (any(is.na(ids) | !nzchar(trimws(ids)))) {
    stop(errorCondition(
      paste0("La colonne ID de scConf ne peut pas contenir de valeurs vides ou NA."),
      class = "sc_conf_error"
    ))
  }
  ids <- trimws(ids)
  if (anyDuplicated(ids) > 0L) {
    dup <- unique(ids[duplicated(ids)])
    stop(errorCondition(
      paste0("Identifiant(s) ID dupliqué(s) dans scConf : ", paste(dup, collapse = ", ")),
      class = "sc_conf_error"
    ))
  }
  if (!is.null(meta_cols)) {
    meta_cols <- as.character(meta_cols)
    bad_cols <- setdiff(ids, meta_cols)
    if (length(bad_cols) > 0L) {
      stop(errorCondition(
        paste0("Colonne(s) scConf absente(s) des métadonnées : ", paste(bad_cols, collapse = ", ")),
        class = "sc_conf_error"
      ))
    }
  }

  bool_cols <- list()
  for (bcol in c("is_categorical", "default_grp", "show")) {
    vec <- conf_df[[bcol]]
    if (is.logical(vec)) {
      if (any(is.na(vec))) {
        stop(errorCondition(
          paste0("La colonne booléenne '", bcol, "' contient des valeurs NA."),
          class = "sc_conf_error"
        ))
      }
      bool_cols[[bcol]] <- vec
    } else {
      chr <- tolower(trimws(as.character(vec)))
      parsed_b <- rep(NA, length(chr))
      parsed_b[chr %in% c("true", "t", "1", "oui", "yes")] <- TRUE
      parsed_b[chr %in% c("false", "f", "0", "non", "no")] <- FALSE
      if (any(is.na(parsed_b))) {
        stop(errorCondition(
          paste0("Valeur booléenne invalide dans la colonne '", bcol, "'."),
          class = "sc_conf_error"
        ))
      }
      bool_cols[[bcol]] <- parsed_b
    }
  }
  is_cat <- bool_cols[["is_categorical"]]
  def_grp <- bool_cols[["default_grp"]]
  show_vec <- bool_cols[["show"]]

  n_lvls <- suppressWarnings(as.integer(conf_df$n_levels))
  if (any(is.na(n_lvls) | n_lvls < 0L)) {
    stop(errorCondition(
      paste0("La colonne n_levels doit contenir uniquement des entiers >= 0."),
      class = "sc_conf_error"
    ))
  }

  if (sum(def_grp) > 1L) {
    stop(errorCondition(
      paste0("Une seule colonne peut être définie comme groupe par défaut (default_grp)."),
      class = "sc_conf_error"
    ))
  }

  ui_lbl <- as.character(conf_df$UI_label)
  ui_lbl[is.na(ui_lbl) | !nzchar(trimws(ui_lbl))] <- ids[is.na(ui_lbl) | !nzchar(trimws(ui_lbl))]
  ui_lbl <- trimws(ui_lbl)

  f_id <- as.character(conf_df$fID)
  f_id[is.na(f_id)] <- ""
  f_cl <- as.character(conf_df$fCL)
  f_cl[is.na(f_cl)] <- ""

  for (i in seq_along(ids)) {
    id_i <- ids[i]
    fid_raw <- trimws(f_id[i])
    fcl_raw <- trimws(f_cl[i])
    f_id[i] <- fid_raw
    f_cl[i] <- fcl_raw

    ids_tok <- if (nzchar(fid_raw)) strsplit(fid_raw, "|", fixed = TRUE)[[1L]] else character(0)
    cols_tok <- if (nzchar(fcl_raw)) strsplit(fcl_raw, "|", fixed = TRUE)[[1L]] else character(0)

    if (length(ids_tok) > 0L) {
      if (any(!nzchar(trimws(ids_tok))) || grepl("\\|$", fid_raw)) {
        stop(errorCondition(
          paste0("Niveau vide détecté dans fID pour la colonne '", id_i, "'."),
          class = "sc_conf_error"
        ))
      }
    }
    if (length(cols_tok) > 0L) {
      if (grepl("\\|$", fcl_raw)) {
        stop(errorCondition(
          paste0("Couleur vide détectée dans fCL pour la colonne '", id_i, "'."),
          class = "sc_conf_error"
        ))
      }
      cols_tok <- toupper(trimws(cols_tok))
      bad_hex <- cols_tok[!grepl("^#[0-9A-F]{6}$", cols_tok)]
      if (length(bad_hex) > 0L) {
        stop(errorCondition(
          paste0("Couleur hexadécimale invalide pour '", id_i, "' : ", paste(bad_hex, collapse = ", ")),
          class = "sc_conf_error"
        ))
      }
      f_cl[i] <- paste(cols_tok, collapse = "|")
    }
    if (length(ids_tok) != length(cols_tok)) {
      stop(errorCondition(
        paste0("Longueur incohérente entre fID (", length(ids_tok), ") et fCL (", length(cols_tok),
               ") pour la colonne '", id_i, "'."),
        class = "sc_conf_error"
      ))
    }
  }

  out <- data.frame(
    ID = ids,
    UI_label = ui_lbl,
    is_categorical = is_cat,
    n_levels = n_lvls,
    fID = f_id,
    fCL = f_cl,
    default_grp = def_grp,
    show = show_vec,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  warns <- attr(conf_df, "warnings", exact = TRUE)
  if (!is.null(warns)) attr(out, "warnings") <- warns
  class(out) <- c("ts_sc_conf", "data.frame")
  out
}

#' Apply a validated `scConf` table onto a `Seurat` object (A-SC-14)
#'
#' Reorders factor levels in `obj@meta.data` according to `fID` while
#' preserving any unlisted observed values at the end, and stores the metadata
#' configuration on `obj@misc$scConf`.
#'
#' @param obj A `Seurat` object.
#' @param conf_df A `scConf` `data.frame`.
#' @return List with `object`, `conf`, `default_col`, `n_active`, `n_categorical`.
ts_sc_conf_apply <- function(obj, conf_df) {
  if (!inherits(obj, "Seurat")) {
    stop(errorCondition(
      paste0("Un objet Seurat est requis pour ts_sc_conf_apply()."),
      class = "sc_conf_error"
    ))
  }
  conf <- ts_sc_conf_validate(conf_df, meta_cols = colnames(obj@meta.data))

  color_map <- list()
  for (i in seq_len(nrow(conf))) {
    id_i <- conf$ID[i]
    if (isTRUE(conf$is_categorical[i]) && nzchar(conf$fID[i])) {
      declared <- strsplit(conf$fID[i], "|", fixed = TRUE)[[1L]]
      obs_chr <- as.character(obj@meta.data[[id_i]])
      obs_unique <- unique(obs_chr[!is.na(obs_chr) & nzchar(obs_chr)])
      final_lvls <- c(declared, setdiff(obs_unique, declared))
      obj@meta.data[[id_i]] <- factor(obs_chr, levels = final_lvls)
      if (nzchar(conf$fCL[i])) {
        cols_i <- strsplit(conf$fCL[i], "|", fixed = TRUE)[[1L]]
        color_map[[id_i]] <- stats::setNames(cols_i, declared)
      }
    }
  }

  ui_labels <- stats::setNames(conf$UI_label, conf$ID)
  default_col <- if (any(conf$default_grp)) conf$ID[which(conf$default_grp)[1L]] else NULL
  obj@misc$scConf <- list(
    schema = "biomentat-scconf/v1",
    table = conf,
    ui_labels = ui_labels,
    color_map = color_map,
    default_col = default_col
  )

  list(
    object = obj,
    conf = conf,
    default_col = default_col,
    n_active = as.integer(sum(conf$show)),
    n_categorical = as.integer(sum(conf$is_categorical))
  )
}

#' Serialize a validated `scConf` table to JSON (`biomentat-scconf/v1`)
#'
#' @param conf_df A `scConf` `data.frame`.
#' @return Single JSON character string.
ts_sc_conf_to_json <- function(conf_df) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(errorCondition(
      paste0("Le package 'jsonlite' est requis pour l'export JSON scConf."),
      class = "sc_conf_error"
    ))
  }
  conf <- ts_sc_conf_validate(conf_df)
  rows_list <- unname(lapply(seq_len(nrow(conf)), function(i) {
    list(
      ID = as.character(conf$ID[i]),
      UI_label = as.character(conf$UI_label[i]),
      is_categorical = isTRUE(conf$is_categorical[i]),
      n_levels = as.integer(conf$n_levels[i]),
      fID = as.character(conf$fID[i]),
      fCL = as.character(conf$fCL[i]),
      default_grp = isTRUE(conf$default_grp[i]),
      show = isTRUE(conf$show[i])
    )
  }))
  payload <- list(
    schema = "biomentat-scconf/v1",
    saved_utc = format(as.POSIXct(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ"),
    n_cols = nrow(conf),
    rows = rows_list
  )
  as.character(jsonlite::toJSON(payload, auto_unbox = TRUE, pretty = TRUE, null = "null"))
}

#' Deserialize and validate a `scConf` table from JSON string or file path
#'
#' @param json_str_or_path Either a JSON string or path to a `.json` file.
#' @param max_bytes Maximum payload size in bytes (default `1048576L`).
#' @param meta_cols Optional character vector of valid metadata column names.
#' @return Normalized `data.frame` of class `c("ts_sc_conf", "data.frame")`.
ts_sc_conf_from_json <- function(json_str_or_path, max_bytes = 1048576L, meta_cols = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(errorCondition(
      paste0("Le package 'jsonlite' est requis pour l'import JSON scConf."),
      class = "sc_conf_error"
    ))
  }
  if (!is.character(json_str_or_path) || length(json_str_or_path) != 1L ||
      is.na(json_str_or_path) || !nzchar(trimws(json_str_or_path))) {
    stop(errorCondition(
      paste0("Une chaîne JSON ou un chemin de fichier valide est requis."),
      class = "sc_conf_error"
    ))
  }
  max_bytes <- suppressWarnings(as.numeric(max_bytes)[1L])
  if (is.na(max_bytes) || max_bytes <= 0) max_bytes <- 1048576

  raw_txt <- trimws(json_str_or_path)
  if (grepl("^\\s*[\\{\\[]", raw_txt)) {
    if (nchar(raw_txt, type = "bytes") > max_bytes) {
      stop(errorCondition(
        paste0("Le JSON scConf dépasse la taille maximale autorisée."),
        class = "sc_conf_error"
      ))
    }
    json_blob <- raw_txt
  } else {
    if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", json_str_or_path)) {
      stop(errorCondition(
        paste0("Chemin JSON refusé : traversée '..' interdite."),
        class = "sc_conf_error"
      ))
    }
    if (!file.exists(json_str_or_path)) {
      stop(errorCondition(
        paste0("Fichier JSON scConf introuvable : ", basename(json_str_or_path)),
        class = "sc_conf_error"
      ))
    }
    f_sz <- tryCatch(file.info(json_str_or_path)$size, error = function(e) NA_real_)
    if (is.na(f_sz) || f_sz > max_bytes) {
      stop(errorCondition(
        paste0("Le fichier JSON scConf dépasse la taille maximale autorisée."),
        class = "sc_conf_error"
      ))
    }
    json_blob <- paste(readLines(json_str_or_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  }

  parsed <- tryCatch(
    jsonlite::fromJSON(json_blob, simplifyVector = FALSE),
    error = function(e) {
      stop(errorCondition(
        paste0("JSON scConf invalide : ", conditionMessage(e)),
        class = "sc_conf_error"
      ))
    }
  )
  if (!is.list(parsed) || !identical(parsed$schema, "biomentat-scconf/v1") ||
      !is.list(parsed$rows) || length(parsed$rows) < 1L) {
    stop(errorCondition(
      paste0("Schéma JSON scConf invalide (attendu : biomentat-scconf/v1 avec 'rows' non vide)."),
      class = "sc_conf_error"
    ))
  }

  req_cols <- c("ID", "UI_label", "is_categorical", "n_levels",
                "fID", "fCL", "default_grp", "show")
  present_keys <- unique(unlist(lapply(parsed$rows, names), use.names = FALSE))
  missing_keys <- setdiff(req_cols, present_keys)
  if (length(missing_keys) > 0L) {
    stop(errorCondition(
      paste0("Colonne(s) scConf manquante(s) dans le JSON : ", paste(missing_keys, collapse = ", ")),
      class = "sc_conf_error"
    ))
  }

  cols_extracted <- stats::setNames(lapply(req_cols, function(k) {
    vapply(parsed$rows, function(r) {
      val <- r[[k]]
      if (is.null(val) || length(val) == 0L) NA_character_ else as.character(val)[1L]
    }, character(1L))
  }), req_cols)

  df <- data.frame(
    ID = cols_extracted[["ID"]],
    UI_label = cols_extracted[["UI_label"]],
    is_categorical = cols_extracted[["is_categorical"]],
    n_levels = suppressWarnings(as.integer(cols_extracted[["n_levels"]])),
    fID = cols_extracted[["fID"]],
    fCL = cols_extracted[["fCL"]],
    default_grp = cols_extracted[["default_grp"]],
    show = cols_extracted[["show"]],
    stringsAsFactors = FALSE
  )
  ts_sc_conf_validate(df, meta_cols = meta_cols)
}

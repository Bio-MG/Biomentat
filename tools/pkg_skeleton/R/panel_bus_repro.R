# =============================================================================
# tools/pkg_skeleton/R/panel_bus_repro.R
# BK-80: Panel R Code Export + Versioned Linked Selection Bus (BH-07 / BH-08)
# BK-84: Explicit Multiview Lock/Sync (Camera, Selection, Shared Color Scale)
# =============================================================================

#' Initialize a versioned linked selection bus state (BK-80 / BH-08).
#'
#' @return Named list `(version, source, ids, mode, updated_at)`.
ts_selection_bus_init <- function() {
  list(
    version    = 0L,
    source     = NULL,
    ids        = character(0),
    mode       = "replace",
    updated_at = Sys.time()
  )
}

#' Publish cell/spot IDs to the versioned linked selection bus (BK-80).
#'
#' Increments `version` monotonically so downstream panels can track
#' `consumer_version` and avoid feedback loops.
#'
#' @param bus_state Current bus state from `ts_selection_bus_init()`.
#' @param ids Character vector of selected barcodes/spot IDs.
#' @param source Character scalar identifying the publishing panel.
#' @param mode One of `"replace"`, `"add"`, or `"clear"`.
#' @return Updated bus state list.
ts_selection_bus_publish <- function(bus_state,
                                     ids = character(0),
                                     source = "unknown",
                                     mode = c("replace", "add", "clear")) {
  mode <- match.arg(mode)
  if (is.null(bus_state) || !is.list(bus_state)) bus_state <- ts_selection_bus_init()
  prev_ver <- suppressWarnings(as.integer(bus_state$version %||% 0L))[1L]
  if (is.na(prev_ver) || prev_ver < 0L) prev_ver <- 0L

  clean_ids <- unique(as.character(ids[!is.na(ids) & nzchar(as.character(ids))]))
  new_ids <- switch(mode,
    "clear"   = character(0),
    "add"     = unique(c(as.character(bus_state$ids %||% character(0)), clean_ids)),
    "replace" = clean_ids
  )

  list(
    version    = prev_ver + 1L,
    source     = as.character(source)[1L],
    ids        = new_ids,
    mode       = mode,
    updated_at = Sys.time()
  )
}

#' Read the versioned selection bus without triggering feedback loops (BK-80).
#'
#' @param bus_state Current bus state.
#' @param consumer_version Last version already processed by the caller.
#' @return Named list `(changed, version, source, ids, n_selected)`.
ts_selection_bus_read <- function(bus_state, consumer_version = 0L) {
  if (is.null(bus_state) || !is.list(bus_state)) bus_state <- ts_selection_bus_init()
  ver <- suppressWarnings(as.integer(bus_state$version %||% 0L))[1L]
  if (is.na(ver)) ver <- 0L
  cver <- suppressWarnings(as.integer(consumer_version))[1L]
  if (is.na(cver)) cver <- 0L
  ids <- as.character(bus_state$ids %||% character(0))

  list(
    changed    = ver > cver,
    version    = ver,
    source     = bus_state$source %||% NULL,
    ids        = ids,
    n_selected = length(ids)
  )
}

#' Generate reproducible R code for the active analysis panel (BK-80 / BH-07).
#'
#' Produces a clean, self-contained R snippet matching the user's current plot
#' parameters so any panel can be reproduced offline in an R script or Quarto doc.
#'
#' @param panel_type Panel identifier (`"sc_dim"`, `"sc_feature"`, `"sc_violin"`,
#'   `"spatial_viz"`, `"sc_qc"`, `"cross_omics_score"`).
#' @param params Named list of panel parameters (`reduction`, `group_by`, `feature`,
#'   `palette`, `pt_size`, `score_name`, `genes`, `sample_col`, `max_mito`).
#' @param dataset_var Symbol name of the Seurat object in the user's R session.
#' @return Character scalar containing formatted R code.
ts_generate_panel_r_code <- function(panel_type,
                                     params = list(),
                                     dataset_var = "obj") {
  if (!is.character(panel_type) || length(panel_type) != 1L || !nzchar(panel_type)) {
    stop(errorCondition("panel_type doit être une chaîne non vide.", class = "panel_repro_error"))
  }
  qstr <- function(x, default) {
    val <- if (is.null(x) || length(x) == 0L || !nzchar(as.character(x)[1L])) default else as.character(x)[1L]
    sprintf('"%s"', gsub('"', '\\"', val, fixed = TRUE))
  }
  num_val <- function(x, default) {
    v <- suppressWarnings(as.numeric(x))[1L]
    if (is.na(v) || !is.finite(v)) default else v
  }

  header <- c(
    sprintf("# Biomentat — Code R reproductible (%s)", panel_type),
    "library(Seurat)",
    "library(ggplot2)",
    ""
  )

  body <- switch(panel_type,
    "sc_dim" = c(
      sprintf("p <- DimPlot(%s, reduction = %s, group.by = %s, pt.size = %s) +",
              dataset_var, qstr(params$reduction, "umap"), qstr(params$group_by, "seurat_clusters"),
              num_val(params$pt_size, 0.8)),
      "  theme_minimal(base_size = 12)",
      "print(p)"
    ),
    "sc_feature" = c(
      sprintf("p <- FeaturePlot(%s, features = %s, reduction = %s, pt.size = %s) +",
              dataset_var, qstr(params$feature, "CD3D"), qstr(params$reduction, "umap"),
              num_val(params$pt_size, 0.8)),
      "  scale_colour_viridis_c(option = \"viridis\") + theme_minimal(base_size = 12)",
      "print(p)"
    ),
    "sc_violin" = c(
      sprintf("p <- VlnPlot(%s, features = %s, group.by = %s, pt.size = 0) +",
              dataset_var, qstr(params$feature, "CD3D"), qstr(params$group_by, "seurat_clusters")),
      "  theme_minimal(base_size = 12)",
      "print(p)"
    ),
    "spatial_viz" = c(
      sprintf("p <- SpatialFeaturePlot(%s, features = %s, pt.size.factor = %s)",
              dataset_var, qstr(params$feature, "nCount_Spatial"), num_val(params$pt_size, 1.6)),
      "print(p)"
    ),
    "sc_qc" = c(
      sprintf('%s[["percent.mt"]] <- PercentageFeatureSet(%s, pattern = "^MT-")', dataset_var, dataset_var),
      sprintf("p <- VlnPlot(%s, features = c(\"nFeature_RNA\", \"nCount_RNA\", \"percent.mt\"), group.by = %s, ncol = 3)",
              dataset_var, qstr(params$sample_col, "orig.ident")),
      "print(p)"
    ),
    "cross_omics_score" = {
      genes_vec <- as.character(params$genes %||% c("CD3D", "CD8A"))
      genes_lit <- paste(sprintf('"%s"', gsub('"', '\\"', genes_vec, fixed = TRUE)), collapse = ", ")
      sname <- qstr(params$score_name, "CrossOmics_Sig")
      c(
        sprintf("sig_genes <- c(%s)", genes_lit),
        sprintf("%s <- AddModuleScore(%s, features = list(sig_genes), name = %s)", dataset_var, dataset_var, sname),
        sprintf("p <- FeaturePlot(%s, features = paste0(%s, \"1\")) + scale_colour_viridis_c()", dataset_var, sname),
        "print(p)"
      )
    },
    stop(errorCondition(sprintf("Type de panneau inconnu : '%s'.", panel_type), class = "panel_repro_error"))
  )

  paste(c(header, body), collapse = "\n")
}

#' Resolve shared or fixed color-scale limits across multiple views (BK-84).
#'
#' @param values_list List of numeric vectors (or a single numeric vector).
#' @param mode One of `"shared"`, `"independent"`, or `"fixed"`.
#' @param fixed_min Optional numeric lower bound when `mode == "fixed"`.
#' @param fixed_max Optional numeric upper bound when `mode == "fixed"`.
#' @param clip_quantiles Numeric length-2 quantile clipping range (default `c(0, 1)`).
#' @return Named list `(limits, mode, per_view)`.
ts_resolve_color_limits <- function(values_list,
                                    mode = c("shared", "independent", "fixed"),
                                    fixed_min = NA_real_,
                                    fixed_max = NA_real_,
                                    clip_quantiles = c(0, 1)) {
  mode <- match.arg(mode)
  if (!is.list(values_list)) values_list <- list(view1 = values_list)

  clean_vec <- function(v) {
    x <- suppressWarnings(as.numeric(v))
    x[is.finite(x)]
  }
  range_for <- function(x) {
    if (length(x) == 0L) return(c(0, 1))
    qs <- stats::quantile(x, probs = clip_quantiles, names = FALSE, na.rm = TRUE)
    if (!all(is.finite(qs)) || qs[1L] >= qs[2L]) {
      m <- mean(x)
      return(c(m - 0.5, m + 0.5))
    }
    as.numeric(qs)
  }

  per_view <- lapply(values_list, function(v) range_for(clean_vec(v)))

  if (identical(mode, "fixed")) {
    lo <- suppressWarnings(as.numeric(fixed_min))[1L]
    hi <- suppressWarnings(as.numeric(fixed_max))[1L]
    if (!is.finite(lo) || !is.finite(hi) || lo >= hi) {
      all_vals <- unlist(lapply(values_list, clean_vec), use.names = FALSE)
      lims <- range_for(all_vals)
    } else {
      lims <- c(lo, hi)
    }
    return(list(limits = lims, mode = mode, per_view = per_view))
  }

  if (identical(mode, "shared")) {
    all_vals <- unlist(lapply(values_list, clean_vec), use.names = FALSE)
    lims <- range_for(all_vals)
    return(list(limits = lims, mode = mode, per_view = per_view))
  }

  list(limits = NULL, mode = mode, per_view = per_view)
}

#' Parse a Plotly relayout event payload into normalized camera/viewport state (BK-84).
#'
#' @param relayout_data List returned by `plotly::event_data("plotly_relayout", ...)`.
#' @return Named list `(has_range, x_range, y_range, autorange, scene_camera)` or NULL.
ts_parse_plotly_relayout <- function(relayout_data) {
  if (is.null(relayout_data) || !is.list(relayout_data) || length(relayout_data) == 0L) {
    return(NULL)
  }
  x0 <- relayout_data[["xaxis.range[0]"]] %||% relayout_data[["xaxis.range"]][[1L]] %||% NULL
  x1 <- relayout_data[["xaxis.range[1]"]] %||% relayout_data[["xaxis.range"]][[2L]] %||% NULL
  y0 <- relayout_data[["yaxis.range[0]"]] %||% relayout_data[["yaxis.range"]][[1L]] %||% NULL
  y1 <- relayout_data[["yaxis.range[1]"]] %||% relayout_data[["yaxis.range"]][[2L]] %||% NULL

  x_range <- if (!is.null(x0) && !is.null(x1) && is.finite(as.numeric(x0)) && is.finite(as.numeric(x1))) {
    c(as.numeric(x0), as.numeric(x1))
  } else NULL
  y_range <- if (!is.null(y0) && !is.null(y1) && is.finite(as.numeric(y0)) && is.finite(as.numeric(y1))) {
    c(as.numeric(y0), as.numeric(y1))
  } else NULL

  autorange <- isTRUE(relayout_data[["xaxis.autorange"]]) || isTRUE(relayout_data[["yaxis.autorange"]])
  scene_cam <- relayout_data[["scene.camera"]] %||% NULL

  list(
    has_range    = !is.null(x_range) || !is.null(y_range) || autorange || !is.null(scene_cam),
    x_range      = x_range,
    y_range      = y_range,
    autorange    = autorange,
    scene_camera = scene_cam
  )
}

#' Initialize explicit multiview lock/sync state (BK-84).
#'
#' @return Named list with lock flags and versioned camera/color-limit payloads.
ts_multiview_sync_init <- function() {
  list(
    lock_camera      = FALSE,
    lock_selection   = TRUE,
    lock_color_scale = FALSE,
    camera_version   = 0L,
    camera_source    = NULL,
    camera_payload   = NULL,
    color_limits     = NULL
  )
}

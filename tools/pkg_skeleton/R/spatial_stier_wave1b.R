# =============================================================================
# tools/pkg_skeleton/R/spatial_stier_wave1b.R — Spatial S-Tier Wave 1B Helpers
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SP-06 (Vitessce):            coordinationSpace link controller
#   - SP-08 (SpatialData):         2D affine coordinate system switcher
#   - SP-09 (SpatialData / Napari): Typed 4-layer stack (images/labels/points/shapes)
#   - SP-10 (Xenium / SpatialX):   Tri-mode layout toggle (mixed/spatial/embedding)
#   - SP-13 (Napari / Xenium):     Cell-to-ROI convex hull polygon builder
#   - SP-14 (Publication Export):  Vector SVG export helper via grDevices::svg()
#
# Zero UI framework symbols. Zero new package dependencies (base R, stats,
# utils, grDevices, grid, ggplot2).
# =============================================================================

.sp_w1b_stop <- function(msg) {
  errorCondition(msg, class = "spatial_stier_wave1b_error")
}

.sp_w1b_check_coords <- function(coords, x_col = "x", y_col = "y") {
  if (!is.data.frame(coords) || nrow(coords) < 1L) {
    stop(.sp_w1b_stop("'coords' must be a data.frame with at least 1 row."))
  }
  if (!is.character(x_col) || length(x_col) != 1L || !nzchar(x_col) ||
      !is.character(y_col) || length(y_col) != 1L || !nzchar(y_col)) {
    stop(.sp_w1b_stop("'x_col' and 'y_col' must be single non-empty character strings."))
  }
  if (!all(c(x_col, y_col) %in% names(coords))) {
    stop(.sp_w1b_stop(sprintf("Columns '%s' and '%s' must exist in 'coords'.", x_col, y_col)))
  }
  if (!is.numeric(coords[[x_col]]) || !is.numeric(coords[[y_col]])) {
    stop(.sp_w1b_stop(sprintf("Coordinate columns '%s' and '%s' must be numeric.", x_col, y_col)))
  }
  coords
}

.sp_w1b_is_scalar_char <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
}

# =============================================================================
# SP-06: coordinationSpace Link Controller
# =============================================================================

#' Create a coordinationSpace link controller across spatial panels
#'
#' Initializes a logical link matrix controlling which coordination keys
#' (e.g. zoom, gene, selection, layer) are synchronized for each panel.
#'
#' @param panel_ids Non-empty character vector of unique panel identifiers.
#' @param linked_keys Non-empty character vector of unique coordination keys.
#' @return A list of class `c("ts_spatial_coord_space", "list")`.
ts_spatial_coord_space <- function(panel_ids,
                                   linked_keys = c("zoom", "gene", "selection", "layer")) {
  if (!is.character(panel_ids) || length(panel_ids) < 1L ||
      anyNA(panel_ids) || any(!nzchar(panel_ids))) {
    stop(.sp_w1b_stop("'panel_ids' must be a non-empty character vector with no NA/empty values."))
  }
  if (anyDuplicated(panel_ids) > 0L) {
    stop(.sp_w1b_stop("'panel_ids' must contain unique identifiers."))
  }
  if (!is.character(linked_keys) || length(linked_keys) < 1L ||
      anyNA(linked_keys) || any(!nzchar(linked_keys))) {
    stop(.sp_w1b_stop("'linked_keys' must be a non-empty character vector with no NA/empty values."))
  }
  if (anyDuplicated(linked_keys) > 0L) {
    stop(.sp_w1b_stop("'linked_keys' must contain unique key names."))
  }

  links <- matrix(
    TRUE,
    nrow = length(panel_ids),
    ncol = length(linked_keys),
    dimnames = list(panel_ids, linked_keys)
  )
  values <- stats::setNames(vector("list", length(linked_keys)), linked_keys)

  structure(
    list(
      panel_ids = panel_ids,
      linked_keys = linked_keys,
      links = links,
      values = values
    ),
    class = c("ts_spatial_coord_space", "list")
  )
}

#' Toggle a panel's link status for a coordination key
#'
#' @param space Object created by `ts_spatial_coord_space()`.
#' @param panel_id Single character panel identifier present in `space`.
#' @param key Single character coordination key present in `space`.
#' @param linked Single logical indicating whether the panel is linked.
#' @return Updated `ts_spatial_coord_space` object.
ts_spatial_toggle_link <- function(space, panel_id, key, linked = TRUE) {
  if (!inherits(space, "ts_spatial_coord_space") || !is.matrix(space$links)) {
    stop(.sp_w1b_stop("'space' must be created by ts_spatial_coord_space()."))
  }
  if (!.sp_w1b_is_scalar_char(panel_id) || !(panel_id %in% space$panel_ids)) {
    stop(.sp_w1b_stop(sprintf("Unknown panel_id '%s'.", as.character(panel_id))))
  }
  if (!.sp_w1b_is_scalar_char(key) || !(key %in% space$linked_keys)) {
    stop(.sp_w1b_stop(sprintf("Unknown coordination key '%s'.", as.character(key))))
  }
  if (!is.logical(linked) || length(linked) != 1L || is.na(linked)) {
    stop(.sp_w1b_stop("'linked' must be a single non-NA logical value."))
  }

  space$links[panel_id, key] <- linked
  space
}

# =============================================================================
# SP-08: 2D Affine Coordinate System Switcher
# =============================================================================

.sp_w1b_validate_affine_mat <- function(mat, sys_name) {
  if (!is.matrix(mat) || !is.numeric(mat) || !identical(dim(mat), c(3L, 3L))) {
    stop(.sp_w1b_stop(sprintf(
      "Transform matrix for system '%s' must be a 3x3 numeric matrix.", sys_name
    )))
  }
  if (any(!is.finite(mat))) {
    stop(.sp_w1b_stop(sprintf(
      "Transform matrix for system '%s' must contain only finite values.", sys_name
    )))
  }
  mat
}

.sp_w1b_to_affine_matrix <- function(spec, sys_name) {
  if (is.matrix(spec)) {
    return(.sp_w1b_validate_affine_mat(spec, sys_name))
  }
  if (!is.list(spec)) {
    stop(.sp_w1b_stop(sprintf(
      "Transform for system '%s' must be a 3x3 matrix or parameter list.", sys_name
    )))
  }
  if (!is.null(spec$matrix)) {
    return(.sp_w1b_validate_affine_mat(spec$matrix, sys_name))
  }

  get_num <- function(field, default) {
    val <- spec[[field]]
    if (is.null(val)) return(default)
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) {
      stop(.sp_w1b_stop(sprintf(
        "Parameter '%s' for system '%s' must be a single finite numeric value.",
        field, sys_name
      )))
    }
    as.numeric(val)
  }

  sx <- get_num("scale_x", 1.0)
  sy <- get_num("scale_y", 1.0)
  rot <- get_num("rotation", 0.0)
  shx <- get_num("shear_x", 0.0)
  shy <- get_num("shear_y", 0.0)
  tx <- get_num("tx", 0.0)
  ty <- get_num("ty", 0.0)

  mat_s <- matrix(c(sx, 0, 0, 0, sy, 0, 0, 0, 1), nrow = 3L, ncol = 3L)
  mat_sh <- matrix(c(1, shy, 0, shx, 1, 0, 0, 0, 1), nrow = 3L, ncol = 3L)
  c_r <- cos(rot)
  s_r <- sin(rot)
  mat_r <- matrix(c(c_r, s_r, 0, -s_r, c_r, 0, 0, 0, 1), nrow = 3L, ncol = 3L)
  mat_t <- matrix(c(1, 0, 0, 0, 1, 0, tx, ty, 1), nrow = 3L, ncol = 3L)

  mat_t %*% mat_r %*% mat_sh %*% mat_s
}

#' Build a registry of named 2D affine coordinate system transforms
#'
#' Each element in `transforms` may be either a 3x3 numeric homogeneous affine
#' matrix or a list containing any subset of `scale_x`, `scale_y`, `rotation`
#' (radians), `shear_x`, `shear_y`, `tx`, `ty` (or a `matrix` entry).
#'
#' @param transforms Non-empty named list of affine transform specifications.
#' @return A list of class `c("ts_spatial_coordsys_registry", "list")`.
ts_spatial_coordsys_registry <- function(transforms) {
  if (!is.list(transforms) || length(transforms) < 1L) {
    stop(.sp_w1b_stop("'transforms' must be a non-empty named list."))
  }
  nms <- names(transforms)
  if (is.null(nms) || anyNA(nms) || any(!nzchar(nms))) {
    stop(.sp_w1b_stop("All elements of 'transforms' must have non-empty names."))
  }
  if (anyDuplicated(nms) > 0L) {
    stop(.sp_w1b_stop("Coordinate system names in 'transforms' must be unique."))
  }

  norm <- stats::setNames(vector("list", length(nms)), nms)
  for (nm in nms) {
    norm[[nm]] <- .sp_w1b_to_affine_matrix(transforms[[nm]], nm)
  }

  structure(
    list(
      systems = nms,
      transforms = norm
    ),
    class = c("ts_spatial_coordsys_registry", "list")
  )
}

#' Apply a registered 2D affine coordinate system transform to coordinates
#'
#' @param coords Data frame containing numeric coordinate columns.
#' @param registry Object created by `ts_spatial_coordsys_registry()`.
#' @param target_sys Single character name of the target coordinate system.
#' @param x_col Name of the x coordinate column (default `"x"`).
#' @param y_col Name of the y coordinate column (default `"y"`).
#' @return Copy of `coords` with transformed coordinates and attribute `ts_coordsys`.
ts_spatial_apply_coordsys <- function(coords,
                                      registry,
                                      target_sys,
                                      x_col = "x",
                                      y_col = "y") {
  .sp_w1b_check_coords(coords, x_col = x_col, y_col = y_col)
  if (!inherits(registry, "ts_spatial_coordsys_registry") || !is.list(registry$transforms)) {
    stop(.sp_w1b_stop("'registry' must be created by ts_spatial_coordsys_registry()."))
  }
  if (!.sp_w1b_is_scalar_char(target_sys) || !(target_sys %in% registry$systems)) {
    stop(.sp_w1b_stop(sprintf("Unknown target coordinate system '%s'.", as.character(target_sys))))
  }

  mat <- registry$transforms[[target_sys]]
  pts <- rbind(as.numeric(coords[[x_col]]), as.numeric(coords[[y_col]]), 1.0)
  res <- mat %*% pts
  w <- res[3L, ]
  if (any(!is.na(w) & w == 0)) {
    stop(.sp_w1b_stop("Degenerate transform produced zero homogeneous weight."))
  }

  out <- coords
  out[[x_col]] <- as.numeric(res[1L, ] / w)
  out[[y_col]] <- as.numeric(res[2L, ] / w)
  attr(out, "ts_coordsys") <- target_sys
  out
}

# =============================================================================
# SP-09: Typed 4-Layer Stack
# =============================================================================

#' Create a typed 4-layer spatial stack
#'
#' Organizes spatial visual elements into the four canonical SpatialData-style
#' layer slots: `images`, `labels`, `points`, and `shapes`.
#'
#' @param images List representing image layers.
#' @param labels List representing label/segmentation mask layers.
#' @param points List representing point/transcript layers.
#' @param shapes List representing polygon/ROI shape layers.
#' @return A list of class `c("ts_spatial_layer_stack", "list")`.
ts_spatial_layer_stack <- function(images = list(),
                                   labels = list(),
                                   points = list(),
                                   shapes = list()) {
  inputs <- list(images = images, labels = labels, points = points, shapes = shapes)
  for (nm in names(inputs)) {
    if (!is.list(inputs[[nm]])) {
      stop(.sp_w1b_stop(sprintf("Layer '%s' must be a list.", nm)))
    }
  }

  layer_names <- names(inputs)
  layers <- stats::setNames(vector("list", length(layer_names)), layer_names)
  for (i in seq_along(layer_names)) {
    nm <- layer_names[i]
    layers[[nm]] <- list(
      name = nm,
      type = nm,
      data = inputs[[nm]],
      visible = TRUE,
      opacity = 1.0,
      order = as.integer(i)
    )
  }

  structure(
    list(
      layers = layers,
      order = layer_names
    ),
    class = c("ts_spatial_layer_stack", "list")
  )
}

#' Update visibility, opacity, or z-order of a layer in a 4-layer stack
#'
#' @param stack Object created by `ts_spatial_layer_stack()`.
#' @param name Layer name (`"images"`, `"labels"`, `"points"`, or `"shapes"`).
#' @param visible Optional single logical visibility flag.
#' @param opacity Optional single numeric opacity in `[0, 1]`.
#' @param order Optional single finite numeric z-order value.
#' @return Updated `ts_spatial_layer_stack` object with recalculated `order`.
ts_spatial_layer_update <- function(stack,
                                    name,
                                    visible = NULL,
                                    opacity = NULL,
                                    order = NULL) {
  if (!inherits(stack, "ts_spatial_layer_stack") || !is.list(stack$layers)) {
    stop(.sp_w1b_stop("'stack' must be created by ts_spatial_layer_stack()."))
  }
  if (!.sp_w1b_is_scalar_char(name) || !(name %in% names(stack$layers))) {
    stop(.sp_w1b_stop(sprintf("Unknown layer name '%s'.", as.character(name))))
  }

  if (!is.null(visible)) {
    if (!is.logical(visible) || length(visible) != 1L || is.na(visible)) {
      stop(.sp_w1b_stop("'visible' must be a single non-NA logical value."))
    }
    stack$layers[[name]]$visible <- visible
  }

  if (!is.null(opacity)) {
    if (!is.numeric(opacity) || length(opacity) != 1L || !is.finite(opacity) ||
        opacity < 0 || opacity > 1) {
      stop(.sp_w1b_stop("'opacity' must be a single numeric value in [0, 1]."))
    }
    stack$layers[[name]]$opacity <- as.numeric(opacity)
  }

  if (!is.null(order)) {
    if (!is.numeric(order) || length(order) != 1L || !is.finite(order)) {
      stop(.sp_w1b_stop("'order' must be a single finite numeric value."))
    }
    stack$layers[[name]]$order <- as.integer(order)
  }

  layer_names <- names(stack$layers)
  ord_vals <- vapply(layer_names, function(nm) as.numeric(stack$layers[[nm]]$order), numeric(1))
  stack$order <- layer_names[order(ord_vals, seq_along(layer_names))]
  stack
}

# =============================================================================
# SP-10: Tri-Mode Layout Toggle
# =============================================================================

#' Compute normalized layout flags for mixed / spatial / embedding modes
#'
#' @param mode One of `"mixed"`, `"spatial"`, or `"embedding"`.
#' @return A list of class `c("ts_spatial_trimode_state", "list")`.
ts_spatial_trimode_state <- function(mode = c("mixed", "spatial", "embedding")) {
  if (missing(mode)) {
    chosen <- "mixed"
  } else {
    valid <- c("mixed", "spatial", "embedding")
    if (!.sp_w1b_is_scalar_char(mode) || !(mode %in% valid)) {
      stop(.sp_w1b_stop("'mode' must be one of 'mixed', 'spatial', or 'embedding'."))
    }
    chosen <- mode
  }

  show_spatial <- chosen %in% c("mixed", "spatial")
  show_embedding <- chosen %in% c("mixed", "embedding")
  spatial_width <- if (chosen == "mixed") 0.5 else if (chosen == "spatial") 1.0 else 0.0
  embedding_width <- if (chosen == "mixed") 0.5 else if (chosen == "embedding") 1.0 else 0.0

  structure(
    list(
      mode = chosen,
      show_spatial = show_spatial,
      show_embedding = show_embedding,
      spatial_width = spatial_width,
      embedding_width = embedding_width,
      split_layout = identical(chosen, "mixed"),
      primary_panel = if (chosen == "embedding") "embedding" else "spatial"
    ),
    class = c("ts_spatial_trimode_state", "list")
  )
}

# =============================================================================
# SP-13: Cell-to-ROI Convex Hull
# =============================================================================

#' Convert grouped spatial cells into ROI convex hull polygons
#'
#' Uses `grDevices::chull()` to compute the convex hull of each metadata group.
#' Groups with fewer than 3 finite points are skipped.
#'
#' @param coords Data frame with coordinate and group columns.
#' @param group_col Column name containing metadata group identifiers.
#' @param x_col Name of the x coordinate column (default `"x"`).
#' @param y_col Name of the y coordinate column (default `"y"`).
#' @return Data frame with columns `roi_id`, `group`, `vertex_id`, `x`, `y`, `n_cells`.
ts_spatial_group_to_roi_polygons <- function(coords,
                                             group_col,
                                             x_col = "x",
                                             y_col = "y") {
  .sp_w1b_check_coords(coords, x_col = x_col, y_col = y_col)
  if (!.sp_w1b_is_scalar_char(group_col) || !(group_col %in% names(coords))) {
    stop(.sp_w1b_stop(sprintf("Column '%s' must exist in 'coords'.", as.character(group_col))))
  }

  empty_df <- data.frame(
    roi_id = character(0),
    group = character(0),
    vertex_id = integer(0),
    x = numeric(0),
    y = numeric(0),
    n_cells = integer(0),
    stringsAsFactors = FALSE
  )

  gx_all <- as.numeric(coords[[x_col]])
  gy_all <- as.numeric(coords[[y_col]])
  grp_all <- as.character(coords[[group_col]])
  keep <- is.finite(gx_all) & is.finite(gy_all) & !is.na(grp_all)
  if (!any(keep)) {
    return(empty_df)
  }

  gx_all <- gx_all[keep]
  gy_all <- gy_all[keep]
  grp_all <- grp_all[keep]
  uniq_groups <- unique(grp_all)

  parts <- list()
  for (g in uniq_groups) {
    idx <- which(grp_all == g)
    if (length(idx) < 3L) {
      next
    }
    xs <- gx_all[idx]
    ys <- gy_all[idx]
    hull_idx <- grDevices::chull(xs, ys)
    if (length(hull_idx) < 3L) {
      next
    }
    parts[[length(parts) + 1L]] <- data.frame(
      roi_id = rep(paste0("ROI_", g), length(hull_idx)),
      group = rep(g, length(hull_idx)),
      vertex_id = seq_along(hull_idx),
      x = xs[hull_idx],
      y = ys[hull_idx],
      n_cells = rep(as.integer(length(idx)), length(hull_idx)),
      stringsAsFactors = FALSE
    )
  }

  if (length(parts) == 0L) {
    return(empty_df)
  }
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

# =============================================================================
# SP-14: Vector SVG Export Helper
# =============================================================================

#' Export a ggplot2 or grid grob object to vector SVG via grDevices::svg()
#'
#' Does not require `svglite`. Automatically creates missing parent directories.
#'
#' @param plot_obj A `ggplot` object or `grid` grob.
#' @param path Output SVG file path.
#' @param width Plot width in inches (default `8`).
#' @param height Plot height in inches (default `6`).
#' @return Invisibly, a metadata list with `path`, `width`, `height`,
#'   `size_bytes`, and `device`.
ts_spatial_export_svg <- function(plot_obj, path, width = 8, height = 6) {
  is_gg <- inherits(plot_obj, "ggplot")
  is_grob <- grid::is.grob(plot_obj)
  if (!is_gg && !is_grob) {
    stop(.sp_w1b_stop("'plot_obj' must be a ggplot object or a grid grob."))
  }
  if (!.sp_w1b_is_scalar_char(path)) {
    stop(.sp_w1b_stop("'path' must be a single non-empty character string."))
  }
  if (!is.numeric(width) || length(width) != 1L || !is.finite(width) || width <= 0) {
    stop(.sp_w1b_stop("'width' must be a single positive finite numeric value."))
  }
  if (!is.numeric(height) || length(height) != 1L || !is.finite(height) || height <= 0) {
    stop(.sp_w1b_stop("'height' must be a single positive finite numeric value."))
  }

  parent_dir <- dirname(path)
  if (!dir.exists(parent_dir)) {
    dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  }

  grDevices::svg(filename = path, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  if (is_gg) {
    print(plot_obj)
  } else {
    grid::grid.draw(plot_obj)
  }
  grDevices::dev.off()
  on.exit(NULL, add = FALSE)

  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size <= 0) {
    stop(.sp_w1b_stop(sprintf("Failed to write non-empty SVG file to '%s'.", path)))
  }

  invisible(list(
    path = normalizePath(path, winslash = "/", mustWork = FALSE),
    width = as.numeric(width),
    height = as.numeric(height),
    size_bytes = as.numeric(file.info(path)$size),
    device = "grDevices::svg"
  ))
}

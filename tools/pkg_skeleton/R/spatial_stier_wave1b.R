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

# =============================================================================
# A-SP-05 (TissUUmaps 3): GeoJSON Region Annotations I/O & Spot Assignment
# =============================================================================

.sp_w1b_confine_path <- function(path, allowed_roots = NULL) {
  if (!.sp_w1b_is_scalar_char(path) || grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path)) {
    stop(.sp_w1b_stop("Invalid path or forbidden '..' traversal segment."))
  }
  p <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    rts <- vapply(as.character(allowed_roots), function(r) sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE)), character(1L))
    cmp <- if (identical(.Platform$OS.type, "windows")) tolower else identity
    if (!any(vapply(cmp(rts), function(r) nzchar(r) && (identical(cmp(p), r) || startsWith(cmp(p), paste0(r, "/"))), logical(1L)))) {
      stop(.sp_w1b_stop("Path escapes allowed_roots confinement."))
    }
  }
  p
}

.sp_w1b_point_in_poly <- function(px, py, poly_x, poly_y) {
  n_v <- length(poly_x)
  if (n_v < 3L) return(rep(FALSE, length(px)))
  inside <- rep(FALSE, length(px))
  j <- n_v
  for (i in seq_len(n_v)) {
    xi <- poly_x[i]; yi <- poly_y[i]
    xj <- poly_x[j]; yj <- poly_y[j]
    # Include exact vertices cleanly
    on_v <- (abs(px - xi) < 1e-9 & abs(py - yi) < 1e-9)
    cross <- ((yi > py) != (yj > py)) & (px < (xj - xi) * (py - yi) / ((yj - yi) + 1e-15) + xi)
    inside <- ifelse(on_v, TRUE, ifelse(cross, !inside, inside))
    j <- i
  }
  inside
}

#' Export spatial ROI polygons to RFC 7946 GeoJSON FeatureCollection (A-SP-05)
#'
#' Compatible with `ts_spatial_group_to_roi_polygons()` output and TissUUmaps 3 /
#' QuPath polygon region annotations. Closes polygon rings automatically and
#' enforces path confinement when writing to disk.
#'
#' @param polygons_df Data frame with columns `roi_id`, `x`, `y` (optional `group`, `vertex_id`, `n_cells`).
#' @param path Optional destination `.geojson` file path (returns JSON string either way).
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @param crs_name Optional metadata coordinate-space tag stored under `properties`.
#' @return Character scalar GeoJSON string (invisibly when `path` is written).
ts_spatial_roi_to_geojson <- function(polygons_df,
                                      path = NULL,
                                      allowed_roots = NULL,
                                      crs_name = "biomentat-pixel-coords") {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(.sp_w1b_stop("jsonlite package is required for ts_spatial_roi_to_geojson()."))
  }
  if (!is.data.frame(polygons_df) || !all(c("roi_id", "x", "y") %in% colnames(polygons_df))) {
    stop(.sp_w1b_stop("'polygons_df' must be a data.frame with columns 'roi_id', 'x', 'y'."))
  }

  features <- list()
  uniq_rois <- unique(as.character(polygons_df$roi_id))
  uniq_rois <- uniq_rois[!is.na(uniq_rois) & nzchar(trimws(uniq_rois))]
  for (rid in uniq_rois) {
    sub_df <- polygons_df[as.character(polygons_df$roi_id) == rid, , drop = FALSE]
    if ("vertex_id" %in% colnames(sub_df)) {
      sub_df <- sub_df[order(sub_df$vertex_id), , drop = FALSE]
    }
    xs <- as.numeric(sub_df$x)
    ys <- as.numeric(sub_df$y)
    ok <- is.finite(xs) & is.finite(ys)
    xs <- xs[ok]; ys <- ys[ok]
    if (length(xs) < 3L) next

    # Ensure GeoJSON ring closure (first vertex == last vertex)
    if (xs[1L] != xs[length(xs)] || ys[1L] != ys[length(ys)]) {
      xs <- c(xs, xs[1L])
      ys <- c(ys, ys[1L])
    }
    ring <- lapply(seq_along(xs), function(k) c(xs[k], ys[k]))
    grp_val <- if ("group" %in% colnames(sub_df)) as.character(sub_df$group[1L]) else rid
    nc_val <- if ("n_cells" %in% colnames(sub_df)) as.integer(sub_df$n_cells[1L]) else NA_integer_

    props <- list(
      roi_id = rid,
      name = rid,
      group = grp_val,
      crs_space = as.character(crs_name)[1L]
    )
    if (!is.na(nc_val)) props$n_cells <- nc_val

    features[[length(features) + 1L]] <- list(
      type = "Feature",
      properties = props,
      geometry = list(
        type = "Polygon",
        coordinates = list(ring)
      )
    )
  }

  fc <- list(
    type = "FeatureCollection",
    name = "biomentat_spatial_rois",
    features = features
  )
  json_txt <- as.character(jsonlite::toJSON(fc, auto_unbox = TRUE, pretty = TRUE, digits = 6))

  if (!is.null(path)) {
    dest <- .sp_w1b_confine_path(path, allowed_roots = allowed_roots)
    parent_dir <- dirname(dest)
    if (!dir.exists(parent_dir)) dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
    writeBin(charToRaw(paste0(json_txt, "\n")), dest)
    return(invisible(json_txt))
  }
  json_txt
}

#' Import spatial ROI polygons from a GeoJSON file or JSON string (A-SP-05)
#'
#' Validates RFC 7946 `FeatureCollection` / `Feature` structure (`Polygon` and
#' `MultiPolygon`), enforces `max_bytes` size limit and strict path confinement,
#' and sanitizes region names against HTML/control-character injection.
#'
#' @param input Confined `.geojson`/`.json` file path OR raw GeoJSON JSON string.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @param max_bytes Maximum allowed GeoJSON payload size in bytes (default `5 MB`).
#' @return Data frame with columns `roi_id`, `group`, `vertex_id`, `x`, `y`.
ts_spatial_geojson_to_roi <- function(input,
                                      allowed_roots = NULL,
                                      max_bytes = 5 * 1024 * 1024) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(.sp_w1b_stop("jsonlite package is required for ts_spatial_geojson_to_roi()."))
  }
  if (!.sp_w1b_is_scalar_char(input)) {
    stop(.sp_w1b_stop("'input' must be a single non-empty GeoJSON string or file path."))
  }
  raw_txt <- trimws(input)
  is_json_literal <- startsWith(raw_txt, "{")
  if (!is_json_literal) {
    src <- .sp_w1b_confine_path(input, allowed_roots = allowed_roots)
    if (!file.exists(src)) {
      stop(.sp_w1b_stop(sprintf("GeoJSON file not found: %s", src)))
    }
    fsize <- file.info(src)$size
    if (!is.na(fsize) && fsize > max_bytes) {
      stop(.sp_w1b_stop(sprintf("GeoJSON file exceeds max_bytes limit (%d bytes).", as.integer(max_bytes))))
    }
    raw_txt <- paste(readLines(src, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  } else if (nchar(raw_txt, type = "bytes") > max_bytes) {
    stop(.sp_w1b_stop(sprintf("GeoJSON string exceeds max_bytes limit (%d bytes).", as.integer(max_bytes))))
  }

  obj <- tryCatch(
    jsonlite::fromJSON(raw_txt, simplifyVector = FALSE),
    error = function(e) stop(.sp_w1b_stop(sprintf("Invalid GeoJSON JSON: %s", conditionMessage(e))))
  )
  if (!is.list(obj) || is.null(obj$type)) {
    stop(.sp_w1b_stop("GeoJSON root must be an object with a 'type' field."))
  }
  feats <- if (identical(obj$type, "FeatureCollection") && is.list(obj$features)) {
    obj$features
  } else if (identical(obj$type, "Feature")) {
    list(obj)
  } else {
    stop(.sp_w1b_stop(sprintf("Unsupported GeoJSON type '%s' (expected FeatureCollection or Feature).", obj$type)))
  }

  parts <- list()
  for (i in seq_along(feats)) {
    ft <- feats[[i]]
    if (!is.list(ft) || !is.list(ft$geometry) || is.null(ft$geometry$type)) next
    gtype <- as.character(ft$geometry$type)[1L]
    coords_raw <- ft$geometry$coordinates
    if (!is.list(coords_raw) || length(coords_raw) < 1L) next

    props <- if (is.list(ft$properties)) ft$properties else list()
    cand_id <- if (!is.null(props$roi_id)) props$roi_id else if (!is.null(props$name)) props$name else if (!is.null(props$id)) props$id else sprintf("GeoJSON_ROI_%d", i)
    raw_id <- as.character(cand_id)[1L]
    cand_grp <- if (!is.null(props$group)) props$group else if (is.list(props$classification) && !is.null(props$classification$name)) props$classification$name else if (!is.null(props$name)) props$name else raw_id
    raw_grp <- as.character(cand_grp)[1L]
    safe_id <- trimws(gsub("[<>\"'`[:cntrl:]]+", "", raw_id))
    safe_grp <- trimws(gsub("[<>\"'`[:cntrl:]]+", "", raw_grp))
    if (!nzchar(safe_id)) safe_id <- sprintf("GeoJSON_ROI_%d", i)
    if (!nzchar(safe_grp)) safe_grp <- safe_id

    rings <- if (identical(gtype, "Polygon")) {
      list(coords_raw[[1L]])
    } else if (identical(gtype, "MultiPolygon")) {
      lapply(coords_raw, function(poly) if (is.list(poly) && length(poly) >= 1L) poly[[1L]] else NULL)
    } else {
      list()
    }

    for (r_idx in seq_along(rings)) {
      ring <- rings[[r_idx]]
      if (!is.list(ring) || length(ring) < 3L) next
      xs <- vapply(ring, function(pt) if (is.list(pt) && length(pt) >= 2L) suppressWarnings(as.numeric(pt[[1L]])) else NA_real_, numeric(1L))
      ys <- vapply(ring, function(pt) if (is.list(pt) && length(pt) >= 2L) suppressWarnings(as.numeric(pt[[2L]])) else NA_real_, numeric(1L))
      ok <- is.finite(xs) & is.finite(ys)
      xs <- xs[ok]; ys <- ys[ok]
      # Drop closing duplicate vertex for clean vertex_id table
      if (length(xs) >= 4L && xs[1L] == xs[length(xs)] && ys[1L] == ys[length(ys)]) {
        xs <- xs[-length(xs)]
        ys <- ys[-length(ys)]
      }
      if (length(xs) < 3L) next
      rid_use <- if (length(rings) > 1L) sprintf("%s_%d", safe_id, r_idx) else safe_id
      parts[[length(parts) + 1L]] <- data.frame(
        roi_id = rep(rid_use, length(xs)),
        group = rep(safe_grp, length(xs)),
        vertex_id = seq_along(xs),
        x = xs,
        y = ys,
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(parts) == 0L) {
    return(data.frame(roi_id = character(0), group = character(0),
                      vertex_id = integer(0), x = numeric(0), y = numeric(0),
                      stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

#' Assign spatial spots to imported GeoJSON ROI polygons via pure-R ray casting (A-SP-05)
#'
#' @param coords Data frame with `id`, `x_col`, `y_col`.
#' @param polygons_df Output of `ts_spatial_geojson_to_roi()` or `ts_spatial_group_to_roi_polygons()`.
#' @param x_col,y_col Coordinate column names in `coords` (default `"x"`, `"y"`).
#' @return List with `assignments` (`id`, `roi_id`, `group`), `matched_ids`, and `summary`.
ts_spatial_points_in_roi_geojson <- function(coords,
                                             polygons_df,
                                             x_col = "x",
                                             y_col = "y") {
  .sp_w1b_check_coords(coords, x_col = x_col, y_col = y_col)
  if (!("id" %in% colnames(coords))) {
    stop(.sp_w1b_stop("'coords' must include an 'id' column."))
  }
  if (!is.data.frame(polygons_df) || !all(c("roi_id", "x", "y") %in% colnames(polygons_df))) {
    stop(.sp_w1b_stop("'polygons_df' must be a data.frame with 'roi_id', 'x', 'y'."))
  }

  ids <- as.character(coords$id)
  px <- as.numeric(coords[[x_col]])
  py <- as.numeric(coords[[y_col]])
  fin <- is.finite(px) & is.finite(py)

  uniq_rois <- unique(as.character(polygons_df$roi_id))
  assign_parts <- list()
  sum_parts <- list()

  for (rid in uniq_rois) {
    sub_p <- polygons_df[as.character(polygons_df$roi_id) == rid, , drop = FALSE]
    if ("vertex_id" %in% colnames(sub_p)) sub_p <- sub_p[order(sub_p$vertex_id), , drop = FALSE]
    grp <- if ("group" %in% colnames(sub_p)) as.character(sub_p$group[1L]) else rid
    hit <- rep(FALSE, length(ids))
    if (any(fin)) {
      hit[fin] <- .sp_w1b_point_in_poly(px[fin], py[fin], as.numeric(sub_p$x), as.numeric(sub_p$y))
    }
    n_hit <- sum(hit)
    sum_parts[[length(sum_parts) + 1L]] <- data.frame(
      roi_id = rid, group = grp, n_spots = as.integer(n_hit), stringsAsFactors = FALSE
    )
    if (n_hit > 0L) {
      assign_parts[[length(assign_parts) + 1L]] <- data.frame(
        id = ids[hit], roi_id = rep(rid, n_hit), group = rep(grp, n_hit), stringsAsFactors = FALSE
      )
    }
  }

  assignments <- if (length(assign_parts) > 0L) do.call(rbind, assign_parts) else {
    data.frame(id = character(0), roi_id = character(0), group = character(0), stringsAsFactors = FALSE)
  }
  summary_df <- if (length(sum_parts) > 0L) do.call(rbind, sum_parts) else {
    data.frame(roi_id = character(0), group = character(0), n_spots = integer(0), stringsAsFactors = FALSE)
  }
  rownames(assignments) <- NULL
  rownames(summary_df) <- NULL

  list(
    assignments = assignments,
    matched_ids = unique(assignments$id),
    summary = summary_df
  )
}

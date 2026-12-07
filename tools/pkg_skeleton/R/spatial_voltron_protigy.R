# =============================================================================
# tools/pkg_skeleton/R/spatial_voltron_protigy.R
# VoltRon-style Spatial Slice Registration + ProTIGY v2 Multi-Layer Omics Stack
# =============================================================================
# Pure R functions (zero Shiny dependency) for:
#   1. VoltRon: 2D affine (n >= 3 landmarks) or rigid Procrustes (n == 2)
#      landmark-based spatial registration between two tissue slices.
#   2. ProTIGY v2: multi-layer spatial/omics stack (RNA, protein/ADT,
#      morphology, metadata) with cell/spot alignment and cross-layer
#      feature correlation.
# =============================================================================

#' Estimate 2D affine (or rigid Procrustes for n=2) transformation matrix
#'
#' Computes a 3x3 homogeneous transformation matrix mapping `src_pts` (query)
#' onto `dst_pts` (reference). Requires >= 2 non-collinear landmark pairs;
#' uses exact least-squares affine fit when >= 3 landmarks are provided, or
#' similarity Procrustes (rotation + uniform scale + translation) when 2 pairs
#' are provided.
#'
#' @param src_pts data.frame or numeric matrix (N x 2) of query landmarks (x, y).
#' @param dst_pts data.frame or numeric matrix (N x 2) of reference landmarks (x, y).
#' @return list(affine_matrix, method, n_landmarks, rmse, residuals, fitted_pts)
ts_spatial_estimate_affine <- function(src_pts, dst_pts) {
  src <- as.matrix(src_pts[, 1:2, drop = FALSE])
  dst <- as.matrix(dst_pts[, 1:2, drop = FALSE])
  storage.mode(src) <- "double"
  storage.mode(dst) <- "double"

  if (nrow(src) != nrow(dst) || nrow(src) < 2L) {
    stop("Au moins 2 paires de points de repere (landmarks) sont requises.")
  }
  if (any(!is.finite(src)) || any(!is.finite(dst))) {
    stop("Les coordonnees des points de repere doivent etre finies.")
  }

  n <- nrow(src)
  if (n >= 3L) {
    X <- cbind(src[, 1L], src[, 2L], 1.0)
    # Check rank to avoid singular collinear landmarks
    if (qr(X)$rank < 3L) {
      stop("Les 3+ points de repere source sont colineaires ; choisissez des points non alignes.")
    }
    coef_x <- qr.solve(X, dst[, 1L])
    coef_y <- qr.solve(X, dst[, 2L])
    M <- rbind(
      as.numeric(coef_x),
      as.numeric(coef_y),
      c(0, 0, 1)
    )
    method <- "affine_ls"
  } else {
    # 2-point similarity Procrustes (rotation + uniform scale + translation)
    c_src <- colMeans(src)
    c_dst <- colMeans(dst)
    s0 <- sweep(src, 2L, c_src, "-")
    d0 <- sweep(dst, 2L, c_dst, "-")
    norm_s <- sqrt(sum(s0^2))
    norm_d <- sqrt(sum(d0^2))
    if (norm_s < 1e-12) {
      stop("Les points de repere source sont confondus.")
    }
    scale_f <- norm_d / norm_s
    H <- crossprod(s0, d0)
    sv <- svd(H)
    R <- sv$v %*% t(sv$u)
    if (det(R) < 0) {
      sv$v[, 2L] <- -sv$v[, 2L]
      R <- sv$v %*% t(sv$u)
    }
    A <- scale_f * R
    t_vec <- c_dst - as.numeric(A %*% c_src)
    M <- rbind(
      c(A[1L, 1L], A[1L, 2L], t_vec[1L]),
      c(A[2L, 1L], A[2L, 2L], t_vec[2L]),
      c(0, 0, 1)
    )
    method <- "similarity_procrustes"
  }

  dimnames(M) <- list(c("x_out", "y_out", "h"), c("x_in", "y_in", "1"))
  homog <- cbind(src, 1.0)
  fitted <- t(M %*% t(homog))[, 1:2, drop = FALSE]
  res_vec <- sqrt(rowSums((fitted - dst)^2))
  rmse <- sqrt(mean(res_vec^2))

  list(
    affine_matrix = M,
    method = method,
    n_landmarks = n,
    rmse = round(rmse, 6),
    residuals = round(res_vec, 6),
    fitted_pts = data.frame(x = fitted[, 1L], y = fitted[, 2L])
  )
}

#' Apply a 3x3 affine transformation matrix to a coordinates data.frame
#'
#' @param coords_df data.frame containing spatial coordinates.
#' @param affine_mat 3x3 numeric matrix returned by `ts_spatial_estimate_affine()`.
#' @param x_col Name of X coordinate column (default `"x"`).
#' @param y_col Name of Y coordinate column (default `"y"`).
#' @return `coords_df` with added `x_reg` and `y_reg` columns.
ts_spatial_apply_affine <- function(coords_df, affine_mat, x_col = "x", y_col = "y") {
  if (!is.data.frame(coords_df) || !all(c(x_col, y_col) %in% colnames(coords_df))) {
    stop("coords_df doit contenir les colonnes x_col et y_col.")
  }
  M <- as.matrix(affine_mat)
  if (!all(dim(M) == c(3L, 3L))) {
    stop("affine_mat doit etre une matrice 3x3.")
  }
  xy <- cbind(as.numeric(coords_df[[x_col]]), as.numeric(coords_df[[y_col]]), 1.0)
  out <- t(M %*% t(xy))
  res <- coords_df
  res$x_reg <- as.numeric(out[, 1L])
  res$y_reg <- as.numeric(out[, 2L])
  res
}

#' End-to-end VoltRon-style registration between reference and query slices
#'
#' @param ref_coords data.frame with `x`, `y` (and optional `id`) for reference slice.
#' @param query_coords data.frame with `x`, `y` (and optional `id`) for query slice.
#' @param src_landmarks N x 2 data.frame/matrix of landmarks in query slice.
#' @param dst_landmarks N x 2 data.frame/matrix of landmarks in reference slice.
#' @param x_col Coordinate column name (default `"x"`).
#' @param y_col Coordinate column name (default `"y"`).
#' @return list(fit, registered_query, overlay_df)
ts_spatial_register_slices <- function(ref_coords, query_coords,
                                       src_landmarks, dst_landmarks,
                                       x_col = "x", y_col = "y") {
  fit <- ts_spatial_estimate_affine(src_landmarks, dst_landmarks)
  reg_q <- ts_spatial_apply_affine(query_coords, fit$affine_matrix, x_col = x_col, y_col = y_col)

  ref_df <- data.frame(
    id = if ("id" %in% colnames(ref_coords)) as.character(ref_coords$id) else paste0("ref_", seq_len(nrow(ref_coords))),
    x = as.numeric(ref_coords[[x_col]]),
    y = as.numeric(ref_coords[[y_col]]),
    slice = "reference",
    stringsAsFactors = FALSE
  )
  qry_df <- data.frame(
    id = if ("id" %in% colnames(reg_q)) as.character(reg_q$id) else paste0("qry_", seq_len(nrow(reg_q))),
    x = as.numeric(reg_q$x_reg),
    y = as.numeric(reg_q$y_reg),
    slice = "registered_query",
    stringsAsFactors = FALSE
  )

  list(
    fit = fit,
    registered_query = reg_q,
    overlay_df = rbind(ref_df, qry_df)
  )
}

#' Create a ProTIGY v2 multi-layer spatial/omics stack
#'
#' @param base_coords data.frame with spot/cell coordinates (`x`, `y`) and
#'   rownames or `id` column identifying spots/cells.
#' @param layers Optional named list of matrices/data.frames (features x cells
#'   or cells x features with dimnames).
#' @return A `protigy_stack` list object.
ts_protigy_create_stack <- function(base_coords, layers = list()) {
  if (!is.data.frame(base_coords) || nrow(base_coords) == 0L) {
    stop("base_coords doit etre un data.frame non vide.")
  }
  ids <- if ("id" %in% colnames(base_coords)) {
    as.character(base_coords$id)
  } else if (!is.null(rownames(base_coords))) {
    rownames(base_coords)
  } else {
    paste0("spot_", seq_len(nrow(base_coords)))
  }
  coords <- base_coords
  coords$id <- ids
  rownames(coords) <- ids

  stack <- structure(
    list(
      coords = coords,
      layers = list(),
      layer_meta = data.frame(
        layer = character(0),
        modality = character(0),
        n_features = integer(0),
        n_cells = integer(0),
        sparsity_pct = numeric(0),
        stringsAsFactors = FALSE
      )
    ),
    class = "protigy_stack"
  )

  if (length(layers) > 0L) {
    for (nm in names(layers)) {
      stack <- ts_protigy_add_layer(stack, name = nm, data_mat = layers[[nm]], modality = nm)
    }
  }
  stack
}

#' Add an omics/morphology/metadata layer to a ProTIGY v2 stack
#'
#' Stores the matrix in `(features x cells)` orientation aligned to `stack$coords$id`.
#'
#' @param stack A `protigy_stack` object.
#' @param name Layer name (e.g. `"rna"`, `"protein"`, `"morphology"`).
#' @param data_mat Matrix, sparse dgCMatrix, or numeric data.frame. If columns
#'   match `stack$coords$id`, kept as features x cells; if rows match, transposed.
#' @param modality Modality label (default `"rna"`).
#' @return Updated `protigy_stack` object.
ts_protigy_add_layer <- function(stack, name, data_mat, modality = "rna") {
  if (!inherits(stack, "protigy_stack")) stop("stack doit etre un objet protigy_stack.")
  if (!nzchar(name)) stop("name doit etre non vide.")

  ids <- stack$coords$id
  if (is.data.frame(data_mat)) {
    num_cols <- vapply(data_mat, is.numeric, logical(1))
    if (!any(num_cols)) stop("La couche data.frame doit contenir au moins une colonne numerique.")
    mat <- as.matrix(data_mat[, num_cols, drop = FALSE])
    rownames(mat) <- rownames(data_mat)
  } else {
    mat <- data_mat
  }

  col_match <- length(intersect(colnames(mat), ids))
  row_match <- length(intersect(rownames(mat), ids))

  if (col_match >= row_match && col_match > 0L) {
    shared <- intersect(ids, colnames(mat))
    aligned <- mat[, shared, drop = FALSE]
  } else if (row_match > 0L) {
    shared <- intersect(ids, rownames(mat))
    aligned <- t(mat[shared, , drop = FALSE])
  } else {
    stop(sprintf("Aucun identifiant commun entre la couche '%s' et base_coords.", name))
  }

  n_tot <- length(aligned)
  n_zero <- if (inherits(aligned, "dgCMatrix")) {
    n_tot - length(aligned@x)
  } else {
    sum(aligned == 0, na.rm = TRUE)
  }
  sparsity <- if (n_tot > 0L) round(100 * n_zero / n_tot, 2) else 0

  stack$layers[[name]] <- aligned
  meta_row <- data.frame(
    layer = as.character(name),
    modality = as.character(modality),
    n_features = nrow(aligned),
    n_cells = ncol(aligned),
    sparsity_pct = sparsity,
    stringsAsFactors = FALSE
  )
  keep <- stack$layer_meta$layer != name
  stack$layer_meta <- rbind(stack$layer_meta[keep, , drop = FALSE], meta_row)
  rownames(stack$layer_meta) <- NULL
  stack
}

#' Summarize layers in a ProTIGY v2 stack
#'
#' @param stack A `protigy_stack` object.
#' @return data.frame summary of all registered layers.
ts_protigy_layer_summary <- function(stack) {
  if (!inherits(stack, "protigy_stack")) stop("stack doit etre un objet protigy_stack.")
  stack$layer_meta
}

#' Compute cross-layer feature correlation in a ProTIGY v2 stack
#'
#' @param stack A `protigy_stack` object.
#' @param layer_a Name of first layer.
#' @param feature_a Feature name in `layer_a`.
#' @param layer_b Name of second layer.
#' @param feature_b Feature name in `layer_b`.
#' @param method Correlation method (`"pearson"` or `"spearman"`).
#' @return list(cor, p_value, n_shared, method, values_df)
ts_protigy_cross_layer_corr <- function(stack, layer_a, feature_a,
                                        layer_b, feature_b,
                                        method = "pearson") {
  if (!inherits(stack, "protigy_stack")) stop("stack doit etre un objet protigy_stack.")
  if (!layer_a %in% names(stack$layers)) stop(sprintf("Couche introuvable : %s", layer_a))
  if (!layer_b %in% names(stack$layers)) stop(sprintf("Couche introuvable : %s", layer_b))

  ma <- stack$layers[[layer_a]]
  mb <- stack$layers[[layer_b]]
  if (!feature_a %in% rownames(ma)) stop(sprintf("Feature '%s' absente de '%s'.", feature_a, layer_a))
  if (!feature_b %in% rownames(mb)) stop(sprintf("Feature '%s' absente de '%s'.", feature_b, layer_b))

  shared <- intersect(colnames(ma), colnames(mb))
  if (length(shared) < 3L) {
    stop("Moins de 3 cellules/spots communs entre les deux couches.")
  }

  va <- as.numeric(ma[feature_a, shared])
  vb <- as.numeric(mb[feature_b, shared])
  ok <- is.finite(va) & is.finite(vb)
  if (sum(ok) < 3L) {
    stop("Moins de 3 paires finies pour calculer la correlation.")
  }

  ct <- stats::cor.test(va[ok], vb[ok], method = method)
  list(
    cor = unname(as.numeric(ct$estimate)),
    p_value = as.numeric(ct$p.value),
    n_shared = sum(ok),
    method = method,
    values_df = data.frame(
      id = shared[ok],
      x = va[ok],
      y = vb[ok],
      stringsAsFactors = FALSE
    )
  )
}

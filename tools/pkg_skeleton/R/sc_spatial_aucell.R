# =============================================================================
# tools/pkg_skeleton/R/sc_spatial_aucell.R — Pilot A ([sapho] Hidden Gem)
# Rank-based Single-Cell & Spatial gene-set / regulon activity scoring (AUCell)
# =============================================================================
# Pure R, zero Shiny dependency, zero network egress. Strictly opt-in via
# requireNamespace("AUCell", quietly = TRUE). Compatible with sparse matrices,
# local msigdbr gene sets, DoRothEA/PROGENy regulons, and group aggregation.
# =============================================================================

.aucell_stop <- function(msg, state = "invalid_input") {
  stop(errorCondition(msg, class = "sc_spatial_aucell_error", state = state))
}

#' Check whether optional AUCell backend is installed
#'
#' @return Logical scalar.
sc_spatial_aucell_available <- function() {
  requireNamespace("AUCell", quietly = TRUE)
}

#' Compute rank-based AUCell activity scores on SC or Spatial matrices
#'
#' @param expr_mat Gene-by-cell/spot expression matrix (dense or sparse `Matrix`)
#'   with rownames (gene symbols) and colnames (cell/spot IDs).
#' @param gene_sets Named list of character vectors (gene symbols per set/regulon).
#' @param auc_max_rank Integer maximum rank threshold for AUC calculation
#'   (default `NULL` -> `max(5L, ceiling(0.05 * nrow(expr_mat)))`).
#' @param min_genes Integer minimum overlapping genes required per set (default `3L`).
#' @param group_by Optional character/factor vector of cluster/niche labels
#'   aligned to `colnames(expr_mat)` (named or positional).
#' @param norm_auc Logical; normalize AUC scores to `[0, 1]` (default `TRUE`).
#' @param seed Integer RNG seed for tie-breaking stability (default `42L`).
#' @return List with `auc_matrix` (`sets x cells`), `group_summary` (or `NULL`),
#'   `n_sets`, `n_cells`, `auc_max_rank`, `dropped_sets`, `provenance`, `timestamp_utc`.
run_sc_spatial_aucell <- function(expr_mat,
                                  gene_sets,
                                  auc_max_rank = NULL,
                                  min_genes = 3L,
                                  group_by = NULL,
                                  norm_auc = TRUE,
                                  seed = 42L) {
  if (!sc_spatial_aucell_available()) {
    .aucell_stop(
      "run_sc_spatial_aucell() : le package optionnel 'AUCell' n'est pas installe.",
      state = "missing_dependency"
    )
  }
  if (is.null(expr_mat) || length(dim(expr_mat)) != 2L ||
      is.null(rownames(expr_mat)) || is.null(colnames(expr_mat))) {
    .aucell_stop("run_sc_spatial_aucell() : expr_mat doit etre une matrice 2D avec rownames et colnames.")
  }
  if (is.null(gene_sets) || !is.list(gene_sets) || length(gene_sets) == 0L ||
      is.null(names(gene_sets)) || any(!nzchar(names(gene_sets)))) {
    .aucell_stop("run_sc_spatial_aucell() : gene_sets doit etre une liste nommee non vide.")
  }
  mg <- as.integer(min_genes)
  if (is.na(mg) || mg < 1L) {
    .aucell_stop("run_sc_spatial_aucell() : min_genes doit etre >= 1.")
  }

  genes <- rownames(expr_mat)
  cells <- colnames(expr_mat)
  filtered_sets <- list()
  dropped_sets <- character(0)
  for (nm in names(gene_sets)) {
    gs <- unique(intersect(as.character(gene_sets[[nm]]), genes))
    if (length(gs) >= mg) {
      filtered_sets[[nm]] <- gs
    } else {
      dropped_sets <- c(dropped_sets, nm)
    }
  }
  if (length(filtered_sets) == 0L) {
    .aucell_stop(
      "run_sc_spatial_aucell() : aucun gene_set ne depasse min_genes dans expr_mat.",
      state = "empty_sets"
    )
  }

  max_rank <- if (is.null(auc_max_rank)) {
    max(5L, min(nrow(expr_mat), as.integer(ceiling(0.05 * nrow(expr_mat)))))
  } else {
    mr <- as.integer(auc_max_rank)
    if (is.na(mr) || mr < 1L) {
      .aucell_stop("run_sc_spatial_aucell() : auc_max_rank doit etre >= 1.")
    }
    min(mr, nrow(expr_mat))
  }

  # Keep sparse dgCMatrix when possible for large atlases
  mat_in <- if (inherits(expr_mat, "dgCMatrix") || is.matrix(expr_mat)) {
    expr_mat
  } else if (inherits(expr_mat, "Matrix")) {
    methods::as(expr_mat, "CsparseMatrix")
  } else {
    as.matrix(expr_mat)
  }

  auc_mat <- tryCatch({
    set.seed(as.integer(seed))
    rankings <- suppressMessages(AUCell::AUCell_buildRankings(
      exprMat = mat_in,
      plotStats = FALSE,
      verbose = FALSE
    ))
    auc_res <- suppressMessages(AUCell::AUCell_calcAUC(
      geneSets = filtered_sets,
      rankings = rankings,
      aucMaxRank = max_rank,
      normAUC = isTRUE(norm_auc),
      verbose = FALSE
    ))
    as.matrix(SummarizedExperiment::assay(auc_res, "AUC"))
  }, error = function(e) {
    .aucell_stop(
      paste0("run_sc_spatial_aucell() : echec AUCell — ", conditionMessage(e)),
      state = "compute_failed"
    )
  })

  # Ensure consistent column order
  auc_mat <- auc_mat[, cells, drop = FALSE]

  group_summary <- NULL
  if (!is.null(group_by)) {
    grp <- if (!is.null(names(group_by))) group_by[cells] else group_by
    if (length(grp) != length(cells)) {
      .aucell_stop("run_sc_spatial_aucell() : group_by doit correspondre aux colonnes de expr_mat.")
    }
    grp_chr <- as.character(grp)
    uniq_grp <- sort(unique(grp_chr[!is.na(grp_chr)]))
    sets_nm <- rownames(auc_mat)
    rows <- list()
    for (g in uniq_grp) {
      g_idx <- which(grp_chr == g)
      sub_m <- auc_mat[, g_idx, drop = FALSE]
      rows[[length(rows) + 1L]] <- data.frame(
        gene_set = sets_nm,
        group = g,
        mean_auc = rowMeans(sub_m, na.rm = TRUE),
        median_auc = apply(sub_m, 1L, stats::median, na.rm = TRUE),
        n_cells = length(g_idx),
        stringsAsFactors = FALSE
      )
    }
    group_summary <- do.call(rbind, rows)
    rownames(group_summary) <- NULL
  }

  prov <- if (exists("new_provenance_entry", mode = "function")) {
    new_provenance_entry(
      analysis_id = "sc-spatial-aucell",
      method = "AUCell::AUCell_buildRankings + AUCell_calcAUC",
      parameters = list(
        n_sets = nrow(auc_mat),
        n_cells = ncol(auc_mat),
        auc_max_rank = max_rank,
        min_genes = mg,
        norm_auc = isTRUE(norm_auc),
        seed = as.integer(seed)
      ),
      dataset = data.frame(n_genes = nrow(expr_mat), n_cells = ncol(expr_mat)),
      warnings = if (length(dropped_sets) > 0L) {
        sprintf("%d gene set(s) ignores (< %d genes).", length(dropped_sets), mg)
      } else {
        character(0)
      }
    )
  } else {
    list(analysis_id = "sc-spatial-aucell", auc_max_rank = max_rank)
  }

  list(
    auc_matrix = auc_mat,
    group_summary = group_summary,
    n_sets = nrow(auc_mat),
    n_cells = ncol(auc_mat),
    auc_max_rank = max_rank,
    dropped_sets = dropped_sets,
    provenance = prov,
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
}

#' Extract top active gene sets per cluster/niche from an AUCell result
#'
#' @param aucell_res Result list from `run_sc_spatial_aucell()`.
#' @param top_n Integer number of top sets per group (default `5L`).
#' @return Data.frame sorted by `group` and descending `mean_auc`.
aucell_top_sets_by_group <- function(aucell_res, top_n = 5L) {
  if (is.null(aucell_res) || is.null(aucell_res$group_summary) ||
      !is.data.frame(aucell_res$group_summary) || nrow(aucell_res$group_summary) == 0L) {
    return(data.frame(
      gene_set = character(0),
      group = character(0),
      mean_auc = numeric(0),
      median_auc = numeric(0),
      n_cells = integer(0),
      stringsAsFactors = FALSE
    ))
  }
  gs <- aucell_res$group_summary
  n_keep <- max(1L, as.integer(top_n))
  spl <- split(gs, gs$group)
  out <- do.call(rbind, lapply(spl, function(df) {
    utils::head(df[order(-df$mean_auc), , drop = FALSE], n_keep)
  }))
  rownames(out) <- NULL
  out
}

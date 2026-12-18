# =============================================================================
# tools/pkg_skeleton/R/generic_omics_t9.R — Generic Omics (T9 / F-16) Engine
# =============================================================================
# Pure domain logic (zero Shiny symbols). Supports non-transcriptomic tabular
# omics bundles from UPSTREAM (biomentat-proteomics-v1, biomentat-lipidomics-v1,
# biomentat-metabolomics-v1, biomentat-generic-omics-v1), continuous Step-1
# preparation (NA-preserved matrix for MNAR DE + finite viz-safe matrix),
# F-16 lipid chain length x double-bond heatmap, PTM-to-protein normalization,
# and MNAR/MAR missingness diagnostics.
#
# Dependencies: base R, stats, utils, jsonlite, ggplot2 (all already in renv).
# =============================================================================

.generic_omics_stop <- function(msg) {
  errorCondition(msg, class = "generic_omics_error")
}

#' Supported UPSTREAM generic-omics artifact profiles
#'
#' @return Character vector of profile IDs.
ts_generic_omics_profiles <- function() {
  c(
    "biomentat-proteomics-v1",
    "biomentat-lipidomics-v1",
    "biomentat-metabolomics-v1",
    "biomentat-generic-omics-v1"
  )
}

.read_manifest_safe <- function(drop_dir) {
  if (is.null(drop_dir) || !is.character(drop_dir) || length(drop_dir) != 1L ||
      is.na(drop_dir) || !nzchar(drop_dir) || !dir.exists(drop_dir)) {
    return(NULL)
  }
  mp <- file.path(drop_dir, "manifest.json")
  if (!file.exists(mp)) return(NULL)
  tryCatch(
    jsonlite::fromJSON(mp, simplifyVector = TRUE),
    error = function(e) NULL
  )
}

#' Read-only check whether a drop directory is a generic-omics UPSTREAM bundle
#'
#' @param drop_dir Path to a dataset drop directory.
#' @return Logical scalar (`TRUE` or `FALSE`).
ts_is_generic_omics_drop <- function(drop_dir) {
  man <- .read_manifest_safe(drop_dir)
  if (is.null(man) || !is.list(man)) return(FALSE)
  dt <- man$biomentat_exchange$data_type %||% man$data_type %||% ""
  prof <- man$artifact_profile %||% ""
  identical(as.character(dt)[1L], "generic_omics") ||
    isTRUE(as.character(prof)[1L] %in% ts_generic_omics_profiles())
}

.resolve_generic_subdir <- function(drop_dir, modality) {
  candidates <- unique(c(
    modality,
    if (identical(modality, "generic")) "generic_omics",
    "generic_omics",
    "proteomics",
    "lipidomics",
    "metabolomics"
  ))
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
  for (sub in candidates) {
    p <- file.path(drop_dir, sub)
    if (dir.exists(p) && file.exists(file.path(p, "intensities.tsv"))) {
      return(p)
    }
  }
  # Fallback to root if flat layout
  if (file.exists(file.path(drop_dir, "intensities.tsv"))) {
    return(drop_dir)
  }
  file.path(drop_dir, if (identical(modality, "generic")) "generic_omics" else modality)
}

.read_tsv_strict <- function(path) {
  utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    na.strings = c("NA", "NaN", "nan", "null", "NULL", "")
  )
}

#' Validate a generic-omics UPSTREAM bundle (strictly read-only)
#'
#' @param drop_dir Path to the dataset bundle directory.
#' @return List with `valid`, `errors`, `warnings`, `dataset_id`, `modality`,
#'   `artifact_profile`, `log_scale`, `value_scale`, and `paths`.
ts_validate_generic_omics_drop <- function(drop_dir) {
  errors <- list()
  warnings <- list()
  add_err <- function(code, msg) {
    errors[[length(errors) + 1L]] <<- list(code = code, message = msg)
  }
  add_warn <- function(code, msg) {
    warnings[[length(warnings) + 1L]] <<- list(code = code, message = msg)
  }

  man <- .read_manifest_safe(drop_dir)
  if (is.null(man)) {
    add_err("manifest_missing", "manifest.json is missing or unreadable.")
    return(list(valid = FALSE, errors = errors, warnings = warnings,
                dataset_id = basename(drop_dir %||% ""), modality = "generic",
                artifact_profile = NA_character_, log_scale = FALSE,
                value_scale = NA_character_, paths = list(dir = drop_dir)))
  }

  modality <- as.character(man$biomentat_exchange$modality %||% man$assay %||% "generic")[1L]
  artifact_profile <- as.character(man$artifact_profile %||% paste0("biomentat-", modality, "-v1"))[1L]
  dataset_id <- as.character(man$dataset_id %||% basename(drop_dir))[1L]
  log_scale <- isTRUE(man$log_scale) || isTRUE(man$biomentat_exchange$log_scale)
  value_scale <- as.character(man$value_scale %||% man$biomentat_exchange$value_scale %||% "")[1L]

  sub_dir <- .resolve_generic_subdir(drop_dir, modality)
  int_path <- file.path(sub_dir, "intensities.tsv")
  feat_path <- file.path(sub_dir, "features.tsv")
  samp_path <- file.path(sub_dir, "samples.tsv")
  ptm_path <- file.path(sub_dir, "ptm_sites.tsv")
  prot_denom_path <- file.path(sub_dir, "protein_denominator.tsv")
  manifest_path <- file.path(drop_dir, "manifest.json")

  paths <- list(
    dir = drop_dir,
    manifest = manifest_path,
    matrix = int_path,
    features = feat_path,
    samplesheet = samp_path,
    ptm_sites = if (file.exists(ptm_path)) ptm_path else NA_character_,
    protein_denominator = if (file.exists(prot_denom_path)) prot_denom_path else NA_character_
  )

  for (req_nm in c("matrix", "features", "samplesheet")) {
    if (!file.exists(paths[[req_nm]])) {
      add_err("file_not_found", sprintf("Required file missing: %s", paths[[req_nm]]))
    }
  }

  if (length(errors) == 0L) {
    int_df <- tryCatch(.read_tsv_strict(int_path), error = function(e) e)
    feat_df <- tryCatch(.read_tsv_strict(feat_path), error = function(e) e)
    samp_df <- tryCatch(.read_tsv_strict(samp_path), error = function(e) e)

    if (inherits(int_df, "error") || inherits(feat_df, "error") || inherits(samp_df, "error")) {
      add_err("file_corrupted", "One or more TSV files could not be parsed.")
    } else {
      if (ncol(int_df) < 3L || nrow(int_df) < 1L || !identical(names(int_df)[1L], "feature_id")) {
        add_err("invalid_matrix_dimensions",
                "intensities.tsv must have 'feature_id' as column 1 and >= 2 sample columns.")
      } else {
        fids <- as.character(int_df$feature_id)
        if (anyNA(fids) || any(!nzchar(fids)) || anyDuplicated(fids)) {
          add_err("invalid_feature_ids", "intensities.tsv 'feature_id' must be non-empty and unique.")
        }
        num_cols <- int_df[, -1L, drop = FALSE]
        mat <- suppressWarnings(apply(num_cols, 2L, as.numeric))
        if (!is.matrix(mat)) mat <- matrix(mat, nrow = nrow(int_df))
        if (any(is.infinite(mat))) {
          add_err("invalid_matrix_values", "intensities.tsv contains Inf/-Inf values.")
        }
        if (any(mat < 0, na.rm = TRUE) && !log_scale && !identical(value_scale, "m_value")) {
          add_warn("negative_values_undeclared",
                   "intensities.tsv contains negative values without log_scale=true or value_scale='m_value'.")
        }
        if (identical(value_scale, "beta_value") &&
            (any(mat < 0, na.rm = TRUE) || any(mat > 1, na.rm = TRUE))) {
          add_err("invalid_matrix_values", "beta_value matrix must lie within [0, 1].")
        }
      }

      if (!all(c("sample_id", "condition") %in% names(samp_df))) {
        add_err("samplesheet_missing_columns", "samples.tsv must contain 'sample_id' and 'condition'.")
      } else if (ncol(int_df) >= 3L) {
        sample_cols <- names(int_df)[-1L]
        s_ids <- as.character(samp_df$sample_id)
        if (anyDuplicated(s_ids) || !setequal(sample_cols, s_ids)) {
          add_err("samplesheet_matrix_mismatch",
                  "samples.tsv sample_id set must match intensities.tsv sample columns.")
        }
        cond_tab <- table(samp_df$condition)
        if (length(cond_tab) < 2L || any(cond_tab < 2L)) {
          add_warn("low_replication", "Fewer than 2 conditions or < 2 replicates in a condition.")
        }
      }

      if (!("feature_id" %in% names(feat_df))) {
        add_err("invalid_feature_ids", "features.tsv must contain 'feature_id'.")
      } else if (nrow(int_df) >= 1L && !setequal(as.character(int_df$feature_id), as.character(feat_df$feature_id))) {
        add_err("invalid_feature_ids", "features.tsv feature_id set must match intensities.tsv.")
      }
    }
  }

  list(
    valid = length(errors) == 0L,
    errors = errors,
    warnings = warnings,
    dataset_id = dataset_id,
    modality = modality,
    artifact_profile = artifact_profile,
    log_scale = log_scale,
    value_scale = value_scale,
    paths = paths
  )
}

#' Read a validated generic-omics UPSTREAM bundle into a bulk_obj-compatible list
#'
#' @param drop_dir Path to the dataset bundle directory.
#' @return A `bulk_obj`-compatible named list with `counts`, `metadata`,
#'   `feature_meta`, `ptm_data`, `data_type = "generic_omics"`, `modality`, etc.
ts_read_generic_omics_bundle <- function(drop_dir) {
  val <- ts_validate_generic_omics_drop(drop_dir)
  if (!isTRUE(val$valid)) {
    msg <- paste(vapply(val$errors, function(e) e$message, character(1L)), collapse = " ; ")
    stop(.generic_omics_stop(sprintf("Invalid generic-omics bundle '%s': %s", drop_dir, msg)))
  }

  man <- .read_manifest_safe(drop_dir)
  int_df <- .read_tsv_strict(val$paths$matrix)
  fids <- as.character(int_df$feature_id)
  sample_cols <- names(int_df)[-1L]
  mat <- as.matrix(int_df[, -1L, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- fids
  colnames(mat) <- sample_cols

  samp_df <- .read_tsv_strict(val$paths$samplesheet)
  rownames(samp_df) <- as.character(samp_df$sample_id)
  samp_df <- samp_df[sample_cols, , drop = FALSE]

  feat_df <- .read_tsv_strict(val$paths$features)
  rownames(feat_df) <- as.character(feat_df$feature_id)
  feat_df <- feat_df[fids, , drop = FALSE]

  ptm_data <- NULL
  if (!is.na(val$paths$ptm_sites) && file.exists(val$paths$ptm_sites)) {
    ptm_df <- .read_tsv_strict(val$paths$ptm_sites)
    prot_denom <- if (!is.na(val$paths$protein_denominator) &&
                      file.exists(val$paths$protein_denominator)) {
      .read_tsv_strict(val$paths$protein_denominator)
    } else NULL
    ptm_data <- list(sites = ptm_df, protein_denominator = prot_denom)
  }

  list(
    counts = mat,
    metadata = samp_df,
    feature_meta = feat_df,
    ptm_data = ptm_data,
    project = val$dataset_id,
    type = "bulk",
    data_type = "generic_omics",
    modality = val$modality,
    is_count_matrix = FALSE,
    de_allowed = TRUE,
    log_scale = val$log_scale,
    value_scale = val$value_scale,
    artifact_profile = val$artifact_profile,
    manifest = man,
    timestamp = Sys.time()
  )
}

#' Prepare Step-1 matrices for continuous / generic_omics datasets
#'
#' Produces BOTH an NA-preserved `filtered` matrix (for MNAR/MAR DE) and a
#' finite, viz-safe `vst_mat` (for PCA, Heatmap, Survival, WGCNA, Reports).
#'
#' @param mat Numeric feature x sample matrix (may contain NAs or negative values).
#' @param min_present_frac Minimum fraction of non-NA samples per feature in `[0, 1]`.
#' @return List with `filtered`, `vst_mat`, `n_in`, `n_kept`, `log_applied`, `na_frac`.
ts_prepare_generic_viz_matrix <- function(mat, min_present_frac = 0.5) {
  if (is.null(mat) || !is.matrix(mat) || !is.numeric(mat) ||
      nrow(mat) < 1L || ncol(mat) < 2L) {
    stop(.generic_omics_stop("ts_prepare_generic_viz_matrix() requires a numeric matrix (>= 1x2)."))
  }
  frac <- min(1, max(0, as.numeric(min_present_frac)[1L]))
  present_frac <- rowMeans(!is.na(mat))
  keep <- present_frac >= frac
  if (!any(keep)) {
    keep <- rowSums(!is.na(mat)) >= 1L
  }
  filtered <- mat[keep, , drop = FALSE]

  viz <- filtered
  log_applied <- FALSE
  if (all(viz >= 0, na.rm = TRUE) && suppressWarnings(max(viz, na.rm = TRUE)) > 100) {
    viz <- log2(viz + 1)
    log_applied <- TRUE
  }

  if (anyNA(viz)) {
    finite_vals <- viz[is.finite(viz)]
    fallback_val <- if (length(finite_vals) > 0L) min(finite_vals) else 0
    for (i in seq_len(nrow(viz))) {
      na_idx <- is.na(viz[i, ])
      if (any(na_idx)) {
        obs <- viz[i, !na_idx]
        fill <- if (length(obs) > 0L) stats::median(obs) else fallback_val
        viz[i, na_idx] <- fill
      }
    }
  }

  list(
    filtered = filtered,
    vst_mat = viz,
    n_in = nrow(mat),
    n_kept = nrow(filtered),
    log_applied = log_applied,
    na_frac = mean(is.na(filtered))
  )
}

#' Parse Goslin / LIPID MAPS shorthand species names into class, carbons, double bonds
#'
#' @param ids Character vector of lipid species names (e.g. `"PC(34:1)"`, `"TG 52:3"`).
#' @return A `data.frame` with `feature_id`, `lipid_class`, `total_carbons`,
#'   and `total_double_bonds`.
ts_parse_lipid_species <- function(ids) {
  ids <- as.character(ids)
  n <- length(ids)
  lipid_class <- rep(NA_character_, n)
  total_c <- rep(NA_integer_, n)
  total_db <- rep(NA_integer_, n)

  for (i in seq_len(n)) {
    s <- trimws(ids[i])
    if (is.na(s) || !nzchar(s)) next
    cls_m <- regmatches(s, regexec("^([A-Za-z0-9-]+?)(?:\\s*\\(|\\s+)", s, perl = TRUE))[[1L]]
    if (length(cls_m) >= 2L) {
      lipid_class[i] <- cls_m[2L]
    }
    pairs <- regmatches(s, gregexpr("(\\d+):(\\d+)", s, perl = TRUE))[[1L]]
    if (length(pairs) >= 1L) {
      c_vals <- as.integer(sub(":.*$", "", pairs))
      db_vals <- as.integer(sub("^.*:", "", pairs))
      total_c[i] <- sum(c_vals, na.rm = TRUE)
      total_db[i] <- sum(db_vals, na.rm = TRUE)
    }
  }

  data.frame(
    feature_id = ids,
    lipid_class = lipid_class,
    total_carbons = total_c,
    total_double_bonds = total_db,
    stringsAsFactors = FALSE
  )
}

#' Plot F-16 Lipidomics Chain-Length x Double-Bond Heatmap faceted by lipid class
#'
#' @param de_df Differential expression result `data.frame` (`gene`/`feature`,
#'   `log2FoldChange`, `padj`).
#' @param feature_meta Optional `features.tsv` data.frame with `feature_id`,
#'   `lipid_class`, `total_carbons`, `total_double_bonds`.
#' @param lfc_col Column name for log2 fold change.
#' @param padj_col Column name for adjusted p-value.
#' @param padj_thresh Significance threshold for `*` tile overlay.
#' @param title Optional plot title.
#' @return A `ggplot` object.
ts_plot_lipid_chain_heatmap <- function(de_df, feature_meta = NULL,
                                        lfc_col = "log2FoldChange",
                                        padj_col = "padj",
                                        padj_thresh = 0.05,
                                        title = NULL) {
  if (is.null(de_df) || !is.data.frame(de_df) || nrow(de_df) == 0L) {
    stop(.generic_omics_stop("ts_plot_lipid_chain_heatmap() requires a non-empty DE data.frame."))
  }
  ids <- if ("gene" %in% names(de_df)) {
    as.character(de_df$gene)
  } else if ("feature" %in% names(de_df)) {
    as.character(de_df$feature)
  } else {
    rownames(de_df)
  }

  parsed <- ts_parse_lipid_species(ids)
  if (is.data.frame(feature_meta) && "feature_id" %in% names(feature_meta)) {
    idx <- match(ids, as.character(feature_meta$feature_id))
    has_idx <- !is.na(idx)
    for (col in c("lipid_class", "total_carbons", "total_double_bonds")) {
      if (col %in% names(feature_meta)) {
        val <- feature_meta[[col]][idx[has_idx]]
        ok <- !is.na(val) & (if (is.character(val)) nzchar(val) else TRUE)
        parsed[[col]][has_idx][ok] <- val[ok]
      }
    }
  }

  df <- data.frame(
    lipid_class = parsed$lipid_class,
    total_carbons = as.integer(parsed$total_carbons),
    total_double_bonds = as.integer(parsed$total_double_bonds),
    lfc = as.numeric(de_df[[lfc_col]]),
    padj = if (padj_col %in% names(de_df)) as.numeric(de_df[[padj_col]]) else NA_real_,
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$lipid_class) & !is.na(df$total_carbons) &
             !is.na(df$total_double_bonds) & is.finite(df$lfc), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(.generic_omics_stop("No lipid species with valid class, carbon count, and double bonds found."))
  }

  agg <- stats::aggregate(
    cbind(lfc = df$lfc) ~ lipid_class + total_carbons + total_double_bonds,
    data = df,
    FUN = mean
  )
  padj_agg <- stats::aggregate(
    padj ~ lipid_class + total_carbons + total_double_bonds,
    data = df,
    FUN = function(x) if (all(is.na(x))) 1 else min(x, na.rm = TRUE),
    na.action = stats::na.pass
  )
  agg$min_padj <- padj_agg$padj
  agg$sig_star <- ifelse(!is.na(agg$min_padj) & agg$min_padj < padj_thresh, "*", "")

  p <- ggplot2::ggplot(
    agg,
    ggplot2::aes(
      x = factor(.data$total_double_bonds),
      y = factor(.data$total_carbons),
      fill = .data$lfc
    )
  ) +
    ggplot2::geom_tile(color = "#ffffff", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = .data$sig_star), color = "#111111", size = 4) +
    ggplot2::facet_wrap(~ lipid_class, scales = "free") +
    ggplot2::scale_fill_gradient2(
      low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
      name = "Mean Log2FC"
    ) +
    ggplot2::labs(
      title = title %||% "Lipid Chain-Length x Unsaturation Map",
      subtitle = sprintf("Mean Log2FC per (C, DB) | * min(padj) < %g", padj_thresh),
      x = "Total Double Bonds",
      y = "Total Carbons"
    ) +
    ts_theme()
  p
}

#' Normalize PTM site intensities against matched protein denominator intensities
#'
#' @param ptm_mat Numeric matrix of PTM site intensities (rows = sites, cols = samples).
#' @param protein_mat Numeric matrix of protein intensities (rows = uniprot_id/gene_symbol).
#' @param ptm_meta `data.frame` aligning with `rownames(ptm_mat)` containing
#'   `uniprot_id` and/or `gene_symbol`.
#' @param log_scale Logical; if `TRUE` subtract log-intensities, else `log2((ptm+1e-6)/(prot+1e-6))`.
#' @return List with `matrix`, `n_sites_in`, `n_sites_matched`, `n_sites_unmatched`.
ts_ptm_normalize_to_protein <- function(ptm_mat, protein_mat, ptm_meta, log_scale = TRUE) {
  if (!is.matrix(ptm_mat) || !is.matrix(protein_mat) || !is.data.frame(ptm_meta)) {
    stop(.generic_omics_stop("ts_ptm_normalize_to_protein() requires numeric matrices and ptm_meta data.frame."))
  }
  shared_cols <- intersect(colnames(ptm_mat), colnames(protein_mat))
  if (length(shared_cols) < 1L) {
    stop(.generic_omics_stop("No shared sample columns between PTM matrix and protein denominator."))
  }

  prot_ids <- rownames(protein_mat)
  match_idx <- rep(NA_integer_, nrow(ptm_mat))
  if ("uniprot_id" %in% names(ptm_meta)) {
    match_idx <- match(as.character(ptm_meta$uniprot_id), prot_ids)
  }
  if ("gene_symbol" %in% names(ptm_meta)) {
    miss <- is.na(match_idx)
    if (any(miss)) {
      match_idx[miss] <- match(as.character(ptm_meta$gene_symbol[miss]), prot_ids)
    }
  }

  keep <- !is.na(match_idx)
  if (!any(keep)) {
    return(list(
      matrix = ptm_mat[0, shared_cols, drop = FALSE],
      n_sites_in = nrow(ptm_mat),
      n_sites_matched = 0L,
      n_sites_unmatched = nrow(ptm_mat)
    ))
  }

  ptm_sub <- ptm_mat[keep, shared_cols, drop = FALSE]
  prot_sub <- protein_mat[match_idx[keep], shared_cols, drop = FALSE]
  norm_mat <- if (isTRUE(log_scale)) {
    ptm_sub - prot_sub
  } else {
    log2((ptm_sub + 1e-6) / (prot_sub + 1e-6))
  }

  list(
    matrix = norm_mat,
    n_sites_in = nrow(ptm_mat),
    n_sites_matched = nrow(norm_mat),
    n_sites_unmatched = nrow(ptm_mat) - nrow(norm_mat)
  )
}

#' Plot MNAR/MAR missingness regime scatter using classify_missingness_regime()
#'
#' @param mat Numeric matrix with `NA`s preserved.
#' @param groups 2-level group vector matching `ncol(mat)`.
#' @param mnar_p_cutoff Fisher exact test cutoff for MNAR classification.
#' @param title Optional plot title.
#' @return A `ggplot` object.
ts_plot_mnar_missingness <- function(mat, groups, mnar_p_cutoff = 0.05, title = NULL) {
  if (!exists("classify_missingness_regime", mode = "function")) {
    stop(.generic_omics_stop("classify_missingness_regime() is required."))
  }
  reg_df <- classify_missingness_regime(mat, groups, mnar_p_cutoff = mnar_p_cutoff)
  reg_df$x_pct <- reg_df$pct_na_g1 * 100
  reg_df$y_pct <- reg_df$pct_na_g2 * 100

  counts <- table(factor(reg_df$regime, levels = c("complete", "MAR", "MNAR")))
  sub_txt <- sprintf("complete: %d | MAR: %d | MNAR: %d (p <= %g)",
                     counts[["complete"]], counts[["MAR"]], counts[["MNAR"]], mnar_p_cutoff)

  ggplot2::ggplot(
    reg_df,
    ggplot2::aes(x = .data$x_pct, y = .data$y_pct, color = .data$regime)
  ) +
    ggplot2::geom_point(alpha = 0.7, size = 2.2) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#7f8c8d") +
    ggplot2::scale_color_manual(
      values = c(complete = "#95a5a6", MAR = "#2980b9", MNAR = "#e74c3c"),
      name = "Regime"
    ) +
    ggplot2::labs(
      title = title %||% "Missingness Regime Diagnostic (MNAR vs MAR)",
      subtitle = sub_txt,
      x = "Missingness Group 1 (%)",
      y = "Missingness Group 2 (%)"
    ) +
    ts_theme()
}

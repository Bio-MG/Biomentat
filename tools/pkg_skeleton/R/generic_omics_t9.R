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

#' Normalize matrix input and assign deterministic dimnames for generic-omics QC
#'
#' @keywords internal
.coerce_generic_qc_matrix <- function(mat, min_rows = 2L, min_cols = 2L, fn_name = "qc") {
  if (is.data.frame(mat)) {
    if (ncol(mat) == 0L || !all(vapply(mat, is.numeric, logical(1L)))) {
      stop(.generic_omics_stop(sprintf("%s() requires a numeric matrix or all-numeric data.frame.", fn_name)))
    }
    mat <- as.matrix(mat)
  }
  if (is.null(mat) || !is.matrix(mat) || !is.numeric(mat)) {
    stop(.generic_omics_stop(sprintf("%s() requires a numeric matrix.", fn_name)))
  }
  if (nrow(mat) < min_rows || ncol(mat) < min_cols) {
    stop(.generic_omics_stop(sprintf(
      "%s() requires a matrix with at least %d row(s) and %d column(s) (got %dx%d).",
      fn_name, min_rows, min_cols, nrow(mat), ncol(mat)
    )))
  }
  if (any(is.infinite(mat))) {
    stop(.generic_omics_stop(sprintf("%s() matrix must not contain Inf/-Inf values.", fn_name)))
  }
  storage.mode(mat) <- "double"

  rn <- rownames(mat)
  if (is.null(rn) || anyNA(rn) || any(!nzchar(rn))) {
    new_rn <- paste0("feature_", seq_len(nrow(mat)))
    if (!is.null(rn)) {
      ok <- !is.na(rn) & nzchar(rn)
      new_rn[ok] <- rn[ok]
    }
    rownames(mat) <- new_rn
  }
  cn <- colnames(mat)
  if (is.null(cn) || anyNA(cn) || any(!nzchar(cn))) {
    new_cn <- paste0("sample_", seq_len(ncol(mat)))
    if (!is.null(cn)) {
      ok <- !is.na(cn) & nzchar(cn)
      new_cn[ok] <- cn[ok]
    }
    colnames(mat) <- new_cn
  }
  mat
}

#' Plot Proteomics / Generic-Omics Binary Missingness & MNAR Regime Heatmap (F-19)
#'
#' Visualizes the binary observation pattern (`Observed = 1`, `Missing = 0`) using
#' `ComplexHeatmap`, with a per-sample missingness barplot on top and optional
#' MNAR/MAR/complete regime annotation + row split when valid 2-level groups are
#' supplied.
#'
#' @param mat Numeric matrix (or all-numeric `data.frame`) with `>= 2` rows and `>= 2` cols.
#' @param groups Optional group vector of length `ncol(mat)`. When valid 2-level
#'   groups are provided, classifies features via `classify_missingness_regime()`.
#' @param mnar_p_cutoff Fisher exact test cutoff in `(0, 1]` for MNAR classification.
#' @param max_features Maximum number of features to display (prioritizing ~50% missingness).
#' @param show_row_names Logical or `NULL` (auto `<= 60` rows).
#' @param show_column_names Logical or `NULL` (auto `<= 60` columns).
#' @param draw Logical; if `TRUE` draws with a safe margin guard and returns
#'   `invisible(DrawnHeatmap)`, else returns the un-drawn `ComplexHeatmap::Heatmap`.
#' @param title Optional column title override.
#' @return A `ComplexHeatmap::Heatmap` (or `HeatmapList` when `draw = TRUE`).
ts_plot_missingness_heatmap <- function(
  mat,
  groups = NULL,
  mnar_p_cutoff = 0.05,
  max_features = 100L,
  show_row_names = NULL,
  show_column_names = NULL,
  draw = TRUE,
  title = NULL
) {
  mat <- .coerce_generic_qc_matrix(mat, min_rows = 2L, min_cols = 2L, fn_name = "ts_plot_missingness_heatmap")

  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    stop(.generic_omics_stop("Package 'ComplexHeatmap' requis pour la heatmap de missingness."))
  }
  if (!is.numeric(mnar_p_cutoff) || length(mnar_p_cutoff) != 1L ||
      is.na(mnar_p_cutoff) || mnar_p_cutoff <= 0 || mnar_p_cutoff > 1) {
    stop(.generic_omics_stop("Parameter 'mnar_p_cutoff' must be a numeric scalar in (0, 1]."))
  }
  if (!is.numeric(max_features) || length(max_features) != 1L ||
      is.na(max_features) || max_features < 2L) {
    stop(.generic_omics_stop("Parameter 'max_features' must be a numeric scalar >= 2."))
  }
  max_features <- as.integer(max_features)

  groups_valid <- NULL
  if (!is.null(groups)) {
    if (length(groups) != ncol(mat)) {
      stop(.generic_omics_stop(sprintf(
        "Length of 'groups' (%d) must equal ncol(mat) (%d).",
        length(groups), ncol(mat)
      )))
    }
    groups_chr <- as.character(groups)
    non_empty <- !is.na(groups_chr) & nzchar(trimws(groups_chr))
    lvls <- if (is.factor(groups)) {
      levels(droplevels(groups[!is.na(groups)]))
    } else {
      unique(groups_chr[non_empty])
    }
    if (all(non_empty) && length(lvls) == 2L) {
      groups_valid <- if (is.factor(groups)) factor(groups_chr, levels = lvls) else groups_chr
    }
  }

  mat_sub <- mat
  if (nrow(mat_sub) > max_features) {
    na_frac_feat <- rowMeans(!is.finite(mat_sub))
    ord <- order(abs(na_frac_feat - 0.5), seq_len(nrow(mat_sub)))
    keep_idx <- sort(ord[seq_len(max_features)])
    mat_sub <- mat_sub[keep_idx, , drop = FALSE]
  }

  if (exists("ts_estimate_matrix_ram_mb", mode = "function")) {
    ram <- ts_estimate_matrix_ram_mb(nrow(mat_sub), ncol(mat_sub),
                                     storage = "dense_double", max_mb = 512)
    if (!isTRUE(ram$within_budget)) {
      stop(.generic_omics_stop(sprintf(
        "ts_plot_missingness_heatmap() matrix exceeds RAM budget (%.1f MB > %.0f MB).",
        ram$estimated_mb, ram$max_mb
      )))
    }
  }

  obs_mat <- ifelse(is.finite(mat_sub), 1L, 0L)
  dimnames(obs_mat) <- dimnames(mat_sub)

  left_ha <- NULL
  row_split_arg <- NULL
  if (!is.null(groups_valid) && exists("classify_missingness_regime", mode = "function")) {
    reg_df <- classify_missingness_regime(mat_sub, groups_valid, mnar_p_cutoff = mnar_p_cutoff)
    reg_chr <- as.character(reg_df$regime)
    reg_fac <- droplevels(factor(reg_chr, levels = c("complete", "MAR", "MNAR")))
    left_ha <- ComplexHeatmap::rowAnnotation(
      Regime = reg_chr,
      col = list(Regime = c(complete = "#95a5a6", MAR = "#2980b9", MNAR = "#e74c3c")),
      annotation_name_side = "top"
    )
    if (length(levels(reg_fac)) >= 2L) {
      row_split_arg <- reg_fac
    }
  }

  pct_miss_col <- colMeans(obs_mat == 0L) * 100
  if (!is.null(groups_valid)) {
    grp_chr <- as.character(groups_valid)
    grp_lvls <- unique(grp_chr)
    grp_pal <- stats::setNames(c("#2c3e50", "#16a085")[seq_along(grp_lvls)], grp_lvls)
    top_ha <- ComplexHeatmap::HeatmapAnnotation(
      Group = grp_chr,
      `Missing (%)` = ComplexHeatmap::anno_barplot(
        pct_miss_col,
        ylim = c(0, 100),
        gp = grid::gpar(fill = "#e74c3c", col = NA),
        border = FALSE,
        height = grid::unit(14, "mm")
      ),
      col = list(Group = grp_pal),
      annotation_name_side = "left"
    )
  } else {
    top_ha <- ComplexHeatmap::HeatmapAnnotation(
      `Missing (%)` = ComplexHeatmap::anno_barplot(
        pct_miss_col,
        ylim = c(0, 100),
        gp = grid::gpar(fill = "#e74c3c", col = NA),
        border = FALSE,
        height = grid::unit(14, "mm")
      ),
      annotation_name_side = "left"
    )
  }

  has_zero <- any(obs_mat == 0L)
  has_one <- any(obs_mat == 1L)
  if (!(has_zero && has_one)) {
    can_cluster_rows <- FALSE
    can_cluster_cols <- FALSE
  } else {
    row_vars <- apply(obs_mat, 1L, stats::var)
    col_vars <- apply(obs_mat, 2L, stats::var)
    can_cluster_rows <- nrow(obs_mat) >= 2L && any(is.finite(row_vars) & row_vars > 0)
    can_cluster_cols <- ncol(obs_mat) >= 2L && any(is.finite(col_vars) & col_vars > 0)

    if (can_cluster_rows && !is.null(row_split_arg)) {
      slice_idx_list <- split(seq_len(nrow(obs_mat)), row_split_arg)
      for (s_idx in slice_idx_list) {
        if (length(s_idx) < 2L) {
          can_cluster_rows <- FALSE
          break
        }
        s_mat <- obs_mat[s_idx, , drop = FALSE]
        s_rv <- apply(s_mat, 1L, stats::var)
        if (!any(is.finite(s_rv) & s_rv > 0)) {
          can_cluster_rows <- FALSE
          break
        }
      }
    }
  }

  max_names <- if (exists("ts_heatmap_max_names", mode = "function")) {
    ts_heatmap_max_names()
  } else {
    60L
  }
  if (is.null(show_row_names)) show_row_names <- nrow(obs_mat) <= max_names
  if (is.null(show_column_names)) show_column_names <- ncol(obs_mat) <= max_names

  pct_miss_total <- 100 * mean(obs_mat == 0L)
  col_title <- title %||% sprintf(
    "Missingness Pattern (%d features x %d samples | %.1f%% missing)",
    nrow(obs_mat), ncol(obs_mat), pct_miss_total
  )

  hm_args <- list(
    obs_mat,
    name = "Status",
    col = c("0" = "#e74c3c", "1" = "#2c3e50"),
    heatmap_legend_param = list(at = c(0L, 1L), labels = c("Missing", "Observed")),
    top_annotation = top_ha,
    cluster_rows = can_cluster_rows,
    cluster_columns = can_cluster_cols,
    cluster_row_slices = FALSE,
    show_row_names = show_row_names,
    show_column_names = show_column_names,
    column_title = col_title
  )
  if (!is.null(left_ha)) hm_args$left_annotation <- left_ha
  if (!is.null(row_split_arg)) hm_args$row_split <- row_split_arg

  ht <- do.call(ComplexHeatmap::Heatmap, hm_args)

  if (isTRUE(draw)) {
    old_mar <- graphics::par("mar")
    on.exit(graphics::par(mar = old_mar), add = TRUE)
    graphics::par(mar = c(1, 1, 1, 1))
    return(invisible(ComplexHeatmap::draw(ht)))
  }
  ht
}

#' Plot Pre- vs Post-Imputation Density & Shift Diagnostic (F-19)
#'
#' Compares the distribution of observed values (pre-imputation), imputed values,
#' and the combined post-imputation matrix using overlaid density curves and mean
#' markers. Supports either an externally provided `mat_imputed` (with automatic
#' `log2(x + 1)` scale alignment when `mat_raw` is linear) or built-in imputation
#' (`"auto"`, `"perseus_mnar"`, `"min_half"`, `"median"`).
#'
#' @param mat_raw Numeric matrix (or all-numeric `data.frame`) with `>= 1` row,
#'   `>= 2` columns, and `>= 2` finite observed entries.
#' @param mat_imputed Optional finite numeric matrix of identical dimensions to `mat_raw`.
#' @param groups Optional group vector of length `ncol(mat_raw)` for regime-aware
#'   Perseus MNAR imputation when `mat_imputed` is `NULL`.
#' @param method Imputation method when `mat_imputed` is `NULL`: `"auto"` (maps to
#'   `"perseus_mnar"`), `"perseus_mnar"`, `"min_half"`, or `"median"`.
#' @param mnar_shift_sd Downward shift in SD units for Perseus MNAR imputation.
#' @param mnar_width_sd Width multiplier in SD units for Perseus MNAR imputation.
#' @param seed Optional integer seed; saves and restores `.Random.seed` on exit.
#' @param log_align Logical; if `TRUE` and external `mat_imputed` is on `log2` scale
#'   (`max <= 50`) while `mat_raw` is non-negative linear (`max > 100`), transforms
#'   `mat_raw` with `log2(mat_raw + 1)` before comparing distributions.
#' @param title Optional plot title override.
#' @return A `ggplot` object with `attr(p, "imputation_stats")`.
ts_plot_imputation_diagnostic <- function(
  mat_raw,
  mat_imputed = NULL,
  groups = NULL,
  method = c("auto", "perseus_mnar", "min_half", "median"),
  mnar_shift_sd = 1.8,
  mnar_width_sd = 0.3,
  seed = 42L,
  log_align = TRUE,
  title = NULL
) {
  mat_raw <- .coerce_generic_qc_matrix(mat_raw, min_rows = 1L, min_cols = 2L,
                                       fn_name = "ts_plot_imputation_diagnostic")
  if (sum(is.finite(mat_raw)) < 2L) {
    stop(.generic_omics_stop("ts_plot_imputation_diagnostic() requires at least 2 finite observed values."))
  }

  valid_methods <- c("auto", "perseus_mnar", "min_half", "median")
  if (!is.character(method) || length(method) < 1L || !(method[1L] %in% valid_methods)) {
    stop(.generic_omics_stop(sprintf(
      "Parameter 'method' must be one of: %s.", paste(valid_methods, collapse = ", ")
    )))
  }
  method <- method[1L]

  if (!is.numeric(mnar_shift_sd) || length(mnar_shift_sd) != 1L ||
      is.na(mnar_shift_sd) || mnar_shift_sd < 0) {
    stop(.generic_omics_stop("Parameter 'mnar_shift_sd' must be a non-negative numeric scalar."))
  }
  if (!is.numeric(mnar_width_sd) || length(mnar_width_sd) != 1L ||
      is.na(mnar_width_sd) || mnar_width_sd <= 0) {
    stop(.generic_omics_stop("Parameter 'mnar_width_sd' must be a positive numeric scalar."))
  }

  scale_aligned <- FALSE
  if (!is.null(mat_imputed)) {
    if (is.data.frame(mat_imputed)) {
      if (ncol(mat_imputed) == 0L || !all(vapply(mat_imputed, is.numeric, logical(1L)))) {
        stop(.generic_omics_stop("Parameter 'mat_imputed' must be a numeric matrix."))
      }
      mat_imputed <- as.matrix(mat_imputed)
    }
    if (!is.matrix(mat_imputed) || !is.numeric(mat_imputed) ||
        !identical(dim(mat_raw), dim(mat_imputed)) || !all(is.finite(mat_imputed))) {
      stop(.generic_omics_stop(
        "Parameter 'mat_imputed' must be a finite numeric matrix with identical dimensions to 'mat_raw'."
      ))
    }
    storage.mode(mat_imputed) <- "double"

    if (isTRUE(log_align) &&
        all(mat_raw >= 0, na.rm = TRUE) &&
        suppressWarnings(max(mat_raw, na.rm = TRUE)) > 100 &&
        suppressWarnings(max(mat_imputed, na.rm = TRUE)) <= 50) {
      mat_raw <- log2(mat_raw + 1)
      scale_aligned <- TRUE
    }
    used_method <- "external"
  } else {
    if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || is.na(seed))) {
      stop(.generic_omics_stop("Parameter 'seed' must be a single integer or NULL."))
    }

    eff_method <- if (identical(method, "auto")) "perseus_mnar" else method
    used_method <- eff_method

    .run_impute <- function() {
      mat_out <- mat_raw
      if (!anyNA(mat_out)) return(mat_out)

      obs_all <- mat_raw[is.finite(mat_raw)]
      g_mean <- mean(obs_all)
      g_sd <- if (length(obs_all) >= 2L) stats::sd(obs_all) else 1.0
      if (!is.finite(g_sd) || g_sd <= 0) g_sd <- 1.0

      if (identical(eff_method, "perseus_mnar")) {
        has_2grp <- FALSE
        groups_valid <- NULL
        if (!is.null(groups) && length(groups) == ncol(mat_raw)) {
          groups_chr <- as.character(groups)
          non_empty <- !is.na(groups_chr) & nzchar(trimws(groups_chr))
          lvls <- unique(groups_chr[non_empty])
          if (all(non_empty) && length(lvls) == 2L &&
              exists("classify_missingness_regime", mode = "function")) {
            has_2grp <- TRUE
            groups_valid <- if (is.factor(groups)) factor(groups_chr, levels = levels(droplevels(groups))) else groups_chr
          }
        }

        if (has_2grp) {
          cls_df <- classify_missingness_regime(mat_raw, groups_valid, mnar_p_cutoff = 0.05)
          for (i in seq_len(nrow(mat_out))) {
            na_idx <- which(!is.finite(mat_out[i, ]))
            if (length(na_idx) == 0L) next
            obs_row <- mat_out[i, -na_idx]
            reg_i <- cls_df$regime[i]
            if (identical(reg_i, "MAR")) {
              mat_out[i, na_idx] <- if (length(obs_row) >= 1L) mean(obs_row) else g_mean
            } else if (identical(reg_i, "MNAR")) {
              m_obs <- if (length(obs_row) >= 1L) mean(obs_row) else g_mean
              s_obs <- if (length(obs_row) >= 2L) stats::sd(obs_row) else g_sd
              if (!is.finite(s_obs) || s_obs <= 0) s_obs <- g_sd
              mat_out[i, na_idx] <- stats::rnorm(
                length(na_idx),
                mean = m_obs - mnar_shift_sd * s_obs,
                sd = mnar_width_sd * s_obs
              )
            }
          }
        } else {
          na_pos <- which(!is.finite(mat_out))
          mat_out[na_pos] <- stats::rnorm(
            length(na_pos),
            mean = g_mean - mnar_shift_sd * g_sd,
            sd = mnar_width_sd * g_sd
          )
        }
      } else if (identical(eff_method, "min_half")) {
        min_v <- min(obs_all)
        fill_v <- if (min_v > 0) 0.5 * min_v else min_v - 1.0
        mat_out[!is.finite(mat_out)] <- fill_v
      } else if (identical(eff_method, "median")) {
        g_med <- stats::median(obs_all)
        for (i in seq_len(nrow(mat_out))) {
          na_idx <- which(!is.finite(mat_out[i, ]))
          if (length(na_idx) > 0L) {
            obs_row <- mat_out[i, -na_idx]
            mat_out[i, na_idx] <- if (length(obs_row) >= 1L) stats::median(obs_row) else g_med
          }
        }
      }
      mat_out
    }

    mat_imputed <- if (is.null(seed)) {
      .run_impute()
    } else if (requireNamespace("withr", quietly = TRUE)) {
      withr::with_seed(as.integer(seed), .run_impute())
    } else {
      had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      prev_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
      on.exit(
        if (had_seed) assign(".Random.seed", prev_seed, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv),
        add = TRUE
      )
      set.seed(as.integer(seed))
      .run_impute()
    }
  }

  na_mask <- !is.finite(mat_raw)
  obs_vals <- as.numeric(mat_raw[!na_mask])
  imp_vals <- as.numeric(mat_imputed[na_mask])
  post_vals <- as.numeric(mat_imputed[is.finite(mat_imputed)])

  n_missing <- sum(na_mask)
  n_total <- length(mat_raw)
  pct_missing <- 100 * n_missing / n_total
  obs_mean <- mean(obs_vals)
  imp_mean <- if (n_missing > 0L) mean(imp_vals) else NA_real_
  post_mean <- mean(post_vals)
  shift <- if (n_missing > 0L) imp_mean - obs_mean else 0

  series_levels <- c("Observed (Pre-imputation)", "Imputed values", "Post-imputation (All)")
  pal <- c(
    "Observed (Pre-imputation)" = "#2c3e50",
    "Imputed values" = "#e74c3c",
    "Post-imputation (All)" = "#2980b9"
  )

  df_parts <- list(
    data.frame(value = obs_vals, series = "Observed (Pre-imputation)", stringsAsFactors = FALSE),
    data.frame(value = post_vals, series = "Post-imputation (All)", stringsAsFactors = FALSE)
  )
  mean_rows <- list(
    data.frame(mean_val = obs_mean, series = "Observed (Pre-imputation)", stringsAsFactors = FALSE),
    data.frame(mean_val = post_mean, series = "Post-imputation (All)", stringsAsFactors = FALSE)
  )
  if (length(imp_vals) >= 2L) {
    df_parts[[3L]] <- data.frame(value = imp_vals, series = "Imputed values", stringsAsFactors = FALSE)
  }
  if (n_missing >= 1L) {
    mean_rows[[3L]] <- data.frame(mean_val = imp_mean, series = "Imputed values", stringsAsFactors = FALSE)
  }

  df_dens <- do.call(rbind, df_parts)
  df_means <- do.call(rbind, mean_rows)
  df_dens$series <- factor(df_dens$series, levels = series_levels)
  df_means$series <- factor(df_means$series, levels = series_levels)

  sub_txt <- if (n_missing > 0L) {
    sprintf(
      "Missing: %d / %d (%.1f%%) | Observed mean: %.2f | Imputed mean: %.2f (shift: %+.2f)%s",
      n_missing, n_total, pct_missing, obs_mean, imp_mean, shift,
      if (scale_aligned) " | log2-aligned" else ""
    )
  } else {
    sprintf(
      "Missing: 0 / %d (0.0%%) | Observed mean: %.2f | No imputation required%s",
      n_total, obs_mean, if (scale_aligned) " | log2-aligned" else ""
    )
  }

  p <- ggplot2::ggplot(
    df_dens,
    ggplot2::aes(x = .data$value, color = .data$series, fill = .data$series)
  ) +
    ggplot2::geom_density(alpha = 0.18, linewidth = 0.9) +
    ggplot2::geom_vline(
      data = df_means,
      ggplot2::aes(xintercept = .data$mean_val, color = .data$series),
      linetype = "dashed",
      linewidth = 0.8,
      show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = pal, drop = TRUE, name = "Distribution") +
    ggplot2::scale_fill_manual(values = pal, drop = TRUE, name = "Distribution") +
    ggplot2::labs(
      title = title %||% sprintf("Pre vs Post-Imputation Density (%s)", used_method),
      subtitle = sub_txt,
      x = "Intensity / Expression",
      y = "Density"
    ) +
    ts_theme()

  attr(p, "imputation_stats") <- list(
    n_missing = as.integer(n_missing),
    n_total = as.integer(n_total),
    pct_missing = pct_missing,
    obs_mean = obs_mean,
    imp_mean = imp_mean,
    observed_mean = obs_mean,
    imputed_mean = imp_mean,
    post_mean = post_mean,
    shift = shift,
    method = used_method,
    scale_aligned = scale_aligned
  )
  p
}

# =============================================================================
# F-21: Lipidomics Offline LION-style Ontology Enrichment (fgsea + pure R)
# =============================================================================

#' Map parsed lipid species to clean-room LION-compatible ontology sets (F-21)
#'
#' @param parsed_df Output of [ts_parse_lipid_species()].
#' @return Named list mapping ontology term names to character vectors of `raw_id`.
ts_lion_curated_terms <- function(parsed_df) {
  if (!is.data.frame(parsed_df) || nrow(parsed_df) == 0L) return(list())
  id_col <- if ("feature_id" %in% colnames(parsed_df)) "feature_id" else "raw_id"
  if (!id_col %in% colnames(parsed_df)) return(list())
  ok <- !is.na(parsed_df[[id_col]]) & nzchar(parsed_df[[id_col]])
  df <- parsed_df[ok, , drop = FALSE]
  if (nrow(df) == 0L) return(list())

  terms <- list()
  add_term <- function(name, mask) {
    ids <- unique(df[[id_col]][which(mask)])
    if (length(ids) > 0L) terms[[name]] <<- ids
  }

  for (cls in unique(stats::na.omit(df$lipid_class))) {
    add_term(paste0("Headgroup: ", cls), df$lipid_class == cls)
  }

  db <- df$total_double_bonds %||% df$total_db
  add_term("Saturation: SFA (0 DB)", is.finite(db) & db == 0)
  add_term("Saturation: MUFA (1-2 DB)", is.finite(db) & db >= 1 & db <= 2)
  add_term("Saturation: PUFA (>=3 DB)", is.finite(db) & db >= 3)

  cc <- df$total_carbons
  add_term("Chain: Medium (<32C)", is.finite(cc) & cc < 32)
  add_term("Chain: Long (32-39C)", is.finite(cc) & cc >= 32 & cc <= 39)
  add_term("Chain: Very Long (>=40C)", is.finite(cc) & cc >= 40)

  cls_up <- toupper(df$lipid_class %||% character(nrow(df)))
  add_term("Biophysics: Membrane Bilayer (PC/PE/PS/PI/SM)", cls_up %in% c("PC", "PE", "PS", "PI", "SM"))
  add_term("Biophysics: Neutral Storage (TG/DG/CE)", cls_up %in% c("TG", "TAG", "DG", "DAG", "CE"))
  add_term("Biophysics: Negative Intrinsic Curvature (PE/CL/PA/DG)", cls_up %in% c("PE", "CL", "PA", "DG", "DAG"))
  terms
}

.pick_stat_vector <- function(de_df, stat_col = NULL) {
  if (!is.data.frame(de_df) || nrow(de_df) == 0L) {
    stop("de_df must be a non-empty data.frame.", call. = FALSE)
  }
  ids <- if ("feature_id" %in% colnames(de_df)) {
    as.character(de_df$feature_id)
  } else if (!is.null(rownames(de_df))) {
    rownames(de_df)
  } else {
    stop("de_df must contain 'feature_id' or rownames.", call. = FALSE)
  }
  col <- stat_col
  if (is.null(col)) {
    cand <- intersect(c("stat", "t", "log2FoldChange", "logFC", "score"), colnames(de_df))
    if (length(cand) == 0L) {
      stop("de_df must contain a numeric statistic column (stat, t, log2FoldChange, or logFC).",
           call. = FALSE)
    }
    col <- cand[1L]
  }
  vals <- suppressWarnings(as.numeric(de_df[[col]]))
  keep <- !is.na(ids) & nzchar(ids) & is.finite(vals)
  stats_vec <- vals[keep]
  names(stats_vec) <- ids[keep]
  stats_vec <- stats_vec[!duplicated(names(stats_vec))]
  sort(stats_vec, decreasing = TRUE)
}

#' Run offline LION-style lipid ontology enrichment via fgsea (F-21)
#'
#' @param de_df Differential lipidomics table with `feature_id` (or rownames) and
#'   a numeric statistic/logFC column.
#' @param feature_meta Optional metadata table (unused when IDs are lipid names).
#' @param stat_col Optional column name to rank lipids by.
#' @param min_size,max_size Minimum and maximum term sizes (default `3L`, `500L`).
#' @return Tidy `data.frame(pathway, NES, pval, padj, size, leading_edge, engine)`.
ts_lipid_lion_enrichment <- function(de_df, feature_meta = NULL, stat_col = NULL,
                                     min_size = 3L, max_size = 500L, seed = 42L) {
  ranks <- .pick_stat_vector(de_df, stat_col = stat_col)
  if (length(ranks) < 4L) {
    stop("ts_lipid_lion_enrichment(): at least 4 finite lipid statistics are required.", call. = FALSE)
  }
  parsed <- ts_parse_lipid_species(names(ranks))
  pathways <- ts_lion_curated_terms(parsed)
  pathways <- pathways[vapply(pathways, function(g) {
    n <- length(intersect(g, names(ranks)))
    n >= as.integer(min_size) && n <= as.integer(max_size)
  }, logical(1))]

  empty_out <- data.frame(
    pathway = character(0), NES = numeric(0), pval = numeric(0),
    padj = numeric(0), size = integer(0), leading_edge = character(0),
    engine = character(0), score_type = character(0), stringsAsFactors = FALSE
  )
  if (length(pathways) == 0L) return(empty_out)

  res_df <- NULL
  engine <- "wilcoxon_fallback"
  if (requireNamespace("fgsea", quietly = TRUE)) {
    # SCI-23: isolate RNG for deterministic fgseaMultilevel p-values.
    fg <- tryCatch(
      withr::with_seed(
        as.integer(seed),
        suppressWarnings(fgsea::fgseaMultilevel(
          pathways = pathways, stats = ranks,
          minSize = as.integer(min_size), maxSize = as.integer(max_size)
        ))
      ),
      error = function(e) NULL
    )
    if (!is.null(fg) && nrow(fg) > 0L) {
      engine <- "fgsea"
      le <- vapply(fg$leadingEdge, function(x) paste(utils::head(x, 8L), collapse = ";"), character(1))
      res_df <- data.frame(
        pathway = as.character(fg$pathway),
        NES = as.numeric(fg$NES),
        pval = as.numeric(fg$pval),
        padj = as.numeric(fg$padj),
        size = as.integer(fg$size),
        leading_edge = le,
        engine = engine,
        score_type = "fgsea_nes",
        stringsAsFactors = FALSE
      )
    }
  }

  if (is.null(res_df)) {
    rows <- lapply(names(pathways), function(pw) {
      in_set <- names(ranks) %in% pathways[[pw]]
      x_in <- ranks[in_set]
      x_out <- ranks[!in_set]
      wt <- suppressWarnings(stats::wilcox.test(x_in, x_out))
      nes <- (mean(x_in) - mean(ranks)) / (stats::sd(ranks) + 1e-8) * sqrt(length(x_in))
      data.frame(
        pathway = pw, NES = nes, pval = wt$p.value %||% 1, padj = NA_real_,
        size = length(x_in), leading_edge = paste(utils::head(names(x_in), 8L), collapse = ";"),
        engine = engine, score_type = "wilcoxon_z", stringsAsFactors = FALSE
      )
    })
    res_df <- do.call(rbind, rows)
    res_df$padj <- stats::p.adjust(res_df$pval, method = "BH")
  }

  res_df <- res_df[order(res_df$padj, -abs(res_df$NES)), , drop = FALSE]
  rownames(res_df) <- NULL
  res_df
}

#' Plot offline LION lipid ontology enrichment results (F-21)
#'
#' @param enrich_df Output of [ts_lipid_lion_enrichment()].
#' @param top_n Maximum terms to display.
#' @param padj_cutoff Significance threshold highlighted in subtitle.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_lipid_lion_enrichment <- function(enrich_df, top_n = 15L,
                                          padj_cutoff = 0.25, title = NULL) {
  if (!is.data.frame(enrich_df) || nrow(enrich_df) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "LION Lipid Enrichment — no terms"))
  }
  df <- utils::head(enrich_df, as.integer(top_n))
  df$pathway <- factor(df$pathway, levels = rev(df$pathway))
  df$direction <- ifelse(df$NES >= 0, "Enriched (+)", "Depleted (-)")
  n_sig <- sum(df$padj <= padj_cutoff, na.rm = TRUE)

  ggplot2::ggplot(df, ggplot2::aes(x = .data$pathway, y = .data$NES, fill = .data$direction)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#6B7280") +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = c("Enriched (+)" = "#D7191C", "Depleted (-)" = "#2C7BB6")) +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = NULL, y = "Normalized Enrichment Score (NES)", fill = NULL,
      title = title %||% "Offline Lipid Ontology Enrichment (LION-style)",
      subtitle = sprintf("%d/%d terms at FDR <= %.2f", n_sig, nrow(df), padj_cutoff)
    )
}

# =============================================================================
# F-22: PTM Site-Level Volcano, KSEA & +/-7aa Sequence Motif Logo (pure R)
# =============================================================================

#' Parse PTM site identifiers (e.g. `AKT1_S473`, `MAPK1-T185`, `EGFR(Y1068)`)
#'
#' @param ids Character vector of PTM site IDs.
#' @return `data.frame(raw_id, gene, residue, position, site_id)`.
ts_ptm_parse_sites <- function(ids) {
  ids_chr <- as.character(ids)
  n <- length(ids_chr)
  gene <- rep(NA_character_, n)
  residue <- rep(NA_character_, n)
  position <- rep(NA_integer_, n)
  site_id <- rep(NA_character_, n)

  pat <- "^([A-Za-z0-9._-]+?)[_(-]+([STYsty])([0-9]+)\\)?$"
  for (i in seq_len(n)) {
    s <- trimws(ids_chr[i])
    m <- regmatches(s, regexec(pat, s, perl = TRUE))[[1L]]
    if (length(m) == 4L) {
      raw_gene <- toupper(m[2L])
      if (grepl("_", raw_gene, fixed = TRUE)) {
        parts <- strsplit(raw_gene, "_", fixed = TRUE)[[1L]]
        parts <- parts[nzchar(parts)]
        gene[i] <- if (length(parts) > 0L) parts[length(parts)] else raw_gene
      } else {
        gene[i] <- raw_gene
      }
      residue[i] <- toupper(m[3L])
      position[i] <- suppressWarnings(as.integer(m[4L]))
      site_id[i] <- paste0(gene[i], "_", residue[i], position[i])
    }
  }
  data.frame(
    raw_id = ids_chr, gene = gene, residue = residue,
    position = position, site_id = site_id, stringsAsFactors = FALSE
  )
}

#' Compact canonical kinase-substrate table for offline KSEA demos/tests (F-22)
#'
#' Callers should pass Bring-Your-Own OmniPath/GMT/TSV `ks_table` for full
#' analyses (no proprietary PhosphoSitePlus data is bundled).
#'
#' @return `data.frame(kinase, site_id)`.
ts_ptm_default_ks_table <- function() {
  data.frame(
    kinase = c(
      rep("AKT1", 4L), rep("MAPK1", 4L), rep("CDK1", 4L), rep("MTOR", 4L),
      rep("PRKACA", 3L), rep("SRC", 3L), rep("GSK3B", 3L), rep("CSNK2A1", 3L)
    ),
    site_id = c(
      "AKT1_S473", "GSK3B_S9", "FOXO3_S253", "TSC2_S939",
      "MAPK1_T185", "MAPK1_Y187", "ELK1_S383", "RSK1_T573",
      "LMNA_S22", "RB1_S807", "NPM1_T199", "CDC25C_S216",
      "RPS6KB1_T389", "EIF4EBP1_T37", "ULK1_S757", "AKT1_S473",
      "CREB1_S133", "BAD_S155", "VASP_S157",
      "STAT3_Y705", "PXN_Y118", "CTNNB1_Y654",
      "CTNNB1_S33", "CTNNB1_S37", "GYS1_S641",
      "NPM1_S125", "TP53_S392", "HSP90AA1_S231"
    ),
    stringsAsFactors = FALSE
  )
}

#' Run Kinase-Substrate Enrichment Analysis (KSEA) on PTM fold-changes (F-22)
#'
#' @param de_df PTM site-level DE table with `feature_id` (or rownames) and a
#'   numeric fold-change/stat column (`log2FoldChange`, `logFC`, `stat`, `t`).
#' @param ks_table Optional `data.frame(kinase, site_id)` (defaults to
#'   [ts_ptm_default_ks_table()]).
#' @param stat_col Optional column override (defaults to `log2FoldChange`/`logFC`).
#' @param min_substrates Minimum matched substrates per kinase (default `3L`).
#' @param use_phosr Logical: optional `PhosR` hook when installed.
#' @return `data.frame(kinase, n_substrates, mean_logfc, z_score, pval, padj, substrates, engine)`.
ts_ptm_ksea <- function(de_df, ks_table = NULL, stat_col = NULL,
                        min_substrates = 3L, use_phosr = TRUE) {
  if (is.null(stat_col)) {
    cand <- intersect(c("log2FoldChange", "logFC", "stat", "t"), colnames(de_df))
    if (length(cand) == 0L) {
      stop("ts_ptm_ksea(): de_df must contain log2FoldChange, logFC, stat, or t.", call. = FALSE)
    }
    stat_col <- cand[1L]
  }
  stats_vec <- .pick_stat_vector(de_df, stat_col = stat_col)
  parsed <- ts_ptm_parse_sites(names(stats_vec))
  norm_names <- ifelse(!is.na(parsed$site_id), parsed$site_id, toupper(names(stats_vec)))
  names(stats_vec) <- norm_names
  stats_vec <- stats_vec[!duplicated(names(stats_vec))]

  ks <- ks_table %||% ts_ptm_default_ks_table()
  if (!is.data.frame(ks) || !all(c("kinase", "site_id") %in% colnames(ks))) {
    stop("ts_ptm_ksea(): ks_table must be a data.frame with columns 'kinase' and 'site_id'.",
         call. = FALSE)
  }
  ks$kinase <- as.character(ks$kinase)
  ks$site_id <- toupper(as.character(ks$site_id))

  # Accurate provenance: always runs built-in z-score KSEA loop (SCI-11).
  engine <- "ksea_zscore"
  mu_all <- mean(stats_vec)
  sd_all <- stats::sd(stats_vec)
  if (!is.finite(sd_all) || sd_all <= 1e-8) sd_all <- 1

  rows <- list()
  for (kin in unique(ks$kinase)) {
    subs <- unique(ks$site_id[ks$kinase == kin])
    matched <- intersect(subs, names(stats_vec))
    m <- length(matched)
    if (m < as.integer(min_substrates)) next
    mu_sub <- mean(stats_vec[matched])
    z <- (mu_sub - mu_all) * sqrt(m) / sd_all
    pv <- 2 * stats::pnorm(-abs(z))
    rows[[length(rows) + 1L]] <- data.frame(
      kinase = kin,
      n_substrates = as.integer(m),
      mean_logfc = mu_sub,
      z_score = z,
      pval = pv,
      padj = NA_real_,
      substrates = paste(matched, collapse = ";"),
      engine = engine,
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0L) {
    return(data.frame(
      kinase = character(0), n_substrates = integer(0), mean_logfc = numeric(0),
      z_score = numeric(0), pval = numeric(0), padj = numeric(0),
      substrates = character(0), engine = character(0), stringsAsFactors = FALSE
    ))
  }
  out <- do.call(rbind, rows)
  out$padj <- stats::p.adjust(out$pval, method = "BH")
  out <- out[order(out$padj, -abs(out$z_score)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Site-level PTM Volcano plot colored by direction and shaped by S/T/Y (F-22)
#'
#' @param de_df PTM site-level DE table.
#' @param ptm_meta Optional metadata table with `residue` column.
#' @param padj_cutoff,lfc_cutoff Significance thresholds (default `0.05`, `1`).
#' @param top_n Maximum top site labels (default `15L`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_ptm_volcano <- function(de_df, ptm_meta = NULL, padj_cutoff = 0.05,
                                lfc_cutoff = 1, top_n = 15L, title = NULL) {
  if (!is.data.frame(de_df) || nrow(de_df) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "PTM Volcano — no data"))
  }
  lfc_hits <- intersect(c("log2FoldChange", "logFC"), names(de_df))
  lfc_col <- if (length(lfc_hits) > 0L) lfc_hits[1L] else NULL
  p_hits <- intersect(c("padj", "adj.P.Val", "FDR", "pvalue", "P.Value"), names(de_df))
  p_col <- if (length(p_hits) > 0L) p_hits[1L] else NULL
  if (is.null(lfc_col) || is.null(p_col)) {
    stop("ts_plot_ptm_volcano(): de_df requires fold-change and adjusted p-value columns.", call. = FALSE)
  }
  ids <- if ("feature_id" %in% colnames(de_df)) as.character(de_df$feature_id) else rownames(de_df)
  parsed <- ts_ptm_parse_sites(ids)
  res_vec <- parsed$residue
  if (!is.null(ptm_meta) && "residue" %in% colnames(ptm_meta) && nrow(ptm_meta) == nrow(de_df)) {
    res_vec <- ifelse(is.na(res_vec), as.character(ptm_meta$residue), res_vec)
  }
  res_vec <- ifelse(res_vec %in% c("S", "T", "Y"), res_vec, "Other")

  lfc <- suppressWarnings(as.numeric(de_df[[lfc_col]]))
  pv <- suppressWarnings(as.numeric(de_df[[p_col]]))
  pv[!is.finite(pv) | pv <= 0] <- 1e-300
  reg <- ifelse(pv <= padj_cutoff & lfc >= lfc_cutoff, "Up",
                ifelse(pv <= padj_cutoff & lfc <= -lfc_cutoff, "Down", "NS"))

  vdf <- data.frame(
    site = ids, lfc = lfc, neg_log10_p = -log10(pv),
    reg = factor(reg, levels = c("Up", "Down", "NS")),
    residue = factor(res_vec, levels = c("S", "T", "Y", "Other")),
    stringsAsFactors = FALSE
  )
  vdf <- vdf[is.finite(vdf$lfc) & is.finite(vdf$neg_log10_p), , drop = FALSE]
  sig_sub <- vdf[vdf$reg != "NS", , drop = FALSE]
  sig_sub <- utils::head(sig_sub[order(-sig_sub$neg_log10_p, -abs(sig_sub$lfc)), , drop = FALSE], as.integer(top_n))

  p <- ggplot2::ggplot(vdf, ggplot2::aes(x = .data$lfc, y = .data$neg_log10_p,
                                         color = .data$reg, shape = .data$residue)) +
    ggplot2::geom_point(size = 2.0, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "#9CA3AF") +
    ggplot2::geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "#9CA3AF") +
    ggplot2::scale_color_manual(values = c("Up" = "#D7191C", "Down" = "#2C7BB6", "NS" = "#9CA3AF"), drop = FALSE) +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = "log2 Fold Change", y = "-log10(FDR)", color = "Regulation", shape = "Residue",
      title = title %||% sprintf("PTM Site-Level Volcano (%d Up / %d Down)",
                                 sum(vdf$reg == "Up"), sum(vdf$reg == "Down"))
    )
  if (nrow(sig_sub) > 0L) {
    p <- p + ggplot2::geom_text(
      data = sig_sub, ggplot2::aes(label = .data$site),
      size = 2.8, vjust = -0.6, check_overlap = TRUE, show.legend = FALSE
    )
  }
  p
}

#' Plot KSEA Kinase Activity Z-Score barplot (F-22)
#'
#' @param ksea_df Output of [ts_ptm_ksea()].
#' @param top_n Maximum kinases to display.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_ptm_ksea <- function(ksea_df, top_n = 15L, title = NULL) {
  if (!is.data.frame(ksea_df) || nrow(ksea_df) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "KSEA Kinase Activity — no hits"))
  }
  df <- utils::head(ksea_df, as.integer(top_n))
  df$kinase <- factor(df$kinase, levels = rev(df$kinase))
  df$activity <- ifelse(df$z_score >= 0, "Activated (+)", "Inhibited (-)")
  ggplot2::ggplot(df, ggplot2::aes(x = .data$kinase, y = .data$z_score, fill = .data$activity)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#6B7280") +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = c("Activated (+)" = "#D7191C", "Inhibited (-)" = "#2C7BB6")) +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = NULL, y = "KSEA Z-Score", fill = NULL,
      title = title %||% "Kinase-Substrate Enrichment Analysis (KSEA)"
    )
}

#' Pure-ggplot2 +/-7aa PTM Sequence Motif Logo using Shannon bits (F-22)
#'
#' @param sequences Character vector of equal-length aligned peptide windows
#'   (e.g. 15-mers centered at position 8).
#' @param center_pos Optional 1-based central phospho-site index (defaults to midpoint).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_ptm_motif_logo <- function(sequences, center_pos = NULL, title = NULL) {
  seqs <- toupper(trimws(as.character(sequences)))
  seqs <- seqs[nzchar(seqs)]
  if (length(seqs) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "PTM Motif Logo — no sequences"))
  }
  lens <- nchar(seqs)
  L <- as.integer(names(sort(table(lens), decreasing = TRUE))[1L])
  seqs <- seqs[lens == L]
  mid <- as.integer(center_pos %||% ceiling(L / 2))
  aa_valid <- c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y")
  aa_chem <- c(
    D = "Acidic", E = "Acidic",
    K = "Basic", R = "Basic", H = "Basic",
    S = "Phospho (S/T/Y)", T = "Phospho (S/T/Y)", Y = "Phospho (S/T/Y)",
    N = "Polar", Q = "Polar", C = "Polar", G = "Polar",
    A = "Hydrophobic", V = "Hydrophobic", L = "Hydrophobic", I = "Hydrophobic",
    M = "Hydrophobic", F = "Hydrophobic", W = "Hydrophobic", P = "Hydrophobic"
  )
  chem_pal <- c(
    "Acidic" = "#DC2626", "Basic" = "#2563EB", "Phospho (S/T/Y)" = "#16A34A",
    "Polar" = "#0D9488", "Hydrophobic" = "#4B5563"
  )

  rows <- list()
  for (pos in seq_len(L)) {
    chars <- substr(seqs, pos, pos)
    chars <- chars[chars %in% aa_valid]
    if (length(chars) == 0L) next
    freq <- table(chars) / length(chars)
    H <- -sum(freq * log2(freq))
    bits_tot <- max(0, log2(20) - H)
    ord <- order(freq)
    cum <- 0
    for (aa in names(freq)[ord]) {
      ht <- as.numeric(freq[[aa]]) * bits_tot
      if (ht < 0.03) next
      rows[[length(rows) + 1L]] <- data.frame(
        rel_pos = pos - mid,
        aa = aa,
        chem = aa_chem[[aa]],
        ymin = cum,
        ymax = cum + ht,
        ymid = cum + ht / 2,
        stringsAsFactors = FALSE
      )
      cum <- cum + ht
    }
  }
  if (length(rows) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "PTM Motif Logo — low information"))
  }
  ldf <- do.call(rbind, rows)
  ggplot2::ggplot(ldf) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = .data$rel_pos - 0.42, xmax = .data$rel_pos + 0.42,
                   ymin = .data$ymin, ymax = .data$ymax, fill = .data$chem),
      alpha = 0.22, color = NA
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = .data$rel_pos, y = .data$ymid, label = .data$aa, color = .data$chem),
      fontface = "bold", size = 3.5
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#16A34A") +
    ggplot2::scale_fill_manual(values = chem_pal, drop = FALSE) +
    ggplot2::scale_color_manual(values = chem_pal, drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = seq(1L - mid, L - mid, by = 1L)) +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = "Position Relative to Phosphosite", y = "Information Content (bits)",
      fill = "Chemistry", color = "Chemistry",
      title = title %||% sprintf("PTM Sequence Motif Logo (n = %d windows)", length(seqs))
    )
}

# =============================================================================
# F-23 — Metabolomics MSEA (Reactome CC BY 4.0 / WikiPathways CC0) + igraph Topology
# =============================================================================

#' Normalize metabolite names, stereochemical prefixes, synonyms, and HMDB IDs (F-23)
#'
#' @param ids Character vector of metabolite names or HMDB identifiers.
#' @return Character vector of canonical uppercase metabolite identifiers.
ts_normalize_metabolite_id <- function(ids) {
  if (is.null(ids) || length(ids) == 0L) return(character(0))
  x <- toupper(trimws(as.character(ids)))
  x[is.na(x)] <- ""
  # Normalize underscores/multiple spaces to single spaces, trim dashes around spaces
  x <- gsub("_+", " ", x)
  x <- gsub("\\s+", " ", x)
  x <- trimws(x)

  hmdb_map <- c(
    "HMDB0000122" = "GLUCOSE",
    "HMDB0000190" = "LACTATE",
    "HMDB0000243" = "PYRUVATE",
    "HMDB0000094" = "CITRATE",
    "HMDB0000208" = "2-OXOGLUTARATE",
    "HMDB0000254" = "SUCCINATE",
    "HMDB0000134" = "FUMARATE",
    "HMDB0000156" = "MALATE",
    "HMDB0000223" = "OXALOACETATE",
    "HMDB0000148" = "GLUTAMATE",
    "HMDB0000641" = "GLUTAMINE",
    "HMDB0000125" = "GLUTATHIONE",
    "HMDB0003337" = "GSSG",
    "HMDB0000161" = "ALANINE",
    "HMDB0000191" = "ASPARTATE",
    "HMDB0000517" = "ARGININE",
    "HMDB0000904" = "CITRULLINE",
    "HMDB0000214" = "ORNITHINE",
    "HMDB0000294" = "UREA",
    "HMDB0000929" = "TRYPTOPHAN",
    "HMDB0000684" = "KYNURENINE",
    "HMDB0000177" = "HISTIDINE",
    "HMDB0000687" = "LEUCINE",
    "HMDB0000172" = "ISOLEUCINE",
    "HMDB0000883" = "VALINE",
    "HMDB0000696" = "METHIONINE",
    "HMDB0000538" = "ATP",
    "HMDB0001341" = "ADP",
    "HMDB0000045" = "AMP",
    "HMDB0000289" = "URATE",
    "HMDB0000296" = "URIDINE",
    "HMDB0000089" = "CYTIDINE",
    "HMDB0000060" = "ACETOACETATE",
    "HMDB0000357" = "3-HYDROXYBUTYRATE",
    "HMDB0000220" = "PALMITATE",
    "HMDB0000062" = "CARNITINE"
  )

  # Direct HMDB lookup before stripping prefixes
  is_hmdb <- x %in% names(hmdb_map)
  x[is_hmdb] <- unname(hmdb_map[x[is_hmdb]])

  # Strip common stereochemical prefixes
  x <- sub("^(DL|L|D|ALPHA|BETA|\\(S\\)|\\(R\\))-", "", x)
  x <- gsub("\\s*-\\s*", "-", x)
  x <- trimws(x)

  syn_map <- c(
    "LACTIC ACID" = "LACTATE",
    "PYRUVIC ACID" = "PYRUVATE",
    "CITRIC ACID" = "CITRATE",
    "ALPHA-KETOGLUTARATE" = "2-OXOGLUTARATE",
    "KETOGLUTARATE" = "2-OXOGLUTARATE",
    "A-KG" = "2-OXOGLUTARATE",
    "SUCCINIC ACID" = "SUCCINATE",
    "FUMARIC ACID" = "FUMARATE",
    "MALIC ACID" = "MALATE",
    "GLUTAMIC ACID" = "GLUTAMATE",
    "GSH" = "GLUTATHIONE",
    "REDUCED GLUTATHIONE" = "GLUTATHIONE",
    "OXIDIZED GLUTATHIONE" = "GSSG",
    "URIC ACID" = "URATE",
    "BHB" = "3-HYDROXYBUTYRATE",
    "BETA-HYDROXYBUTYRATE" = "3-HYDROXYBUTYRATE",
    "HYDROXYBUTYRATE" = "3-HYDROXYBUTYRATE",
    "GLUCOSE-6-PHOSPHATE" = "GLUCOSE 6-PHOSPHATE",
    "G6P" = "GLUCOSE 6-PHOSPHATE",
    "FRUCTOSE-6-PHOSPHATE" = "FRUCTOSE 6-PHOSPHATE",
    "F6P" = "FRUCTOSE 6-PHOSPHATE",
    "FRUCTOSE-1,6-BISPHOSPHATE" = "FRUCTOSE 1,6-BISPHOSPHATE",
    "F1,6BP" = "FRUCTOSE 1,6-BISPHOSPHATE",
    "PHOSPHOENOLPYRUVATE" = "PHOSPHOENOLPYRUVATE",
    "PEP" = "PHOSPHOENOLPYRUVATE"
  )

  # Re-check HMDB after prefix strip isn't needed; apply synonym map
  is_syn <- x %in% names(syn_map)
  x[is_syn] <- unname(syn_map[x[is_syn]])
  # Also check original-like hyphenated form for GLUCOSE-6-PHOSPHATE etc.
  x
}

#' Curated open-license metabolite pathways (Reactome CC BY 4.0 & WikiPathways CC0) (F-23)
#'
#' Contains 12 human metabolic pathways with reaction-edge graphs for `igraph`
#' topology impact scoring. KEGG dumps are intentionally excluded for GPL-3.0
#' compatibility; supply custom KEGG/HMDB pathways via [ts_read_metabolomics_gmt()].
#'
#' @return Named list of pathway records (`source`, `pathway_id`, `metabolites`, `edges`).
ts_metabolomics_curated_pathways <- function() {
  mk_edges <- function(...) {
    pairs <- list(...)
    if (length(pairs) == 0L) return(NULL)
    do.call(rbind, lapply(pairs, function(p) matrix(p, nrow = 1L, ncol = 2L)))
  }

  list(
    "Glycolysis & Gluconeogenesis" = list(
      source = "Reactome (CC BY 4.0)",
      pathway_id = "R-HSA-70171",
      metabolites = c(
        "GLUCOSE", "GLUCOSE 6-PHOSPHATE", "FRUCTOSE 6-PHOSPHATE",
        "FRUCTOSE 1,6-BISPHOSPHATE", "GLYCERALDEHYDE 3-PHOSPHATE",
        "3-PHOSPHOGLYCERATE", "PHOSPHOENOLPYRUVATE", "PYRUVATE", "LACTATE"
      ),
      edges = mk_edges(
        c("GLUCOSE", "GLUCOSE 6-PHOSPHATE"),
        c("GLUCOSE 6-PHOSPHATE", "FRUCTOSE 6-PHOSPHATE"),
        c("FRUCTOSE 6-PHOSPHATE", "FRUCTOSE 1,6-BISPHOSPHATE"),
        c("FRUCTOSE 1,6-BISPHOSPHATE", "GLYCERALDEHYDE 3-PHOSPHATE"),
        c("GLYCERALDEHYDE 3-PHOSPHATE", "3-PHOSPHOGLYCERATE"),
        c("3-PHOSPHOGLYCERATE", "PHOSPHOENOLPYRUVATE"),
        c("PHOSPHOENOLPYRUVATE", "PYRUVATE"),
        c("PYRUVATE", "LACTATE")
      )
    ),
    "TCA Cycle (Citric Acid Cycle)" = list(
      source = "Reactome (CC BY 4.0)",
      pathway_id = "R-HSA-71403",
      metabolites = c(
        "PYRUVATE", "ACETYL-COA", "CITRATE", "ISOCITRATE",
        "2-OXOGLUTARATE", "SUCCINYL-COA", "SUCCINATE", "FUMARATE",
        "MALATE", "OXALOACETATE"
      ),
      edges = mk_edges(
        c("PYRUVATE", "ACETYL-COA"),
        c("ACETYL-COA", "CITRATE"),
        c("OXALOACETATE", "CITRATE"),
        c("CITRATE", "ISOCITRATE"),
        c("ISOCITRATE", "2-OXOGLUTARATE"),
        c("2-OXOGLUTARATE", "SUCCINYL-COA"),
        c("SUCCINYL-COA", "SUCCINATE"),
        c("SUCCINATE", "FUMARATE"),
        c("FUMARATE", "MALATE"),
        c("MALATE", "OXALOACETATE")
      )
    ),
    "Pentose Phosphate Pathway" = list(
      source = "WikiPathways (CC0)",
      pathway_id = "WP134",
      metabolites = c(
        "GLUCOSE 6-PHOSPHATE", "6-PHOSPHOGLUCONATE", "RIBULOSE 5-PHOSPHATE",
        "RIBOSE 5-PHOSPHATE", "XYLULOSE 5-PHOSPHATE", "SEDOHEPTULOSE 7-PHOSPHATE",
        "ERYTHROSE 4-PHOSPHATE", "FRUCTOSE 6-PHOSPHATE", "GLYCERALDEHYDE 3-PHOSPHATE"
      ),
      edges = mk_edges(
        c("GLUCOSE 6-PHOSPHATE", "6-PHOSPHOGLUCONATE"),
        c("6-PHOSPHOGLUCONATE", "RIBULOSE 5-PHOSPHATE"),
        c("RIBULOSE 5-PHOSPHATE", "RIBOSE 5-PHOSPHATE"),
        c("RIBULOSE 5-PHOSPHATE", "XYLULOSE 5-PHOSPHATE"),
        c("RIBOSE 5-PHOSPHATE", "SEDOHEPTULOSE 7-PHOSPHATE"),
        c("XYLULOSE 5-PHOSPHATE", "SEDOHEPTULOSE 7-PHOSPHATE"),
        c("SEDOHEPTULOSE 7-PHOSPHATE", "ERYTHROSE 4-PHOSPHATE"),
        c("ERYTHROSE 4-PHOSPHATE", "FRUCTOSE 6-PHOSPHATE"),
        c("ERYTHROSE 4-PHOSPHATE", "GLYCERALDEHYDE 3-PHOSPHATE")
      )
    ),
    "Urea Cycle & Arginine Metabolism" = list(
      source = "Reactome (CC BY 4.0)",
      pathway_id = "R-HSA-70635",
      metabolites = c(
        "CARBAMOYL PHOSPHATE", "ORNITHINE", "CITRULLINE", "ASPARTATE",
        "ARGININOSUCCINATE", "FUMARATE", "ARGININE", "UREA"
      ),
      edges = mk_edges(
        c("CARBAMOYL PHOSPHATE", "CITRULLINE"),
        c("ORNITHINE", "CITRULLINE"),
        c("CITRULLINE", "ARGININOSUCCINATE"),
        c("ASPARTATE", "ARGININOSUCCINATE"),
        c("ARGININOSUCCINATE", "ARGININE"),
        c("ARGININOSUCCINATE", "FUMARATE"),
        c("ARGININE", "ORNITHINE"),
        c("ARGININE", "UREA")
      )
    ),
    "Glutathione & Redox Metabolism" = list(
      source = "WikiPathways (CC0)",
      pathway_id = "WP100",
      metabolites = c(
        "GLUTAMINE", "GLUTAMATE", "CYSTEINE", "GLYCINE",
        "GAMMA-GLUTAMYLCYSTEINE", "GLUTATHIONE", "GSSG", "CYSTATHIONINE"
      ),
      edges = mk_edges(
        c("GLUTAMINE", "GLUTAMATE"),
        c("GLUTAMATE", "GAMMA-GLUTAMYLCYSTEINE"),
        c("CYSTEINE", "GAMMA-GLUTAMYLCYSTEINE"),
        c("CYSTATHIONINE", "CYSTEINE"),
        c("GAMMA-GLUTAMYLCYSTEINE", "GLUTATHIONE"),
        c("GLYCINE", "GLUTATHIONE"),
        c("GLUTATHIONE", "GSSG")
      )
    ),
    "Fatty Acid Beta-Oxidation" = list(
      source = "Reactome (CC BY 4.0)",
      pathway_id = "R-HSA-77289",
      metabolites = c(
        "PALMITATE", "PALMITOYL-COA", "CARNITINE", "PALMITOYLCARNITINE",
        "ACETYL-COA", "MYRISTATE", "OCTANOATE", "BUTYRATE"
      ),
      edges = mk_edges(
        c("PALMITATE", "PALMITOYL-COA"),
        c("PALMITOYL-COA", "PALMITOYLCARNITINE"),
        c("CARNITINE", "PALMITOYLCARNITINE"),
        c("PALMITOYLCARNITINE", "MYRISTATE"),
        c("MYRISTATE", "OCTANOATE"),
        c("OCTANOATE", "BUTYRATE"),
        c("BUTYRATE", "ACETYL-COA")
      )
    ),
    "Purine Metabolism" = list(
      source = "WikiPathways (CC0)",
      pathway_id = "WP4224",
      metabolites = c(
        "IMP", "AMP", "ADP", "ATP", "ADENOSINE", "INOSINE",
        "HYPOXANTHINE", "XANTHINE", "URATE", "GUANOSINE"
      ),
      edges = mk_edges(
        c("IMP", "AMP"),
        c("AMP", "ADP"),
        c("ADP", "ATP"),
        c("AMP", "ADENOSINE"),
        c("ADENOSINE", "INOSINE"),
        c("IMP", "INOSINE"),
        c("INOSINE", "HYPOXANTHINE"),
        c("HYPOXANTHINE", "XANTHINE"),
        c("XANTHINE", "URATE"),
        c("IMP", "GUANOSINE")
      )
    ),
    "Pyrimidine Metabolism" = list(
      source = "WikiPathways (CC0)",
      pathway_id = "WP4022",
      metabolites = c(
        "OROTATE", "UMP", "UDP", "UTP", "URIDINE", "URACIL",
        "CTP", "CMP", "CYTIDINE"
      ),
      edges = mk_edges(
        c("OROTATE", "UMP"),
        c("UMP", "UDP"),
        c("UDP", "UTP"),
        c("UTP", "CTP"),
        c("CTP", "CMP"),
        c("CMP", "CYTIDINE"),
        c("UMP", "URIDINE"),
        c("URIDINE", "URACIL")
      )
    ),
    "Branched-Chain Amino Acid Catabolism" = list(
      source = "Reactome (CC BY 4.0)",
      pathway_id = "R-HSA-70895",
      metabolites = c(
        "LEUCINE", "ISOLEUCINE", "VALINE", "2-OXOGLUTARATE",
        "GLUTAMATE", "KETOISOCAPROATE", "ISOVALERYL-COA", "SUCCINYL-COA"
      ),
      edges = mk_edges(
        c("LEUCINE", "KETOISOCAPROATE"),
        c("KETOISOCAPROATE", "ISOVALERYL-COA"),
        c("ISOLEUCINE", "SUCCINYL-COA"),
        c("VALINE", "SUCCINYL-COA"),
        c("LEUCINE", "GLUTAMATE"),
        c("2-OXOGLUTARATE", "GLUTAMATE")
      )
    ),
    "Tryptophan & Kynurenine Metabolism" = list(
      source = "WikiPathways (CC0)",
      pathway_id = "WP465",
      metabolites = c(
        "TRYPTOPHAN", "KYNURENINE", "KYNURENATE", "3-HYDROXYKYNURENINE",
        "QUINOLINATE", "SEROTONIN", "MELATONIN", "ALANINE"
      ),
      edges = mk_edges(
        c("TRYPTOPHAN", "KYNURENINE"),
        c("KYNURENINE", "KYNURENATE"),
        c("KYNURENINE", "3-HYDROXYKYNURENINE"),
        c("3-HYDROXYKYNURENINE", "QUINOLINATE"),
        c("KYNURENINE", "ALANINE"),
        c("TRYPTOPHAN", "SEROTONIN"),
        c("SEROTONIN", "MELATONIN")
      )
    ),
    "Ketone Body Metabolism" = list(
      source = "Reactome (CC BY 4.0)",
      pathway_id = "R-HSA-74182",
      metabolites = c(
        "ACETYL-COA", "ACETOACETYL-COA", "HMG-COA",
        "ACETOACETATE", "3-HYDROXYBUTYRATE", "ACETONE"
      ),
      edges = mk_edges(
        c("ACETYL-COA", "ACETOACETYL-COA"),
        c("ACETOACETYL-COA", "HMG-COA"),
        c("HMG-COA", "ACETOACETATE"),
        c("ACETOACETATE", "3-HYDROXYBUTYRATE"),
        c("ACETOACETATE", "ACETONE")
      )
    ),
    "One-Carbon & Methionine Cycle" = list(
      source = "WikiPathways (CC0)",
      pathway_id = "WP241",
      metabolites = c(
        "METHIONINE", "S-ADENOSYLMETHIONINE", "S-ADENOSYLHOMOCYSTEINE",
        "HOMOCYSTEINE", "CYSTATHIONINE", "SERINE", "GLYCINE", "BETAINE"
      ),
      edges = mk_edges(
        c("METHIONINE", "S-ADENOSYLMETHIONINE"),
        c("S-ADENOSYLMETHIONINE", "S-ADENOSYLHOMOCYSTEINE"),
        c("S-ADENOSYLHOMOCYSTEINE", "HOMOCYSTEINE"),
        c("HOMOCYSTEINE", "METHIONINE"),
        c("BETAINE", "METHIONINE"),
        c("HOMOCYSTEINE", "CYSTATHIONINE"),
        c("SERINE", "CYSTATHIONINE"),
        c("SERINE", "GLYCINE")
      )
    )
  )
}

#' Read a user-supplied BYO metabolomics GMT/TSV/CSV pathway file (F-23)
#'
#' Allows users to supply custom KEGG/HMDB/local metabolite pathway sets at
#' runtime without bundling restricted pathway dumps.
#'
#' @param path Path to a `.gmt`, `.tsv`, `.csv`, or `.txt` file.
#' @return Named list of pathway records compatible with [ts_metabolomics_msea()].
ts_read_metabolomics_gmt <- function(path) {
  if (is.null(path) || !is.character(path) || length(path) != 1L || !nzchar(path) || !file.exists(path)) {
    stop(errorCondition(
      sprintf("ts_read_metabolomics_gmt(): file not found: %s", as.character(path %||% "")),
      class = "biomentat_metabolomics_error"
    ))
  }
  ext <- tolower(tools::file_ext(path))
  out <- list()

  if (identical(ext, "gmt")) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    lines <- lines[nzchar(trimws(lines))]
    for (ln in lines) {
      parts <- strsplit(ln, "\t", fixed = TRUE)[[1L]]
      if (length(parts) < 3L) next
      pw_name <- trimws(parts[1L])
      if (!nzchar(pw_name)) next
      pw_id <- trimws(parts[2L])
      if (!nzchar(pw_id)) pw_id <- pw_name
      mets <- unique(ts_normalize_metabolite_id(parts[-(1:2)]))
      mets <- mets[nzchar(mets)]
      if (length(mets) == 0L) next
      out[[pw_name]] <- list(
        source = "User BYO",
        pathway_id = pw_id,
        metabolites = mets,
        edges = NULL
      )
    }
  } else {
    sep <- if (identical(ext, "csv")) "," else "\t"
    df <- tryCatch(
      utils::read.delim(path, sep = sep, stringsAsFactors = FALSE, check.names = FALSE, header = TRUE),
      error = function(e) NULL
    )
    if (is.null(df) || ncol(df) < 2L || nrow(df) == 0L) {
      stop(errorCondition(
        "ts_read_metabolomics_gmt(): expected at least 2 columns (pathway, metabolite).",
        class = "biomentat_metabolomics_error"
      ))
    }
    cn <- tolower(trimws(names(df)))
    pw_col <- which(cn %in% c("pathway", "set", "term", "pathway_name", "name"))[1L]
    met_col <- which(cn %in% c("metabolite", "compound", "feature", "feature_id", "id", "hmdb"))[1L]
    if (is.na(pw_col)) pw_col <- 1L
    if (is.na(met_col) || met_col == pw_col) met_col <- setdiff(seq_len(ncol(df)), pw_col)[1L]
    pw_vec <- trimws(as.character(df[[pw_col]]))
    met_vec <- ts_normalize_metabolite_id(df[[met_col]])
    valid <- nzchar(pw_vec) & nzchar(met_vec) & !is.na(pw_vec) & !is.na(met_vec)
    if (any(valid)) {
      split_mets <- split(met_vec[valid], pw_vec[valid])
      for (pw_name in names(split_mets)) {
        out[[pw_name]] <- list(
          source = "User BYO",
          pathway_id = pw_name,
          metabolites = unique(split_mets[[pw_name]]),
          edges = NULL
        )
      }
    }
  }
  out
}

#' Metabolomics MSEA (fgsea) with igraph pathway topology impact scoring (F-23)
#'
#' @param de_df Differential abundance table with metabolite identifiers and a
#'   numeric statistic/logFC column.
#' @param pathways Optional curated pathway list (defaults to
#'   [ts_metabolomics_curated_pathways()]).
#' @param custom_gmt Optional path to a BYO GMT/TSV/CSV file (or pre-parsed list)
#'   merged on top of `pathways`.
#' @param stat_col Optional column name to rank metabolites by.
#' @param min_size,max_size Minimum and maximum matched pathway sizes.
#' @param fdr_thresh Significance threshold stored as attribute metadata.
#' @return List `list(table, n_matched, n_pathways, engine)`.
ts_metabolomics_msea <- function(de_df, pathways = NULL, custom_gmt = NULL,
                                 stat_col = NULL, min_size = 3L, max_size = 500L,
                                 fdr_thresh = 0.05, seed = 42L) {
  ranks_raw <- tryCatch(
    .pick_stat_vector(de_df, stat_col = stat_col),
    error = function(e) numeric(0)
  )
  if (length(ranks_raw) < 4L) {
    stop(errorCondition(
      "ts_metabolomics_msea(): at least 4 finite metabolite statistics are required.",
      class = "biomentat_metabolomics_error"
    ))
  }

  # Normalize IDs; when duplicates map to the same canonical ID, keep largest |stat|
  norm_ids <- ts_normalize_metabolite_id(names(ranks_raw))
  keep_nonempty <- nzchar(norm_ids)
  ranks_raw <- ranks_raw[keep_nonempty]
  norm_ids <- norm_ids[keep_nonempty]
  if (length(ranks_raw) < 4L) {
    stop(errorCondition(
      "ts_metabolomics_msea(): at least 4 valid metabolite identifiers are required.",
      class = "biomentat_metabolomics_error"
    ))
  }
  # SCI-23: aggregate duplicate normalized metabolite IDs by mean (avoid extreme-value bias).
  agg_vals <- tapply(as.numeric(ranks_raw), norm_ids, mean, na.rm = TRUE)
  ranks <- stats::setNames(as.numeric(agg_vals), names(agg_vals))
  ranks <- sort(ranks, decreasing = TRUE)

  pw_list <- pathways %||% ts_metabolomics_curated_pathways()
  if (!is.null(custom_gmt)) {
    byo_list <- if (is.character(custom_gmt)) {
      ts_read_metabolomics_gmt(custom_gmt)
    } else if (is.list(custom_gmt)) {
      custom_gmt
    } else {
      list()
    }
    for (nm in names(byo_list)) {
      pw_list[[nm]] <- byo_list[[nm]]
    }
  }

  all_pw_mets <- unique(unlist(lapply(pw_list, `[[`, "metabolites"), use.names = FALSE))
  n_matched_unique <- length(intersect(names(ranks), all_pw_mets))

  pw_sets <- lapply(pw_list, function(p) unique(ts_normalize_metabolite_id(p$metabolites)))
  pw_keep <- vapply(pw_sets, function(mets) {
    n <- length(intersect(mets, names(ranks)))
    n >= as.integer(min_size) && n <= as.integer(max_size)
  }, logical(1))
  pw_sets <- pw_sets[pw_keep]
  pw_list <- pw_list[pw_keep]

  empty_tbl <- data.frame(
    pathway = character(0), source = character(0), pathway_id = character(0),
    NES = numeric(0), pval = numeric(0), padj = numeric(0),
    size = integer(0), total_size = integer(0), pathway_impact = numeric(0),
    leading_edge = character(0), engine = character(0), score_type = character(0),
    stringsAsFactors = FALSE
  )
  if (length(pw_sets) == 0L) {
    return(list(table = empty_tbl, n_matched = n_matched_unique,
                n_pathways = 0L, engine = "none"))
  }

  res_df <- NULL
  engine <- "wilcoxon_fallback"
  if (requireNamespace("fgsea", quietly = TRUE)) {
    # SCI-23: isolate RNG for deterministic fgseaMultilevel p-values.
    fg <- tryCatch(
      withr::with_seed(
        as.integer(seed),
        suppressWarnings(fgsea::fgseaMultilevel(
          pathways = pw_sets, stats = ranks,
          minSize = as.integer(min_size), maxSize = as.integer(max_size)
        ))
      ),
      error = function(e) NULL
    )
    if (!is.null(fg) && nrow(fg) > 0L) {
      engine <- "fgsea"
      le_list <- lapply(fg$leadingEdge, function(x) as.character(x))
      res_df <- data.frame(
        pathway = as.character(fg$pathway),
        NES = as.numeric(fg$NES),
        pval = as.numeric(fg$pval),
        padj = as.numeric(fg$padj),
        size = as.integer(fg$size),
        leading_edge = vapply(le_list, function(x) paste(utils::head(x, 8L), collapse = ";"), character(1)),
        engine = engine,
        score_type = "fgsea_nes",
        stringsAsFactors = FALSE
      )
      attr(res_df, ".le_list") <- stats::setNames(le_list, res_df$pathway)
    }
  }

  if (is.null(res_df)) {
    le_list <- list()
    rows <- lapply(names(pw_sets), function(pw) {
      in_set <- names(ranks) %in% pw_sets[[pw]]
      x_in <- ranks[in_set]
      x_out <- ranks[!in_set]
      wt <- suppressWarnings(stats::wilcox.test(x_in, x_out))
      nes <- (mean(x_in) - mean(ranks)) / (stats::sd(ranks) + 1e-8) * sqrt(length(x_in))
      le_list[[pw]] <<- names(x_in)
      data.frame(
        pathway = pw, NES = nes, pval = wt$p.value %||% 1, padj = NA_real_,
        size = length(x_in),
        leading_edge = paste(utils::head(names(x_in), 8L), collapse = ";"),
        engine = engine, score_type = "wilcoxon_z", stringsAsFactors = FALSE
      )
    })
    res_df <- do.call(rbind, rows)
    res_df$padj <- stats::p.adjust(res_df$pval, method = "BH")
    attr(res_df, ".le_list") <- le_list
  }

  le_map <- attr(res_df, ".le_list")
  attr(res_df, ".le_list") <- NULL

  has_igraph <- requireNamespace("igraph", quietly = TRUE)
  res_df$source <- vapply(res_df$pathway, function(nm) as.character(pw_list[[nm]]$source %||% "Curated"), character(1))
  res_df$pathway_id <- vapply(res_df$pathway, function(nm) as.character(pw_list[[nm]]$pathway_id %||% nm), character(1))
  res_df$total_size <- vapply(res_df$pathway, function(nm) as.integer(length(pw_sets[[nm]])), integer(1))

  res_df$pathway_impact <- vapply(res_df$pathway, function(nm) {
    pw <- pw_list[[nm]]
    mets_all <- pw_sets[[nm]]
    matched_mets <- intersect(mets_all, names(ranks))
    impact_nodes <- le_map[[nm]]
    if (is.null(impact_nodes) || length(impact_nodes) == 0L) impact_nodes <- matched_mets

    if (!is.null(pw$edges) && is.matrix(pw$edges) && nrow(pw$edges) > 0L && has_igraph) {
      g <- tryCatch(igraph::graph_from_edgelist(pw$edges, directed = FALSE), error = function(e) NULL)
      if (!is.null(g) && igraph::vcount(g) > 0L) {
        bet <- igraph::betweenness(g, directed = FALSE, normalized = FALSE)
        deg <- igraph::degree(g)
        bet_n <- bet / max(sum(bet), 1e-12)
        deg_n <- deg / max(sum(deg), 1e-12)
        w <- 0.5 * bet_n + 0.5 * deg_n
        w_sum <- sum(w)
        if (w_sum > 0) {
          w <- w / w_sum
        } else {
          w <- stats::setNames(rep(1 / length(w), length(w)), names(w))
        }
        return(min(1, max(0, sum(w[names(w) %in% impact_nodes]))))
      }
    }
    min(1, length(matched_mets) / max(1L, length(mets_all)))
  }, numeric(1))

  res_df$hit_ratio <- round(res_df$size / pmax(1L, res_df$total_size), 4)

  cols_order <- c(
    "pathway", "source", "pathway_id", "NES", "pval", "padj",
    "size", "total_size", "hit_ratio", "pathway_impact", "leading_edge", "engine"
  )
  res_df <- res_df[, cols_order, drop = FALSE]
  res_df <- res_df[order(res_df$padj, -res_df$pathway_impact, -abs(res_df$NES)), , drop = FALSE]
  rownames(res_df) <- NULL

  list(
    table = res_df,
    n_matched = n_matched_unique,
    n_pathways = nrow(res_df),
    engine = engine,
    fdr_thresh = fdr_thresh
  )
}

#' MetaboAnalyst-style Metabolomics MSEA Topology Bubble Plot (F-23 / A-PM-12)
#'
#' @param msea_res Output list of [ts_metabolomics_msea()] or its `$table` data.frame.
#' @param top_n Maximum pathways to display (ordered by padj, impact).
#' @param padj_cutoff FDR threshold summarized in subtitle (and horizontal cutoff
#'   when `y_metric = "padj"`).
#' @param impact_cutoff Topology impact vertical quadrant guide line in `[0, 1]`
#'   (default `0.10`, set `NULL` or `0` to omit).
#' @param y_metric Y-axis significance scale: `"pval"` (default, `-log10(p)`)
#'   or `"padj"` (`-log10(FDR)`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_metabolomics_msea_bubble <- function(msea_res, top_n = 15L,
                                             padj_cutoff = 0.25,
                                             impact_cutoff = 0.10,
                                             y_metric = c("pval", "padj"),
                                             title = NULL) {
  y_metric <- match.arg(y_metric)
  df <- if (is.list(msea_res) && !is.data.frame(msea_res)) msea_res$table else msea_res
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "Metabolomics MSEA — no enriched pathways"))
  }
  df <- utils::head(df, as.integer(top_n))
  y_raw <- if (identical(y_metric, "padj") && "padj" %in% colnames(df)) df$padj else df$pval
  y_cut <- if (identical(y_metric, "padj")) padj_cutoff else 0.05
  df$neg_log_p <- -log10(pmax(y_raw, 1e-300))
  n_sig <- sum(df$padj <= padj_cutoff, na.rm = TRUE)
  eng_lbl <- paste(unique(df$engine), collapse = "/")

  use_imp_cut <- !is.null(impact_cutoff) && is.numeric(impact_cutoff) &&
    length(impact_cutoff) == 1L && is.finite(impact_cutoff) &&
    impact_cutoff > 0 && impact_cutoff <= 1
  sub_txt <- if (use_imp_cut) {
    n_quad <- sum(y_raw <= y_cut & df$pathway_impact >= impact_cutoff, na.rm = TRUE)
    sprintf("%d/%d pathways at FDR <= %.2f | high-impact (>= %.2f): %d | engine: %s",
            n_sig, nrow(df), padj_cutoff, impact_cutoff, n_quad, eng_lbl)
  } else {
    sprintf("%d/%d pathways at FDR <= %.2f | engine: %s", n_sig, nrow(df), padj_cutoff, eng_lbl)
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$pathway_impact,
      y = .data$neg_log_p,
      size = .data$size,
      fill = .data$NES
    )
  ) +
    ggplot2::geom_hline(yintercept = -log10(y_cut), linetype = "dashed", color = "#6B7280")
  if (use_imp_cut) {
    p <- p + ggplot2::geom_vline(xintercept = impact_cutoff, linetype = "dashed", color = "#9CA3AF")
  }
  p <- p +
    ggplot2::geom_point(shape = 21, color = "#1F2937", stroke = 0.6, alpha = 0.88) +
    ggplot2::scale_fill_gradient2(low = "#2C7BB6", mid = "#F7F7F7", high = "#D7191C", midpoint = 0) +
    ggplot2::scale_size_continuous(range = c(3.5, 11)) +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = "Pathway Topology Impact (igraph centrality)",
      y = if (identical(y_metric, "padj")) expression(-log[10](FDR)) else expression(-log[10](p)),
      size = "Matched Hits",
      fill = "NES",
      title = title %||% "Metabolomics MSEA & Topology Impact (Reactome / WikiPathways)",
      subtitle = sub_txt
    )

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      ggplot2::aes(label = .data$pathway),
      size = 3.2, max.overlaps = 15, box.padding = 0.4, seed = 42
    )
  } else {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = .data$pathway),
      size = 3.0, vjust = -1.0, check_overlap = TRUE
    )
  }
  p
}

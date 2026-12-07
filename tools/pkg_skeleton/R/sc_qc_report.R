# =============================================================================
# tools/pkg_skeleton/R/sc_qc_report.R
# BK-82: Standardized Multi-Sample Single-Cell QC Report (SCTK-QC style)
# =============================================================================

#' Compute standardized multi-sample single-cell QC metrics (BK-82).
#'
#' Summarizes per-sample and global QC metrics (cell counts, detected genes,
#' UMIs, mitochondrial %, ribosomal %, optional doublet rate & ambient RNA
#' fraction) and flags cells passing donor/sample thresholds.
#'
#' @param obj Seurat object.
#' @param sample_col Metadata column identifying sample/donor (default `"orig.ident"`).
#' @param mito_pattern Regex for mitochondrial genes (default `"^MT-"`).
#' @param ribo_pattern Regex for ribosomal genes (default `"^RP[SL]"`).
#' @param doublets_col Optional metadata column with doublet calls (`TRUE`/`"doublet"`).
#' @param ambient_col Optional metadata column with ambient RNA contamination fraction.
#' @param min_features Minimum genes per cell for QC pass (default `200L`).
#' @param max_features Maximum genes per cell for QC pass (default `Inf`).
#' @param max_mito Maximum mitochondrial percentage for QC pass (default `20`).
#' @return Named list `(per_sample, global, thresholds, cell_pass)`.
sc_qc_compute_sample_metrics <- function(obj,
                                         sample_col = "orig.ident",
                                         mito_pattern = "^MT-",
                                         ribo_pattern = "^RP[SL]",
                                         doublets_col = NULL,
                                         ambient_col = NULL,
                                         min_features = 200L,
                                         max_features = Inf,
                                         max_mito = 20) {
  if (is.null(obj) || !inherits(obj, "Seurat")) {
    stop(errorCondition("obj doit être un objet Seurat valide.", class = "sc_qc_error"))
  }
  meta <- obj@meta.data
  if (!sample_col %in% colnames(meta)) {
    meta[[sample_col]] <- rep("sample_1", nrow(meta))
  }
  samples <- as.character(meta[[sample_col]])
  samples[is.na(samples) | !nzchar(samples)] <- "unknown"

  n_feat <- suppressWarnings(as.numeric(meta$nFeature_RNA %||% rep(NA_real_, nrow(meta))))
  n_umi  <- suppressWarnings(as.numeric(meta$nCount_RNA %||% rep(NA_real_, nrow(meta))))

  pct_mt <- if ("percent.mt" %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta$percent.mt))
  } else {
    tryCatch(as.numeric(Seurat::PercentageFeatureSet(obj, pattern = mito_pattern)[, 1L]),
             error = function(e) rep(0, nrow(meta)))
  }
  pct_rb <- if ("percent.rb" %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta$percent.rb))
  } else {
    tryCatch(as.numeric(Seurat::PercentageFeatureSet(obj, pattern = ribo_pattern)[, 1L]),
             error = function(e) rep(0, nrow(meta)))
  }

  is_doublet <- if (!is.null(doublets_col) && doublets_col %in% colnames(meta)) {
    vals <- tolower(as.character(meta[[doublets_col]]))
    vals %in% c("true", "1", "doublet", "yes")
  } else {
    rep(FALSE, nrow(meta))
  }

  amb_vals <- if (!is.null(ambient_col) && ambient_col %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta[[ambient_col]]))
  } else {
    rep(NA_real_, nrow(meta))
  }

  cell_pass <- !is.na(n_feat) & n_feat >= min_features & n_feat <= max_features &
    !is.na(pct_mt) & pct_mt <= max_mito & !is_doublet

  summarize_subset <- function(idx, label) {
    n_tot <- length(idx)
    n_pass <- sum(cell_pass[idx], na.rm = TRUE)
    data.frame(
      sample = label,
      n_cells = n_tot,
      median_genes = round(stats::median(n_feat[idx], na.rm = TRUE), 1),
      median_umi = round(stats::median(n_umi[idx], na.rm = TRUE), 1),
      median_pct_mito = round(stats::median(pct_mt[idx], na.rm = TRUE), 2),
      median_pct_ribo = round(stats::median(pct_rb[idx], na.rm = TRUE), 2),
      doublet_rate_pct = if (!is.null(doublets_col) && doublets_col %in% colnames(meta)) {
        round(100 * mean(is_doublet[idx], na.rm = TRUE), 2)
      } else NA_real_,
      ambient_median = if (!is.null(ambient_col) && ambient_col %in% colnames(meta)) {
        round(stats::median(amb_vals[idx], na.rm = TRUE), 4)
      } else NA_real_,
      pass_qc_n = n_pass,
      pass_qc_pct = if (n_tot > 0L) round(100 * n_pass / n_tot, 1) else 0,
      stringsAsFactors = FALSE
    )
  }

  uniq_s <- unique(samples)
  per_sample <- do.call(rbind, lapply(uniq_s, function(s) summarize_subset(which(samples == s), s)))
  rownames(per_sample) <- NULL
  global <- summarize_subset(seq_len(nrow(meta)), "ALL_SAMPLES")

  list(
    per_sample = per_sample,
    global     = global,
    thresholds = list(
      sample_col   = sample_col,
      min_features = min_features,
      max_features = max_features,
      max_mito     = max_mito,
      doublets_col = doublets_col,
      ambient_col  = ambient_col
    ),
    cell_pass  = cell_pass
  )
}

#' Filter a Seurat object using donor/sample QC thresholds (BK-82).
#'
#' @param obj Seurat object.
#' @inheritParams sc_qc_compute_sample_metrics
#' @param drop_doublets Logical (default TRUE): drop cells flagged in `doublets_col`.
#' @return Named list `(object, before_n, after_n, dropped_n, qc_summary)`.
sc_qc_filter_by_donor <- function(obj,
                                  sample_col = "orig.ident",
                                  min_features = 200L,
                                  max_features = Inf,
                                  max_mito = 20,
                                  drop_doublets = TRUE,
                                  doublets_col = NULL) {
  dcol <- if (isTRUE(drop_doublets)) doublets_col else NULL
  qc_sum <- sc_qc_compute_sample_metrics(
    obj,
    sample_col = sample_col,
    doublets_col = dcol,
    min_features = min_features,
    max_features = max_features,
    max_mito = max_mito
  )
  keep <- colnames(obj)[qc_sum$cell_pass]
  if (length(keep) == 0L) {
    stop(errorCondition("Aucune cellule ne passe les seuils QC spécifiés.", class = "sc_qc_error"))
  }
  filtered <- subset(obj, cells = keep)
  list(
    object     = filtered,
    before_n   = as.integer(ncol(obj)),
    after_n    = as.integer(ncol(filtered)),
    dropped_n  = as.integer(ncol(obj) - ncol(filtered)),
    qc_summary = qc_sum
  )
}

#' Build a standalone offline HTML QC report (BK-82 / SCTK-QC style).
#'
#' @param qc_summary Output list from `sc_qc_compute_sample_metrics()`.
#' @param title Report title string.
#' @return Character scalar containing complete HTML document.
sc_qc_build_html_report <- function(qc_summary, title = "Biomentat Single-Cell QC Report") {
  if (is.null(qc_summary) || !is.list(qc_summary) || is.null(qc_summary$per_sample)) {
    stop(errorCondition("qc_summary invalide pour sc_qc_build_html_report().", class = "sc_qc_error"))
  }
  df <- rbind(qc_summary$global, qc_summary$per_sample)
  hdr_cells <- lapply(colnames(df), function(cn) htmltools::tags$th(cn))
  body_rows <- lapply(seq_len(nrow(df)), function(i) {
    cells <- lapply(seq_len(ncol(df)), function(j) {
      val <- df[i, j]
      txt <- if (is.na(val)) "NA" else as.character(val)
      htmltools::tags$td(txt)
    })
    htmltools::tags$tr(cells)
  })
  th <- qc_summary$thresholds
  doc <- htmltools::tags$html(
    htmltools::tags$head(
      htmltools::tags$meta(charset = "utf-8"),
      htmltools::tags$title(title),
      htmltools::tags$style(
        "body{font-family:system-ui,sans-serif;margin:24px;color:#1e293b;} table{border-collapse:collapse;width:100%;margin-top:16px;} th,td{border:1px solid #cbd5e1;padding:6px 10px;text-align:right;} th:first-child,td:first-child{text-align:left;font-weight:600;} th{background:#f1f5f9;}"
      )
    ),
    htmltools::tags$body(
      htmltools::tags$h1(title),
      htmltools::tags$p(sprintf(
        "Thresholds — sample_col: %s | min_features: %s | max_features: %s | max_mito: %s%%",
        th$sample_col, th$min_features, th$max_features, th$max_mito
      )),
      htmltools::tags$table(
        htmltools::tags$thead(htmltools::tags$tr(hdr_cells)),
        htmltools::tags$tbody(body_rows)
      )
    )
  )
  as.character(htmltools::renderTags(doc)$html)
}

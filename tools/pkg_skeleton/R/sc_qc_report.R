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
    tryCatch({
      res_mt <- Seurat::PercentageFeatureSet(obj, pattern = mito_pattern)
      if (is.data.frame(res_mt) || is.matrix(res_mt)) as.numeric(res_mt[, 1L]) else as.numeric(res_mt)
    }, error = function(e) rep(0, nrow(meta)))
  }
  pct_rb <- if ("percent.rb" %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta$percent.rb))
  } else {
    tryCatch({
      res_rb <- Seurat::PercentageFeatureSet(obj, pattern = ribo_pattern)
      if (is.data.frame(res_rb) || is.matrix(res_rb)) as.numeric(res_rb[, 1L]) else as.numeric(res_rb)
    }, error = function(e) rep(0, nrow(meta)))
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

  uniq_s <- unique(samples)
  idx_list <- c(lapply(uniq_s, function(s) which(samples == s)), list(seq_len(nrow(meta))))
  lbl_list <- c(uniq_s, "ALL_SAMPLES")
  rows_list <- lapply(seq_along(idx_list), function(k) {
    idx <- idx_list[[k]]
    label <- lbl_list[k]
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
  })
  per_sample <- do.call(rbind, rows_list[seq_along(uniq_s)])
  rownames(per_sample) <- NULL
  global <- rows_list[[length(rows_list)]]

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

# =============================================================================
# A-SC-16 (Trailmaker): Step-by-Step QC Wizard w/ Pre- vs Post-Filter Stats
# =============================================================================

#' Preview step-by-step Trailmaker-style SC QC wizard attrition & pre/post stats (A-SC-16).
#'
#' Evaluates sequential QC filters across 3 filtering stages (Genes & UMI,
#' Mitochondrial & Ribosomal %, Doublets & Ambient RNA) and computes both a
#' cumulative attrition funnel and an exact Pre-filter vs Post-filter summary
#' table (globally and per sample).
#'
#' @param obj Seurat object.
#' @param sample_col Metadata column identifying sample/donor (default `"orig.ident"`).
#' @param min_features Minimum detected genes per cell (default `200L`).
#' @param max_features Maximum detected genes per cell (default `8000L`).
#' @param min_counts Minimum UMI counts per cell (default `0L`).
#' @param max_counts Maximum UMI counts per cell (default `Inf`).
#' @param max_mito Maximum mitochondrial percentage (default `20`).
#' @param max_ribo Maximum ribosomal percentage (default `100`).
#' @param drop_doublets Logical: exclude doublet-flagged cells (default `FALSE`).
#' @param doublets_col Optional metadata column with doublet calls.
#' @param max_ambient Maximum ambient RNA fraction in `[0, 1]` (default `1`).
#' @param ambient_col Optional metadata column with ambient RNA fraction.
#' @return Named list `(funnel, pre_post, per_sample, cell_pass, before_n, after_n,
#'   dropped_n, thresholds, cell_metrics_df)`.
ts_sc_qc_wizard_preview <- function(obj,
                                    sample_col = "orig.ident",
                                    min_features = 200L,
                                    max_features = 8000L,
                                    min_counts = 0L,
                                    max_counts = Inf,
                                    max_mito = 20,
                                    max_ribo = 100,
                                    drop_doublets = FALSE,
                                    doublets_col = NULL,
                                    max_ambient = 1,
                                    ambient_col = NULL) {
  if (is.null(obj) || !inherits(obj, "Seurat")) {
    stop(errorCondition("obj doit être un objet Seurat valide.", class = "sc_qc_wizard_error"))
  }
  if (ncol(obj) < 1L) {
    stop(errorCondition("L'objet Seurat ne contient aucune cellule.", class = "sc_qc_wizard_error"))
  }

  num_specs <- list(
    list(val = min_features, nm = "min_features", allow_inf = FALSE),
    list(val = max_features, nm = "max_features", allow_inf = TRUE),
    list(val = min_counts,   nm = "min_counts",   allow_inf = FALSE),
    list(val = max_counts,   nm = "max_counts",   allow_inf = TRUE),
    list(val = max_mito,     nm = "max_mito",     allow_inf = FALSE),
    list(val = max_ribo,     nm = "max_ribo",     allow_inf = FALSE),
    list(val = max_ambient,  nm = "max_ambient",  allow_inf = FALSE)
  )
  for (sp in num_specs) {
    if (!is.numeric(sp$val) || length(sp$val) != 1L || is.na(sp$val) || is.nan(sp$val)) {
      stop(errorCondition(paste0("Paramètre numérique invalide pour ", sp$nm, "."), class = "sc_qc_wizard_error"))
    }
    if (!sp$allow_inf && !is.finite(sp$val)) {
      stop(errorCondition(paste0("Paramètre ", sp$nm, " doit être fini."), class = "sc_qc_wizard_error"))
    }
  }
  min_features <- as.numeric(min_features)
  max_features <- as.numeric(max_features)
  min_counts   <- as.numeric(min_counts)
  max_counts   <- as.numeric(max_counts)
  max_mito     <- as.numeric(max_mito)
  max_ribo     <- as.numeric(max_ribo)
  max_ambient  <- as.numeric(max_ambient)

  if (min_features < 0 || min_features > max_features) {
    stop(errorCondition(paste0("Bornes gènes invalides : min_features (", min_features,
                               ") doit être >= 0 et <= max_features (", max_features, ")."),
                        class = "sc_qc_wizard_error"))
  }
  if (min_counts < 0 || min_counts > max_counts) {
    stop(errorCondition(paste0("Bornes UMI invalides : min_counts (", min_counts,
                               ") doit être >= 0 et <= max_counts (", max_counts, ")."),
                        class = "sc_qc_wizard_error"))
  }
  if (max_mito < 0 || max_mito > 100) {
    stop(errorCondition(paste0("max_mito (", max_mito, ") doit être dans [0, 100]."),
                        class = "sc_qc_wizard_error"))
  }
  if (max_ribo < 0 || max_ribo > 100) {
    stop(errorCondition(paste0("max_ribo (", max_ribo, ") doit être dans [0, 100]."),
                        class = "sc_qc_wizard_error"))
  }
  if (max_ambient < 0 || max_ambient > 1) {
    stop(errorCondition(paste0("max_ambient (", max_ambient, ") doit être dans [0, 1]."),
                        class = "sc_qc_wizard_error"))
  }

  meta <- obj@meta.data
  if (is.null(sample_col) || !nzchar(sample_col) || !sample_col %in% colnames(meta)) {
    sample_col <- if ("orig.ident" %in% colnames(meta)) "orig.ident" else "sample_fallback"
    if (!sample_col %in% colnames(meta)) {
      meta[[sample_col]] <- rep("sample_1", nrow(meta))
    }
  }
  samples <- as.character(meta[[sample_col]])
  samples[is.na(samples) | !nzchar(samples)] <- "unknown"

  n_feat <- if ("nFeature_RNA" %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta$nFeature_RNA))
  } else {
    tryCatch({
      cnt <- SeuratObject::GetAssayData(obj, layer = "counts")
      as.numeric(Matrix::colSums(cnt > 0))
    }, error = function(e) rep(NA_real_, nrow(meta)))
  }

  n_umi <- if ("nCount_RNA" %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta$nCount_RNA))
  } else {
    tryCatch({
      cnt <- SeuratObject::GetAssayData(obj, layer = "counts")
      as.numeric(Matrix::colSums(cnt))
    }, error = function(e) rep(NA_real_, nrow(meta)))
  }

  pct_mt <- if ("percent.mt" %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta$percent.mt))
  } else {
    mito_pat <- if (any(grepl("^MT-", rownames(obj)))) "^MT-" else if (any(grepl("^mt-", rownames(obj)))) "^mt-" else "^MT-"
    tryCatch({
      res_mt <- Seurat::PercentageFeatureSet(obj, pattern = mito_pat)
      if (is.data.frame(res_mt) || is.matrix(res_mt)) as.numeric(res_mt[, 1L]) else as.numeric(res_mt)
    }, error = function(e) rep(0, nrow(meta)))
  }
  pct_mt[is.na(pct_mt)] <- 0

  pct_rb <- if ("percent.rb" %in% colnames(meta)) {
    suppressWarnings(as.numeric(meta$percent.rb))
  } else {
    ribo_pat <- if (any(grepl("^RP[SL]", rownames(obj)))) "^RP[SL]" else if (any(grepl("^Rp[sl]", rownames(obj)))) "^Rp[sl]" else "^RP[SL]"
    tryCatch({
      res_rb <- Seurat::PercentageFeatureSet(obj, pattern = ribo_pat)
      if (is.data.frame(res_rb) || is.matrix(res_rb)) as.numeric(res_rb[, 1L]) else as.numeric(res_rb)
    }, error = function(e) rep(0, nrow(meta)))
  }
  pct_rb[is.na(pct_rb)] <- 0

  has_doublets <- !is.null(doublets_col) && nzchar(doublets_col) && doublets_col %in% colnames(meta)
  is_doublet <- if (has_doublets) {
    vals <- tolower(as.character(meta[[doublets_col]]))
    vals %in% c("true", "1", "doublet", "yes")
  } else {
    rep(FALSE, nrow(meta))
  }

  has_ambient <- !is.null(ambient_col) && nzchar(ambient_col) && ambient_col %in% colnames(meta)
  amb_vals <- if (has_ambient) {
    suppressWarnings(as.numeric(meta[[ambient_col]]))
  } else {
    rep(NA_real_, nrow(meta))
  }

  n_total <- as.integer(nrow(meta))
  pass_step1 <- !is.na(n_feat) & n_feat >= min_features & n_feat <= max_features &
    !is.na(n_umi) & n_umi >= min_counts & n_umi <= max_counts
  pass_step2 <- pass_step1 & pct_mt <= max_mito & pct_rb <= max_ribo
  pass_step3 <- pass_step2 &
    (!isTRUE(drop_doublets) | !is_doublet) &
    (is.na(amb_vals) | amb_vals <= max_ambient)
  cell_pass <- pass_step3

  n_s1 <- as.integer(sum(pass_step1))
  n_s2 <- as.integer(sum(pass_step2))
  n_s3 <- as.integer(sum(pass_step3))

  funnel <- data.frame(
    step_id = c("raw", "step1_genes_umi", "step2_mito_ribo", "step3_doublets_ambient", "final_pass"),
    step_label = c("0. Données brutes", "1. Gènes & UMI", "2. Mito & Ribo", "3. Doublets & Ambiant", "4. Final conservé"),
    n_cells_remaining = c(n_total, n_s1, n_s2, n_s3, n_s3),
    n_cells_dropped_step = c(0L, n_total - n_s1, n_s1 - n_s2, n_s2 - n_s3, 0L),
    pct_retained_cumulative = round(100 * c(n_total, n_s1, n_s2, n_s3, n_s3) / n_total, 2),
    stringsAsFactors = FALSE
  )

  pre_vals <- c(
    as.numeric(n_total),
    round(if (any(is.finite(n_feat))) stats::median(n_feat[is.finite(n_feat)]) else NA_real_, 1),
    round(if (any(is.finite(n_umi))) stats::median(n_umi[is.finite(n_umi)]) else NA_real_, 1),
    round(if (any(is.finite(pct_mt))) stats::median(pct_mt[is.finite(pct_mt)]) else NA_real_, 2),
    round(if (any(is.finite(pct_rb))) stats::median(pct_rb[is.finite(pct_rb)]) else NA_real_, 2),
    as.numeric(length(unique(samples)))
  )
  post_vals <- if (n_s3 > 0L) {
    nf_p <- n_feat[cell_pass]; nu_p <- n_umi[cell_pass]; mt_p <- pct_mt[cell_pass]; rb_p <- pct_rb[cell_pass]
    c(
      as.numeric(n_s3),
      round(if (any(is.finite(nf_p))) stats::median(nf_p[is.finite(nf_p)]) else NA_real_, 1),
      round(if (any(is.finite(nu_p))) stats::median(nu_p[is.finite(nu_p)]) else NA_real_, 1),
      round(if (any(is.finite(mt_p))) stats::median(mt_p[is.finite(mt_p)]) else NA_real_, 2),
      round(if (any(is.finite(rb_p))) stats::median(rb_p[is.finite(rb_p)]) else NA_real_, 2),
      as.numeric(length(unique(samples[cell_pass])))
    )
  } else {
    c(0, NA_real_, NA_real_, NA_real_, NA_real_, 0)
  }
  delta_vals <- round(post_vals - pre_vals, 2)
  pct_chg <- ifelse(is.finite(pre_vals) & pre_vals != 0 & is.finite(delta_vals),
                    round(100 * delta_vals / pre_vals, 2),
                    NA_real_)

  pre_post <- data.frame(
    metric = c("Cells", "Median Genes", "Median UMIs", "Median % Mito", "Median % Ribo", "Samples"),
    pre = pre_vals,
    post = post_vals,
    delta = delta_vals,
    pct_change = pct_chg,
    stringsAsFactors = FALSE
  )

  uniq_s <- unique(samples)
  per_sample <- do.call(rbind, lapply(uniq_s, function(s) {
    idx_pre <- which(samples == s)
    idx_post <- idx_pre[cell_pass[idx_pre]]
    n_pre_s <- length(idx_pre)
    n_post_s <- length(idx_post)
    nf_pre <- n_feat[idx_pre]; nu_pre <- n_umi[idx_pre]; mt_pre <- pct_mt[idx_pre]; rb_pre <- pct_rb[idx_pre]
    nf_pst <- n_feat[idx_post]; nu_pst <- n_umi[idx_post]; mt_pst <- pct_mt[idx_post]; rb_pst <- pct_rb[idx_post]
    data.frame(
      sample = s,
      pre_cells = as.integer(n_pre_s),
      post_cells = as.integer(n_post_s),
      dropped_cells = as.integer(n_pre_s - n_post_s),
      pct_retained = if (n_pre_s > 0L) round(100 * n_post_s / n_pre_s, 1) else 0,
      pre_median_genes = round(if (any(is.finite(nf_pre))) stats::median(nf_pre[is.finite(nf_pre)]) else NA_real_, 1),
      post_median_genes = if (n_post_s > 0L && any(is.finite(nf_pst))) round(stats::median(nf_pst[is.finite(nf_pst)]), 1) else NA_real_,
      pre_median_umi = round(if (any(is.finite(nu_pre))) stats::median(nu_pre[is.finite(nu_pre)]) else NA_real_, 1),
      post_median_umi = if (n_post_s > 0L && any(is.finite(nu_pst))) round(stats::median(nu_pst[is.finite(nu_pst)]), 1) else NA_real_,
      pre_median_pct_mito = round(if (any(is.finite(mt_pre))) stats::median(mt_pre[is.finite(mt_pre)]) else NA_real_, 2),
      post_median_pct_mito = if (n_post_s > 0L && any(is.finite(mt_pst))) round(stats::median(mt_pst[is.finite(mt_pst)]), 2) else NA_real_,
      pre_median_pct_ribo = round(if (any(is.finite(rb_pre))) stats::median(rb_pre[is.finite(rb_pre)]) else NA_real_, 2),
      post_median_pct_ribo = if (n_post_s > 0L && any(is.finite(rb_pst))) round(stats::median(rb_pst[is.finite(rb_pst)]), 2) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
  rownames(per_sample) <- NULL

  cell_metrics_df <- data.frame(
    cell_id = colnames(obj),
    sample = samples,
    nFeature_RNA = n_feat,
    nCount_RNA = n_umi,
    percent.mt = pct_mt,
    percent.rb = pct_rb,
    is_doublet = is_doublet,
    ambient = amb_vals,
    cell_pass = cell_pass,
    stringsAsFactors = FALSE
  )

  list(
    funnel = funnel,
    pre_post = pre_post,
    per_sample = per_sample,
    cell_pass = cell_pass,
    before_n = n_total,
    after_n = n_s3,
    dropped_n = as.integer(n_total - n_s3),
    thresholds = list(
      sample_col = sample_col,
      min_features = min_features,
      max_features = max_features,
      min_counts = min_counts,
      max_counts = max_counts,
      max_mito = max_mito,
      max_ribo = max_ribo,
      drop_doublets = isTRUE(drop_doublets),
      doublets_col = if (has_doublets) doublets_col else NULL,
      max_ambient = max_ambient,
      ambient_col = if (has_ambient) ambient_col else NULL
    ),
    cell_metrics_df = cell_metrics_df
  )
}

#' Apply a Trailmaker-style QC wizard preview onto a Seurat object (A-SC-16).
#'
#' Refuses cleanly when zero cells pass (`sc_qc_wizard_error`), preventing empty
#' Seurat object commits.
#'
#' @param obj Seurat object.
#' @param wizard_res Result list from `ts_sc_qc_wizard_preview()`.
#' @return Named list `(object, before_n, after_n, dropped_n, pre_post, funnel)`.
ts_sc_qc_wizard_apply <- function(obj, wizard_res) {
  if (is.null(obj) || !inherits(obj, "Seurat")) {
    stop(errorCondition("obj doit être un objet Seurat valide.", class = "sc_qc_wizard_error"))
  }
  if (is.null(wizard_res) || !is.list(wizard_res) || is.null(wizard_res$cell_pass)) {
    stop(errorCondition("wizard_res invalide pour ts_sc_qc_wizard_apply().", class = "sc_qc_wizard_error"))
  }
  if (length(wizard_res$cell_pass) != ncol(obj)) {
    stop(errorCondition("wizard_res$cell_pass ne correspond pas au nombre de cellules de obj.",
                        class = "sc_qc_wizard_error"))
  }
  n_keep <- sum(wizard_res$cell_pass, na.rm = TRUE)
  if (n_keep == 0L) {
    stop(errorCondition("Aucune cellule ne passe les filtres QC — ajustez les seuils.",
                        class = "sc_qc_wizard_error"))
  }
  keep_cells <- colnames(obj)[wizard_res$cell_pass]
  filtered <- subset(obj, cells = keep_cells)
  list(
    object = filtered,
    before_n = as.integer(ncol(obj)),
    after_n = as.integer(ncol(filtered)),
    dropped_n = as.integer(ncol(obj) - ncol(filtered)),
    pre_post = wizard_res$pre_post,
    funnel = wizard_res$funnel
  )
}

#' Plot the step-by-step Trailmaker QC attrition funnel (A-SC-16).
#'
#' @param wizard_res Result list from `ts_sc_qc_wizard_preview()`.
#' @param title Optional plot title.
#' @return A `ggplot` object.
ts_plot_sc_qc_wizard_funnel <- function(wizard_res, title = NULL) {
  if (is.null(wizard_res) || !is.list(wizard_res) || !is.data.frame(wizard_res$funnel)) {
    stop(errorCondition("wizard_res invalide pour ts_plot_sc_qc_wizard_funnel().",
                        class = "sc_qc_wizard_error"))
  }
  df <- wizard_res$funnel
  before_n <- max(1L, as.integer(if (!is.null(wizard_res$before_n)) wizard_res$before_n else df$n_cells_remaining[1L]))
  df$step_label <- factor(df$step_label, levels = rev(df$step_label))
  df$cum_dropped <- pmax(0L, before_n - df$n_cells_remaining)
  df$label_txt <- sprintf("%d (%.1f%%)", df$n_cells_remaining, df$pct_retained_cumulative)

  long_df <- rbind(
    data.frame(
      step_label = df$step_label,
      status = "Conservées",
      count = df$n_cells_remaining,
      stringsAsFactors = FALSE
    ),
    data.frame(
      step_label = df$step_label,
      status = "Écartées (cumul)",
      count = df$cum_dropped,
      stringsAsFactors = FALSE
    )
  )
  long_df$status <- factor(long_df$status, levels = c("Écartées (cumul)", "Conservées"))

  plot_title <- if (!is.null(title) && nzchar(title)) title else "Entonnoir QC pas-à-pas (Trailmaker)"
  ggplot2::ggplot(long_df, ggplot2::aes(x = .data$step_label, y = .data$count, fill = .data$status)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_text(
      data = df,
      ggplot2::aes(x = .data$step_label, y = .data$n_cells_remaining, label = .data$label_txt),
      inherit.aes = FALSE,
      hjust = -0.08,
      size = 3.3,
      color = "#0F172A"
    ) +
    ggplot2::coord_flip(ylim = c(0, before_n * 1.22)) +
    ggplot2::scale_fill_manual(values = c("Conservées" = "#0D9488", "Écartées (cumul)" = "#E2E8F0")) +
    ggplot2::labs(
      title = plot_title,
      subtitle = sprintf("Total initial : %d | Conservées : %d | Écartées : %d",
                         before_n,
                         as.integer(if (!is.null(wizard_res$after_n)) wizard_res$after_n else df$n_cells_remaining[nrow(df)]),
                         as.integer(if (!is.null(wizard_res$dropped_n)) wizard_res$dropped_n else 0L)),
      x = NULL,
      y = "Nombre de cellules",
      fill = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

#' Plot Pre-filter vs Post-filter cell metric distributions (A-SC-16).
#'
#' @param wizard_res Result list from `ts_sc_qc_wizard_preview()`.
#' @param metric One of `"nFeature_RNA"`, `"nCount_RNA"`, `"percent.mt"`, `"percent.rb"`.
#' @param title Optional plot title.
#' @return A `ggplot` object.
ts_plot_sc_qc_pre_post <- function(wizard_res,
                                   metric = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
                                   title = NULL) {
  if (is.null(wizard_res) || !is.list(wizard_res) || !is.data.frame(wizard_res$cell_metrics_df)) {
    stop(errorCondition("wizard_res invalide pour ts_plot_sc_qc_pre_post().",
                        class = "sc_qc_wizard_error"))
  }
  metric <- match.arg(metric)
  cmd <- wizard_res$cell_metrics_df
  vals_all <- suppressWarnings(as.numeric(cmd[[metric]]))
  ok_pre <- is.finite(vals_all)
  ok_post <- ok_pre & !is.na(cmd$cell_pass) & cmd$cell_pass

  pre_df <- if (any(ok_pre)) {
    data.frame(stage = "Pré-filtre", value = vals_all[ok_pre], stringsAsFactors = FALSE)
  } else {
    data.frame(stage = character(0), value = numeric(0), stringsAsFactors = FALSE)
  }
  post_df <- if (any(ok_post)) {
    data.frame(stage = "Post-filtre", value = vals_all[ok_post], stringsAsFactors = FALSE)
  } else {
    data.frame(stage = character(0), value = numeric(0), stringsAsFactors = FALSE)
  }
  plot_df <- rbind(pre_df, post_df)
  plot_df$stage <- factor(plot_df$stage, levels = c("Pré-filtre", "Post-filtre"))

  th <- wizard_res$thresholds
  vlines <- numeric(0)
  if (identical(metric, "nFeature_RNA")) {
    vlines <- c(th$min_features, if (is.finite(th$max_features)) th$max_features)
  } else if (identical(metric, "nCount_RNA")) {
    vlines <- c(th$min_counts, if (is.finite(th$max_counts)) th$max_counts)
  } else if (identical(metric, "percent.mt")) {
    vlines <- th$max_mito
  } else if (identical(metric, "percent.rb")) {
    vlines <- th$max_ribo
  }

  plot_title <- if (!is.null(title) && nzchar(title)) title else paste0("Distribution Pré vs Post-filtre : ", metric)

  can_dens_pre <- sum(ok_pre) >= 2L && isTRUE(stats::sd(pre_df$value) > 0)
  can_dens_post <- sum(ok_post) >= 2L && isTRUE(stats::sd(post_df$value) > 0)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$value, fill = .data$stage, color = .data$stage))
  if (can_dens_pre || can_dens_post) {
    dens_df <- rbind(
      if (can_dens_pre) pre_df else pre_df[0, , drop = FALSE],
      if (can_dens_post) post_df else post_df[0, , drop = FALSE]
    )
    p <- p + ggplot2::geom_density(data = dens_df, alpha = 0.28, linewidth = 0.8)
  } else if (nrow(plot_df) > 0L) {
    p <- p + ggplot2::geom_histogram(position = "identity", alpha = 0.35, bins = 20L)
  }

  if (length(vlines) > 0L) {
    for (vl in vlines) {
      p <- p + ggplot2::geom_vline(xintercept = vl, linetype = "dashed", color = "#DC2626", linewidth = 0.7)
    }
  }

  med_df <- do.call(rbind, lapply(levels(plot_df$stage), function(st) {
    sub_v <- plot_df$value[plot_df$stage == st]
    if (!length(sub_v)) return(NULL)
    data.frame(stage = factor(st, levels = levels(plot_df$stage)), med = stats::median(sub_v), stringsAsFactors = FALSE)
  }))
  if (!is.null(med_df) && nrow(med_df) > 0L) {
    p <- p + ggplot2::geom_vline(
      data = med_df,
      ggplot2::aes(xintercept = .data$med, color = .data$stage),
      linetype = "dotted",
      linewidth = 0.8,
      show.legend = FALSE
    )
  }

  p +
    ggplot2::scale_fill_manual(values = c("Pré-filtre" = "#64748B", "Post-filtre" = "#0EA5E9")) +
    ggplot2::scale_color_manual(values = c("Pré-filtre" = "#475569", "Post-filtre" = "#0284C7")) +
    ggplot2::labs(
      title = plot_title,
      subtitle = sprintf("Pré : n=%d | Post : n=%d", sum(ok_pre), sum(ok_post)),
      x = metric,
      y = "Densité",
      fill = NULL,
      color = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

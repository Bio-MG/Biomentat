# =============================================================================
# tools/pkg_skeleton/R/bulk_survival_glmnet.R — Pilot C ([sapho] Hidden Gem)
# Penalized Cox survival signatures (LASSO / Elastic-Net / Ridge) via glmnet.
# =============================================================================
# Companion module to bulk_survival.R (whose public API & contract remain
# 100% frozen). Pure R, zero Shiny dependency, strictly opt-in via
# requireNamespace("glmnet", quietly = TRUE).
# =============================================================================

.surv_glmnet_stop <- function(msg, state = "invalid_input") {
  stop(errorCondition(msg, class = "bulk_survival_glmnet_error", state = state))
}

#' Check whether optional glmnet backend is installed
#'
#' @return Logical scalar.
bulk_survival_glmnet_available <- function() {
  requireNamespace("glmnet", quietly = TRUE)
}

#' Fit cross-validated penalized Cox model (LASSO / Elastic-Net / Ridge)
#'
#' @param feature_matrix Numeric matrix or data.frame (`features x samples`)
#'   with column names covering `surv$samples`.
#' @param surv Validated survival list from `bulk_survival_validate_metadata()`.
#' @param alpha Elastic-net mixing parameter in `[0, 1]`: `1` = LASSO (default),
#'   `0.5` = Elastic-Net, `0` = Ridge.
#' @param nfolds Integer number of CV folds (default `5L`, min `3L`).
#' @param lambda_rule Selection rule for active signature: `"lambda.1se"`
#'   (default, parsimonious) or `"lambda.min"`.
#' @param max_features Integer cap on candidate features (default `500L`).
#' @param standardize Logical; standardize features before fitting (default `TRUE`).
#' @param seed Integer RNG seed for reproducible CV folds (default `42L`).
#' @return List with `type`, `status`, `alpha`, `lambda_rule`, `lambda_min`,
#'   `lambda_1se`, `lambda_used`, `c_index_min`, `c_index_1se`, `signature`
#'   (data.frame of non-zero `feature`, `coef`, `hr`), `risk_score` (named
#'   numeric vector), `n_obs`, `n_events`, `n_features_in`, `n_features_used`,
#'   `n_folds`, `warnings`, `provenance`, `timestamp_utc`.
bulk_survival_glmnet_fit <- function(feature_matrix,
                                     surv,
                                     alpha = 1,
                                     nfolds = 5L,
                                     lambda_rule = "lambda.1se",
                                     max_features = 500L,
                                     standardize = TRUE,
                                     seed = 42L) {
  if (!bulk_survival_glmnet_available()) {
    .surv_glmnet_stop(
      "bulk_survival_glmnet_fit() : le package optionnel 'glmnet' n'est pas installe.",
      state = "missing_dependency"
    )
  }
  if (is.null(surv) || !is.list(surv) ||
      !all(c("time", "status", "samples") %in% names(surv))) {
    .surv_glmnet_stop("bulk_survival_glmnet_fit() : objet 'surv' invalide (attendu : bulk_survival_validate_metadata()).")
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1) {
    .surv_glmnet_stop("bulk_survival_glmnet_fit() : alpha doit etre un scalaire numerique dans [0, 1].")
  }
  if (!is.character(lambda_rule) || length(lambda_rule) != 1L ||
      !(lambda_rule %in% c("lambda.1se", "lambda.min"))) {
    .surv_glmnet_stop("bulk_survival_glmnet_fit() : lambda_rule doit etre 'lambda.1se' ou 'lambda.min'.")
  }
  if (is.null(feature_matrix) || (!is.matrix(feature_matrix) && !is.data.frame(feature_matrix))) {
    .surv_glmnet_stop("bulk_survival_glmnet_fit() : feature_matrix doit etre une matrice ou un data.frame (variables x echantillons).")
  }
  fmat_raw <- as.matrix(feature_matrix)
  if (is.null(colnames(fmat_raw)) || is.null(rownames(fmat_raw))) {
    .surv_glmnet_stop("bulk_survival_glmnet_fit() : feature_matrix doit avoir rownames (variables) et colnames (echantillons).")
  }

  idx <- match(surv$samples, colnames(fmat_raw))
  if (anyNA(idx)) {
    .surv_glmnet_stop(sprintf(
      "bulk_survival_glmnet_fit() : %d echantillon(s) valide(s) absent(s) de feature_matrix.",
      sum(is.na(idx))
    ))
  }

  x_all <- t(fmat_raw[, idx, drop = FALSE])
  storage.mode(x_all) <- "double"
  n_features_in <- ncol(x_all)

  warnings_out <- character(0)
  if (n_features_in > as.integer(max_features)) {
    # Keep top-variance features up to max_features
    vars <- apply(x_all, 2L, stats::var, na.rm = TRUE)
    vars[!is.finite(vars)] <- -1
    keep_top <- order(vars, decreasing = TRUE)[seq_len(as.integer(max_features))]
    x_all <- x_all[, keep_top, drop = FALSE]
    warnings_out <- c(warnings_out, sprintf(
      "Selection top-%d variables les plus variables (sur %d).",
      as.integer(max_features), n_features_in
    ))
  }

  # Drop complete-case-invalid samples and constant/NA features
  ok_row <- is.finite(surv$time) & is.finite(surv$status) & surv$time > 0
  x_sub <- x_all[ok_row, , drop = FALSE]
  t_sub <- as.numeric(surv$time[ok_row])
  s_sub <- as.numeric(surv$status[ok_row])
  samp_sub <- surv$samples[ok_row]

  ok_col <- apply(x_sub, 2L, function(v) {
    all(is.finite(v)) && stats::sd(v) > 0
  })
  x_sub <- x_sub[, ok_col, drop = FALSE]

  if (ncol(x_sub) < 2L) {
    .surv_glmnet_stop(
      "bulk_survival_glmnet_fit() : au moins 2 variables finies et non constantes sont requises.",
      state = "invalid_input"
    )
  }

  n_events <- sum(s_sub == 1)
  if (nrow(x_sub) < 12L || n_events < 6L) {
    .surv_glmnet_stop(sprintf(
      "bulk_survival_glmnet_fit() : effectif insuffisant (n=%d, events=%d ; requis >= 12 obs et >= 6 events).",
      nrow(x_sub), n_events
    ), state = "min_events")
  }

  nf <- as.integer(nfolds)
  if (is.na(nf) || nf < 3L) nf <- 3L
  max_safe_folds <- max(3L, min(10L, as.integer(floor(n_events / 2))))
  if (nf > max_safe_folds) {
    nf <- max_safe_folds
    warnings_out <- c(warnings_out, sprintf(
      "nfolds ajuste a %d pour conserver des evenements dans chaque pli CV.", nf
    ))
  }

  y_surv <- survival::Surv(time = t_sub, event = s_sub)
  cv_fit <- tryCatch({
    foldid <- integer(nrow(x_sub))
    withr::with_seed(as.integer(seed), {
      ev_idx <- which(s_sub == 1L)
      ce_idx <- which(s_sub != 1L)
      if (length(ev_idx) > 0L) foldid[ev_idx] <- sample(rep_len(seq_len(nf), length(ev_idx)))
      if (length(ce_idx) > 0L) foldid[ce_idx] <- sample(rep_len(seq_len(nf), length(ce_idx)))
      glmnet::cv.glmnet(
        x = x_sub,
        y = y_surv,
        family = "cox",
        alpha = as.numeric(alpha),
        nfolds = nf,
        foldid = foldid,
        type.measure = "C",
        cox.ties = "efron",
        standardize = isTRUE(standardize)
      )
    })
  }, error = function(e) {
    .surv_glmnet_stop(
      paste0("bulk_survival_glmnet_fit() : echec glmnet::cv.glmnet — ", conditionMessage(e)),
      state = "compute_failed"
    )
  })

  lam_min <- as.numeric(cv_fit$lambda.min)
  lam_1se <- as.numeric(cv_fit$lambda.1se)
  lam_used <- if (identical(lambda_rule, "lambda.min")) lam_min else lam_1se

  idx_min <- which.min(abs(cv_fit$lambda - lam_min))
  idx_1se <- which.min(abs(cv_fit$lambda - lam_1se))
  c_min <- as.numeric(cv_fit$cvm[idx_min])
  c_1se <- as.numeric(cv_fit$cvm[idx_1se])

  coef_mat <- as.matrix(stats::coef(cv_fit, s = lam_used))
  nz_idx <- which(is.finite(coef_mat[, 1L]) & abs(coef_mat[, 1L]) > 0)
  if (length(nz_idx) == 0L && identical(lambda_rule, "lambda.1se")) {
    # Fallback cleanly to lambda.min if 1se shrinks everything to zero
    warnings_out <- c(warnings_out,
      "lambda.1se a retenu 0 variable ; repli automatique sur lambda.min pour l'inspection.")
    coef_mat <- as.matrix(stats::coef(cv_fit, s = lam_min))
    nz_idx <- which(is.finite(coef_mat[, 1L]) & abs(coef_mat[, 1L]) > 0)
    lam_used <- lam_min
  }

  sig_df <- if (length(nz_idx) > 0L) {
    betas <- as.numeric(coef_mat[nz_idx, 1L])
    df_tmp <- data.frame(
      feature = rownames(coef_mat)[nz_idx],
      coef = betas,
      hr = exp(betas),
      direction = ifelse(betas > 0, "Risk (HR > 1)", "Protective (HR < 1)"),
      stringsAsFactors = FALSE
    )
    df_tmp[order(-abs(df_tmp$coef)), , drop = FALSE]
  } else {
    data.frame(
      feature = character(0),
      coef = numeric(0),
      hr = numeric(0),
      direction = character(0),
      stringsAsFactors = FALSE
    )
  }
  rownames(sig_df) <- NULL

  lp <- as.numeric(stats::predict(cv_fit, newx = x_sub, s = lam_used, type = "link"))
  names(lp) <- samp_sub

  prov <- if (exists("new_provenance_entry", mode = "function")) {
    new_provenance_entry(
      analysis_id = "bulk-survival-glmnet-cox",
      method = sprintf("glmnet::cv.glmnet (Cox, alpha=%.2f, %s)", alpha, lambda_rule),
      parameters = list(
        alpha = alpha,
        nfolds = nf,
        stratified_cv = TRUE,
        lambda_rule = lambda_rule,
        lambda_used = lam_used,
        seed = as.integer(seed),
        n_features_used = ncol(x_sub),
        n_selected = nrow(sig_df),
        n_obs = nrow(x_sub),
        n_events = n_events
      ),
      dataset = NULL,
      warnings = warnings_out
    )
  } else {
    list(analysis_id = "bulk-survival-glmnet-cox", alpha = alpha, lambda_used = lam_used)
  }

  list(
    type = "bulk_survival_glmnet",
    status = "valid",
    alpha = as.numeric(alpha),
    lambda_rule = lambda_rule,
    lambda_min = lam_min,
    lambda_1se = lam_1se,
    lambda_used = lam_used,
    c_index_min = c_min,
    c_index_1se = c_1se,
    signature = sig_df,
    risk_score = lp,
    n_obs = nrow(x_sub),
    n_events = n_events,
    n_features_in = n_features_in,
    n_features_used = ncol(x_sub),
    n_folds = nf,
    warnings = warnings_out,
    provenance = prov,
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
}

#' Plot penalized Cox signature coefficients (ggplot2-autonomous)
#'
#' @param res Result list from `bulk_survival_glmnet_fit()`.
#' @param top_n Integer maximum number of features to plot (default `25L`).
#' @param tr Optional translation function.
#' @return A `ggplot` object.
plot_survival_glmnet_signature <- function(res, top_n = 25L, tr = NULL) {
  tr <- if (is.function(tr)) tr else function(x) x
  if (is.null(res) || !is.data.frame(res$signature) || nrow(res$signature) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::labs(title = tr("Aucune variable non nulle retenue par glmnet.")) +
        (if (exists("ts_theme", mode = "function")) ts_theme("minimal", 12) else ggplot2::theme_minimal())
    )
  }
  df <- utils::head(res$signature, as.integer(top_n))
  df$feature <- factor(df$feature, levels = rev(df$feature))
  pal <- c("Risk (HR > 1)" = "#B2182B", "Protective (HR < 1)" = "#2166AC")
  ggplot2::ggplot(df, ggplot2::aes(x = coef, y = feature, fill = direction)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#475569") +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
    ggplot2::labs(
      title = sprintf(
        tr("Signature Cox pénalisée (glmnet, alpha = %.2f, %d variable(s))"),
        res$alpha, nrow(res$signature)
      ),
      subtitle = sprintf(
        tr("CV C-index (1se) = %.3f | (min) = %.3f | lambda = %.4g"),
        res$c_index_1se, res$c_index_min, res$lambda_used
      ),
      x = tr("Coefficient pénalisé (beta)"),
      y = NULL,
      fill = tr("Effet")
    ) +
    (if (exists("ts_theme", mode = "function")) ts_theme("minimal", 12) else ggplot2::theme_minimal())
}

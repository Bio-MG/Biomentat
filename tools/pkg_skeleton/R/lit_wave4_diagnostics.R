# =============================================================================
# lit_wave4_diagnostics.R — LIT-Wave-4 pure-R clinical, survival, ML &
# pharmacology diagnostics engine (ZERO new CRAN/Bioconductor dependencies).
# =============================================================================
# Items implemented:
#   LIT-33 : Decision Curve Analysis (DCA) & Net Interventions Avoided
#   LIT-34 : Restricted Cubic Splines (RCS) Non-Linear Hazard Ratio Curve
#   LIT-35 : IPCW Dynamic AUC(t), Brier BS(t)/IBS & GiViTI Calibration Belt
#   LIT-36 : Precision-Recall (PR) vs ROC Dual Diagnostic & Risk Deciles
#   LIT-37 : Exact LinearSHAP (glmnet/Cox) Beeswarm, Dependence & Waterfall
#   LIT-38 : Drug Combination Synergy (Bliss/HSA/Loewe/ZIP) & 4PL Hill Diag
#   LIT-39 : Growth-Rate Inhibition (GR50/GRmax/GR_AOC) vs Classical IC50
#   LIT-40 : Clinical Cohort Trio (Onco-Waterfall + Biomarker Strip + Swimmer)
#
# Reference: docs/proposals/LITERATURE_STAT_VISUAL_GAP_PROPOSAL_2026-12-26.md
# =============================================================================

# ── Internal safe helpers ────────────────────────────────────────────────────

.lw4_theme <- function(base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    return(ts_theme("minimal", base_size))
  }
  ggplot2::theme_minimal(base_size = base_size)
}

.lw4_empty_plot <- function(msg, title = NULL) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg,
                      size = 4, color = "#64748B", hjust = 0.5, vjust = 0.5) +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void()
}

# Reverse Kaplan-Meier censoring survival function G(t) = P(C > t)
.lw4_censor_km <- function(time, status) {
  ord <- order(time)
  t_s <- time[ord]
  c_ev <- as.integer(status[ord] == 0L)
  fit <- survival::survfit(survival::Surv(t_s, c_ev) ~ 1)
  function(q) {
    idx <- findInterval(q, fit$time)
    out <- rep(1, length(q))
    ok <- idx > 0L
    out[ok] <- fit$surv[idx[ok]]
    pmax(out, 1e-4)
  }
}

# Survival probability S(t | lp) from Cox linear predictor and baseline hazard
.lw4_cox_risk_at_t <- function(fit, lp, t0) {
  bh <- tryCatch(survival::basehaz(fit, centered = FALSE), error = function(e) NULL)
  if (is.null(bh) || nrow(bh) == 0L) {
    p_hat <- stats::plogis(lp)
    return(pmin(pmax(p_hat, 1e-6), 1 - 1e-6))
  }
  idx <- max(c(0L, which(bh$time <= t0)))
  H0 <- if (idx > 0L) bh$hazard[idx] else 0
  surv_t <- exp(-H0 * exp(lp))
  pmin(pmax(1 - surv_t, 1e-6), 1 - 1e-6)
}

# ── LIT-33 : Decision Curve Analysis (DCA) & Net Interventions Avoided ───────

ts_compute_dca <- function(outcome, pred_list,
                           thresholds = seq(0.05, 0.80, by = 0.01)) {
  outcome <- as.integer(outcome)
  ok <- is.finite(outcome) & outcome %in% c(0L, 1L)
  if (is.data.frame(pred_list)) pred_list <- as.list(pred_list)
  if (!is.list(pred_list) || length(pred_list) == 0L) {
    stop("pred_list must be a non-empty named list of predicted probability vectors.")
  }
  n_all <- length(outcome)
  for (nm in names(pred_list)) {
    v <- as.numeric(pred_list[[nm]])
    if (length(v) != n_all) stop(sprintf("Model '%s' length mismatch.", nm))
    ok <- ok & is.finite(v)
  }
  outcome <- outcome[ok]
  n <- length(outcome)
  if (n < 10L) stop("At least 10 complete observations are required for DCA.")
  prev <- mean(outcome)

  thresholds <- sort(unique(thresholds[is.finite(thresholds) & thresholds > 0 & thresholds < 1]))
  if (length(thresholds) < 2L) thresholds <- seq(0.05, 0.80, by = 0.02)

  rows <- list()
  # Treat None & Treat All
  rows[["none"]] <- data.frame(
    threshold = thresholds,
    model = "Treat None",
    net_benefit = 0,
    interventions_avoided = 0,
    stringsAsFactors = FALSE
  )
  nb_all <- prev - (1 - prev) * (thresholds / (1 - thresholds))
  rows[["all"]] <- data.frame(
    threshold = thresholds,
    model = "Treat All",
    net_benefit = nb_all,
    interventions_avoided = 0,
    stringsAsFactors = FALSE
  )

  for (nm in names(pred_list)) {
    p <- as.numeric(pred_list[[nm]])[ok]
    p <- pmin(pmax(p, 0), 1)
    nb <- vapply(thresholds, function(pt) {
      flagged <- p >= pt
      tp <- sum(flagged & outcome == 1L)
      fp <- sum(flagged & outcome == 0L)
      (tp / n) - (fp / n) * (pt / (1 - pt))
    }, numeric(1))
    ia <- 100 * (nb - nb_all) / (thresholds / (1 - thresholds))
    rows[[nm]] <- data.frame(
      threshold = thresholds,
      model = nm,
      net_benefit = nb,
      interventions_avoided = ia,
      stringsAsFactors = FALSE
    )
  }

  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  list(
    data = df,
    prevalence = prev,
    n = n,
    events = sum(outcome == 1L),
    models = names(pred_list)
  )
}

ts_plot_dca <- function(dca_res, mode = c("net_benefit", "interventions_avoided"),
                        title = NULL) {
  mode <- match.arg(mode)
  if (is.null(dca_res) || is.null(dca_res$data) || nrow(dca_res$data) == 0L) {
    return(.lw4_empty_plot("No DCA data available.", title = title))
  }
  df <- dca_res$data
  y_col <- if (mode == "net_benefit") "net_benefit" else "interventions_avoided"
  df$.y <- df[[y_col]]

  # Clip extreme negative tail of Treat All for readability
  if (mode == "net_benefit") {
    y_min <- max(-0.10, min(0, min(df$.y[df$model != "Treat All"], na.rm = TRUE)) - 0.05)
    y_max <- max(dca_res$prevalence * 1.15, max(df$.y, na.rm = TRUE) + 0.02)
    y_lab <- "Net Benefit"
    ttl <- title %||% sprintf("Decision Curve Analysis (n=%d, prev=%.1f%%)",
                              dca_res$n, 100 * dca_res$prevalence)
  } else {
    df <- df[df$model %in% dca_res$models, , drop = FALSE]
    y_min <- min(-5, min(df$.y, na.rm = TRUE) - 2)
    y_max <- max(10, max(df$.y, na.rm = TRUE) + 5)
    y_lab <- "Net Interventions Avoided (per 100 pts)"
    ttl <- title %||% sprintf("Net Interventions Avoided (n=%d, prev=%.1f%%)",
                              dca_res$n, 100 * dca_res$prevalence)
  }

  model_cols <- setdiff(unique(df$model), c("Treat All", "Treat None"))
  pal <- c("Treat None" = "#64748B", "Treat All" = "#94A3B8")
  extra_pal <- c("#0D9488", "#2563EB", "#D97706", "#DC2626", "#7C3AED", "#059669")
  for (i in seq_along(model_cols)) {
    pal[model_cols[i]] <- extra_pal[(i - 1L) %% length(extra_pal) + 1L]
  }
  lt <- stats::setNames(rep("solid", length(pal)), names(pal))
  lt["Treat None"] <- "dashed"
  lt["Treat All"] <- "dotted"

  ggplot2::ggplot(df, ggplot2::aes(x = threshold, y = .y, color = model, linetype = model)) +
    ggplot2::geom_hline(yintercept = 0, color = "#CBD5E1", linewidth = 0.5) +
    ggplot2::geom_line(linewidth = 1.0, na.rm = TRUE) +
    ggplot2::scale_color_manual(values = pal, drop = TRUE) +
    ggplot2::scale_linetype_manual(values = lt, drop = TRUE) +
    ggplot2::coord_cartesian(ylim = c(y_min, y_max)) +
    .lw4_theme(11) +
    ggplot2::labs(
      title = ttl,
      subtitle = "Vickers & Elkin (2006) — compare models vs Treat All & Treat None",
      x = "Threshold probability (p_t)",
      y = y_lab,
      color = "Strategy",
      linetype = "Strategy"
    )
}

# ── LIT-34 : Restricted Cubic Splines (RCS) Non-Linear Hazard Ratio ──────────

ts_compute_rcs_cox <- function(time, status, x, df_knots = 4L, ref = NULL,
                               n_grid = 120L, feature_name = "Predictor") {
  d <- data.frame(
    time = as.numeric(time),
    status = as.integer(status),
    x = as.numeric(x)
  )
  d <- d[is.finite(d$time) & d$time > 0 & d$status %in% c(0L, 1L) & is.finite(d$x), , drop = FALSE]
  if (nrow(d) < 15L || sum(d$status == 1L) < 5L) {
    stop("At least 15 observations and 5 events are required for RCS Cox.")
  }
  df_knots <- as.integer(max(3L, min(5L, df_knots)))
  if (length(unique(d$x)) < df_knots + 2L) {
    stop("Insufficient unique predictor values for spline knots.")
  }

  # Harrell quantile knots
  knot_probs <- switch(as.character(df_knots),
    "3" = c(0.10, 0.50, 0.90),
    "4" = c(0.05, 0.35, 0.65, 0.95),
    "5" = c(0.05, 0.275, 0.50, 0.725, 0.95),
    c(0.05, 0.35, 0.65, 0.95)
  )
  all_knots <- as.numeric(stats::quantile(d$x, probs = knot_probs, na.rm = TRUE))
  all_knots <- sort(unique(all_knots))
  if (length(all_knots) < 3L) stop("Could not place distinct spline knots.")
  b_knots <- c(all_knots[1L], all_knots[length(all_knots)])
  i_knots <- if (length(all_knots) > 2L) all_knots[-c(1L, length(all_knots))] else numeric(0)

  B_fit <- splines::ns(d$x, knots = i_knots, Boundary.knots = b_knots)
  fit_lin <- survival::coxph(survival::Surv(time, status) ~ x, data = d)
  fit_rcs <- survival::coxph(survival::Surv(time, status) ~ B_fit, data = d)

  # Likelihood-ratio tests: overall & non-linearity
  lrt_nl <- tryCatch(stats::anova(fit_lin, fit_rcs, test = "LRT"), error = function(e) NULL)
  p_nonlinear <- if (!is.null(lrt_nl) && nrow(lrt_nl) >= 2L) as.numeric(lrt_nl[2L, ncol(lrt_nl)]) else NA_real_
  p_overall <- tryCatch({
    sm <- summary(fit_rcs)
    as.numeric(sm$logtest["pvalue"])
  }, error = function(e) NA_real_)

  ref_val <- if (!is.null(ref) && is.finite(ref)) as.numeric(ref) else stats::median(d$x, na.rm = TRUE)
  x_grid <- seq(stats::quantile(d$x, 0.01, na.rm = TRUE),
                stats::quantile(d$x, 0.99, na.rm = TRUE),
                length.out = as.integer(n_grid))
  B_grid <- splines::ns(x_grid, knots = i_knots, Boundary.knots = b_knots)
  B_ref <- splines::ns(ref_val, knots = i_knots, Boundary.knots = b_knots)
  delta_B <- sweep(B_grid, 2L, as.numeric(B_ref[1L, ]), "-")

  coef_v <- stats::coef(fit_rcs)
  vcov_m <- stats::vcov(fit_rcs)
  ok_c <- is.finite(coef_v)
  lp <- as.numeric(delta_B[, ok_c, drop = FALSE] %*% coef_v[ok_c])
  se <- sqrt(pmax(0, rowSums((delta_B[, ok_c, drop = FALSE] %*% vcov_m[ok_c, ok_c, drop = FALSE]) *
                               delta_B[, ok_c, drop = FALSE])))

  curve <- data.frame(
    x = x_grid,
    hr = exp(lp),
    hr_lo = exp(lp - 1.96 * se),
    hr_hi = exp(lp + 1.96 * se),
    log_hr = lp,
    stringsAsFactors = FALSE
  )

  list(
    curve = curve,
    data = d,
    knots = all_knots,
    ref = ref_val,
    df_knots = df_knots,
    aic_rcs = stats::AIC(fit_rcs),
    aic_lin = stats::AIC(fit_lin),
    p_overall = p_overall,
    p_nonlinear = p_nonlinear,
    feature_name = feature_name
  )
}

ts_plot_rcs_cox <- function(rcs_res) {
  if (is.null(rcs_res) || is.null(rcs_res$curve) || nrow(rcs_res$curve) == 0L) {
    return(.lw4_empty_plot("No RCS Cox fit available."))
  }
  cv <- rcs_res$curve
  d <- rcs_res$data
  nl_flag <- if (is.finite(rcs_res$p_nonlinear) && rcs_res$p_nonlinear < 0.05) {
    "NON-LINEAR"
  } else {
    "Linear compatible"
  }
  sub_txt <- sprintf(
    "k=%d knots | ref=%.2f | p_overall=%s | p_nonlinear=%s (%s) | AIC RCS=%.1f vs Lin=%.1f",
    rcs_res$df_knots, rcs_res$ref,
    signif(rcs_res$p_overall, 3), signif(rcs_res$p_nonlinear, 3),
    nl_flag, rcs_res$aic_rcs, rcs_res$aic_lin
  )

  p_hr <- ggplot2::ggplot(cv, ggplot2::aes(x = x, y = hr)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "#64748B") +
    ggplot2::geom_vline(xintercept = rcs_res$ref, linetype = "dotted", color = "#0D9488") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = hr_lo, ymax = hr_hi),
                         fill = "#2563EB", alpha = 0.20) +
    ggplot2::geom_line(color = "#1D4ED8", linewidth = 1.1) +
    ggplot2::scale_y_log10() +
    .lw4_theme(11) +
    ggplot2::labs(
      title = sprintf("Restricted Cubic Spline — %s", rcs_res$feature_name),
      subtitle = sub_txt,
      x = NULL,
      y = "Hazard Ratio (log scale, 95% CI)"
    )

  p_dist <- ggplot2::ggplot(d, ggplot2::aes(x = x, fill = factor(status))) +
    ggplot2::geom_histogram(bins = 28, position = "stack", alpha = 0.75, color = "white") +
    ggplot2::geom_vline(xintercept = rcs_res$knots, linetype = "dotted", color = "#475569", alpha = 0.6) +
    ggplot2::scale_fill_manual(
      values = c("0" = "#94A3B8", "1" = "#DC2626"),
      labels = c("0" = "Censored", "1" = "Event"),
      name = "Status"
    ) +
    .lw4_theme(10) +
    ggplot2::labs(x = rcs_res$feature_name, y = "Count")

  if (requireNamespace("patchwork", quietly = TRUE)) {
    p_hr / p_dist + patchwork::plot_layout(heights = c(3, 1))
  } else {
    p_hr
  }
}

# ── LIT-35 : IPCW Dynamic AUC(t), Brier BS(t)/IBS & GiViTI Calibration Belt ──

ts_compute_ipcw_metrics <- function(time, status, risk_score, risk_prob_fn = NULL,
                                    times = NULL, n_times = 12L) {
  d <- data.frame(
    time = as.numeric(time),
    status = as.integer(status),
    score = as.numeric(risk_score)
  )
  ok <- is.finite(d$time) & d$time > 0 & d$status %in% c(0L, 1L) & is.finite(d$score)
  d <- d[ok, , drop = FALSE]
  if (nrow(d) < 12L || sum(d$status == 1L) < 4L) {
    stop("At least 12 complete observations and 4 events are required for IPCW metrics.")
  }

  if (is.null(times)) {
    ev_t <- d$time[d$status == 1L]
    qs <- seq(0.15, 0.85, length.out = as.integer(max(5L, n_times)))
    times <- sort(unique(round(as.numeric(stats::quantile(ev_t, qs, na.rm = TRUE)), 3)))
  } else {
    times <- sort(unique(as.numeric(times[is.finite(times) & times > 0])))
  }
  if (length(times) < 2L) stop("At least 2 valid time horizons are required.")

  G_fn <- .lw4_censor_km(d$time, d$status)
  km_null <- survival::survfit(survival::Surv(time, status) ~ 1, data = d)
  null_surv_at <- function(t0) {
    idx <- findInterval(t0, km_null$time)
    if (idx <= 0L) 1 else km_null$surv[idx]
  }

  n <- nrow(d)
  auc_v <- rep(NA_real_, length(times))
  bs_v <- rep(NA_real_, length(times))
  bs_null_v <- rep(NA_real_, length(times))

  for (k in seq_along(times)) {
    t0 <- times[k]
    is_case <- d$time <= t0 & d$status == 1L
    is_ctrl <- d$time > t0
    if (sum(is_case) < 2L || sum(is_ctrl) < 2L) next

    # IPCW cumulative/dynamic AUC(t) (Uno / Blanche style)
    w_case <- 1 / G_fn(d$time[is_case])
    w_ctrl <- 1 / G_fn(rep(t0, sum(is_ctrl)))
    s_case <- d$score[is_case]
    s_ctrl <- d$score[is_ctrl]
    num <- 0
    for (i in seq_along(s_case)) {
      num <- num + w_case[i] * sum(w_ctrl * (as.numeric(s_case[i] > s_ctrl) + 0.5 * as.numeric(s_case[i] == s_ctrl)))
    }
    den <- sum(w_case) * sum(w_ctrl)
    if (den > 0) auc_v[k] <- num / den

    # IPCW Brier Score BS(t) (Graf et al., 1999)
    if (!is.null(risk_prob_fn)) {
      p_ev <- pmin(pmax(as.numeric(risk_prob_fn(t0))[ok], 1e-6), 1 - 1e-6)
      p_null <- min(max(1 - null_surv_at(t0), 1e-6), 1 - 1e-6)
      w_b <- numeric(n)
      y_b <- numeric(n)
      w_b[is_case] <- 1 / G_fn(d$time[is_case])
      y_b[is_case] <- 1
      w_b[is_ctrl] <- 1 / G_fn(rep(t0, sum(is_ctrl)))
      y_b[is_ctrl] <- 0
      use <- is_case | is_ctrl
      bs_v[k] <- sum(w_b[use] * (y_b[use] - p_ev[use])^2) / sum(w_b[use])
      bs_null_v[k] <- sum(w_b[use] * (y_b[use] - p_null)^2) / sum(w_b[use])
    }
  }

  # Integrated Brier Score (trapezoidal)
  ok_bs <- is.finite(bs_v)
  ibs <- if (sum(ok_bs) >= 2L) {
    tt <- times[ok_bs]
    sum(diff(tt) * (bs_v[ok_bs][-1L] + bs_v[ok_bs][-length(tt)]) / 2) / (max(tt) - min(tt))
  } else {
    NA_real_
  }

  # Calibration belt data at median valid horizon t*
  t_star <- times[which.min(abs(times - stats::median(times)))]
  calib_df <- NULL
  if (!is.null(risk_prob_fn)) {
    p_star <- pmin(pmax(as.numeric(risk_prob_fn(t_star))[ok], 1e-4), 1 - 1e-4)
    y_star <- as.integer(d$time <= t_star & d$status == 1L)
    keep <- (d$time <= t_star & d$status == 1L) | (d$time > t_star)
    if (sum(keep) >= 12L && length(unique(y_star[keep])) == 2L) {
      g_df <- data.frame(
        y = y_star[keep],
        logit_p = stats::qlogis(p_star[keep]),
        p = p_star[keep]
      )
      fit_cal <- tryCatch(
        stats::glm(y ~ logit_p + I(logit_p^2), data = g_df, family = stats::binomial()),
        error = function(e) NULL
      )
      if (!is.null(fit_cal)) {
        p_grid <- seq(max(0.01, min(g_df$p)), min(0.99, max(g_df$p)), length.out = 80L)
        nd <- data.frame(logit_p = stats::qlogis(p_grid))
        pr <- stats::predict(fit_cal, newdata = nd, type = "link", se.fit = TRUE)
        calib_df <- data.frame(
          pred = p_grid,
          obs = stats::plogis(pr$fit),
          lo95 = stats::plogis(pr$fit - 1.96 * pr$se.fit),
          hi95 = stats::plogis(pr$fit + 1.96 * pr$se.fit),
          lo80 = stats::plogis(pr$fit - 1.2816 * pr$se.fit),
          hi80 = stats::plogis(pr$fit + 1.2816 * pr$se.fit),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  list(
    metrics = data.frame(
      time = times,
      auc_ipcw = auc_v,
      brier_ipcw = bs_v,
      brier_null = bs_null_v,
      stringsAsFactors = FALSE
    ),
    ibs = ibs,
    mean_auc = mean(auc_v, na.rm = TRUE),
    t_star = t_star,
    calib_belt = calib_df,
    n = n,
    events = sum(d$status == 1L)
  )
}

ts_plot_ipcw_suite <- function(ipcw_res) {
  if (is.null(ipcw_res) || is.null(ipcw_res$metrics) || nrow(ipcw_res$metrics) == 0L) {
    return(.lw4_empty_plot("No IPCW survival metrics available."))
  }
  m <- ipcw_res$metrics
  m_auc <- m[is.finite(m$auc_ipcw), , drop = FALSE]
  p_auc <- ggplot2::ggplot(m_auc, ggplot2::aes(x = time, y = auc_ipcw)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "#94A3B8") +
    ggplot2::geom_vline(xintercept = ipcw_res$t_star, linetype = "dotted", color = "#0D9488") +
    ggplot2::geom_line(color = "#2563EB", linewidth = 1.0) +
    ggplot2::geom_point(color = "#1D4ED8", size = 2.2) +
    ggplot2::coord_cartesian(ylim = c(0.3, 1.0)) +
    .lw4_theme(10) +
    ggplot2::labs(
      title = sprintf("IPCW Dynamic AUC(t) (mean = %.3f)", ipcw_res$mean_auc),
      x = "Time", y = "IPCW AUC(t)"
    )

  m_bs <- m[is.finite(m$brier_ipcw), , drop = FALSE]
  if (nrow(m_bs) >= 2L) {
    p_bs <- ggplot2::ggplot(m_bs, ggplot2::aes(x = time)) +
      ggplot2::geom_line(ggplot2::aes(y = brier_null, color = "Null (KM)"), linewidth = 0.9, linetype = "dashed") +
      ggplot2::geom_line(ggplot2::aes(y = brier_ipcw, color = "Cox Model"), linewidth = 1.0) +
      ggplot2::geom_point(ggplot2::aes(y = brier_ipcw, color = "Cox Model"), size = 2.0) +
      ggplot2::scale_color_manual(values = c("Cox Model" = "#0D9488", "Null (KM)" = "#94A3B8")) +
      .lw4_theme(10) +
      ggplot2::labs(
        title = sprintf("IPCW Brier Score BS(t) (IBS = %.3f)", ipcw_res$ibs),
        x = "Time", y = "Brier Score", color = NULL
      )
  } else {
    p_bs <- .lw4_empty_plot("Brier score requires risk probabilities.")
  }

  if (!is.null(ipcw_res$calib_belt) && nrow(ipcw_res$calib_belt) >= 2L) {
    cb <- ipcw_res$calib_belt
    p_cal <- ggplot2::ggplot(cb, ggplot2::aes(x = pred, y = obs)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#64748B") +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lo95, ymax = hi95), fill = "#93C5FD", alpha = 0.35) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lo80, ymax = hi80), fill = "#3B82F6", alpha = 0.35) +
      ggplot2::geom_line(color = "#1E3A8A", linewidth = 0.9) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      .lw4_theme(10) +
      ggplot2::labs(
        title = sprintf("GiViTI Calibration Belt (t* = %.2f)", ipcw_res$t_star),
        x = "Predicted risk", y = "Observed risk"
      )
  } else {
    p_cal <- .lw4_empty_plot("Insufficient data for GiViTI belt.")
  }

  if (requireNamespace("patchwork", quietly = TRUE)) {
    (p_auc | p_bs | p_cal) + patchwork::plot_annotation(
      title = sprintf("IPCW Survival Validation (n=%d, events=%d)", ipcw_res$n, ipcw_res$events)
    )
  } else {
    p_auc
  }
}

# ── LIT-36 : Precision-Recall (PR) vs ROC + Risk Deciles ─────────────────────

ts_compute_pr_roc <- function(y, score, n_deciles = 10L) {
  y <- as.integer(y)
  score <- as.numeric(score)
  ok <- is.finite(y) & y %in% c(0L, 1L) & is.finite(score)
  y <- y[ok]; score <- score[ok]
  if (length(y) < 10L || sum(y == 1L) < 2L || sum(y == 0L) < 2L) {
    stop("Both classes (>=2 each) and >=10 observations are required for PR/ROC.")
  }
  prev <- mean(y)
  ord <- order(score, decreasing = TRUE)
  y_o <- y[ord]; s_o <- score[ord]
  tp <- cumsum(y_o == 1L)
  fp <- cumsum(y_o == 0L)
  P <- sum(y_o == 1L)
  N <- sum(y_o == 0L)
  tpr <- tp / P
  fpr <- fp / N
  prec <- tp / pmax(tp + fp, 1)
  rec <- tpr
  f1 <- ifelse((prec + rec) > 0, 2 * prec * rec / (prec + rec), 0)
  youden <- tpr - fpr

  # Trapezoidal AUROC & AUPRC
  fpr_c <- c(0, fpr, 1); tpr_c <- c(0, tpr, 1)
  auroc <- sum(diff(fpr_c) * (tpr_c[-1L] + tpr_c[-length(tpr_c)]) / 2)
  rec_c <- c(0, rec, 1); prec_c <- c(1, prec, prev)
  auprc <- sum(diff(rec_c) * (prec_c[-1L] + prec_c[-length(prec_c)]) / 2)

  # Risk deciles
  p_cal <- stats::plogis(as.numeric(scale(score)))
  rk <- rank(score, ties.method = "first")
  n_d <- as.integer(max(3L, min(n_deciles, floor(length(y) / 3))))
  grp <- cut(rk, breaks = seq(0, length(y), length.out = n_d + 1L),
             labels = paste0("D", seq_len(n_d)), include.lowest = TRUE)
  dec_df <- stats::aggregate(
    data.frame(obs = y, pred = p_cal),
    by = list(decile = grp),
    FUN = mean
  )
  dec_df$n <- as.integer(table(grp))

  list(
    curve = data.frame(score = s_o, fpr = fpr, tpr = tpr, recall = rec,
                       precision = prec, f1 = f1, youden = youden,
                       stringsAsFactors = FALSE),
    deciles = dec_df,
    auroc = auroc,
    auprc = auprc,
    prevalence = prev,
    best_youden = s_o[which.max(youden)],
    best_f1 = s_o[which.max(f1)],
    n = length(y),
    events = P
  )
}

ts_plot_pr_roc <- function(pr_res, threshold = NULL) {
  if (is.null(pr_res) || is.null(pr_res$curve)) {
    return(.lw4_empty_plot("No PR/ROC data available."))
  }
  cv <- pr_res$curve
  th <- if (!is.null(threshold) && is.finite(threshold)) threshold else pr_res$best_youden
  idx <- which.min(abs(cv$score - th))
  pt <- cv[idx, , drop = FALSE]

  p_pr <- ggplot2::ggplot(cv, ggplot2::aes(x = recall, y = precision)) +
    ggplot2::geom_hline(yintercept = pr_res$prevalence, linetype = "dashed", color = "#94A3B8") +
    ggplot2::geom_line(color = "#0D9488", linewidth = 1.0) +
    ggplot2::geom_point(data = pt, color = "#DC2626", size = 3.0) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    .lw4_theme(10) +
    ggplot2::labs(
      title = sprintf("Precision-Recall (AUPRC = %.3f)", pr_res$auprc),
      subtitle = sprintf("Baseline prevalence = %.1f%% | F1@thr = %.3f",
                         100 * pr_res$prevalence, pt$f1),
      x = "Recall (Sensitivity)", y = "Precision (PPV)"
    )

  p_roc <- ggplot2::ggplot(cv, ggplot2::aes(x = fpr, y = tpr)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#94A3B8") +
    ggplot2::geom_line(color = "#2563EB", linewidth = 1.0) +
    ggplot2::geom_point(data = pt, color = "#DC2626", size = 3.0) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    .lw4_theme(10) +
    ggplot2::labs(
      title = sprintf("ROC (AUROC = %.3f)", pr_res$auroc),
      subtitle = sprintf("Youden J@thr = %.3f", pt$youden),
      x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)"
    )

  dec <- pr_res$deciles
  p_dec <- ggplot2::ggplot(dec, ggplot2::aes(x = decile, y = obs)) +
    ggplot2::geom_col(fill = "#3B82F6", alpha = 0.80) +
    ggplot2::geom_hline(yintercept = pr_res$prevalence, linetype = "dashed", color = "#DC2626") +
    .lw4_theme(10) +
    ggplot2::labs(title = "Risk Deciles (Observed Rate)", x = "Decile", y = "Event rate")

  if (requireNamespace("patchwork", quietly = TRUE)) {
    (p_pr | p_roc | p_dec)
  } else {
    p_pr
  }
}

# ── LIT-37 : Exact LinearSHAP (glmnet / Cox) ─────────────────────────────────

ts_compute_linear_shap <- function(X, coef_vec, sample_ids = NULL) {
  X <- as.matrix(X)
  if (is.null(rownames(X))) rownames(X) <- paste0("Sample_", seq_len(nrow(X)))
  if (is.null(colnames(X))) colnames(X) <- paste0("F_", seq_len(ncol(X)))
  coef_vec <- as.numeric(coef_vec)
  if (length(coef_vec) != ncol(X)) {
    stop("coef_vec length must match ncol(X).")
  }
  mu <- colMeans(X, na.rm = TRUE)
  sd_x <- apply(X, 2L, stats::sd, na.rm = TRUE)
  sd_x[!is.finite(sd_x) | sd_x == 0] <- 1
  Xc <- sweep(X, 2L, mu, "-")
  Xc[is.na(Xc)] <- 0
  # Exact LinearSHAP: phi_{i,j} = beta_j * (x_{i,j} - E[x_j])
  shap_mat <- sweep(Xc, 2L, coef_vec, "*")
  base_val <- sum(mu * coef_vec, na.rm = TRUE)
  pred_val <- base_val + rowSums(shap_mat)
  Xz <- sweep(Xc, 2L, sd_x, "/")

  imp <- colMeans(abs(shap_mat), na.rm = TRUE)
  ord <- order(imp, decreasing = TRUE)
  list(
    shap = shap_mat[, ord, drop = FALSE],
    feature_z = Xz[, ord, drop = FALSE],
    feature_raw = X[, ord, drop = FALSE],
    importance = data.frame(
      feature = colnames(shap_mat)[ord],
      mean_abs_shap = imp[ord],
      coef = coef_vec[ord],
      stringsAsFactors = FALSE
    ),
    base_value = base_val,
    predictions = stats::setNames(pred_val, rownames(X)),
    sample_ids = if (is.null(sample_ids)) rownames(X) else sample_ids
  )
}

ts_plot_shap_suite <- function(shap_res, sample_idx = 1L, top_k = 12L) {
  if (is.null(shap_res) || is.null(shap_res$shap) || ncol(shap_res$shap) == 0L) {
    return(.lw4_empty_plot("No LinearSHAP values available."))
  }
  k <- min(as.integer(top_k), ncol(shap_res$shap))
  feats <- colnames(shap_res$shap)[seq_len(k)]
  sh <- shap_res$shap[, feats, drop = FALSE]
  fz <- shap_res$feature_z[, feats, drop = FALSE]

  long_df <- data.frame(
    feature = factor(rep(feats, each = nrow(sh)), levels = rev(feats)),
    shap = as.numeric(sh),
    z = pmin(pmax(as.numeric(fz), -3), 3),
    stringsAsFactors = FALSE
  )
  p_bee <- ggplot2::ggplot(long_df, ggplot2::aes(x = shap, y = feature, color = z)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
    ggplot2::geom_jitter(height = 0.22, width = 0, size = 1.6, alpha = 0.78) +
    ggplot2::scale_color_gradient2(low = "#2563EB", mid = "#E2E8F0", high = "#DC2626", midpoint = 0) +
    .lw4_theme(10) +
    ggplot2::labs(
      title = "Exact LinearSHAP Beeswarm",
      x = "SHAP contribution to log-hazard / score",
      y = NULL,
      color = "Expr Z"
    )

  # Waterfall for selected patient
  s_i <- max(1L, min(nrow(sh), as.integer(sample_idx)))
  s_id <- shap_res$sample_ids[s_i]
  wf_df <- data.frame(
    feature = factor(feats, levels = rev(feats)),
    contrib = as.numeric(sh[s_i, ]),
    stringsAsFactors = FALSE
  )
  wf_df$dir <- ifelse(wf_df$contrib >= 0, "Increases risk", "Decreases risk")
  p_wf <- ggplot2::ggplot(wf_df, ggplot2::aes(x = contrib, y = feature, fill = dir)) +
    ggplot2::geom_vline(xintercept = 0, color = "#475569") +
    ggplot2::geom_col(alpha = 0.85) +
    ggplot2::scale_fill_manual(values = c("Increases risk" = "#DC2626", "Decreases risk" = "#2563EB")) +
    .lw4_theme(10) +
    ggplot2::labs(
      title = sprintf("Patient Force Waterfall — %s", s_id),
      subtitle = sprintf("f(x)=%.3f (E[f]=%.3f)", shap_res$predictions[s_i], shap_res$base_value),
      x = "SHAP contribution", y = NULL, fill = NULL
    )

  if (requireNamespace("patchwork", quietly = TRUE)) {
    p_bee | p_wf
  } else {
    p_bee
  }
}

# ── LIT-38 : Drug Combination Synergy (Bliss / HSA / Loewe) & Hill Diag ─────

ts_compute_synergy_matrix <- function(dose_a, dose_b, response_pct,
                                      method = c("bliss", "hsa")) {
  method <- match.arg(method)
  d <- data.frame(
    a = as.numeric(dose_a),
    b = as.numeric(dose_b),
    r = as.numeric(response_pct)
  )
  d <- d[is.finite(d$a) & is.finite(d$b) & is.finite(d$r), , drop = FALSE]
  if (nrow(d) < 4L) stop("At least 4 (dose_a, dose_b, response) observations required.")

  # Aggregate replicates by mean inhibition %
  agg <- stats::aggregate(r ~ a + b, data = d, FUN = mean)
  single_a <- agg[agg$b == 0, , drop = FALSE]
  single_b <- agg[agg$a == 0, , drop = FALSE]
  e_a <- stats::setNames(single_a$r / 100, as.character(single_a$a))
  e_b <- stats::setNames(single_b$r / 100, as.character(single_b$b))

  agg$ea <- ifelse(as.character(agg$a) %in% names(e_a), e_a[as.character(agg$a)], 0)
  agg$eb <- ifelse(as.character(agg$b) %in% names(e_b), e_b[as.character(agg$b)], 0)
  agg$ea <- pmin(pmax(agg$ea, 0), 1)
  agg$eb <- pmin(pmax(agg$eb, 0), 1)

  if (method == "bliss") {
    agg$expected <- 100 * (agg$ea + agg$eb - agg$ea * agg$eb)
  } else {
    agg$expected <- 100 * pmax(agg$ea, agg$eb)
  }
  agg$synergy <- agg$r - agg$expected
  agg$label <- ifelse(agg$a == 0 | agg$b == 0, "Single", ifelse(agg$synergy > 10, "Synergy",
                      ifelse(agg$synergy < -10, "Antagonism", "Additive")))

  combo <- agg[agg$a > 0 & agg$b > 0, , drop = FALSE]
  list(
    grid = agg,
    method = method,
    mean_score = if (nrow(combo) > 0L) mean(combo$synergy, na.rm = TRUE) else 0,
    max_score = if (nrow(combo) > 0L) max(combo$synergy, na.rm = TRUE) else 0,
    min_score = if (nrow(combo) > 0L) min(combo$synergy, na.rm = TRUE) else 0
  )
}

ts_plot_synergy_heatmap <- function(syn_res, title = NULL) {
  if (is.null(syn_res) || is.null(syn_res$grid) || nrow(syn_res$grid) == 0L) {
    return(.lw4_empty_plot("No synergy matrix data available."))
  }
  g <- syn_res$grid
  g$a_f <- factor(signif(g$a, 3), levels = sort(unique(signif(g$a, 3))))
  g$b_f <- factor(signif(g$b, 3), levels = sort(unique(signif(g$b, 3))))
  ttl <- title %||% sprintf("%s Synergy Map (mean=%.1f, peak=%.1f)",
                            toupper(syn_res$method), syn_res$mean_score, syn_res$max_score)
  ggplot2::ggplot(g, ggplot2::aes(x = a_f, y = b_f, fill = synergy)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", synergy)), size = 3.2, color = "#0F172A") +
    ggplot2::scale_fill_gradient2(low = "#16A34A", mid = "#F8FAFC", high = "#DC2626", midpoint = 0,
                                  limits = c(-40, 40), oob = scales::squish) +
    .lw4_theme(11) +
    ggplot2::labs(
      title = ttl,
      subtitle = "Yadav et al. (2015) — > +10 synergy (red), < -10 antagonism (green)",
      x = "Drug A concentration", y = "Drug B concentration", fill = "delta"
    )
}

# ── LIT-39 : Growth-Rate Inhibition (GR50 / GRmax / GR_AOC) vs IC50 ─────────

ts_compute_gr_metrics <- function(dose, rel_cell_count, doubling_time = 24, assay_time = 72) {
  d <- data.frame(dose = as.numeric(dose), x = as.numeric(rel_cell_count))
  d <- d[is.finite(d$dose) & d$dose >= 0 & is.finite(d$x) & d$x >= 0, , drop = FALSE]
  if (nrow(d) < 4L) stop("At least 4 valid dose/viability points are required for GR metrics.")
  # Normalize to DMSO (dose == 0) if not already in [0, 1.5]
  x0 <- if (any(d$dose == 0)) mean(d$x[d$dose == 0], na.rm = TRUE) else max(d$x, na.rm = TRUE)
  if (!is.finite(x0) || x0 <= 0) x0 <- 1
  x_rel <- d$x / x0

  # Number of divisions k_ctrl = T / T_d
  k_ctrl <- assay_time / doubling_time
  # Hafner et al. (2016) GR(c) = 2^( log2(x/x_ctrl) / (1 - log2(x_0/x_ctrl)) ) - 1
  # Using T/T_d approximation for endpoint assays when x0 is unknown:
  # x_ctrl / x_0 = 2^(k_ctrl) => GR = 2^(1 + log2(x_rel) / k_ctrl) - 1
  x_safe <- pmax(x_rel, 1e-6)
  gr <- 2^(1 + log2(x_safe) / max(k_ctrl, 0.25)) - 1
  gr <- pmin(pmax(gr, -1), 1.5)

  ord <- order(d$dose)
  df <- data.frame(dose = d$dose[ord], viability = x_rel[ord], gr = gr[ord], stringsAsFactors = FALSE)
  pos <- df[df$dose > 0, , drop = FALSE]
  gr_max <- if (nrow(pos) > 0L) min(pos$gr, na.rm = TRUE) else NA_real_

  # Linear interpolation on log10(dose) for GR50 (GR = 0.5) and IC50 (viability = 0.5)
  .interp_50 <- function(d_pos, y_pos) {
    if (length(d_pos) < 2L) return(NA_real_)
    ld <- log10(d_pos)
    below <- which(y_pos <= 0.5)
    if (length(below) == 0L || min(below) == 1L) return(NA_real_)
    i2 <- min(below)
    i1 <- i2 - 1L
    if (y_pos[i1] == y_pos[i2]) return(10^ld[i1])
    frac <- (0.5 - y_pos[i1]) / (y_pos[i2] - y_pos[i1])
    10^(ld[i1] + frac * (ld[i2] - ld[i1]))
  }
  gr50 <- .interp_50(pos$dose, pos$gr)
  ic50 <- .interp_50(pos$dose, pos$viability)
  # GR_AOC = mean(1 - GR) over log10-spaced dose grid
  gr_aoc <- if (nrow(pos) >= 2L) {
    ld <- log10(pos$dose)
    sum(diff(ld) * ((1 - pos$gr[-1L]) + (1 - pos$gr[-length(ld)])) / 2) / (max(ld) - min(ld))
  } else {
    NA_real_
  }
  pheno <- if (!is.finite(gr_max)) "Unknown" else if (gr_max < 0) "Cytotoxic" else if (gr_max < 0.9) "Cytostatic" else "Inactive"

  list(
    curve = df,
    gr50 = gr50,
    ic50 = ic50,
    gr_max = gr_max,
    gr_aoc = gr_aoc,
    phenotype = pheno,
    doubling_time = doubling_time,
    assay_time = assay_time
  )
}

ts_plot_gr_metrics <- function(gr_res, title = NULL) {
  if (is.null(gr_res) || is.null(gr_res$curve) || nrow(gr_res$curve) == 0L) {
    return(.lw4_empty_plot("No GR metrics data available."))
  }
  df <- gr_res$curve[gr_res$curve$dose > 0, , drop = FALSE]
  if (nrow(df) == 0L) return(.lw4_empty_plot("Positive doses required for GR plot."))
  sub_txt <- sprintf(
    "GR50=%s | IC50=%s | GRmax=%.2f (%s) | GR_AOC=%.2f | Td=%.0fh",
    if (is.finite(gr_res$gr50)) signif(gr_res$gr50, 3) else "NR",
    if (is.finite(gr_res$ic50)) signif(gr_res$ic50, 3) else "NR",
    gr_res$gr_max, gr_res$phenotype, gr_res$gr_aoc, gr_res$doubling_time
  )
  ggplot2::ggplot(df, ggplot2::aes(x = dose)) +
    ggplot2::annotate("rect", xmin = min(df$dose), xmax = max(df$dose),
                      ymin = -1, ymax = 0, fill = "#FEE2E2", alpha = 0.45) +
    ggplot2::annotate("rect", xmin = min(df$dose), xmax = max(df$dose),
                      ymin = 0, ymax = 1, fill = "#DBEAFE", alpha = 0.30) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#DC2626", linewidth = 0.6) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dotted", color = "#64748B", linewidth = 0.5) +
    ggplot2::geom_line(ggplot2::aes(y = viability, color = "Classical Viability"), linewidth = 0.9, linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(y = gr, color = "GR(c)"), linewidth = 1.1) +
    ggplot2::geom_point(ggplot2::aes(y = gr, color = "GR(c)"), size = 2.4) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_color_manual(values = c("GR(c)" = "#0D9488", "Classical Viability" = "#64748B")) +
    ggplot2::coord_cartesian(ylim = c(-1.05, 1.25)) +
    .lw4_theme(11) +
    ggplot2::labs(
      title = title %||% "Growth-Rate Inhibition GR(c) vs Classical Viability",
      subtitle = sub_txt,
      x = "Concentration (log10 scale)",
      y = "Normalized response / GR value",
      color = NULL
    )
}

# ── LIT-40 : Clinical Cohort Trio (Onco-Waterfall + Biomarker + Swimmer) ─────

ts_plot_clinical_cohort_trio <- function(patient_id, response_pct, duration,
                                         event_status, biomarker_mat = NULL,
                                         title = "Clinical Cohort Trio") {
  n <- length(patient_id)
  if (n < 3L || length(response_pct) != n || length(duration) != n || length(event_status) != n) {
    return(.lw4_empty_plot("Need >= 3 aligned patient records for Cohort Trio."))
  }
  df <- data.frame(
    id = as.character(patient_id),
    resp = as.numeric(response_pct),
    dur = as.numeric(duration),
    status = as.integer(event_status),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$resp) & is.finite(df$dur), , drop = FALSE]
  if (nrow(df) < 3L) return(.lw4_empty_plot("Insufficient finite records for Cohort Trio."))
  ord <- order(df$resp, decreasing = TRUE)
  df <- df[ord, , drop = FALSE]
  df$id <- factor(df$id, levels = df$id)
  df$recist <- ifelse(df$resp <= -30, "PR/CR (<= -30%)",
                      ifelse(df$resp >= 20, "PD (>= +20%)", "SD (-30%..+20%)"))

  pal_r <- c("PR/CR (<= -30%)" = "#0D9488", "SD (-30%..+20%)" = "#64748B", "PD (>= +20%)" = "#DC2626")

  p_wf <- ggplot2::ggplot(df, ggplot2::aes(x = id, y = resp, fill = recist)) +
    ggplot2::geom_hline(yintercept = c(-30, 20), linetype = "dashed", color = "#475569", linewidth = 0.5) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::scale_fill_manual(values = pal_r, drop = FALSE) +
    .lw4_theme(9) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank()) +
    ggplot2::labs(title = title, x = NULL, y = "% Change (RECIST)", fill = "Response")

  p_sw <- ggplot2::ggplot(df, ggplot2::aes(x = id, y = dur)) +
    ggplot2::geom_col(fill = "#93C5FD", width = 0.72) +
    ggplot2::geom_point(ggplot2::aes(shape = factor(status), color = factor(status)), size = 2.2) +
    ggplot2::scale_shape_manual(values = c("0" = 17, "1" = 4), labels = c("0" = "Ongoing/Censored", "1" = "Event")) +
    ggplot2::scale_color_manual(values = c("0" = "#0D9488", "1" = "#DC2626"), labels = c("0" = "Ongoing/Censored", "1" = "Event")) +
    .lw4_theme(9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7)) +
    ggplot2::labs(x = "Patient ID", y = "Duration / Follow-up", shape = "Status", color = "Status")

  plots <- list(p_wf)
  heights <- c(1.3)

  if (!is.null(biomarker_mat) && is.matrix(biomarker_mat) && nrow(biomarker_mat) >= 1L) {
    keep_cols <- intersect(as.character(df$id), colnames(biomarker_mat))
    if (length(keep_cols) >= 3L) {
      bm <- biomarker_mat[seq_len(min(10L, nrow(biomarker_mat))), keep_cols, drop = FALSE]
      bm_z <- t(scale(t(bm)))
      bm_z[!is.finite(bm_z)] <- 0
      bm_long <- expand.grid(
        feature = rownames(bm_z),
        id = colnames(bm_z),
        stringsAsFactors = FALSE
      )
      bm_long$z <- pmin(pmax(as.numeric(bm_z), -2.5), 2.5)
      bm_long$id <- factor(bm_long$id, levels = levels(df$id))
      p_bm <- ggplot2::ggplot(bm_long, ggplot2::aes(x = id, y = feature, fill = z)) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(low = "#2563EB", mid = "#F8FAFC", high = "#DC2626", midpoint = 0) +
        .lw4_theme(8) +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank()) +
        ggplot2::labs(x = NULL, y = "Biomarker", fill = "Z")
      plots[[length(plots) + 1L]] <- p_bm
      heights <- c(heights, 1.0)
    }
  }

  plots[[length(plots) + 1L]] <- p_sw
  heights <- c(heights, 1.2)

  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(plots, ncol = 1, heights = heights)
  } else {
    p_wf
  }
}

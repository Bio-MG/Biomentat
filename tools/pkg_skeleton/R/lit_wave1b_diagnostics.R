# =============================================================================
# lit_wave1b_diagnostics.R — LIT-Wave-1B pure-R ZERO-DEP diagnostic visuals
# =============================================================================
# Implements 6 peer-reviewed visual diagnostics plugging existing 0-plot tabs:
#   - LIT-05: Pseudoreplication & Intra-Donor ICC Diagnostic (Squair et al. 2021)
#   - LIT-16: Multi-Block (DIABLO/NEMO) Diagnostics (Argelaguet 2018; Singh 2019)
#   - LIT-17: Survival Schoenfeld PH + Shaded RMST + Calibration (Grambsch 1994;
#             Royston & Parmar 2013; Van Calster 2019)
#   - LIT-18: Pre-Seq Confounder Matrix + 2D Iso-Power Contour (Hart 2013)
#   - LIT-19: Drug Reversal Barcode + TF Perturbation Lollipop (Subramanian 2017)
#   - LIT-20: GSEA Ridgeplot & Leading-Edge Jaccard Cluster Tree (Wu 2021)
#
# All functions use only locked/base R packages (ggplot2, patchwork, survival,
# stats, utils). Optional ggridges used when available with pure-ggplot2 fallback.
# =============================================================================

# Internal safe helper
.w1b_theme <- function(base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme("minimal", base_size = base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.w1b_empty_plot <- function(msg, title = NULL) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg,
                      size = 3.8, color = "#64748B") +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
}

.w1b_cramers_v <- function(x, y) {
  tbl <- table(x, y)
  if (nrow(tbl) < 2L || ncol(tbl) < 2L) return(NA_real_)
  n <- sum(tbl)
  if (n == 0L) return(NA_real_)
  chi <- suppressWarnings(stats::chisq.test(tbl, correct = FALSE)$statistic)
  k <- min(nrow(tbl), ncol(tbl)) - 1L
  if (k <= 0L || !is.finite(chi)) return(NA_real_)
  min(1, sqrt(as.numeric(chi) / (n * k)))
}

.w1b_assoc_score <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  a <- a[ok]; b <- b[ok]
  if (length(a) < 3L) return(NA_real_)
  num_a <- is.numeric(a)
  num_b <- is.numeric(b)
  if (num_a && num_b) {
    if (stats::sd(a) == 0 || stats::sd(b) == 0) return(0)
    return(abs(suppressWarnings(stats::cor(a, b))))
  }
  if (!num_a && !num_b) {
    return(.w1b_cramers_v(as.character(a), as.character(b)))
  }
  num_v <- if (num_a) a else b
  cat_v <- factor(if (num_a) as.character(b) else as.character(a))
  if (nlevels(cat_v) < 2L || stats::sd(num_v) == 0) return(0)
  fit <- tryCatch(stats::lm(num_v ~ cat_v), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  sqrt(max(0, min(1, summary(fit)$r.squared)))
}

# =============================================================================
# LIT-05 — Pseudoreplication & Intra-Donor ICC Diagnostic
# =============================================================================
ts_compute_gene_icc <- function(expr_mat, donor_vec, max_genes = 400L, seed = 42L) {
  stopifnot(is.matrix(expr_mat) || inherits(expr_mat, "Matrix"))
  if (ncol(expr_mat) != length(donor_vec)) {
    stop("expr_mat columns must match donor_vec length.")
  }
  ok <- !is.na(donor_vec) & nzchar(as.character(donor_vec))
  expr_mat <- expr_mat[, ok, drop = FALSE]
  grp <- factor(as.character(donor_vec[ok]))
  if (nlevels(grp) < 2L || ncol(expr_mat) <= nlevels(grp)) {
    return(data.frame(gene = character(0), icc = numeric(0), stringsAsFactors = FALSE))
  }
  genes <- rownames(expr_mat) %||% paste0("G", seq_len(nrow(expr_mat)))
  if (nrow(expr_mat) > max_genes) {
    set.seed(seed)
    idx <- sample.int(nrow(expr_mat), max_genes)
    expr_mat <- expr_mat[idx, , drop = FALSE]
    genes <- genes[idx]
  }
  m <- as.matrix(expr_mat)
  n_tot <- ncol(m)
  a <- nlevels(grp)
  ni <- as.numeric(tabulate(grp, nbins = a))
  k0 <- (n_tot - sum(ni^2) / n_tot) / (a - 1)
  if (!is.finite(k0) || k0 <= 0) {
    return(data.frame(gene = character(0), icc = numeric(0), stringsAsFactors = FALSE))
  }
  g_list <- split(seq_len(n_tot), grp)
  grand_mean <- rowMeans(m, na.rm = TRUE)
  ssb <- numeric(nrow(m))
  ssw <- numeric(nrow(m))
  for (ii in seq_along(g_list)) {
    sub <- m[, g_list[[ii]], drop = FALSE]
    gm <- rowMeans(sub, na.rm = TRUE)
    ssb <- ssb + length(g_list[[ii]]) * (gm - grand_mean)^2
    ssw <- ssw + rowSums((sub - gm)^2, na.rm = TRUE)
  }
  msb <- ssb / (a - 1)
  msw <- ssw / max(1, n_tot - a)
  denom <- msb + (k0 - 1) * msw
  icc <- ifelse(is.finite(denom) & denom > 0, (msb - msw) / denom, NA_real_)
  icc <- pmax(0, pmin(1, icc))
  out <- data.frame(gene = genes, icc = icc, stringsAsFactors = FALSE)
  out <- out[is.finite(out$icc), , drop = FALSE]
  out[order(-out$icc), , drop = FALSE]
}

ts_plot_pseudobulk_icc <- function(pb_meta, expr_mat = NULL, donor_vec = NULL,
                                   min_cells = 20L, max_genes = 400L,
                                   title = NULL) {
  if (is.null(pb_meta) || !is.data.frame(pb_meta) || nrow(pb_meta) == 0L) {
    return(.w1b_empty_plot("No pseudobulk metadata available.", title = title))
  }
  tile_df <- data.frame(
    sample = as.character(pb_meta$sample %||% rownames(pb_meta)),
    split = as.character(pb_meta$split %||% "All"),
    n_cells = as.numeric(pb_meta$n_cells %||% rep(NA_real_, nrow(pb_meta))),
    stringsAsFactors = FALSE
  )
  tile_df$flag <- ifelse(
    is.na(tile_df$n_cells), "NA",
    ifelse(tile_df$n_cells < min_cells, paste0("< ", min_cells, " (low)"), "OK")
  )

  low_lbl <- paste0("< ", min_cells, " (low)")
  p_tile <- ggplot2::ggplot(tile_df, ggplot2::aes(x = sample, y = split, fill = flag)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(is.finite(n_cells), as.integer(n_cells), "?")),
                       size = 3.2, fontface = "bold", color = "#0F172A") +
    ggplot2::scale_fill_manual(
      values = stats::setNames(c("#99F6E4", "#FDE68A", "#E2E8F0"),
                               c("OK", low_lbl, "NA")),
      drop = FALSE, name = "Status"
    ) +
    ggplot2::labs(
      title = "Donor x Group Cell Counts",
      subtitle = sprintf("Flagged if < %d cells per pseudo-sample", min_cells),
      x = "Sample / Donor", y = "Group / Cluster"
    ) +
    .w1b_theme(10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
                   legend.position = "bottom")

  if (!is.null(expr_mat) && !is.null(donor_vec)) {
    icc_df <- tryCatch(
      ts_compute_gene_icc(expr_mat, donor_vec, max_genes = max_genes),
      error = function(e) data.frame(gene = character(0), icc = numeric(0))
    )
    if (nrow(icc_df) >= 5L) {
      med_icc <- stats::median(icc_df$icc, na.rm = TRUE)
      top_trap <- paste(utils::head(icc_df$gene, 5L), collapse = ", ")
      p_icc <- ggplot2::ggplot(icc_df, ggplot2::aes(x = icc)) +
        ggplot2::geom_histogram(bins = 25, fill = "#0D9488", alpha = 0.78, color = "white") +
        ggplot2::geom_vline(xintercept = med_icc, linetype = "dashed",
                            color = "#DC2626", linewidth = 0.8) +
        ggplot2::labs(
          title = "Intra-Donor ICC (Pseudoreplication Risk)",
          subtitle = sprintf("Median ICC = %.3f | Top traps: %s", med_icc, top_trap),
          x = "ICC (0 = independent cells, 1 = donor-driven)", y = "Genes"
        ) +
        .w1b_theme(10)
      return(patchwork::wrap_plots(p_tile, p_icc, ncol = 2L) +
               patchwork::plot_annotation(
                 title = title %||% "LIT-05: Pseudoreplication & Intra-Donor ICC Diagnostic"
               ))
    }
  }
  p_tile + ggplot2::labs(
    title = title %||% "LIT-05: Donor x Group Balance (Pseudobulk QC)",
    subtitle = sprintf("Re-run with expression matrix for per-gene ICC | Threshold: %d cells", min_cells)
  )
}

# =============================================================================
# LIT-16 — Multi-Block (DIABLO / NEMO) Visual Diagnostics
# =============================================================================
ts_plot_multiblock_diagnostics <- function(mb_mode, mb_res, top_n = 12L, title = NULL) {
  if (is.null(mb_res) || !is.list(mb_res)) {
    return(.w1b_empty_plot("Run multi-block integration first.", title = title))
  }
  if (identical(mb_mode, "diablo")) {
    loadings_list <- mb_res$loadings %||% list()
    if (length(loadings_list) == 0L) {
      return(.w1b_empty_plot("No DIABLO loadings found.", title = title))
    }
    energy_rows <- list()
    top_rows <- list()
    for (bn in names(loadings_list)) {
      mat <- as.matrix(loadings_list[[bn]])
      if (nrow(mat) == 0L || ncol(mat) == 0L) next
      for (cc in seq_len(ncol(mat))) {
        energy_rows[[length(energy_rows) + 1L]] <- data.frame(
          block = bn,
          comp = paste0("Comp", cc),
          score = mean(mat[, cc]^2, na.rm = TRUE) * 100,
          stringsAsFactors = FALSE
        )
      }
      v <- mat[, 1L]
      names(v) <- rownames(mat)
      v <- v[is.finite(v)]
      if (length(v) > 0L) {
        ord <- order(-abs(v))
        sel <- utils::head(ord, max(1L, as.integer(top_n / max(1L, length(loadings_list)))))
        top_rows[[length(top_rows) + 1L]] <- data.frame(
          block = bn,
          feature = names(v)[sel],
          loading = as.numeric(v[sel]),
          stringsAsFactors = FALSE
        )
      }
    }
    energy_df <- do.call(rbind, energy_rows)
    top_df <- do.call(rbind, top_rows)

    p1 <- ggplot2::ggplot(energy_df, ggplot2::aes(x = comp, y = block, fill = score)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.7) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", score)),
                         size = 3.2, color = "#0F172A", fontface = "bold") +
      ggplot2::scale_fill_gradient(low = "#F0FDFA", high = "#0D9488", name = "Energy\n(x100)") +
      ggplot2::labs(title = "Block x Component Loading Energy",
                    x = "Component", y = "Block") +
      .w1b_theme(10)

    if (!is.null(top_df) && nrow(top_df) > 0L) {
      top_df$label <- paste0(top_df$feature, " (", top_df$block, ")")
      top_df$label <- factor(top_df$label, levels = top_df$label[order(top_df$loading)])
      p2 <- ggplot2::ggplot(top_df, ggplot2::aes(x = loading, y = label, color = loading > 0)) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = loading, y = label, yend = label),
                              linewidth = 0.7) +
        ggplot2::geom_point(size = 2.8) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
        ggplot2::scale_color_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#2563EB"),
                                    guide = "none") +
        ggplot2::labs(title = "Top Comp1 Diverging Loadings",
                      x = "Loading (Comp1)", y = NULL) +
        .w1b_theme(10)
      return(patchwork::wrap_plots(p1, p2, ncol = 2L) +
               patchwork::plot_annotation(title = title %||% "LIT-16: DIABLO Multi-Block Diagnostics"))
    }
    return(p1)
  }

  # NEMO mode
  cov_mat <- mb_res$block_coverage
  cl_vec <- mb_res$clusters
  if (is.null(cov_mat) || is.null(cl_vec)) {
    return(.w1b_empty_plot("No NEMO block coverage found.", title = title))
  }
  cov_df <- as.data.frame(cov_mat, stringsAsFactors = FALSE)
  cov_df$sample <- rownames(cov_mat) %||% names(cl_vec)
  cov_df$cluster <- paste0("C", cl_vec[match(cov_df$sample, names(cl_vec))])
  block_cols <- colnames(cov_mat)

  long_list <- lapply(block_cols, function(bc) {
    data.frame(sample = cov_df$sample, cluster = cov_df$cluster,
               block = bc, present = as.integer(as.logical(cov_df[[bc]])),
               stringsAsFactors = FALSE)
  })
  long_df <- do.call(rbind, long_list)
  ord_samples <- cov_df$sample[order(cov_df$cluster, cov_df$sample)]
  long_df$sample <- factor(long_df$sample, levels = unique(ord_samples))

  p_cov <- ggplot2::ggplot(long_df, ggplot2::aes(x = sample, y = block, fill = factor(present))) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_manual(values = c("0" = "#E2E8F0", "1" = "#0D9488"),
                               labels = c("0" = "Missing", "1" = "Present"),
                               name = "Coverage") +
    ggplot2::labs(title = "Sample x Block Coverage Matrix",
                  x = "Samples (ordered by cluster)", y = "Omics Block") +
    .w1b_theme(10) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   legend.position = "bottom")

  cl_tab <- as.data.frame(table(Cluster = paste0("C", cl_vec)), stringsAsFactors = FALSE)
  sil <- mb_res$silhouette_mean %||% NA_real_
  p_cl <- ggplot2::ggplot(cl_tab, ggplot2::aes(x = Cluster, y = Freq, fill = Cluster)) +
    ggplot2::geom_col(show.legend = FALSE, alpha = 0.85) +
    ggplot2::geom_text(ggplot2::aes(label = Freq), vjust = -0.3, size = 3.3, fontface = "bold") +
    ggplot2::labs(
      title = "Cluster Sizes",
      subtitle = if (is.finite(sil)) sprintf("Mean silhouette = %.3f", sil) else NULL,
      x = "NEMO Cluster", y = "Samples"
    ) +
    .w1b_theme(10)

  patchwork::wrap_plots(p_cov, p_cl, ncol = 2L, widths = c(1.6, 1)) +
    patchwork::plot_annotation(title = title %||% "LIT-16: NEMO Multi-Block Diagnostics")
}

# =============================================================================
# LIT-17 — Survival Schoenfeld PH (cox.zph) + Shaded RMST + Calibration
# =============================================================================
ts_plot_survival_ph_rmst <- function(df, time_col = "time", status_col = "status",
                                     predictor_col = NULL, tau = NULL,
                                     title = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) < 8L) {
    return(.w1b_empty_plot("Need >= 8 samples for PH/RMST diagnostics.", title = title))
  }
  if (!all(c(time_col, status_col) %in% colnames(df))) {
    return(.w1b_empty_plot("Missing time/status columns.", title = title))
  }
  t_vec <- as.numeric(df[[time_col]])
  s_vec <- as.integer(df[[status_col]])
  if (is.null(predictor_col) || !predictor_col %in% colnames(df)) {
    num_cands <- setdiff(colnames(df), c(time_col, status_col))
    predictor_col <- num_cands[1L]
  }
  if (is.na(predictor_col) || is.null(predictor_col)) {
    return(.w1b_empty_plot("No predictor column available.", title = title))
  }
  x_vec <- as.numeric(df[[predictor_col]])
  ok <- is.finite(t_vec) & t_vec > 0 & s_vec %in% c(0L, 1L) & is.finite(x_vec)
  d <- data.frame(time = t_vec[ok], status = s_vec[ok], x = x_vec[ok])
  if (nrow(d) < 8L || sum(d$status == 1L) < 4L) {
    return(.w1b_empty_plot("Insufficient events (>= 4) for PH/RMST diagnostics.", title = title))
  }
  if (is.null(tau) || !is.finite(tau)) {
    tau <- as.numeric(stats::quantile(d$time, 0.75, na.rm = TRUE))
  }
  med_x <- stats::median(d$x, na.rm = TRUE)
  d$grp <- factor(ifelse(d$x >= med_x, "High", "Low"), levels = c("Low", "High"))

  # Panel A: Schoenfeld residuals (cox.zph)
  fit_cox <- tryCatch(survival::coxph(survival::Surv(time, status) ~ x, data = d),
                      error = function(e) NULL)
  p_ph <- .w1b_empty_plot("cox.zph unavailable", title = "Schoenfeld PH Test")
  if (!is.null(fit_cox)) {
    zph <- tryCatch(survival::cox.zph(fit_cox), error = function(e) NULL)
    if (!is.null(zph) && nrow(zph$table) >= 1L) {
      pval <- as.numeric(zph$table[1L, "p"])
      badge <- if (is.finite(pval) && pval < 0.05) "PH VIOLATION" else "PH OK"
      col_line <- if (is.finite(pval) && pval < 0.05) "#DC2626" else "#0D9488"
      zdf <- data.frame(t = as.numeric(zph$x), r = as.numeric(zph$y[, 1L]))
      p_ph <- ggplot2::ggplot(zdf, ggplot2::aes(x = t, y = r)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B") +
        ggplot2::geom_point(alpha = 0.6, color = "#334155", size = 1.8) +
        ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
                             color = col_line, fill = col_line, alpha = 0.18) +
        ggplot2::labs(
          title = sprintf("Schoenfeld PH — %s (%s)", predictor_col, badge),
          subtitle = sprintf("cox.zph p = %.3g", pval),
          x = "Transformed Time", y = "Scaled Schoenfeld Residual"
        ) +
        .w1b_theme(10)
    }
  }

  # Panel B: Shaded RMST under KM curves up to tau
  .rmst_from_sf <- function(sf, tau_val) {
    tt <- c(0, sf$time)
    ss <- c(1, sf$surv)
    keep <- tt <= tau_val
    tt_k <- c(tt[keep], tau_val)
    ss_k <- c(ss[keep], ss[sum(keep)])
    sum(diff(tt_k) * ss_k[-length(ss_k)])
  }
  sf_lo <- survival::survfit(survival::Surv(time, status) ~ 1, data = d[d$grp == "Low", , drop = FALSE])
  sf_hi <- survival::survfit(survival::Surv(time, status) ~ 1, data = d[d$grp == "High", , drop = FALSE])
  rmst_lo <- .rmst_from_sf(sf_lo, tau)
  rmst_hi <- .rmst_from_sf(sf_hi, tau)
  delta_rmst <- rmst_hi - rmst_lo

  km_df <- rbind(
    data.frame(time = c(0, sf_lo$time), surv = c(1, sf_lo$surv), grp = "Low"),
    data.frame(time = c(0, sf_hi$time), surv = c(1, sf_hi$surv), grp = "High")
  )
  shade_df <- km_df[km_df$time <= tau, , drop = FALSE]
  p_rmst <- ggplot2::ggplot(km_df, ggplot2::aes(x = time, y = surv, color = grp)) +
    ggplot2::geom_area(data = shade_df, ggplot2::aes(fill = grp),
                       alpha = 0.14, position = "identity", show.legend = FALSE) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::geom_vline(xintercept = tau, linetype = "dashed", color = "#475569") +
    ggplot2::scale_color_manual(values = c("Low" = "#2563EB", "High" = "#DC2626"), name = "Group") +
    ggplot2::scale_fill_manual(values = c("Low" = "#2563EB", "High" = "#DC2626")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      title = sprintf("Shaded RMST (tau = %.2f)", tau),
      subtitle = sprintf("RMST Low=%.2f | High=%.2f | Delta=%.2f", rmst_lo, rmst_hi, delta_rmst),
      x = "Time", y = "Survival Probability"
    ) +
    .w1b_theme(10) +
    ggplot2::theme(legend.position = "bottom")

  # Panel C: Calibration (Observed KM vs Cox predicted survival at tau)
  p_cal <- .w1b_empty_plot("Calibration unavailable", title = "Survival Calibration")
  if (!is.null(fit_cox)) {
    bh <- tryCatch(survival::basehaz(fit_cox, centered = FALSE), error = function(e) NULL)
    if (!is.null(bh) && nrow(bh) > 0L) {
      idx_t <- which(bh$time <= tau)
      h0 <- if (length(idx_t) > 0L) bh$hazard[max(idx_t)] else 0
      lp <- as.numeric(stats::predict(fit_cox, type = "lp"))
      pred_s <- exp(-h0 * exp(lp))
      n_bins <- min(5L, max(2L, floor(nrow(d) / 8L)))
      brk <- unique(stats::quantile(pred_s, probs = seq(0, 1, length.out = n_bins + 1L), na.rm = TRUE))
      if (length(brk) >= 3L) {
        d$bin <- cut(pred_s, breaks = brk, include.lowest = TRUE)
        d$pred_s <- pred_s
        cal_rows <- lapply(levels(d$bin), function(lv) {
          sub <- d[d$bin == lv, , drop = FALSE]
          if (nrow(sub) < 2L) return(NULL)
          sf_b <- survival::survfit(survival::Surv(time, status) ~ 1, data = sub)
          idx_b <- which(sf_b$time <= tau)
          obs_s <- if (length(idx_b) > 0L) sf_b$surv[max(idx_b)] else 1
          data.frame(pred = mean(sub$pred_s, na.rm = TRUE), obs = obs_s, n = nrow(sub))
        })
        cal_df <- do.call(rbind, Filter(Negate(is.null), cal_rows))
        if (!is.null(cal_df) && nrow(cal_df) >= 2L) {
          p_cal <- ggplot2::ggplot(cal_df, ggplot2::aes(x = pred, y = obs)) +
            ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#94A3B8") +
            ggplot2::geom_line(color = "#0D9488", linewidth = 0.8) +
            ggplot2::geom_point(ggplot2::aes(size = n), color = "#0D9488") +
            ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
            ggplot2::labs(
              title = sprintf("Calibration at tau = %.2f", tau),
              x = "Predicted Survival", y = "Observed KM Survival", size = "n"
            ) +
            .w1b_theme(10) +
            ggplot2::theme(legend.position = "bottom")
        }
      }
    }
  }

  patchwork::wrap_plots(p_ph, p_rmst, p_cal, ncol = 3L) +
    patchwork::plot_annotation(title = title %||% "LIT-17: PH Assumption, RMST & Calibration")
}

# =============================================================================
# LIT-18 — Pre-Seq Confounder Matrix + 2D Iso-Power Contour Surface
# =============================================================================
ts_plot_preseq_confounder_heatmap <- function(df, cols = NULL, title = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) < 3L) {
    return(.w1b_empty_plot("Load a design CSV (>= 3 rows) to inspect confounding.", title = title))
  }
  if (is.null(cols)) {
    cols <- colnames(df)[vapply(df, function(x) {
      ux <- length(unique(x[!is.na(x)]))
      ux >= 2L && ux < nrow(df)
    }, logical(1))]
  }
  cols <- intersect(cols, colnames(df))
  if (length(cols) < 2L) {
    return(.w1b_empty_plot("Need >= 2 non-constant columns for confounder matrix.", title = title))
  }
  k <- length(cols)
  rows <- list()
  for (i in seq_len(k)) {
    for (j in seq_len(i)) {
      sc <- if (i == j) 1 else .w1b_assoc_score(df[[cols[i]]], df[[cols[j]]])
      rows[[length(rows) + 1L]] <- data.frame(
        v1 = cols[i], v2 = cols[j], assoc = sc, stringsAsFactors = FALSE
      )
    }
  }
  mat_df <- do.call(rbind, rows)
  mat_df$v1 <- factor(mat_df$v1, levels = cols)
  mat_df$v2 <- factor(mat_df$v2, levels = cols)
  ggplot2::ggplot(mat_df, ggplot2::aes(x = v2, y = v1, fill = assoc)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(is.finite(assoc), sprintf("%.2f", assoc), "NA")),
                       size = 3.3, fontface = "bold", color = "#0F172A") +
    ggplot2::scale_fill_gradient2(low = "#F8FAFC", mid = "#FDE68A", high = "#DC2626",
                                  midpoint = 0.5, limits = c(0, 1), name = "Assoc\n(V / |r| / R)") +
    ggplot2::labs(
      title = title %||% "LIT-18: Covariate Confounding Matrix",
      subtitle = "Lower triangle: Cramer's V (cat-cat), |r| (num-num), sqrt(R2) (mixed)",
      x = NULL, y = NULL
    ) +
    .w1b_theme(10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

ts_plot_preseq_isopower <- function(modality = "bulk_nb", lfc = 1.0, alpha = 0.05,
                                    dispersion = 0.1,
                                    n_grid = seq(2L, 20L, by = 1L),
                                    depth_grid = c(10, 20, 40, 80, 150, 300),
                                    fdr_mode = FALSE, n_tests = 10000L,
                                    title = NULL) {
  if (!exists("preseq_compute_power", mode = "function")) {
    return(.w1b_empty_plot("preseq_compute_power() not loaded.", title = title))
  }
  grid <- expand.grid(n = n_grid, depth = depth_grid, KEEP.OUT.ATTRS = FALSE)
  grid$power <- vapply(seq_len(nrow(grid)), function(i) {
    res <- tryCatch(
      preseq_compute_power(
        modality = modality,
        n_per_group = grid$n[i],
        lfc = lfc,
        alpha = alpha,
        dispersion = dispersion,
        mean_counts = grid$depth[i],
        fdr_mode = fdr_mode,
        n_tests = n_tests
      ),
      error = function(e) list(power = NA_real_)
    )
    as.numeric(res$power)
  }, numeric(1))
  grid$depth_f <- factor(grid$depth, levels = depth_grid)
  ggplot2::ggplot(grid, ggplot2::aes(x = n, y = depth, z = power)) +
    ggplot2::geom_tile(ggplot2::aes(fill = power), height = NA) +
    ggplot2::geom_contour(breaks = c(0.7, 0.8, 0.9), color = "#0F172A", linewidth = 0.7) +
    ggplot2::scale_y_log10(breaks = depth_grid) +
    ggplot2::scale_fill_gradient2(low = "#FEE2E2", mid = "#FEF3C7", high = "#0D9488",
                                  midpoint = 0.8, limits = c(0, 1), name = "Power") +
    ggplot2::labs(
      title = title %||% "LIT-18: 2D Iso-Power Surface (Replicates vs Mean Depth)",
      subtitle = sprintf("Contours at 70%%, 80%%, 90%% power | |log2FC|=%.2f, disp=%.2f", lfc, dispersion),
      x = "Biological Replicates / Group (n)", y = "Mean Counts / Gene (log scale)"
    ) +
    .w1b_theme(10)
}

# =============================================================================
# LIT-19 — Drug Reversal Barcode + TF Perturbation Lollipop
# =============================================================================
ts_plot_drug_reversal_barcode <- function(sig_df, lib_df, drug_name, title = NULL) {
  if (is.null(sig_df) || is.null(lib_df) || !is.data.frame(sig_df) ||
      !is.data.frame(lib_df) || nrow(sig_df) == 0L || nrow(lib_df) == 0L) {
    return(.w1b_empty_plot("No signature/library data for barcode.", title = title))
  }
  dsub <- lib_df[lib_df$drug_name == drug_name | lib_df$drug_id == drug_name, , drop = FALSE]
  if (nrow(dsub) == 0L) {
    dsub <- lib_df[lib_df$drug_name == lib_df$drug_name[1L], , drop = FALSE]
    drug_name <- as.character(dsub$drug_name[1L])
  }
  dsub$gene <- toupper(trimws(as.character(dsub$gene)))
  s_tmp <- sig_df
  s_tmp$gene <- toupper(trimws(as.character(s_tmp$gene)))
  m <- merge(dsub, s_tmp, by = "gene", suffixes = c("_drug", "_sig"))
  if (nrow(m) < 2L) {
    return(.w1b_empty_plot("Insufficient overlapping genes for reversal barcode.", title = title))
  }
  m <- m[order(m$score_drug), , drop = FALSE]
  m$rank <- seq_len(nrow(m))
  m$direction <- ifelse(m$score_sig > 0, "Disease UP", "Disease DOWN")
  m$contrib <- -m$score_sig * m$score_drug
  m$run_sum <- cumsum(m$contrib) / max(1e-9, sum(abs(m$contrib)))

  p_top <- ggplot2::ggplot(m, ggplot2::aes(x = rank, y = run_sum)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8") +
    ggplot2::geom_line(color = "#0D9488", linewidth = 0.95) +
    ggplot2::geom_point(ggplot2::aes(color = direction), size = 2.0) +
    ggplot2::scale_color_manual(values = c("Disease UP" = "#DC2626", "Disease DOWN" = "#2563EB"),
                                name = "Signature") +
    ggplot2::labs(
      title = title %||% sprintf("LIT-19: Reversal Barcode — %s", drug_name),
      subtitle = "Positive running sum = drug opposes disease gene direction",
      x = "Gene Rank (sorted by drug perturbation score)", y = "Cumulative Reversal"
    ) +
    .w1b_theme(10) +
    ggplot2::theme(legend.position = "bottom")
  p_top
}

ts_plot_tf_lollipop <- function(tf_activities, tf_targets = NULL,
                                selected_tf = NULL, title = NULL) {
  if (is.null(tf_activities) || !is.data.frame(tf_activities) || nrow(tf_activities) == 0L) {
    return(.w1b_empty_plot("No TF activities available.", title = title))
  }
  df <- tf_activities
  val_col <- intersect(c("score", "statistic", "activity", "t_stat"), colnames(df))[1L]
  name_col <- intersect(c("source", "tf", "TF", "gene"), colnames(df))[1L]
  if (is.na(val_col) || is.na(name_col)) {
    return(.w1b_empty_plot("Missing TF activity columns.", title = title))
  }
  df$tf_lbl <- as.character(df[[name_col]])
  df$val <- as.numeric(df[[val_col]])
  df <- df[is.finite(df$val), , drop = FALSE]
  total_tfs <- nrow(df)
  if (total_tfs > 20L) {
    ord_abs <- order(-abs(df$val))
    keep_idx <- utils::head(ord_abs, 20L)
    if (!is.null(selected_tf) && nzchar(as.character(selected_tf))) {
      sel_idx <- which(df$tf_lbl == as.character(selected_tf))
      if (length(sel_idx) > 0L) {
        keep_idx <- unique(c(keep_idx, sel_idx[1L]))
      }
    }
    df <- df[keep_idx, , drop = FALSE]
  }
  df$tf_lbl <- factor(df$tf_lbl, levels = df$tf_lbl[order(df$val)])

  tf_title <- if (total_tfs > nrow(df)) {
    sprintf("Inferred TF Activities (ULM, top %d/%d)", nrow(df), total_tfs)
  } else {
    "Inferred TF Activities (ULM)"
  }
  p1 <- ggplot2::ggplot(df, ggplot2::aes(x = val, y = tf_lbl, color = val > 0)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = val, y = tf_lbl, yend = tf_lbl),
                          linewidth = 0.8) +
    ggplot2::geom_point(size = 3.0) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
    ggplot2::scale_color_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#2563EB"),
                                guide = "none") +
    ggplot2::labs(title = tf_title, x = "Activity Score", y = NULL) +
    .w1b_theme(10)

  if (!is.null(tf_targets) && is.data.frame(tf_targets) && nrow(tf_targets) > 0L) {
    tg_col <- intersect(c("target", "gene"), colnames(tf_targets))[1L]
    eff_col <- intersect(c("predicted_delta", "delta", "score", "effect"), colnames(tf_targets))[1L]
    if (!is.na(tg_col) && !is.na(eff_col)) {
      tdf <- utils::head(tf_targets, 18L)
      tdf$target_lbl <- as.character(tdf[[tg_col]])
      tdf$eff <- as.numeric(tdf[[eff_col]])
      tdf <- tdf[is.finite(tdf$eff), , drop = FALSE]
      tdf$target_lbl <- factor(tdf$target_lbl, levels = tdf$target_lbl[order(tdf$eff)])
      p2 <- ggplot2::ggplot(tdf, ggplot2::aes(x = eff, y = target_lbl, fill = eff > 0)) +
        ggplot2::geom_col(show.legend = FALSE, alpha = 0.85) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B") +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#DC2626", "FALSE" = "#2563EB")) +
        ggplot2::labs(
          title = sprintf("Predicted Downstream Targets (%s)", selected_tf %||% "TF"),
          x = "Predicted Delta", y = NULL
        ) +
        .w1b_theme(10)
      return(patchwork::wrap_plots(p1, p2, ncol = 2L) +
               patchwork::plot_annotation(title = title %||% "LIT-19: TF Regulon Perturbation"))
    }
  }
  p1 + ggplot2::labs(title = title %||% "LIT-19: TF Regulon Perturbation")
}

# =============================================================================
# LIT-20 — GSEA Ridgeplot & Leading-Edge Jaccard Cluster Tree
# =============================================================================
ts_plot_gsea_ridge_tree <- function(pathway_df, gsea_obj = NULL, top_n = 15L,
                                    title = NULL) {
  if (is.null(pathway_df) || !is.data.frame(pathway_df) || nrow(pathway_df) == 0L) {
    return(.w1b_empty_plot("No GSEA pathway results available.", title = title))
  }
  df <- pathway_df
  if ("p.adjust" %in% colnames(df)) df <- df[order(df$p.adjust), , drop = FALSE]
  df <- utils::head(df, max(2L, as.integer(top_n)))
  if (!"core_enrichment" %in% colnames(df) || nrow(df) < 2L) {
    return(.w1b_empty_plot("Need >= 2 GSEA pathways with core_enrichment.", title = title))
  }
  gene_sets <- stats::setNames(
    lapply(strsplit(as.character(df$core_enrichment), "/"), function(x) unique(trimws(x[nzchar(x)]))),
    substr(as.character(df$Description %||% df$ID), 1L, 38L)
  )

  # Panel A: Ridgeplot of gene-level statistic distribution (if gsea_obj@geneList available)
  p_ridge <- NULL
  gl <- tryCatch(gsea_obj@geneList, error = function(e) NULL)
  if (!is.null(gl) && is.numeric(gl) && length(gl) > 0L) {
    ridge_rows <- lapply(seq_len(nrow(df)), function(i) {
      gs <- gene_sets[[i]]
      vals <- as.numeric(gl[intersect(gs, names(gl))])
      vals <- vals[is.finite(vals)]
      if (length(vals) < 2L) return(NULL)
      data.frame(
        pathway = names(gene_sets)[i],
        stat = vals,
        nes = as.numeric(df$NES[i] %||% 0),
        stringsAsFactors = FALSE
      )
    })
    rdf <- do.call(rbind, Filter(Negate(is.null), ridge_rows))
    if (!is.null(rdf) && nrow(rdf) >= 4L) {
      ord_p <- names(gene_sets)[order(df$NES %||% seq_len(nrow(df)))]
      rdf$pathway <- factor(rdf$pathway, levels = rev(unique(ord_p)))
      if (requireNamespace("ggridges", quietly = TRUE)) {
        p_ridge <- ggplot2::ggplot(rdf, ggplot2::aes(x = stat, y = pathway, fill = nes)) +
          ggridges::geom_density_ridges(alpha = 0.82, scale = 1.25, color = "white", linewidth = 0.35) +
          ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#475569") +
          ggplot2::scale_fill_gradient2(low = "#2563EB", mid = "#F8FAFC", high = "#DC2626",
                                        midpoint = 0, name = "NES") +
          ggplot2::labs(title = "GSEA Core-Enrichment Ridgeplot",
                        x = "Ranked Gene Statistic (log2FC / t)", y = NULL) +
          .w1b_theme(9.5)
      } else {
        p_ridge <- ggplot2::ggplot(rdf, ggplot2::aes(x = stat, y = pathway, fill = nes)) +
          ggplot2::geom_boxplot(alpha = 0.8, outlier.size = 0.8) +
          ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#475569") +
          ggplot2::scale_fill_gradient2(low = "#2563EB", mid = "#F8FAFC", high = "#DC2626",
                                        midpoint = 0, name = "NES") +
          ggplot2::labs(title = "GSEA Core-Enrichment Distribution",
                        x = "Ranked Gene Statistic", y = NULL) +
          .w1b_theme(9.5)
      }
    }
  }

  # Panel B: Leading-edge Jaccard similarity cluster matrix
  k <- length(gene_sets)
  jmat <- matrix(0, nrow = k, ncol = k, dimnames = list(names(gene_sets), names(gene_sets)))
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      a <- gene_sets[[i]]; b <- gene_sets[[j]]
      u <- length(union(a, b))
      jmat[i, j] <- if (u > 0L) length(intersect(a, b)) / u else 0
    }
  }
  ord <- if (k >= 3L) stats::hclust(stats::as.dist(1 - jmat), method = "average")$order else seq_len(k)
  lv <- names(gene_sets)[ord]
  jdf <- expand.grid(p1 = lv, p2 = lv, stringsAsFactors = FALSE)
  jdf$jaccard <- as.numeric(jmat[cbind(match(jdf$p1, rownames(jmat)),
                                       match(jdf$p2, colnames(jmat)))])
  jdf$p1 <- factor(jdf$p1, levels = lv)
  jdf$p2 <- factor(jdf$p2, levels = rev(lv))

  p_tree <- ggplot2::ggplot(jdf, ggplot2::aes(x = p1, y = p2, fill = jaccard)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.35) +
    ggplot2::scale_fill_gradient(low = "#F8FAFC", high = "#0D9488", limits = c(0, 1), name = "Jaccard") +
    ggplot2::labs(title = "Leading-Edge Jaccard Similarity Clusters",
                  x = NULL, y = NULL) +
    .w1b_theme(8.5) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(p_ridge)) {
    return(patchwork::wrap_plots(p_ridge, p_tree, ncol = 2L, widths = c(1.15, 1)) +
             patchwork::plot_annotation(title = title %||% "LIT-20: GSEA Ridgeplot & Leading-Edge Clusters"))
  }
  p_tree + ggplot2::labs(title = title %||% "LIT-20: GSEA Leading-Edge Jaccard Clusters")
}

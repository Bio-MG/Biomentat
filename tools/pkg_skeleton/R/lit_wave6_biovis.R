# =============================================================================
# lit_wave6_biovis.R — LIT-Wave-6 Cross-App BioVis & GUI Visual-Analytics
# Multipliers (ZERO new dependencies; reuses renv.lock stack + inline SVG).
# =============================================================================
# Items implemented:
#   LIT-41 : Perceptual Color Science (scico/Crameri) & Machado-2009 linearRGB
#            CVD Simulator + 4-up Contact Sheet + CIE DeltaE2000 audit
#   LIT-42 : Inline Visual DT Cells (FDR micro-bar, 95% CI forest whisker,
#            Ctrl-vs-Trt dot-strip) with numeric data-order sorting
#   LIT-43 : Hypothetical Outcome Plots (HOPs) — deterministic 20-draw 2.5 Hz
#            discrete SVG uncertainty stepper (zero server traffic)
#   LIT-44 : Publication Figure Studio physical-mm print-scale font audit
#   LIT-45 : Pre-Flight Statistical Sanity Traffic-Light Strip + Attrition
#            inline SVG Sankey breadcrumb
#   LIT-46 : Sortable Visual Small-Multiples (Trelliscope-style) Card Gallery
#
# Reference: docs/proposals/LITERATURE_STAT_VISUAL_GAP_PROPOSAL_2026-12-26.md
# =============================================================================

# ── Internal safe helpers ────────────────────────────────────────────────────

.lw6_escape_html <- function(x) {
  x <- as.character(x %||% "")
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

.lw6_has_pkg <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

# ── LIT-41 : Machado (2009) linearRGB CVD Simulator & Perceptual Audit ───────

#' Return exact Machado et al. (2009, IEEE TVCG) linearRGB CVD simulation
#' matrices (severity = 1.0) formatted for SVG `<feColorMatrix values="..."/>`.
#' @return Named list of 3x3 numeric matrices (`normal`, `deutan`, `protan`, `tritan`, `gray`).
ts_machado_cvd_matrices <- function() {
  list(
    normal = matrix(c(
      1.00000, 0.00000, 0.00000,
      0.00000, 1.00000, 0.00000,
      0.00000, 0.00000, 1.00000
    ), nrow = 3L, byrow = TRUE),
    protan = matrix(c(
      0.152286, 1.052583, -0.204868,
      0.114503, 0.786281,  0.099216,
     -0.003882, -0.048116, 1.051998
    ), nrow = 3L, byrow = TRUE),
    deutan = matrix(c(
      0.367322, 0.860646, -0.227968,
      0.280085, 0.672501,  0.047413,
     -0.011820, 0.042940,  0.968881
    ), nrow = 3L, byrow = TRUE),
    tritan = matrix(c(
      1.255528, -0.076749, -0.178779,
     -0.078411,  0.930809,  0.147602,
      0.004733,  0.691367,  0.303900
    ), nrow = 3L, byrow = TRUE),
    gray = matrix(c(
      0.2126, 0.7152, 0.0722,
      0.2126, 0.7152, 0.0722,
      0.2126, 0.7152, 0.0722
    ), nrow = 3L, byrow = TRUE)
  )
}

#' Build hidden inline SVG `<defs>` containing Machado-2009 `linearRGB`
#' `<feColorMatrix>` filters (`#ts-cvd-protan`, `#ts-cvd-deutan`,
#' `#ts-cvd-tritan`, `#ts-cvd-gray`).
ts_cvd_svg_filter_defs <- function() {
  mats <- ts_machado_cvd_matrices()
  make_filter <- function(nm) {
    m <- mats[[nm]]
    vals <- sprintf(
      "%.5f %.5f %.5f 0 0  %.5f %.5f %.5f 0 0  %.5f %.5f %.5f 0 0  0 0 0 1 0",
      m[1, 1], m[1, 2], m[1, 3],
      m[2, 1], m[2, 2], m[2, 3],
      m[3, 1], m[3, 2], m[3, 3]
    )
    htmltools::tags$filter(
      id = paste0("ts-cvd-", nm),
      `color-interpolation-filters` = "linearRGB",
      htmltools::tags$feColorMatrix(type = "matrix", values = vals)
    )
  }
  htmltools::tags$svg(
    id = "ts-cvd-svg-defs",
    xmlns = "http://www.w3.org/2000/svg",
    style = "position:absolute;width:0;height:0;overflow:hidden;pointer-events:none;",
    `aria-hidden` = "true",
    htmltools::tags$defs(
      make_filter("protan"),
      make_filter("deutan"),
      make_filter("tritan"),
      make_filter("gray")
    )
  )
}

#' Audit a vector of hex colors for perceptual distinguishability (CIE Lab
#' DeltaE2000 when `farver` is installed), lightness (`L*`) monotonicity, and
#' worst-case CVD separation.
#' @param cols Character vector of hex colors (length >= 2).
#' @return List with `n_colors`, `min_delta_e`, `lightness_monotonic`,
#'   `min_cvd_delta_e`, `cvd_safe`, `status`, and `recommendation`.
ts_audit_palette_perceptual <- function(cols) {
  cols <- unique(as.character(cols))
  cols <- cols[!is.na(cols) & nzchar(cols)]
  if (length(cols) < 2L) {
    return(list(
      n_colors = length(cols),
      min_delta_e = NA_real_,
      lightness_monotonic = NA,
      min_cvd_delta_e = NA_real_,
      cvd_safe = TRUE,
      status = "ok",
      recommendation = NULL
    ))
  }

  rgb <- t(grDevices::col2rgb(cols)) / 255
  # Convert sRGB -> linearRGB for Machado matrix transforms (preserve matrix dims)
  srgb_to_lin <- function(u) {
    out <- ifelse(u <= 0.04045, u / 12.92, ((u + 0.055) / 1.055)^2.4)
    if (is.matrix(u)) matrix(out, nrow = nrow(u), ncol = ncol(u)) else out
  }
  lin_to_srgb <- function(u) {
    clamped <- pmin(1, pmax(0, u))
    out <- ifelse(clamped <= 0.0031308, 12.92 * clamped, 1.055 * clamped^(1 / 2.4) - 0.055)
    if (is.matrix(u)) matrix(out, nrow = nrow(u), ncol = ncol(u)) else out
  }

  rgb_to_lab <- function(rgb01) {
    if (!is.matrix(rgb01)) rgb01 <- matrix(rgb01, ncol = 3L, byrow = TRUE)
    if (.lw6_has_pkg("farver")) {
      return(farver::convert_colour(rgb01 * 255, from = "rgb", to = "lab"))
    }
    grDevices::convertColor(rgb01, from = "sRGB", to = "Lab", scale.in = 1)
  }

  min_de <- function(lab_mat) {
    if (nrow(lab_mat) < 2L) return(NA_real_)
    if (.lw6_has_pkg("farver")) {
      dm <- farver::compare_colour(lab_mat, lab_mat, from_space = "lab", method = "cie2000")
      vals <- dm[upper.tri(dm)]
    } else {
      vals <- as.numeric(stats::dist(lab_mat))
    }
    if (length(vals) == 0L) NA_real_ else min(vals, na.rm = TRUE)
  }

  lab_norm <- rgb_to_lab(rgb)
  d_norm <- min_de(lab_norm)
  l_vals <- lab_norm[, 1L]
  diffs <- diff(l_vals)
  l_mono <- isTRUE(all(diffs >= -1.5) || all(diffs <= 1.5))

  mats <- ts_machado_cvd_matrices()[c("protan", "deutan", "tritan")]
  lin_rgb <- srgb_to_lin(rgb)
  cvd_des <- vapply(mats, function(M) {
    sim_lin <- lin_rgb %*% t(M)
    sim_srgb <- lin_to_srgb(sim_lin)
    min_de(rgb_to_lab(sim_srgb))
  }, numeric(1))
  d_cvd <- min(cvd_des, na.rm = TRUE)
  worst_type <- names(cvd_des)[which.min(cvd_des)]

  safe <- is.finite(d_cvd) && d_cvd >= 8.0
  status <- if (!is.finite(d_cvd) || d_cvd < 5.0) {
    "fail"
  } else if (d_cvd < 8.0) {
    "warn"
  } else {
    "pass"
  }
  rec <- if (identical(status, "pass")) {
    NULL
  } else if (isTRUE(l_mono)) {
    paste0("Low ", worst_type, " contrast (dE=", round(d_cvd, 1), "). Consider scico 'batlow' or 'cividis'.")
  } else {
    paste0("Low ", worst_type, " contrast (dE=", round(d_cvd, 1), "). Consider 'okabeito' or 'batlow'.")
  }

  list(
    n_colors = length(cols),
    min_delta_e = round(d_norm, 2),
    lightness_monotonic = l_mono,
    min_cvd_delta_e = round(d_cvd, 2),
    worst_cvd = worst_type,
    cvd_by_type = round(cvd_des, 2),
    cvd_safe = safe,
    status = status,
    recommendation = rec
  )
}

#' Build a 4-up CVD contact sheet preview (Normal, Deuteranopia, Protanopia, Tritanopia)
#' for a palette vector (pure ggplot2 + patchwork, zero extra deps).
ts_plot_cvd_contact_sheet <- function(cols, title = "CVD Contact Sheet (Machado 2009)") {
  cols <- as.character(cols)
  cols <- cols[!is.na(cols) & nzchar(cols)]
  if (length(cols) == 0L) {
    return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = title))
  }

  srgb_to_lin <- function(u) {
    out <- ifelse(u <= 0.04045, u / 12.92, ((u + 0.055) / 1.055)^2.4)
    if (is.matrix(u)) matrix(out, nrow = nrow(u), ncol = ncol(u)) else out
  }
  lin_to_srgb <- function(u) {
    clamped <- pmin(1, pmax(0, u))
    out <- ifelse(clamped <= 0.0031308, 12.92 * clamped, 1.055 * clamped^(1 / 2.4) - 0.055)
    if (is.matrix(u)) matrix(out, nrow = nrow(u), ncol = ncol(u)) else out
  }
  sim_hex <- function(hex_vec, M) {
    rgb01 <- t(grDevices::col2rgb(hex_vec)) / 255
    out <- lin_to_srgb(srgb_to_lin(rgb01) %*% t(M))
    grDevices::rgb(out[, 1L], out[, 2L], out[, 3L])
  }

  mats <- ts_machado_cvd_matrices()[c("normal", "deutan", "protan", "tritan")]
  labels <- c(
    normal = "Normal",
    deutan = "Deuteranopia",
    protan = "Protanopia",
    tritan = "Tritanopia"
  )
  df <- do.call(rbind, lapply(names(mats), function(nm) {
    data.frame(
      idx = seq_along(cols),
      hex = sim_hex(cols, mats[[nm]]),
      mode = factor(labels[[nm]], levels = unname(labels)),
      stringsAsFactors = FALSE
    )
  }))

  ggplot2::ggplot(df, ggplot2::aes(x = idx, y = mode, fill = I(hex))) +
    ggplot2::geom_tile(width = 0.92, height = 0.72, color = "white", linewidth = 0.6) +
    ggplot2::scale_x_continuous(breaks = seq_along(cols), expand = c(0.02, 0.02)) +
    ggplot2::scale_y_discrete(limits = rev(unname(labels))) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 11)
    )
}

# ── LIT-42 : Inline Visual DT Cells (pure inline SVG, numeric data-order) ───

#' Render a proportional `-log10(p_adj)` horizontal micro-bar as inline SVG
#' wrapped with `data-order` for lossless numeric sorting in DataTables.
ts_dt_svg_fdr_bar <- function(p_adj, max_neglog = 10, width = 72L, height = 14L,
                              color = "#0D9488") {
  vapply(as.numeric(p_adj), function(p) {
    if (!is.finite(p) || p < 0) {
      return('<span data-order="0" class="text-muted">—</span>')
    }
    p_clamped <- max(p, 1e-300)
    nlp <- -log10(p_clamped)
    frac <- min(1, max(0, nlp / max(1, as.numeric(max_neglog))))
    bw <- round(frac * (as.numeric(width) - 2), 1)
    lbl <- formatC(p, format = "e", digits = 1)
    sprintf(
      '<span data-order="%.6g" title="p.adj = %s" style="display:inline-flex;align-items:center;gap:4px;"><svg width="%d" height="%d" viewBox="0 0 %d %d" aria-hidden="true"><rect x="0" y="2" width="%d" height="%d" rx="2" fill="#E2E8F0"/><rect x="0" y="2" width="%.1f" height="%d" rx="2" fill="%s"/></svg><span style="font-size:10px;color:#334155;">%s</span></span>',
      nlp, lbl, width, height, width, height, width, height - 4L, bw, height - 4L, color, lbl
    )
  }, character(1))
}

#' Render a 95% CI forest-plot whisker cell as inline SVG with dashed null line.
ts_dt_svg_forest_ci <- function(est, lo, hi, null_val = 0, xlim = NULL,
                                width = 96L, height = 16L) {
  est <- as.numeric(est)
  lo <- as.numeric(lo)
  hi <- as.numeric(hi)
  n <- length(est)
  if (length(lo) != n || length(hi) != n) {
    stop("est, lo, and hi must have the same length.", call. = FALSE)
  }
  if (is.null(xlim)) {
    fin <- c(est, lo, hi, null_val)
    fin <- fin[is.finite(fin)]
    if (length(fin) == 0L) fin <- c(-1, 1)
    rng <- range(fin)
    pad <- max(0.1, diff(rng) * 0.08)
    xlim <- c(rng[1L] - pad, rng[2L] + pad)
  }
  span <- max(1e-9, xlim[2L] - xlim[1L])
  sx <- function(v) round(4 + (pmin(xlim[2L], pmax(xlim[1L], v)) - xlim[1L]) / span * (width - 8), 1)
  nx <- sx(null_val)
  cy <- round(height / 2, 1)

  vapply(seq_len(n), function(i) {
    if (!is.finite(est[i]) || !is.finite(lo[i]) || !is.finite(hi[i])) {
      return('<span data-order="0" class="text-muted">—</span>')
    }
    x1 <- sx(lo[i])
    x2 <- sx(hi[i])
    xm <- sx(est[i])
    col <- if (lo[i] > null_val) "#DC2626" else if (hi[i] < null_val) "#2563EB" else "#64748B"
    ttl <- sprintf("%.2f [%.2f, %.2f]", est[i], lo[i], hi[i])
    sprintf(
      '<span data-order="%.6g" title="%s"><svg width="%d" height="%d" viewBox="0 0 %d %d" aria-hidden="true"><line x1="%.1f" y1="1" x2="%.1f" y2="%d" stroke="#94A3B8" stroke-dasharray="2,2" stroke-width="1"/><line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.8"/><circle cx="%.1f" cy="%.1f" r="2.8" fill="%s"/></svg></span>',
      est[i], ttl, width, height, width, height, nx, nx, height - 1L, x1, cy, x2, cy, col, xm, cy, col
    )
  }, character(1))
}

#' Render a compact Ctrl-vs-Trt dot-strip as inline SVG.
ts_dt_svg_dot_strip <- function(ctrl, trt, width = 84L, height = 16L,
                                ctrl_col = "#64748B", trt_col = "#0D9488") {
  ctrl <- as.numeric(ctrl)
  trt <- as.numeric(trt)
  fin <- c(ctrl, trt)
  fin <- fin[is.finite(fin)]
  if (length(fin) == 0L) {
    return('<span class="text-muted">—</span>')
  }
  rng <- range(fin)
  span <- max(1e-9, diff(rng))
  sx <- function(v) round(5 + (v - rng[1L]) / span * (width - 10), 1)
  dots_c <- paste(sprintf(
    '<circle cx="%.1f" cy="5.5" r="2.2" fill="%s" fill-opacity="0.8"/>',
    sx(ctrl[is.finite(ctrl)]), ctrl_col
  ), collapse = "")
  dots_t <- paste(sprintf(
    '<circle cx="%.1f" cy="10.5" r="2.2" fill="%s" fill-opacity="0.85"/>',
    sx(trt[is.finite(trt)]), trt_col
  ), collapse = "")
  diff_med <- stats::median(trt[is.finite(trt)]) - stats::median(ctrl[is.finite(ctrl)])
  sprintf(
    '<span data-order="%.6g" title="Delta median = %.2f"><svg width="%d" height="%d" viewBox="0 0 %d %d" aria-hidden="true"><line x1="4" y1="5.5" x2="%d" y2="5.5" stroke="#E2E8F0" stroke-width="0.8"/><line x1="4" y1="10.5" x2="%d" y2="10.5" stroke="#E2E8F0" stroke-width="0.8"/>%s%s</svg></span>',
    diff_med, diff_med, width, height, width, height, width - 4L, width - 4L, dots_c, dots_t
  )
}

#' Add opt-in inline visual SVG columns to a results data.frame prior to
#' passing it to `ts_datatable(..., escape = FALSE)`.
ts_dt_add_visual_cells <- function(df, fdr_col = NULL, est_col = NULL,
                                   lo_col = NULL, hi_col = NULL, null_val = 0) {
  if (!is.data.frame(df) || nrow(df) == 0L) return(df)
  out <- df
  if (!is.null(fdr_col) && fdr_col %in% colnames(out)) {
    out$FDR_bar <- ts_dt_svg_fdr_bar(out[[fdr_col]])
  }
  if (!is.null(est_col) && !is.null(lo_col) && !is.null(hi_col) &&
      all(c(est_col, lo_col, hi_col) %in% colnames(out))) {
    out$CI_forest <- ts_dt_svg_forest_ci(
      out[[est_col]], out[[lo_col]], out[[hi_col]], null_val = null_val
    )
  }
  out
}

# ── LIT-43 : Hypothetical Outcome Plots (HOPs) — 20-draw SVG stepper ─────────

#' Generate deterministic hypothetical outcome draws from `(x, y, se)` curves
#' without altering the global RNG state.
ts_compute_hops_draws <- function(df, x_col = "x", y_col = "y", se_col = "se",
                                  n_draws = 20L, seed = 42L) {
  stopifnot(is.data.frame(df), x_col %in% colnames(df), y_col %in% colnames(df))
  n_draws <- max(2L, min(50L, as.integer(n_draws %||% 20L)))
  x <- as.numeric(df[[x_col]])
  y <- as.numeric(df[[y_col]])
  se <- if (!is.null(se_col) && se_col %in% colnames(df)) {
    pmax(0, as.numeric(df[[se_col]]))
  } else {
    rep(stats::sd(y, na.rm = TRUE) * 0.12, length(y))
  }
  ok <- is.finite(x) & is.finite(y) & is.finite(se)
  x <- x[ok]; y <- y[ok]; se <- se[ok]
  ord <- order(x)
  x <- x[ord]; y <- y[ord]; se <- se[ord]

  # Local RNG restore
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(as.integer(seed %||% 42L))

  draws <- lapply(seq_len(n_draws), function(i) {
    # Correlated smooth perturbation (AR-1 feel across x)
    eps_raw <- stats::rnorm(length(x))
    if (length(x) >= 3L) {
      eps <- as.numeric(stats::filter(eps_raw, c(0.25, 0.5, 0.25), sides = 2))
      eps[is.na(eps)] <- eps_raw[is.na(eps)]
      s_e <- stats::sd(eps)
      if (is.finite(s_e) && s_e > 0) eps <- eps / s_e
    } else {
      eps <- eps_raw
    }
    data.frame(draw = i, x = x, y = y + se * eps, stringsAsFactors = FALSE)
  })
  list(
    draws = draws,
    mean_curve = data.frame(x = x, y = y, se = se, stringsAsFactors = FALSE),
    n_draws = n_draws
  )
}

#' Render an interactive zero-server-traffic inline SVG HOPs player (2.5 Hz
#' discrete jumps, zero tweening per Kale et al. 2019).
ts_render_hops_svg <- function(hops_obj, width = 560L, height = 250L,
                               title = "Hypothetical Outcome Plots (HOPs)",
                               id = "ts_hops_player", fps = 2.5) {
  draws <- hops_obj$draws
  mc <- hops_obj$mean_curve
  if (is.null(draws) || length(draws) == 0L || nrow(mc) < 2L) {
    return(htmltools::div(class = "text-muted small p-2", "No HOPs draws available."))
  }
  all_y <- unlist(lapply(draws, `[[`, "y"))
  all_x <- mc$x
  rx <- range(all_x, na.rm = TRUE); ry <- range(all_y, na.rm = TRUE)
  if (diff(rx) == 0) rx <- rx + c(-1, 1)
  if (diff(ry) == 0) ry <- ry + c(-1, 1)

  pad_l <- 40; pad_r <- 16; pad_t <- 24; pad_b <- 28
  pw <- width - pad_l - pad_r
  ph <- height - pad_t - pad_b
  sx <- function(v) round(pad_l + (v - rx[1L]) / diff(rx) * pw, 1)
  sy <- function(v) round(pad_t + ph - (v - ry[1L]) / diff(ry) * ph, 1)

  to_poly <- function(df) {
    paste(sprintf("%.1f,%.1f", sx(df$x), sy(df$y)), collapse = " ")
  }

  ghost_lines <- lapply(draws, function(d) {
    sprintf('<polyline points="%s" fill="none" stroke="#94A3B8" stroke-opacity="0.16" stroke-width="1"/>', to_poly(d))
  })
  frame_groups <- lapply(seq_along(draws), function(i) {
    vis <- if (i == 1L) "inline" else "none"
    sprintf(
      '<g class="ts-hop-frame" data-draw="%d" style="display:%s;"><polyline points="%s" fill="none" stroke="#0D9488" stroke-width="2.4"/></g>',
      i, vis, to_poly(draws[[i]])
    )
  })
  mean_line <- sprintf(
    '<polyline points="%s" fill="none" stroke="#0F172A" stroke-width="1.2" stroke-dasharray="4,3"/>',
    to_poly(mc)
  )
  interval_ms <- as.integer(round(1000 / max(0.5, as.numeric(fps))))
  esc_id <- .lw6_escape_html(id)

  svg_str <- paste0(
    sprintf('<svg id="%s_svg" width="100%%" viewBox="0 0 %d %d" style="max-width:%dpx;display:block;background:#FFFFFF;border:1px solid #E2E8F0;border-radius:6px;">', esc_id, width, height, width),
    sprintf('<text x="%d" y="15" font-size="11" font-weight="600" fill="#1E293B">%s</text>', pad_l, .lw6_escape_html(title)),
    sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#CBD5E1"/>', pad_l, pad_t + ph, width - pad_r, pad_t + ph),
    sprintf('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#CBD5E1"/>', pad_l, pad_t, pad_l, pad_t + ph),
    sprintf('<g class="ts-hop-ghost" style="display:inline;">%s</g>', paste(ghost_lines, collapse = "")),
    mean_line,
    paste(frame_groups, collapse = ""),
    sprintf('<text id="%s_lbl" x="%d" y="15" text-anchor="end" font-size="10" fill="#64748B">Draw 1/%d</text>', esc_id, width - pad_r, length(draws)),
    '</svg>'
  )

  js_str <- sprintf(
    "(function(){var r=document.getElementById('%s');if(!r)return;var fr=r.querySelectorAll('.ts-hop-frame');var lb=document.getElementById('%s_lbl');var gh=r.querySelector('.ts-hop-ghost');var i=0,t=null;function show(k){i=(k+fr.length)%%fr.length;fr.forEach(function(g,j){g.style.display=(j===i)?'inline':'none';});if(lb)lb.textContent='Draw '+(i+1)+'/'+fr.length;}var bP=r.querySelector('[data-act=play]'),bB=r.querySelector('[data-act=prev]'),bN=r.querySelector('[data-act=next]'),bG=r.querySelector('[data-act=ghost]');if(bP)bP.onclick=function(){if(t){clearInterval(t);t=null;bP.textContent='\\u25b6 Animate';}else{t=setInterval(function(){show(i+1);},%d);bP.textContent='\\u23f8 Pause';}};if(bB)bB.onclick=function(){show(i-1);};if(bN)bN.onclick=function(){show(i+1);};if(bG&&gh)bG.onclick=function(){gh.style.display=(gh.style.display==='none')?'inline':'none';};})();",
    esc_id, esc_id, interval_ms
  )

  htmltools::div(
    id = esc_id,
    class = "ts-hops-container",
    htmltools::HTML(svg_str),
    htmltools::div(
      class = "d-flex flex-wrap gap-1 mt-1 align-items-center",
      htmltools::tags$button(type = "button", `data-act` = "play", class = "btn btn-xs btn-sm btn-outline-primary py-0 px-2", "\u25b6 Animate"),
      htmltools::tags$button(type = "button", `data-act` = "prev", class = "btn btn-xs btn-sm btn-outline-secondary py-0 px-2", "\u25c0"),
      htmltools::tags$button(type = "button", `data-act` = "next", class = "btn btn-xs btn-sm btn-outline-secondary py-0 px-2", "\u25b6"),
      htmltools::tags$button(type = "button", `data-act` = "ghost", class = "btn btn-xs btn-sm btn-outline-secondary py-0 px-2", "Ghost")
    ),
    htmltools::tags$script(htmltools::HTML(js_str))
  )
}

# ── LIT-44 : Publication Figure Studio physical-mm print-scale font audit ────

#' Audit effective print-scale typography of a ggplot/patchwork object at target
#' journal dimensions (mm). Flags `< 5 pt` red, `5..7 pt` amber, `>= 7 pt` green.
ts_figure_studio_mm_audit <- function(p, width_mm = 183, height_mm = 120,
                                      min_font_pt = 5, target_font_pt = 7) {
  if (!inherits(p, "ggplot")) {
    return(list(status = "unknown", width_mm = width_mm, height_mm = height_mm,
                axis_text_pt = NA_real_, title_pt = NA_real_, note = "Not a ggplot object."))
  }
  th <- p$theme %||% ggplot2::theme_get()
  get_pt <- function(elem_name, fallback = 9) {
    el <- tryCatch(ggplot2::calc_element(elem_name, th), error = function(e) NULL)
    sz <- if (!is.null(el) && is.numeric(el$size) && is.finite(el$size)) el$size else fallback
    as.numeric(sz)[1L]
  }
  axis_pt <- get_pt("axis.text", 8.8)
  title_pt <- get_pt("plot.title", 11)
  status <- if (axis_pt < min_font_pt) {
    "fail"
  } else if (axis_pt < target_font_pt) {
    "warn"
  } else {
    "pass"
  }
  list(
    status = status,
    width_mm = as.numeric(width_mm),
    height_mm = as.numeric(height_mm),
    axis_text_pt = round(axis_pt, 1),
    title_pt = round(title_pt, 1),
    note = sprintf("axis.text=%.1f pt, title=%.1f pt at %g x %g mm (%s)",
                   axis_pt, title_pt, width_mm, height_mm, toupper(status))
  )
}

# ── LIT-45 : Pre-Flight Statistical Sanity Traffic-Light Strip + Sankey ──────

#' Render a compact sticky 40px statistical sanity strip with 4 traffic-light
#' pills and an optional inline SVG tapered attrition Sankey breadcrumb.
#' @param checks Named list of `list(label, status = c("pass","warn","fail","na"), detail)`.
#' @param attrition Optional data.frame with columns `stage` and `count`.
ts_stat_sanity_strip_ui <- function(checks = NULL, attrition = NULL) {
  if (is.null(checks)) {
    checks <- list(
      norm  = list(label = "Norm/RLE",    status = "na", detail = "Pending"),
      calib = list(label = "Calib \u03bbGC", status = "na", detail = "Pending"),
      reps  = list(label = "Replicats/ICC", status = "na", detail = "Pending"),
      model = list(label = "Model Fit",   status = "na", detail = "Pending")
    )
  }
  badge_style <- function(st) {
    switch(tolower(as.character(st %||% "na")),
      pass = "background:#DCFCE7;color:#166534;border:1px solid #86EFAC;",
      warn = "background:#FEF3C7;color:#92400E;border:1px solid #FCD34D;",
      fail = "background:#FEE2E2;color:#991B1B;border:1px solid #FCA5A5;",
      "background:#F1F5F9;color:#475569;border:1px solid #CBD5E1;"
    )
  }
  dot_char <- function(st) {
    switch(tolower(as.character(st %||% "na")),
      pass = "\u25cf", warn = "\u25b2", fail = "\u2716", "\u25cb"
    )
  }
  pills <- lapply(checks, function(ck) {
    st <- ck$status %||% "na"
    htmltools::tags$span(
      title = as.character(ck$detail %||% ""),
      style = paste0(
        "display:inline-flex;align-items:center;gap:4px;font-size:11px;font-weight:600;",
        "padding:2px 8px;border-radius:999px;white-space:nowrap;", badge_style(st)
      ),
      dot_char(st),
      " ",
      as.character(ck$label %||% "")
    )
  })

  sankey_el <- NULL
  if (is.data.frame(attrition) && nrow(attrition) >= 2L &&
      all(c("stage", "count") %in% colnames(attrition))) {
    cnt <- as.numeric(attrition$count)
    stg <- as.character(attrition$stage)
    mx <- max(1, max(cnt, na.rm = TRUE))
    n <- length(cnt)
    w <- 260; h <- 28; seg <- (w - 16) / (n - 1)
    polys <- lapply(seq_len(n - 1L), function(i) {
      x1 <- 8 + (i - 1) * seg; x2 <- 8 + i * seg
      h1 <- max(2, (cnt[i] / mx) * (h - 8))
      h2 <- max(2, (cnt[i + 1L] / mx) * (h - 8))
      cy <- h / 2
      sprintf(
        '<polygon points="%.1f,%.1f %.1f,%.1f %.1f,%.1f %.1f,%.1f" fill="#0D9488" fill-opacity="0.28" stroke="#0D9488" stroke-width="0.7"><title>%s (%g) -&gt; %s (%g)</title></polygon>',
        x1, cy - h1 / 2, x2, cy - h2 / 2, x2, cy + h2 / 2, x1, cy + h1 / 2,
        .lw6_escape_html(stg[i]), cnt[i], .lw6_escape_html(stg[i + 1L]), cnt[i + 1L]
      )
    })
    sankey_el <- htmltools::HTML(sprintf(
      '<svg width="%d" height="%d" viewBox="0 0 %d %d" style="flex-shrink:0;" aria-label="Pipeline attrition">%s</svg>',
      w, h, w, h, paste(polys, collapse = "")
    ))
  }

  htmltools::div(
    class = "ts-stat-sanity-strip d-flex flex-wrap align-items-center justify-content-between gap-2 px-2 py-1 mb-2",
    style = "background:#F8FAFC;border:1px solid #E2E8F0;border-radius:8px;min-height:36px;",
    htmltools::div(class = "d-flex flex-wrap align-items-center gap-1", pills),
    sankey_el
  )
}

# ── LIT-46 : Sortable Visual Small-Multiples (Trelliscope-Style) Gallery ─────

#' Render a responsive CSS-Grid small-multiples card gallery with client-side
#' cognostic sorting and column density controls (`3 | 4 | 5`).
#' @param cards List of lists, each containing `id`, `title`, `badge`, `score`
#'   (numeric sort key), and `body` (`htmltools` tag or raw HTML string).
ts_trelliscope_gallery_ui <- function(cards, ncol = 4L, id = "ts_trelliscope",
                                      sort_label = "Cognostic score") {
  ncol <- max(2L, min(6L, as.integer(ncol %||% 4L)))
  esc_id <- .lw6_escape_html(id)
  if (length(cards) == 0L) {
    return(htmltools::div(class = "text-muted small p-3", "No cards to display."))
  }

  card_tags <- lapply(seq_along(cards), function(i) {
    cd <- cards[[i]]
    sc <- as.numeric(cd$score %||% 0)
    if (!is.finite(sc)) sc <- 0
    htmltools::div(
      class = "ts-trelli-card",
      `data-score` = sprintf("%.6g", sc),
      `data-title` = tolower(as.character(cd$title %||% "")),
      style = "background:#FFFFFF;border:1px solid #E2E8F0;border-radius:8px;padding:8px;display:flex;flex-direction:column;gap:4px;",
      htmltools::div(
        class = "d-flex align-items-center justify-content-between gap-1",
        htmltools::tags$span(
          style = "font-size:12px;font-weight:600;color:#0F172A;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;",
          as.character(cd$title %||% paste("Item", i))
        ),
        if (!is.null(cd$badge)) {
          htmltools::tags$span(
            class = "badge bg-light text-dark border",
            style = "font-size:10px;",
            as.character(cd$badge)
          )
        }
      ),
      htmltools::div(class = "ts-trelli-body", cd$body)
    )
  })

  js_str <- sprintf(
    "(function(){var r=document.getElementById('%s');if(!r)return;var g=r.querySelector('.ts-trelli-grid');var sel=r.querySelector('.ts-trelli-sort');var col=r.querySelector('.ts-trelli-cols');if(sel&&g)sel.onchange=function(){var items=Array.from(g.children);items.sort(function(a,b){if(sel.value==='title')return a.dataset.title.localeCompare(b.dataset.title);var d=parseFloat(b.dataset.score)-parseFloat(a.dataset.score);return sel.value==='asc'?-d:d;});items.forEach(function(el){g.appendChild(el);});};if(col&&g)col.onchange=function(){g.style.gridTemplateColumns='repeat('+col.value+',minmax(0,1fr))';};})();",
    esc_id
  )

  htmltools::div(
    id = esc_id,
    class = "ts-trelliscope-gallery",
    htmltools::div(
      class = "d-flex flex-wrap align-items-center justify-content-between gap-2 mb-2",
      htmltools::tags$span(
        class = "small text-muted",
        sprintf("%d cards", length(cards))
      ),
      htmltools::div(
        class = "d-flex align-items-center gap-2",
        htmltools::tags$select(
          class = "form-select form-select-sm ts-trelli-sort",
          style = "width:auto;font-size:11px;",
          htmltools::tags$option(value = "desc", paste0(sort_label, " (high \u2192 low)")),
          htmltools::tags$option(value = "asc",  paste0(sort_label, " (low \u2192 high)")),
          htmltools::tags$option(value = "title", "A \u2192 Z")
        ),
        htmltools::tags$select(
          class = "form-select form-select-sm ts-trelli-cols",
          style = "width:auto;font-size:11px;",
          htmltools::tags$option(value = "3", selected = if (ncol == 3L) "selected" else NULL, "3 cols"),
          htmltools::tags$option(value = "4", selected = if (ncol == 4L) "selected" else NULL, "4 cols"),
          htmltools::tags$option(value = "5", selected = if (ncol == 5L) "selected" else NULL, "5 cols")
        )
      )
    ),
    htmltools::div(
      class = "ts-trelli-grid",
      style = sprintf("display:grid;grid-template-columns:repeat(%d,minmax(0,1fr));gap:10px;", ncol),
      card_tags
    ),
    htmltools::tags$script(htmltools::HTML(js_str))
  )
}

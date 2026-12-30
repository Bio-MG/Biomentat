# ==============================================================================
# tools/pkg_skeleton/R/preseq_clinic.R
# P1.2 (Pilier #3) — Pre-Sequencing Clinic (pure R, 0 new renv.lock dep)
#
# Provides:
#   1. Closed-form statistical power & minimal sample size calculator for:
#      - Bulk RNA-seq (Negative Binomial approximation)
#      - Single-Cell pseudobulk (biological donor replicates)
#      - Spatial FOV/section design (design-effect adjusted by ICC)
#   2. Pre-sequencing experimental design CSV/TSV bias & confounding audit
#   3. Copy-paste-ready FR/EN grant justification generator (ANR/ERC, NIH R01)
#
# Zero Shiny calls (C2 compliant).
# ==============================================================================

#' Compute statistical power and minimum n per group for omics study planning
#'
#' @param modality One of "bulk_nb", "sc_pseudobulk", "spatial_fov".
#' @param n_per_group Integer/numeric replicates (samples/donors/sections) per group.
#' @param lfc Target absolute log2 fold change.
#' @param alpha Two-sided significance level (default 0.05).
#' @param dispersion Negative-binomial / biological dispersion parameter.
#' @param mean_counts Mean gene counts per replicate (bulk / pseudobulk scaling).
#' @param cells_per_donor Total captured cells per donor (SC pseudobulk).
#' @param celltype_prop Fraction of target cell type (0-1, SC pseudobulk).
#' @param fovs_per_section Number of FOVs/ROIs per tissue section (Spatial).
#' @param icc Intra-class correlation across FOVs in the same section (Spatial).
#' @param target_power Desired statistical power threshold (default 0.80).
#' @param max_n Upper bound when searching for min_n_target.
#' @param fdr_mode Logical; if TRUE and n_tests > 1, adjusts alpha conservatively
#'   for genome-wide planning (Bonferroni-equivalent alpha / n_tests).
#' @param n_tests Integer number of genes/features tested when fdr_mode is TRUE.
#' @return Named list with modality, power, min_n_target, se, status, warnings, params.
preseq_compute_power <- function(
    modality = c("bulk_nb", "sc_pseudobulk", "spatial_fov"),
    n_per_group = 4L,
    lfc = 1.0,
    alpha = 0.05,
    dispersion = 0.1,
    mean_counts = 50,
    cells_per_donor = 200L,
    celltype_prop = 0.25,
    fovs_per_section = 4L,
    icc = 0.25,
    target_power = 0.80,
    max_n = 50L,
    fdr_mode = FALSE,
    n_tests = 1L
) {
  modality <- match.arg(modality)
  n_per_group <- max(2L, as.integer(round(n_per_group)))
  lfc <- max(0.05, as.numeric(lfc))
  alpha <- min(0.25, max(1e-6, as.numeric(alpha)))
  dispersion <- max(1e-4, as.numeric(dispersion))
  mean_counts <- max(1, as.numeric(mean_counts))
  cells_per_donor <- max(1, as.numeric(cells_per_donor))
  celltype_prop <- min(1, max(0.01, as.numeric(celltype_prop)))
  fovs_per_section <- max(1L, as.integer(round(fovs_per_section)))
  icc <- min(0.99, max(0, as.numeric(icc)))
  target_power <- min(0.99, max(0.10, as.numeric(target_power)))
  max_n <- max(n_per_group, as.integer(max_n))
  fdr_mode <- isTRUE(fdr_mode)
  n_tests <- max(1L, as.integer(round(n_tests)))
  alpha_eff <- if (fdr_mode && n_tests > 1L) max(1e-12, alpha / n_tests) else alpha

  delta <- abs(lfc) * log(2)

  .calc_one <- function(n) {
    if (identical(modality, "bulk_nb")) {
      v <- (1 / mean_counts) + dispersion
      se <- sqrt(2 * v / n)
    } else if (identical(modality, "sc_pseudobulk")) {
      m_eff <- max(1, cells_per_donor * celltype_prop)
      v <- dispersion + (1 / (m_eff * (mean_counts / 50)))
      se <- sqrt(2 * v / n)
    } else {
      deff <- 1 + max(0, fovs_per_section - 1) * icc
      n_eff <- (n * fovs_per_section) / deff
      v <- (1 / mean_counts) + dispersion
      se <- sqrt(2 * v / max(1e-6, n_eff))
    }
    # Two-sided non-central t-distribution power (SCI-12: avoids normal z overestimation at small n)
    df <- max(1, 2 * (n - 1))
    t_crit <- stats::qt(1 - alpha_eff / 2, df = df)
    ncp <- delta / se
    pwr <- stats::pt(-t_crit, df = df, ncp = ncp) +
      stats::pt(t_crit, df = df, ncp = ncp, lower.tail = FALSE)
    list(power = min(1, max(0, pwr)), se = se, df = df)
  }

  cur <- .calc_one(n_per_group)
  grid_n <- seq.int(2L, max_n)
  grid_pwr <- vapply(grid_n, function(k) .calc_one(k)$power, numeric(1L))
  hit <- which(grid_pwr >= target_power)[1L]
  min_n_target <- if (is.na(hit)) NA_integer_ else grid_n[hit]

  warns <- character(0)
  if (n_per_group < 3L) {
    warns <- c(warns, "n < 3 replicates per group: variance estimation is unreliable.")
  }
  if (identical(modality, "sc_pseudobulk")) {
    m_eff <- cells_per_donor * celltype_prop
    if (m_eff < 20) {
      warns <- c(warns, sprintf(
        "Low effective cells per donor (~%.0f cells of target type); pseudobulk noise increases.",
        m_eff
      ))
    }
  }
  if (identical(modality, "spatial_fov") && icc > 0.5) {
    warns <- c(warns, sprintf(
      "High intra-section correlation (ICC=%.2f); adding more sections beats adding FOVs.",
      icc
    ))
  }

  status <- if (n_per_group < 3L || cur$power < 0.60) {
    "underpowered"
  } else if (cur$power < target_power || length(warns) > 0L) {
    "warn"
  } else {
    "ok"
  }

  list(
    modality = modality,
    n_per_group = n_per_group,
    lfc = lfc,
    alpha = alpha,
    power = cur$power,
    target_power = target_power,
    min_n_target = min_n_target,
    se = cur$se,
    status = status,
    warnings = warns,
    params = list(
      dispersion = dispersion,
      mean_counts = mean_counts,
      cells_per_donor = cells_per_donor,
      celltype_prop = celltype_prop,
      fovs_per_section = fovs_per_section,
      icc = icc,
      alpha_effective = alpha_eff,
      fdr_mode = fdr_mode,
      n_tests = n_tests,
      df = cur$df
    )
  )
}

#' Compute power curve across a range of n per group
#' @return data.frame with n_per_group, power, modality.
preseq_power_curve <- function(
    modality = c("bulk_nb", "sc_pseudobulk", "spatial_fov"),
    n_range = 2L:20L,
    ...
) {
  modality <- match.arg(modality)
  n_vals <- sort(unique(pmax(2L, as.integer(n_range))))
  pwrs <- vapply(n_vals, function(n) {
    preseq_compute_power(modality = modality, n_per_group = n, ...)$power
  }, numeric(1L))
  data.frame(
    n_per_group = n_vals,
    power = pwrs,
    modality = modality,
    stringsAsFactors = FALSE
  )
}

#' Plot a statistical power curve using ggplot2
#' @param curve_df Output from preseq_power_curve().
#' @param target_power Horizontal target power line (default 0.80).
#' @param current_n Optional vertical marker for currently selected n.
#' @param tr Optional translation function.
#' @return ggplot object.
plot_preseq_power_curve <- function(
    curve_df,
    target_power = 0.80,
    current_n = NULL,
    tr = identity
) {
  p <- ggplot2::ggplot(curve_df, ggplot2::aes(x = .data$n_per_group, y = .data$power)) +
    ggplot2::geom_line(color = "#0d6efd", linewidth = 1.1) +
    ggplot2::geom_point(color = "#0d6efd", size = 2.4) +
    ggplot2::geom_hline(yintercept = target_power, linetype = "dashed", color = "#198754", linewidth = 0.8) +
    ggplot2::annotate(
      "text",
      x = max(curve_df$n_per_group, na.rm = TRUE),
      y = min(0.99, target_power + 0.03),
      label = sprintf("%d%%", round(target_power * 100)),
      hjust = 1, vjust = 0, size = 3.5, color = "#198754"
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1.02), labels = function(x) paste0(round(x * 100), "%")) +
    ggplot2::scale_x_continuous(breaks = unique(curve_df$n_per_group)) +
    ggplot2::labs(
      x = tr("R\u00e9plicats biologiques par groupe (n)"),
      y = tr("Puissance statistique"),
      title = tr("Courbe de puissance exp\u00e9rimentale")
    )
  if (!is.null(current_n) && is.finite(current_n)) {
    p <- p + ggplot2::geom_vline(xintercept = current_n, linetype = "dotted", color = "#dc3545", linewidth = 0.9)
  }
  if (exists("ts_theme", mode = "function")) {
    p <- p + ts_theme()
  } else {
    p <- p + ggplot2::theme_minimal(base_size = 12)
  }
  p
}

#' Built-in demonstration experimental designs for 1-click audit testing
#' @param scenario "confounded" or "balanced".
#' @return data.frame with sample_id, condition, batch, donor.
preseq_demo_design <- function(scenario = c("confounded", "balanced")) {
  scenario <- match.arg(scenario)
  if (identical(scenario, "confounded")) {
    data.frame(
      sample_id = paste0("S", 1L:8L),
      condition = rep(c("Control", "Treated"), each = 4L),
      batch     = rep(c("Batch1", "Batch2"), each = 4L),
      donor     = c("D1", "D1", "D2", "D2", "D3", "D3", "D4", "D4"),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      sample_id = paste0("S", 1L:12L),
      condition = rep(c("Control", "Treated"), times = 6L),
      batch     = rep(c("Batch1", "Batch2", "Batch3"), each = 4L),
      donor     = rep(paste0("D", 1L:6L), each = 2L),
      stringsAsFactors = FALSE
    )
  }
}

#' Audit a planned experimental design table for bias, imbalance, and confounding
#' @param df data.frame representing planned sample sheet.
#' @param condition_col Column name for experimental condition.
#' @param batch_col Optional column name for processing batch.
#' @param subject_col Optional column name for donor/subject ID.
#' @return Named list with status ("pass"|"warn"|"fail"), score, checks, contingency, cramers_v, recommendations.
preseq_audit_design_csv <- function(df, condition_col, batch_col = NULL, subject_col = NULL) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("Design table must be a non-empty data.frame.", call. = FALSE)
  }
  if (is.null(condition_col) || !nzchar(condition_col) || !(condition_col %in% colnames(df))) {
    stop(sprintf("Condition column '%s' not found in design table.", as.character(condition_col)), call. = FALSE)
  }

  cond <- as.character(df[[condition_col]])
  cond[is.na(cond) | !nzchar(trimws(cond))] <- NA_character_
  tab_c <- table(stats::na.omit(cond))
  checks <- list()
  recs <- character(0)
  add_check <- function(name, severity, detail) {
    checks[[length(checks) + 1L]] <<- data.frame(
      check = name,
      severity = severity,
      detail = detail,
      stringsAsFactors = FALSE
    )
  }

  # 1. Condition count & minimum group size
  if (length(tab_c) < 2L) {
    add_check("Condition levels", "fail", "Fewer than 2 non-missing condition groups detected.")
    recs <- c(recs, "Define at least 2 experimental conditions before sequencing.")
  } else {
    min_g <- min(as.integer(tab_c))
    max_g <- max(as.integer(tab_c))
    if (min_g < 3L) {
      add_check("Sample size per group", "fail", sprintf("Minimum group size is n=%d (< 3).", min_g))
      recs <- c(recs, "Increase every condition group to at least n=3 biological replicates (n>=5 recommended).")
    } else if (min_g < 5L) {
      add_check("Sample size per group", "warn", sprintf("Minimum group size is n=%d (moderate power).", min_g))
      recs <- c(recs, "Consider n>=5 replicates per group for robust dispersion estimation.")
    } else {
      add_check("Sample size per group", "pass", sprintf("All groups have n>=%d replicates.", min_g))
    }

    # 2. Group balance ratio
    ratio <- max_g / max(1L, min_g)
    if (ratio > 3.0) {
      add_check("Group balance", "fail", sprintf("Severe imbalance (max/min = %.2f > 3.0).", ratio))
      recs <- c(recs, "Rebalance sample counts across conditions (target max/min <= 1.5).")
    } else if (ratio > 2.0) {
      add_check("Group balance", "warn", sprintf("Moderate imbalance (max/min = %.2f > 2.0).", ratio))
    } else {
      add_check("Group balance", "pass", sprintf("Balanced design (max/min = %.2f).", ratio))
    }
  }

  # 3. Batch x Condition confounding
  cont <- NULL
  cramers_v <- NA_real_
  if (!is.null(batch_col) && nzchar(batch_col) && batch_col %in% colnames(df)) {
    b <- as.character(df[[batch_col]])
    valid <- !is.na(cond) & !is.na(b) & nzchar(trimws(b))
    if (sum(valid) >= 2L) {
      cont <- as.matrix(table(Batch = b[valid], Condition = cond[valid]))
      if (nrow(cont) >= 2L && ncol(cont) >= 2L) {
        chi <- suppressWarnings(stats::chisq.test(cont, correct = FALSE))
        k_min <- min(nrow(cont), ncol(cont))
        cramers_v <- sqrt(unname(chi$statistic) / (sum(cont) * (k_min - 1)))
        batch_single_cond <- all(rowSums(cont > 0) <= 1L)
        cond_single_batch <- all(colSums(cont > 0) <= 1L)
        if (batch_single_cond || cond_single_batch) {
          add_check(
            "Batch x Condition confounding",
            "fail",
            sprintf("PERFECT confounding detected (Cramer's V = %.2f). Batch and condition cannot be separated.", cramers_v)
          )
          recs <- c(recs, "Randomize samples from EVERY condition across ALL sequencing batches.")
        } else if (cramers_v >= 0.5) {
          add_check(
            "Batch x Condition confounding",
            "warn",
            sprintf("Partial batch confounding detected (Cramer's V = %.2f).", cramers_v)
          )
          recs <- c(recs, "Include batch as a covariate (~ batch + condition) and rebalance batches if possible.")
        } else {
          add_check(
            "Batch x Condition confounding",
            "pass",
            sprintf("Low batch-condition association (Cramer's V = %.2f).", cramers_v)
          )
        }
      } else {
        add_check("Batch x Condition confounding", "pass", "Single batch detected (no cross-batch confounding).")
      }
    }
  }

  # 4. Subject / Donor nesting & pseudoreplication
  if (!is.null(subject_col) && nzchar(subject_col) && subject_col %in% colnames(df)) {
    subj <- as.character(df[[subject_col]])
    valid <- !is.na(cond) & !is.na(subj) & nzchar(trimws(subj))
    if (sum(valid) >= 2L) {
      sc_tab <- table(subj[valid], cond[valid])
      n_conds_per_subj <- rowSums(sc_tab > 0)
      max_rep_within <- max(sc_tab)
      if (any(n_conds_per_subj >= 2L)) {
        add_check(
          "Donor / Subject pairing",
          "pass",
          sprintf("Paired design detected (%d subject(s) observed across >=2 conditions).", sum(n_conds_per_subj >= 2L))
        )
        recs <- c(recs, "Use a paired/blocked model (~ donor + condition) to gain statistical power.")
      } else if (max_rep_within > 1L) {
        add_check(
          "Pseudoreplication risk",
          "warn",
          sprintf("Repeated samples from the same donor within a single condition (max=%d). Technical replicates are not independent.", max_rep_within)
        )
        recs <- c(recs, "Collapse technical replicates (or model donor as random effect) before DE testing.")
      } else {
        add_check("Donor / Subject independence", "pass", "Each sample corresponds to a distinct biological donor.")
      }
    }
  }

  checks_df <- do.call(rbind, checks)
  severities <- checks_df$severity
  status <- if ("fail" %in% severities) {
    "fail"
  } else if ("warn" %in% severities) {
    "warn"
  } else {
    "pass"
  }
  penalties <- sum(ifelse(severities == "fail", 35, ifelse(severities == "warn", 15, 0)))
  score <- max(0L, as.integer(100L - penalties))

  list(
    status = status,
    score = score,
    checks = checks_df,
    contingency = cont,
    cramers_v = cramers_v,
    recommendations = unique(recs)
  )
}

.preseq_translate_rec_fr <- function(recs) {
  if (length(recs) == 0L) return(character(0))
  dict <- c(
    "Define at least 2 experimental conditions before sequencing." =
      "D\u00e9finir au moins 2 conditions exp\u00e9rimentales avant le s\u00e9quen\u00e7age.",
    "Increase every condition group to at least n=3 biological replicates (n>=5 recommended)." =
      "Augmenter chaque groupe exp\u00e9rimental \u00e0 au moins n=3 r\u00e9plicats biologiques (n>=5 recommand\u00e9).",
    "Consider n>=5 replicates per group for robust dispersion estimation." =
      "Envisager n>=5 r\u00e9plicats par groupe pour une estimation robuste de la dispersion.",
    "Rebalance sample counts across conditions (target max/min <= 1.5)." =
      "R\u00e9\u00e9quilibrer les effectifs entre conditions (ratio cible max/min <= 1,5).",
    "Randomize samples from EVERY condition across ALL sequencing batches." =
      "Randomiser les \u00e9chantillons de CHAQUE condition sur TOUS les lots de s\u00e9quen\u00e7age.",
    "Include batch as a covariate (~ batch + condition) and rebalance batches if possible." =
      "Inclure le lot en covariable (~ batch + condition) et r\u00e9\u00e9quilibrer les lots si possible.",
    "Use a paired/blocked model (~ donor + condition) to gain statistical power." =
      "Utiliser un mod\u00e8le appari\u00e9/bloqu\u00e9 (~ donor + condition) pour gagner en puissance statistique.",
    "Collapse technical replicates (or model donor as random effect) before DE testing." =
      "Agr\u00e9ger les r\u00e9plicats techniques (ou mod\u00e9liser le donneur en effet al\u00e9atoire) avant l'analyse DE."
  )
  unname(ifelse(recs %in% names(dict), dict[recs], recs))
}

#' Generate copy-paste-ready FR/EN grant justification text
#' @param power_res Output from preseq_compute_power().
#' @param audit_res Optional output from preseq_audit_design_csv().
#' @param lang "fr" or "en".
#' @param agency "ANR/ERC" or "NIH R01".
#' @return Character scalar formatted justification paragraph.
preseq_grant_justification <- function(
    power_res,
    audit_res = NULL,
    lang = c("fr", "en"),
    agency = c("ANR/ERC", "NIH R01")
) {
  lang <- match.arg(lang)
  agency <- match.arg(agency)
  mod_lbl_fr <- switch(
    power_res$modality,
    bulk_nb = "RNA-seq bulk (approximation binomiale n\u00e9gative)",
    sc_pseudobulk = "Single-Cell pseudobulk (r\u00e9plicats biologiques par donneur)",
    spatial_fov = "transcriptomique spatiale (ajust\u00e9e par l'effet de plan ICC)"
  )
  mod_lbl_en <- switch(
    power_res$modality,
    bulk_nb = "bulk RNA-seq (negative binomial approximation)",
    sc_pseudobulk = "single-cell pseudobulk (donor-level biological replicates)",
    spatial_fov = "spatial transcriptomics (ICC-adjusted design effect)"
  )
  min_n_txt_fr <- if (is.na(power_res$min_n_target)) "> 50" else as.character(power_res$min_n_target)
  min_n_txt_en <- if (is.na(power_res$min_n_target)) "> 50" else as.character(power_res$min_n_target)

  alpha_eff <- power_res$params$alpha_effective %||% power_res$alpha
  is_fdr <- isTRUE(power_res$params$fdr_mode) && (power_res$params$n_tests %||% 1L) > 1L
  df_val <- power_res$params$df %||% max(1L, 2L * (power_res$n_per_group - 1L))
  assump_fr <- sprintf(
    paste0(
      "\nHypoth\u00e8ses : test t non central bilat\u00e9ral (ddl = %d, effet de taille log2FC en base 2), ",
      "comptes moyens = %.1f/g\u00e8ne, dispersion = %.3g, alpha effectif = %.3g (%s)."
    ),
    as.integer(df_val), power_res$params$mean_counts, power_res$params$dispersion, alpha_eff,
    if (is_fdr) sprintf("ajust\u00e9 conservativement pour %d tests", as.integer(power_res$params$n_tests)) else "non ajust\u00e9, g\u00e8ne unique"
  )
  assump_en <- sprintf(
    paste0(
      "\nAssumptions: two-sided non-central t-distribution (df = %d, log2FC effect size), ",
      "mean counts = %.1f/gene, dispersion = %.3g, effective alpha = %.3g (%s)."
    ),
    as.integer(df_val), power_res$params$mean_counts, power_res$params$dispersion, alpha_eff,
    if (is_fdr) sprintf("conservatively adjusted for %d tests", as.integer(power_res$params$n_tests)) else "unadjusted single-gene"
  )

  if (identical(lang, "fr")) {
    txt <- paste0(sprintf(
      paste0(
        "Justification statistique de la taille d'\u00e9chantillon (%s)\n",
        "------------------------------------------------------------\n",
        "Pour une analyse en %s visant \u00e0 d\u00e9tecter un changement d'expression ",
        "minimal |log2FC| >= %.2f au seuil bilat\u00e9ral alpha = %.3g (dispersion = %.3g), ",
        "un effectif de n = %d r\u00e9plicats biologiques par groupe atteint une puissance ",
        "statistique estim\u00e9e de %.1f%%. Pour atteindre une puissance cible de %.0f%%, ",
        "un effectif minimal de n = %s par groupe est recommand\u00e9."
      ),
      agency, mod_lbl_fr, power_res$lfc, power_res$alpha,
      power_res$params$dispersion, power_res$n_per_group,
      power_res$power * 100, power_res$target_power * 100, min_n_txt_fr
    ), assump_fr)
    if (!is.null(audit_res)) {
      txt <- paste0(
        txt, "\n\n",
        sprintf(
          "Audit du plan exp\u00e9rimental : statut %s (score %d/100). ",
          toupper(audit_res$status), audit_res$score
        ),
        if (is.finite(audit_res$cramers_v)) {
          sprintf("Association batch x condition (V de Cram\u00e9r) = %.2f. ", audit_res$cramers_v)
        } else {
          ""
        },
        if (length(audit_res$recommendations) > 0L) {
          paste("Recommandations :", paste(.preseq_translate_rec_fr(audit_res$recommendations), collapse = " "))
        } else {
          "Aucun biais majeur de randomisation ou d'\u00e9quilibre d\u00e9tect\u00e9."
        }
      )
    }
  } else {
    txt <- paste0(sprintf(
      paste0(
        "Statistical Power & Randomization Justification (%s)\n",
        "------------------------------------------------------------\n",
        "For %s targeting a minimum effect size of |log2FC| >= %.2f at a two-sided ",
        "significance level of alpha = %.3g (dispersion = %.3g), a sample size of ",
        "n = %d biological replicates per group provides an estimated statistical power ",
        "of %.1f%%. Achieving the target power of %.0f%% requires at least n = %s ",
        "biological replicates per group."
      ),
      agency, mod_lbl_en, power_res$lfc, power_res$alpha,
      power_res$params$dispersion, power_res$n_per_group,
      power_res$power * 100, power_res$target_power * 100, min_n_txt_en
    ), assump_en)
    if (!is.null(audit_res)) {
      txt <- paste0(
        txt, "\n\n",
        sprintf(
          "Experimental design audit: %s (score %d/100). ",
          toupper(audit_res$status), audit_res$score
        ),
        if (is.finite(audit_res$cramers_v)) {
          sprintf("Batch x condition association (Cramer's V) = %.2f. ", audit_res$cramers_v)
        } else {
          ""
        },
        if (length(audit_res$recommendations) > 0L) {
          paste("Recommendations:", paste(audit_res$recommendations, collapse = " "))
        } else {
          "No major confounding or imbalance risk detected."
        }
      )
    }
  }
  txt
}

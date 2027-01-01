# =============================================================================
# tools/pkg_skeleton/R/lipidomics_core.R — Lipidomics Core (Wave 1, ZERO-DEP)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - AM-PM-13 (lipidr):       LSEA structural enrichment (class/length/unsat)
#   - AM-PM-14 (lipidr):       Structural regulation trend (log2FC vs length/DB)
#   - AM-PM-15 (LipidSig 2.0): Extended automated lipid name & trait parser
#   - AM-PM-17 (LipidSig 2.0): Clinical trait correlation & regression heatmap
#   - AM-PM-18 (LION/web):     LION-PCA enrichment heatmap across samples
#
# NOTE: AM-PM-12 (F-16 chain length x unsaturation heatmap) and AM-PM-19
# (F-21 offline LION enrichment) already live in generic_omics_t9.R and are
# reused rather than duplicated.
#
# Zero Shiny symbols. Zero new dependencies (base R, stats, utils, ggplot2;
# optional fgsea with Wilcoxon fallback).
# =============================================================================

.lipid_core_stop <- function(msg) {
  errorCondition(msg, class = "lipidomics_core_error")
}

.lipid_core_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.lipid_category_map <- function(cls_upper) {
  if (is.na(cls_upper) || !nzchar(cls_upper)) return(NA_character_)
  if (cls_upper %in% c("PC", "PE", "PS", "PI", "PG", "PA", "CL", "LPC", "LPE", "LPS", "LPI", "LPG", "LPA",
                       "PC-O", "PC-P", "PE-O", "PE-P", "PCO", "PCP", "PEO", "PEP", "BMP")) {
    return("Glycerophospholipids")
  }
  if (cls_upper %in% c("TG", "TAG", "DG", "DAG", "MG", "MAG", "MGDG", "DGDG", "SQDG")) {
    return("Glycerolipids")
  }
  if (cls_upper %in% c("SM", "CER", "CERAMIDE", "HEXCER", "HEXCERAMIDE", "GLCCER", "GALCER",
                       "LACCER", "SHEXCER", "SPB", "S1P", "SPH", "GM3", "GM1", "GD1", "GD3")) {
    return("Sphingolipids")
  }
  if (cls_upper %in% c("CE", "CHOL", "FC", "CHOLESTEROL", "ST", "SE", "BA")) {
    return("Sterol Lipids")
  }
  if (cls_upper %in% c("FA", "FFA", "CAR", "AC", "ACYLCARNITINE", "WE", "OXFA", "HETE", "PGD2", "PGE2")) {
    return("Fatty Acyls")
  }
  if (cls_upper %in% c("COQ", "COQ9", "COQ10", "PR")) {
    return("Prenol Lipids")
  }
  "Other"
}

.lipid_headgroup_charge <- function(cls_upper) {
  if (is.na(cls_upper) || !nzchar(cls_upper)) return(NA_character_)
  if (cls_upper %in% c("PC", "LPC", "PE", "LPE", "SM", "PC-O", "PC-P", "PE-O", "PE-P")) {
    return("Zwitterionic")
  }
  if (cls_upper %in% c("PS", "LPS", "PI", "LPI", "PG", "LPG", "PA", "LPA", "CL", "BMP", "GM3", "GM1", "S1P")) {
    return("Anionic")
  }
  if (cls_upper %in% c("TG", "TAG", "DG", "DAG", "MG", "MAG", "CE", "CHOL", "FC", "CER", "HEXCER", "LACCER", "WE")) {
    return("Neutral")
  }
  if (cls_upper %in% c("CAR", "AC", "SPB", "SPH")) {
    return("Cationic/Amphoteric")
  }
  "Unknown"
}

#' Parse extended structural & biophysical lipid characteristics (AM-PM-15)
#'
#' Clean-room LipidSig 2.0-inspired automated shorthand parser extracting class,
#' LIPID MAPS category, headgroup charge, total carbons, total double bonds,
#' bond type (ester / ether / plasmalogen), parity (odd / even), saturation
#' class (SFA / MUFA / PUFA / HUFA), chain-length bin, lyso status, sphingoid
#' base annotation, hydroxylation flag, and individual acyl chains when present.
#'
#' @param ids Character vector of lipid names (e.g. `"PC(16:0_18:1)"`,
#'   `"PE(P-18:0/20:4)"`, `"SM(d18:1/24:1)"`, `"TG 52:3"`).
#' @return A `data.frame` with one row per input ID and structural columns.
ts_parse_lipid_characteristics <- function(ids) {
  ids_chr <- as.character(ids)
  n <- length(ids_chr)
  if (n == 0L) {
    return(data.frame(
      feature_id = character(0), lipid_class = character(0),
      lipid_category = character(0), headgroup_charge = character(0),
      total_carbons = integer(0), total_double_bonds = integer(0),
      saturation_class = character(0), chain_length_bin = character(0),
      carbon_parity = character(0), bond_type = character(0),
      is_lyso = logical(0), is_hydroxylated = logical(0),
      sphingoid_base = character(0), n_chains = integer(0),
      acyl_chains = character(0), biophysics_role = character(0),
      stringsAsFactors = FALSE
    ))
  }

  lipid_class <- rep(NA_character_, n)
  lipid_category <- rep(NA_character_, n)
  headgroup_charge <- rep(NA_character_, n)
  total_c <- rep(NA_integer_, n)
  total_db <- rep(NA_integer_, n)
  sat_cls <- rep(NA_character_, n)
  len_bin <- rep(NA_character_, n)
  parity <- rep(NA_character_, n)
  bond_type <- rep("ester", n)
  is_lyso <- rep(FALSE, n)
  is_oh <- rep(FALSE, n)
  sph_base <- rep(NA_character_, n)
  n_chains <- rep(0L, n)
  acyl_str <- rep(NA_character_, n)
  biophys <- rep(NA_character_, n)

  for (i in seq_len(n)) {
    s <- trimws(ids_chr[i])
    if (is.na(s) || !nzchar(s)) {
      bond_type[i] <- NA_character_
      next
    }

    # Class prefix (supports hyphenated like PC-O, PE-P, HexCer)
    cls_m <- regmatches(s, regexec("^([A-Za-z0-9-]+?)(?:\\s*\\(|\\s+)", s, perl = TRUE))[[1L]]
    if (length(cls_m) >= 2L) {
      lipid_class[i] <- cls_m[2L]
    } else {
      cls_m2 <- regmatches(s, regexec("^([A-Za-z]+)", s, perl = TRUE))[[1L]]
      if (length(cls_m2) >= 2L) lipid_class[i] <- cls_m2[2L]
    }
    cls_up <- toupper(lipid_class[i] %||% "")

    # Bond type detection: plasmalogen (P-), ether (O-), or ester
    if (grepl("(?:\\(|\\s|-)P-\\d+:\\d+", s, perl = TRUE) || grepl("-P$", cls_up)) {
      bond_type[i] <- "plasmalogen"
    } else if (grepl("(?:\\(|\\s|-)O-\\d+:\\d+", s, perl = TRUE) || grepl("-O$", cls_up)) {
      bond_type[i] <- "ether"
    } else if (grepl("^[A-Za-z]+", s)) {
      bond_type[i] <- "ester"
    } else {
      bond_type[i] <- NA_character_
    }

    # Hydroxylation / sphingoid base annotations (d18:1, t18:0, m18:1, ;O2)
    sph_m <- regmatches(s, regexec("([dtm]\\d+:\\d+)", s, perl = TRUE))[[1L]]
    if (length(sph_m) >= 2L) {
      sph_base[i] <- sph_m[2L]
      if (startsWith(sph_base[i], "t") || startsWith(sph_base[i], "d")) {
        is_oh[i] <- TRUE
      }
    }
    if (grepl(";O\\d*|-OH\\b", s, perl = TRUE)) {
      is_oh[i] <- TRUE
    }

    # Individual carbon:double-bond pairs
    pairs <- regmatches(s, gregexpr("(\\d+):(\\d+)", s, perl = TRUE))[[1L]]
    if (length(pairs) >= 1L) {
      c_vals <- as.integer(sub(":.*$", "", pairs))
      db_vals <- as.integer(sub("^.*:", "", pairs))
      total_c[i] <- sum(c_vals, na.rm = TRUE)
      total_db[i] <- sum(db_vals, na.rm = TRUE)
      n_chains[i] <- length(pairs)
      acyl_str[i] <- paste(pairs, collapse = "_")

      # SCI-22: classify per-chain when chains are resolved (so PC(18:2_16:0)
      # and FA 18:2 are PUFA, not MUFA), while keeping PC(18:1_18:1) as MUFA.
      max_db <- max(db_vals, na.rm = TRUE)
      sat_cls[i] <- if (total_db[i] == 0L) {
        "SFA"
      } else if (total_db[i] > 4L) {
        "HUFA"
      } else if (max_db >= 2L || (length(db_vals) == 1L && total_db[i] >= 2L)) {
        "PUFA"
      } else {
        "MUFA"
      }

      len_bin[i] <- if (total_c[i] < 24L) {
        "Short (<24C)"
      } else if (total_c[i] < 32L) {
        "Medium (24-31C)"
      } else if (total_c[i] <= 39L) {
        "Long (32-39C)"
      } else {
        "Very Long (>=40C)"
      }

      parity[i] <- if ((total_c[i] %% 2L) == 0L) "Even" else "Odd"
    }

    is_lyso[i] <- grepl("^(LPC|LPE|LPS|LPI|LPG|LPA|LYSO)", cls_up, perl = TRUE)
    lipid_category[i] <- .lipid_category_map(cls_up)
    headgroup_charge[i] <- .lipid_headgroup_charge(cls_up)

    biophys[i] <- if (cls_up %in% c("TG", "TAG", "DG", "DAG", "CE")) {
      "Neutral Storage"
    } else if (cls_up %in% c("PE", "CL", "PA", "DG", "DAG", "PE-P", "PE-O")) {
      "Negative Curvature"
    } else if (cls_up %in% c("PC", "SM", "PS", "PI", "PC-O", "PC-P")) {
      "Membrane Bilayer"
    } else if (is_lyso[i]) {
      "Positive Curvature (Lyso)"
    } else {
      "Other"
    }
  }

  data.frame(
    feature_id = ids_chr,
    lipid_class = lipid_class,
    lipid_category = lipid_category,
    headgroup_charge = headgroup_charge,
    total_carbons = total_c,
    total_double_bonds = total_db,
    saturation_class = sat_cls,
    chain_length_bin = len_bin,
    carbon_parity = parity,
    bond_type = bond_type,
    is_lyso = is_lyso,
    is_hydroxylated = is_oh,
    sphingoid_base = sph_base,
    n_chains = n_chains,
    acyl_chains = acyl_str,
    biophysics_role = biophys,
    stringsAsFactors = FALSE
  )
}

.lipid_extract_id_vec <- function(de_df) {
  if ("feature_id" %in% colnames(de_df)) {
    as.character(de_df$feature_id)
  } else if ("gene" %in% colnames(de_df)) {
    as.character(de_df$gene)
  } else if ("feature" %in% colnames(de_df)) {
    as.character(de_df$feature)
  } else if (!is.null(rownames(de_df))) {
    rownames(de_df)
  } else {
    stop(.lipid_core_stop("Input data.frame must contain 'feature_id', 'gene', 'feature', or rownames."))
  }
}

.lipid_extract_stat_vec <- function(de_df, stat_col = NULL) {
  if (!is.data.frame(de_df) || nrow(de_df) == 0L) {
    stop(.lipid_core_stop("de_df must be a non-empty data.frame."))
  }
  ids <- .lipid_extract_id_vec(de_df)
  col <- stat_col
  if (is.null(col)) {
    cand <- intersect(c("stat", "t", "log2FoldChange", "logFC", "score"), colnames(de_df))
    if (length(cand) == 0L) {
      stop(.lipid_core_stop("de_df must contain a numeric statistic column (stat, t, log2FoldChange, or logFC)."))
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

#' lipidr-style Structural Lipid Set Enrichment Analysis (LSEA, AM-PM-13)
#'
#' Performs enrichment analysis separately across structural axes:
#' `class`, `total_carbons`, `total_double_bonds`, `saturation`, `chain_bin`,
#' and `bond_type`. Uses `fgsea::fgseaMultilevel` when available with a pure-R
#' Wilcoxon rank-sum fallback.
#'
#' @param de_df Differential lipidomics table with lipid IDs and a numeric stat
#'   or `log2FoldChange` column.
#' @param axes Character vector of structural axes to test.
#' @param stat_col Optional column name to rank lipids by.
#' @param min_size,max_size Minimum and maximum lipid set sizes.
#' @return Tidy `data.frame(axis, set_name, NES, pval, padj, size, mean_stat,
#'   median_stat, leading_edge, engine)`.
ts_lipid_lsea <- function(de_df,
                          axes = c("class", "total_carbons", "total_double_bonds", "saturation", "chain_bin"),
                          stat_col = NULL,
                          min_size = 3L,
                          max_size = 500L) {
  ranks <- .lipid_extract_stat_vec(de_df, stat_col = stat_col)
  if (length(ranks) < 4L) {
    stop(.lipid_core_stop("ts_lipid_lsea(): at least 4 finite lipid statistics are required."))
  }
  parsed <- ts_parse_lipid_characteristics(names(ranks))

  axis_col_map <- c(
    class = "lipid_class",
    category = "lipid_category",
    total_carbons = "total_carbons",
    total_double_bonds = "total_double_bonds",
    saturation = "saturation_class",
    chain_bin = "chain_length_bin",
    bond_type = "bond_type",
    parity = "carbon_parity"
  )
  valid_axes <- intersect(axes, names(axis_col_map))
  if (length(valid_axes) == 0L) {
    stop(.lipid_core_stop("No valid LSEA axes requested."))
  }

  sets <- list()
  set_axis <- character(0)
  for (ax in valid_axes) {
    col_nm <- axis_col_map[[ax]]
    vals <- as.character(parsed[[col_nm]])
    uniq_vals <- sort(unique(stats::na.omit(vals)))
    for (uv in uniq_vals) {
      if (!nzchar(uv)) next
      members <- unique(parsed$feature_id[!is.na(vals) & vals == uv])
      n_in <- length(intersect(members, names(ranks)))
      if (n_in >= as.integer(min_size) && n_in <= as.integer(max_size)) {
        key <- paste0(ax, "::", uv)
        sets[[key]] <- members
        set_axis[[key]] <- ax
      }
    }
  }

  empty_out <- data.frame(
    axis = character(0), set_name = character(0), NES = numeric(0),
    pval = numeric(0), padj = numeric(0), size = integer(0),
    mean_stat = numeric(0), median_stat = numeric(0),
    leading_edge = character(0), engine = character(0),
    stringsAsFactors = FALSE
  )
  if (length(sets) == 0L) return(empty_out)

  res_df <- NULL
  engine <- "wilcoxon_fallback"
  if (requireNamespace("fgsea", quietly = TRUE)) {
    fg <- tryCatch(
      suppressWarnings(fgsea::fgseaMultilevel(
        pathways = sets, stats = ranks,
        minSize = as.integer(min_size), maxSize = as.integer(max_size)
      )),
      error = function(e) NULL
    )
    if (!is.null(fg) && nrow(fg) > 0L) {
      engine <- "fgsea"
      keys <- as.character(fg$pathway)
      le <- vapply(fg$leadingEdge, function(x) paste(utils::head(x, 8L), collapse = ";"), character(1))
      res_df <- data.frame(
        axis = unname(set_axis[keys]),
        set_name = sub("^[^:]+::", "", keys),
        NES = as.numeric(fg$NES),
        pval = as.numeric(fg$pval),
        padj = as.numeric(fg$padj),
        size = as.integer(fg$size),
        mean_stat = vapply(keys, function(k) mean(ranks[intersect(names(ranks), sets[[k]])], na.rm = TRUE), numeric(1)),
        median_stat = vapply(keys, function(k) stats::median(ranks[intersect(names(ranks), sets[[k]])], na.rm = TRUE), numeric(1)),
        leading_edge = le,
        engine = engine,
        stringsAsFactors = FALSE
      )
    }
  }

  if (is.null(res_df)) {
    sd_r <- stats::sd(ranks)
    if (!is.finite(sd_r) || sd_r <= 0) sd_r <- 1e-8
    rows <- lapply(names(sets), function(k) {
      in_set <- names(ranks) %in% sets[[k]]
      x_in <- ranks[in_set]
      x_out <- ranks[!in_set]
      pval <- if (length(x_out) >= 1L) {
        suppressWarnings(stats::wilcox.test(x_in, x_out)$p.value %||% 1)
      } else {
        1
      }
      nes <- (mean(x_in) - mean(ranks)) / sd_r * sqrt(length(x_in))
      data.frame(
        axis = unname(set_axis[[k]]),
        set_name = sub("^[^:]+::", "", k),
        NES = nes,
        pval = pval,
        padj = NA_real_,
        size = length(x_in),
        mean_stat = mean(x_in, na.rm = TRUE),
        median_stat = stats::median(x_in, na.rm = TRUE),
        leading_edge = paste(utils::head(names(x_in), 8L), collapse = ";"),
        engine = engine,
        stringsAsFactors = FALSE
      )
    })
    res_df <- do.call(rbind, rows)
    res_df$padj <- stats::p.adjust(res_df$pval, method = "BH")
  }

  res_df <- res_df[order(res_df$axis, res_df$padj, -abs(res_df$NES)), , drop = FALSE]
  rownames(res_df) <- NULL
  res_df
}

#' Plot lipidr-style LSEA structural enrichment faceted by axis (AM-PM-13)
#'
#' @param lsea_df Output of [ts_lipid_lsea()].
#' @param top_n Maximum sets shown per plot.
#' @param padj_cutoff FDR threshold for highlighting significance.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_lipid_lsea <- function(lsea_df, top_n = 25L, padj_cutoff = 0.05, title = NULL) {
  if (!is.data.frame(lsea_df) || nrow(lsea_df) == 0L) {
    return(ggplot2::ggplot() + .lipid_core_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "Lipid LSEA — no enriched structural sets"))
  }
  df <- lsea_df[order(lsea_df$padj, -abs(lsea_df$NES)), , drop = FALSE]
  df <- utils::head(df, as.integer(top_n))
  df$label <- paste0(df$set_name)
  df$sig <- !is.na(df$padj) & df$padj <= padj_cutoff
  df$neg_log_padj <- -log10(pmax(df$padj, 1e-12))

  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$NES,
      y = stats::reorder(.data$label, .data$NES),
      size = .data$size,
      color = .data$sig
    )
  ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280") +
    ggplot2::geom_point(alpha = 0.88) +
    ggplot2::facet_wrap(~ axis, scales = "free_y") +
    ggplot2::scale_color_manual(
      values = c("TRUE" = "#B2182B", "FALSE" = "#6B7280"),
      labels = c("TRUE" = sprintf("FDR <= %g", padj_cutoff), "FALSE" = "NS"),
      name = "Significance"
    ) +
    ggplot2::scale_size_continuous(range = c(2.5, 7), name = "Lipids") +
    .lipid_core_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "Structural Lipid Set Enrichment (LSEA)",
      subtitle = sprintf("%d/%d structural sets significant at FDR <= %g", sum(df$sig), nrow(df), padj_cutoff),
      x = "Normalized Enrichment Score (NES)",
      y = NULL
    )
}

#' lipidr-style Structural Regulation Trend Plot (AM-PM-14)
#'
#' Plots `log2FC` against total chain length (or total double bonds), faceted
#' by lipid class, colored by the complementary structural property, with linear
#' trend lines per class to expose chain-elongation or desaturation shifts.
#'
#' @param de_df Differential lipidomics table with lipid IDs, `log2FoldChange`,
#'   and optional `padj`.
#' @param lfc_col Column name for log2 fold change.
#' @param padj_col Column name for adjusted p-value.
#' @param x_var Either `"total_carbons"` (default) or `"total_double_bonds"`.
#' @param padj_thresh Significance threshold for shape/outline highlight.
#' @param min_species Minimum species required per class facet.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_lipid_chain_trend <- function(de_df,
                                      lfc_col = "log2FoldChange",
                                      padj_col = "padj",
                                      x_var = c("total_carbons", "total_double_bonds"),
                                      padj_thresh = 0.05,
                                      min_species = 3L,
                                      title = NULL) {
  x_var <- match.arg(x_var)
  if (!is.data.frame(de_df) || nrow(de_df) == 0L || !(lfc_col %in% colnames(de_df))) {
    stop(.lipid_core_stop("ts_plot_lipid_chain_trend() requires a non-empty DE data.frame with lfc_col."))
  }
  ids <- .lipid_extract_id_vec(de_df)
  parsed <- ts_parse_lipid_characteristics(ids)
  df <- data.frame(
    feature_id = ids,
    lipid_class = parsed$lipid_class,
    total_carbons = parsed$total_carbons,
    total_double_bonds = parsed$total_double_bonds,
    lfc = suppressWarnings(as.numeric(de_df[[lfc_col]])),
    padj = if (padj_col %in% colnames(de_df)) suppressWarnings(as.numeric(de_df[[padj_col]])) else NA_real_,
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$lipid_class) & is.finite(df$total_carbons) &
             is.finite(df$total_double_bonds) & is.finite(df$lfc), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(.lipid_core_stop("No parseable lipid species with finite coordinates and log2FC."))
  }

  cls_counts <- table(df$lipid_class)
  keep_cls <- names(cls_counts)[cls_counts >= as.integer(min_species)]
  if (length(keep_cls) > 0L) {
    df <- df[df$lipid_class %in% keep_cls, , drop = FALSE]
  }
  df$sig <- ifelse(!is.na(df$padj) & df$padj <= padj_thresh, "Significant", "NS")
  color_var <- if (identical(x_var, "total_carbons")) "total_double_bonds" else "total_carbons"
  x_lbl <- if (identical(x_var, "total_carbons")) "Total Acyl Carbons" else "Total Double Bonds"
  c_lbl <- if (identical(color_var, "total_double_bonds")) "Double Bonds" else "Total Carbons"

  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data[[x_var]],
      y = .data$lfc,
      color = .data[[color_var]],
      shape = .data$sig
    )
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#6B7280") +
    ggplot2::geom_point(size = 2.6, alpha = 0.85) +
    ggplot2::geom_smooth(
      mapping = ggplot2::aes(x = .data[[x_var]], y = .data$lfc, group = 1L),
      method = "lm", formula = y ~ x,
      se = TRUE, color = "#1F2937", linewidth = 0.7, alpha = 0.16,
      inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(~ lipid_class, scales = "free_x") +
    ggplot2::scale_color_viridis_c(option = "plasma", name = c_lbl) +
    ggplot2::scale_shape_manual(values = c("Significant" = 16, "NS" = 1), name = sprintf("FDR <= %g", padj_thresh)) +
    .lipid_core_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% sprintf("Lipid Structural Regulation Trend (%s)", x_lbl),
      subtitle = "Linear trend across lipid species per class | log2FC vs structural axis",
      x = x_lbl,
      y = expression(log[2]("Fold Change"))
    )
}

#' LipidSig 2.0-style Clinical Trait Correlation & Regression (AM-PM-17)
#'
#' Correlates lipid abundance profiles (individual species or class-summed)
#' against numeric clinical traits with Pearson or Spearman correlation,
#' univariate linear regression slope, R-squared, and BH-adjusted p-values.
#'
#' @param expr_mat Numeric matrix (rows = lipid species, cols = samples).
#' @param traits_df `data.frame` of clinical traits indexed by rownames matching
#'   `colnames(expr_mat)` (or containing a `sample_id` column).
#' @param level Either `"class"` (summed lipid classes) or `"species"`.
#' @param method Correlation method: `"spearman"` (default) or `"pearson"`.
#' @param p_adjust Multiple-testing adjustment method (default `"BH"`).
#' @return List with `table` (tidy correlation/regression results), `cor_matrix`,
#'   `padj_matrix`, `level`, and `method`.
ts_lipid_trait_correlation <- function(expr_mat,
                                       traits_df,
                                       level = c("class", "species"),
                                       method = c("spearman", "pearson"),
                                       p_adjust = "BH") {
  level <- match.arg(level)
  method <- match.arg(method)
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 1L || ncol(expr_mat) < 3L) {
    stop(.lipid_core_stop("expr_mat must be a numeric matrix with >= 1 row and >= 3 sample columns."))
  }
  if (!is.data.frame(traits_df) || nrow(traits_df) < 3L) {
    stop(.lipid_core_stop("traits_df must be a data.frame with >= 3 samples."))
  }

  tdf <- traits_df
  if ("sample_id" %in% colnames(tdf)) {
    rownames(tdf) <- as.character(tdf$sample_id)
  }
  shared <- intersect(colnames(expr_mat), rownames(tdf))
  if (length(shared) < 3L) {
    stop(.lipid_core_stop("At least 3 shared samples between expr_mat and traits_df are required."))
  }
  mat <- expr_mat[, shared, drop = FALSE]
  tdf <- tdf[shared, , drop = FALSE]

  num_cols <- names(tdf)[vapply(tdf, is.numeric, logical(1))]
  if (length(num_cols) == 0L) {
    stop(.lipid_core_stop("traits_df must contain at least one numeric clinical trait column."))
  }

  if (identical(level, "class")) {
    parsed <- ts_parse_lipid_characteristics(rownames(mat))
    cls <- parsed$lipid_class
    keep <- !is.na(cls) & nzchar(cls)
    if (!any(keep)) {
      stop(.lipid_core_stop("No lipid classes could be parsed for level = 'class'."))
    }
    mat_k <- mat[keep, , drop = FALSE]
    cls_k <- cls[keep]
    uniq_cls <- unique(cls_k)
    agg <- matrix(NA_real_, nrow = length(uniq_cls), ncol = ncol(mat_k),
                  dimnames = list(uniq_cls, colnames(mat_k)))
    for (ci in seq_along(uniq_cls)) {
      sub <- mat_k[cls_k == uniq_cls[ci], , drop = FALSE]
      agg[ci, ] <- colMeans(sub, na.rm = TRUE)
    }
    mat <- agg
  }

  feat_ids <- rownames(mat)
  cor_mat <- matrix(NA_real_, nrow = length(feat_ids), ncol = length(num_cols),
                    dimnames = list(feat_ids, num_cols))
  pval_mat <- cor_mat
  rows <- vector("list", length(feat_ids) * length(num_cols))
  idx <- 0L

  for (fi in seq_along(feat_ids)) {
    y <- as.numeric(mat[fi, ])
    for (tj in seq_along(num_cols)) {
      x <- as.numeric(tdf[[num_cols[tj]]])
      ok <- is.finite(x) & is.finite(y)
      if (sum(ok) < 3L || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
        r_val <- NA_real_
        p_val <- NA_real_
        slope <- NA_real_
        r2 <- NA_real_
      } else {
        ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = method))
        r_val <- unname(ct$estimate)
        p_val <- unname(ct$p.value)
        fit <- stats::lm(y[ok] ~ x[ok])
        sm <- summary(fit)
        slope <- unname(stats::coef(fit)[2L])
        r2 <- sm$r.squared
      }
      cor_mat[fi, tj] <- r_val
      pval_mat[fi, tj] <- p_val
      idx <- idx + 1L
      rows[[idx]] <- data.frame(
        feature = feat_ids[fi],
        trait = num_cols[tj],
        r = r_val,
        pval = p_val,
        padj = NA_real_,
        slope = slope,
        r_squared = r2,
        n = sum(ok),
        stringsAsFactors = FALSE
      )
    }
  }

  tbl <- do.call(rbind, rows)
  tbl$padj <- stats::p.adjust(tbl$pval, method = p_adjust)
  padj_mat <- matrix(tbl$padj, nrow = length(feat_ids), ncol = length(num_cols),
                     byrow = TRUE, dimnames = list(feat_ids, num_cols))
  tbl <- tbl[order(tbl$padj, -abs(tbl$r)), , drop = FALSE]
  rownames(tbl) <- NULL

  list(
    table = tbl,
    cor_matrix = cor_mat,
    padj_matrix = padj_mat,
    level = level,
    method = method
  )
}

#' Plot clinical trait correlation heatmap with FDR star overlay (AM-PM-17)
#'
#' @param cor_res Output of [ts_lipid_trait_correlation()].
#' @param p_thresh Adjusted p-value threshold for `*` / `**` overlay.
#' @param show_values Logical; overlay correlation coefficients on tiles.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_lipid_trait_heatmap <- function(cor_res,
                                        p_thresh = 0.05,
                                        show_values = TRUE,
                                        title = NULL) {
  df <- if (is.list(cor_res) && !is.data.frame(cor_res)) cor_res$table else cor_res
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot() + .lipid_core_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "Lipid-Trait Correlation — no data"))
  }
  df$stars <- ifelse(
    !is.na(df$padj) & df$padj <= 0.01, "**",
    ifelse(!is.na(df$padj) & df$padj <= p_thresh, "*", "")
  )
  df$lbl <- if (isTRUE(show_values)) {
    ifelse(is.finite(df$r), sprintf("%.2f%s", df$r, df$stars), "")
  } else {
    df$stars
  }

  ggplot2::ggplot(df, ggplot2::aes(x = .data$trait, y = .data$feature, fill = .data$r)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = .data$lbl), color = "#111827", size = 3.2) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, limits = c(-1, 1), name = "r"
    ) +
    .lipid_core_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% sprintf("Lipid (%s) — Clinical Trait Correlation (%s)",
                                 cor_res$level %||% "lipid", cor_res$method %||% "spearman"),
      subtitle = sprintf("* FDR <= %g  |  ** FDR <= 0.01", p_thresh),
      x = "Clinical Trait",
      y = NULL
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

#' LION/web-style PCA Ontology Enrichment Across Samples (AM-PM-18)
#'
#' Runs PCA on the lipid abundance matrix, scores every sample on curated
#' LION-compatible ontology sets using mean feature z-scores, and ranks
#' ontology terms by absolute correlation with leading PCs.
#'
#' @param expr_mat Numeric matrix (rows = lipid species, cols = samples).
#' @param sample_meta Optional `data.frame` with sample metadata (`rownames` or
#'   `sample_id` matching `colnames(expr_mat)`).
#' @param n_pcs Number of leading PCs to compute term correlations against.
#' @param min_size Minimum lipid species required per ontology term.
#' @param scale Logical; scale features to unit variance before PCA.
#' @return List with `score_matrix` (terms x samples), `term_stats`, `pca_scores`,
#'   `var_explained`, and `sample_meta`.
ts_lipid_pca_enrichment <- function(expr_mat,
                                    sample_meta = NULL,
                                    n_pcs = 3L,
                                    min_size = 3L,
                                    scale = TRUE) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 4L || ncol(expr_mat) < 3L) {
    stop(.lipid_core_stop("expr_mat must be a numeric matrix with >= 4 lipids and >= 3 samples."))
  }
  parsed <- ts_parse_lipid_characteristics(rownames(expr_mat))
  terms <- if (exists("ts_lion_curated_terms", mode = "function")) {
    ts_lion_curated_terms(parsed)
  } else {
    out <- list()
    for (cls in unique(stats::na.omit(parsed$lipid_class))) {
      out[[paste0("Headgroup: ", cls)]] <- parsed$feature_id[parsed$lipid_class == cls]
    }
    for (sc in unique(stats::na.omit(parsed$saturation_class))) {
      out[[paste0("Saturation: ", sc)]] <- parsed$feature_id[parsed$saturation_class == sc]
    }
    out
  }

  terms <- terms[vapply(terms, function(ids) length(intersect(ids, rownames(expr_mat))) >= as.integer(min_size), logical(1))]
  if (length(terms) == 0L) {
    stop(.lipid_core_stop("No lipid ontology terms met min_size in expr_mat."))
  }

  # Impute row means for PCA only (NA-safe)
  mat_imp <- expr_mat
  for (i in seq_len(nrow(mat_imp))) {
    bad <- !is.finite(mat_imp[i, ])
    if (any(bad)) {
      mu <- mean(mat_imp[i, !bad], na.rm = TRUE)
      mat_imp[i, bad] <- if (is.finite(mu)) mu else 0
    }
  }
  row_sd <- apply(mat_imp, 1L, stats::sd)
  keep_var <- is.finite(row_sd) & row_sd > 0
  if (sum(keep_var) < 3L) {
    stop(.lipid_core_stop("Fewer than 3 non-constant lipid features available for PCA."))
  }
  mat_pca <- mat_imp[keep_var, , drop = FALSE]
  pca <- stats::prcomp(t(mat_pca), center = TRUE, scale. = isTRUE(scale))
  k <- min(as.integer(n_pcs), ncol(pca$x))
  pca_scores <- pca$x[, seq_len(k), drop = FALSE]
  var_exp <- (pca$sdev^2) / sum(pca$sdev^2)

  # Z-score matrix per lipid across samples
  z_mat <- t(scale(t(mat_imp)))
  z_mat[!is.finite(z_mat)] <- 0

  score_mat <- matrix(NA_real_, nrow = length(terms), ncol = ncol(z_mat),
                      dimnames = list(names(terms), colnames(z_mat)))
  max_abs_r <- numeric(length(terms))
  best_pc <- character(length(terms))
  set_size <- integer(length(terms))

  for (i in seq_along(terms)) {
    m <- intersect(terms[[i]], rownames(z_mat))
    set_size[i] <- length(m)
    sc <- colMeans(z_mat[m, , drop = FALSE], na.rm = TRUE)
    score_mat[i, ] <- sc
    if (stats::sd(sc) > 0) {
      rs <- vapply(seq_len(k), function(pc) {
        stats::cor(sc, pca_scores[, pc], use = "pairwise.complete.obs")
      }, numeric(1))
      bi <- which.max(abs(rs))
      max_abs_r[i] <- abs(rs[bi])
      best_pc[i] <- sprintf("PC%d (%.1f%%)", bi, 100 * var_exp[bi])
    } else {
      max_abs_r[i] <- 0
      best_pc[i] <- "PC1"
    }
  }

  term_stats <- data.frame(
    term = names(terms),
    size = set_size,
    max_abs_pc_cor = max_abs_r,
    best_pc = best_pc,
    stringsAsFactors = FALSE
  )
  term_stats <- term_stats[order(-term_stats$max_abs_pc_cor), , drop = FALSE]
  rownames(term_stats) <- NULL
  score_mat <- score_mat[term_stats$term, , drop = FALSE]

  list(
    score_matrix = score_mat,
    term_stats = term_stats,
    pca_scores = pca_scores,
    var_explained = var_exp[seq_len(k)],
    sample_meta = sample_meta
  )
}

#' Plot LION-PCA ontology enrichment heatmap across samples (AM-PM-18)
#'
#' @param pca_res Output of [ts_lipid_pca_enrichment()].
#' @param top_terms Maximum number of PC-associated ontology terms to show.
#' @param group_col Optional column name in `pca_res$sample_meta` for faceting.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_lipid_pca_heatmap <- function(pca_res,
                                      top_terms = 15L,
                                      group_col = NULL,
                                      title = NULL) {
  if (!is.list(pca_res) || is.null(pca_res$score_matrix) || nrow(pca_res$score_matrix) == 0L) {
    stop(.lipid_core_stop("pca_res must be a valid output of ts_lipid_pca_enrichment()."))
  }
  keep_n <- min(as.integer(top_terms), nrow(pca_res$score_matrix))
  sm <- pca_res$score_matrix[seq_len(keep_n), , drop = FALSE]
  long <- expand.grid(
    term = rownames(sm),
    sample_id = colnames(sm),
    stringsAsFactors = FALSE
  )
  long$score <- as.numeric(sm)
  long$term <- factor(long$term, levels = rev(rownames(sm)))

  has_grp <- FALSE
  if (!is.null(group_col) && is.data.frame(pca_res$sample_meta) &&
      group_col %in% colnames(pca_res$sample_meta)) {
    meta <- pca_res$sample_meta
    if ("sample_id" %in% colnames(meta)) rownames(meta) <- as.character(meta$sample_id)
    grp <- as.character(meta[long$sample_id, group_col])
    if (!all(is.na(grp))) {
      long$group <- grp
      has_grp <- TRUE
    }
  }

  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$sample_id, y = .data$term, fill = .data$score)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.25) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, name = "Mean z"
    ) +
    .lipid_core_theme("minimal", 10.5) +
    ggplot2::labs(
      title = title %||% "LION-PCA Lipid Ontology Enrichment Heatmap",
      subtitle = sprintf("Top %d PC-correlated terms | PC1: %.1f%% variance",
                         keep_n, 100 * (pca_res$var_explained[1L] %||% 0)),
      x = "Sample",
      y = NULL
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (has_grp) {
    p <- p + ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x")
  }
  p
}

# =============================================================================
# A-PM-17 (MetaboAnalyst 6.0) — RefMet / Lipid Shorthand ID Harmonizer
# =============================================================================
# Pure-R offline RefMet & lipid shorthand harmonizer (zero Shiny, ZERO-DEP).
# Normalizes lipid class synonyms (TAG->TG, DAG->DG, MAG->MG, Ceramide->Cer,
# LysoPC->LPC, PC-O->PC O-, PE-P->PE P-), shorthand separators & sphingoid
# hydroxylation (PC(16:0_18:1)/PC 16:0/18:1 -> PC 16:0_18:1; Cer(d18:1/16:0) ->
# Cer 18:1;O2/16:0), curated metabolite synonyms, and HMDB IDs.
# =============================================================================

#' Curated offline RefMet-compatible lipid and metabolite dictionary (A-PM-17)
#'
#' Returns an offline curated reference dictionary covering >150 canonical
#' lipids and central metabolites (fatty acids, acylcarnitines, sterols & bile
#' acids, glycerophospholipids, glycerolipids, sphingolipids, glycolysis/TCA
#' intermediates, amino acids, nucleotides, and cofactors) with RefMet-style
#' `super_class`, `main_class`, `sub_class`, `formula_hint`, `hmdb_id`, and
#' pipe-delimited `synonyms`.
#'
#' @return A `data.frame` with columns `canonical_refmet`, `super_class`,
#'   `main_class`, `sub_class`, `formula_hint`, `hmdb_id`, and `synonyms`.
ts_refmet_curated_dictionary <- function() {
  rows <- list(
    # --- Fatty Acyls: Fatty Acids & Eicosanoids (20) ---
    c("FA 8:0", "Fatty Acyls", "Fatty acids", "Saturated FA", "C8H16O2", "HMDB0000482", "Caprylic acid|Octanoic acid|C8:0|Caprylate"),
    c("FA 10:0", "Fatty Acyls", "Fatty acids", "Saturated FA", "C10H20O2", "HMDB0000511", "Capric acid|Decanoic acid|C10:0|Caprate"),
    c("FA 12:0", "Fatty Acyls", "Fatty acids", "Saturated FA", "C12H24O2", "HMDB0000638", "Lauric acid|Dodecanoic acid|C12:0|Laurate"),
    c("FA 14:0", "Fatty Acyls", "Fatty acids", "Saturated FA", "C14H28O2", "HMDB0000806", "Myristic acid|Tetradecanoic acid|C14:0|Myristate"),
    c("FA 16:0", "Fatty Acyls", "Fatty acids", "Saturated FA", "C16H32O2", "HMDB0000220", "Palmitic acid|Hexadecanoic acid|C16:0|Palmitate"),
    c("FA 16:1", "Fatty Acyls", "Fatty acids", "Monounsaturated FA", "C16H30O2", "HMDB0003229", "Palmitoleic acid|Hexadecenoic acid|C16:1|Palmitoleate"),
    c("FA 18:0", "Fatty Acyls", "Fatty acids", "Saturated FA", "C18H36O2", "HMDB0000827", "Stearic acid|Octadecanoic acid|C18:0|Stearate"),
    c("FA 18:1", "Fatty Acyls", "Fatty acids", "Monounsaturated FA", "C18H34O2", "HMDB0000207", "Oleic acid|Octadecenoic acid|C18:1|Oleate|Vaccenic acid"),
    c("FA 18:2", "Fatty Acyls", "Fatty acids", "Polyunsaturated FA", "C18H32O2", "HMDB0000673", "Linoleic acid|Octadecadienoic acid|C18:2|Linoleate|LA"),
    c("FA 18:3", "Fatty Acyls", "Fatty acids", "Polyunsaturated FA", "C18H30O2", "HMDB0001388", "alpha-Linolenic acid|Linolenic acid|C18:3|ALA"),
    c("FA 20:3", "Fatty Acyls", "Fatty acids", "Polyunsaturated FA", "C20H34O2", "HMDB0002925", "Dihomo-gamma-linolenic acid|DGLA|C20:3"),
    c("FA 20:4", "Fatty Acyls", "Fatty acids", "Polyunsaturated FA", "C20H32O2", "HMDB0001043", "Arachidonic acid|Arachidonate|C20:4|AA"),
    c("FA 20:5", "Fatty Acyls", "Fatty acids", "Polyunsaturated FA", "C20H30O2", "HMDB0001999", "Eicosapentaenoic acid|EPA|C20:5"),
    c("FA 22:5", "Fatty Acyls", "Fatty acids", "Polyunsaturated FA", "C22H34O2", "HMDB0006528", "Docosapentaenoic acid|DPA|C22:5"),
    c("FA 22:6", "Fatty Acyls", "Fatty acids", "Polyunsaturated FA", "C22H32O2", "HMDB0002183", "Docosahexaenoic acid|DHA|C22:6"),
    c("FA 24:0", "Fatty Acyls", "Fatty acids", "Saturated FA", "C24H48O2", "HMDB0002003", "Lignoceric acid|Tetracosanoic acid|C24:0"),
    c("FA 24:1", "Fatty Acyls", "Fatty acids", "Monounsaturated FA", "C24H46O2", "HMDB0002368", "Nervonic acid|Tetracosenoic acid|C24:1"),
    c("PGE2", "Fatty Acyls", "Eicosanoids", "Prostaglandins", "C20H32O5", "HMDB0001220", "Prostaglandin E2|Dinoprostone"),
    c("PGD2", "Fatty Acyls", "Eicosanoids", "Prostaglandins", "C20H32O5", "HMDB0001403", "Prostaglandin D2"),
    c("LTB4", "Fatty Acyls", "Eicosanoids", "Leukotrienes", "C20H32O4", "HMDB0001085", "Leukotriene B4"),

    # --- Fatty Acyls: Acylcarnitines (14) ---
    c("CAR 0:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C7H15NO3", "HMDB0000062", "L-Carnitine|Carnitine|C0"),
    c("CAR 2:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C9H17NO4", "HMDB0000201", "Acetylcarnitine|L-Acetylcarnitine|Acetyl-L-carnitine|C2"),
    c("CAR 3:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C10H19NO4", "HMDB0000824", "Propionylcarnitine|Propionyl-L-carnitine|C3"),
    c("CAR 4:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C11H21NO4", "HMDB0002013", "Butyrylcarnitine|Isobutyrylcarnitine|C4"),
    c("CAR 5:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C12H23NO4", "HMDB0013128", "Valerylcarnitine|Isovalerylcarnitine|C5"),
    c("CAR 6:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C13H25NO4", "HMDB0000756", "Hexanoylcarnitine|C6"),
    c("CAR 8:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C15H29NO4", "HMDB0000791", "Octanoylcarnitine|C8"),
    c("CAR 10:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C17H33NO4", "HMDB0000651", "Decanoylcarnitine|C10"),
    c("CAR 12:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C19H37NO4", "HMDB0002250", "Lauroylcarnitine|Dodecanoylcarnitine|C12"),
    c("CAR 14:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C21H41NO4", "HMDB0005066", "Myristoylcarnitine|Tetradecanoylcarnitine|C14"),
    c("CAR 16:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C23H45NO4", "HMDB0000222", "Palmitoylcarnitine|L-Palmitoylcarnitine|Hexadecanoylcarnitine|C16"),
    c("CAR 18:0", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C25H49NO4", "HMDB0000848", "Stearoylcarnitine|Octadecanoylcarnitine|C18"),
    c("CAR 18:1", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C25H47NO4", "HMDB0005065", "Oleoylcarnitine|Octadecenoylcarnitine|C18:1"),
    c("CAR 18:2", "Fatty Acyls", "Fatty esters", "Acylcarnitines", "C25H45NO4", "HMDB0006469", "Linoleoylcarnitine|C18:2"),

    # --- Sterol Lipids: Sterols, Cholesteryl Esters, Bile Acids, Steroids (18) ---
    c("Cholesterol", "Sterol Lipids", "Sterols", "Cholesterol", "C27H46O", "HMDB0000067", "Chol|FC|Free cholesterol"),
    c("CE 16:0", "Sterol Lipids", "Sterols", "Cholesteryl esters", "C43H76O2", "HMDB0000885", "Cholesteryl palmitate|Cholesteryl ester 16:0"),
    c("CE 18:1", "Sterol Lipids", "Sterols", "Cholesteryl esters", "C45H78O2", "HMDB0000918", "Cholesteryl oleate|Cholesteryl ester 18:1"),
    c("CE 18:2", "Sterol Lipids", "Sterols", "Cholesteryl esters", "C45H76O2", "HMDB0000610", "Cholesteryl linoleate|Cholesteryl ester 18:2"),
    c("CE 20:4", "Sterol Lipids", "Sterols", "Cholesteryl esters", "C47H76O2", "HMDB0006726", "Cholesteryl arachidonate|Cholesteryl ester 20:4"),
    c("7-Dehydrocholesterol", "Sterol Lipids", "Sterols", "Cholesterol", "C27H44O", "HMDB0000032", "7-DHC|Provitamin D3"),
    c("Desmosterol", "Sterol Lipids", "Sterols", "Cholesterol", "C27H44O", "HMDB0002719", "24-Dehydrocholesterol"),
    c("Cholic acid", "Sterol Lipids", "Bile acids", "Primary bile acids", "C24H40O5", "HMDB0000619", "Cholate|CA"),
    c("Chenodeoxycholic acid", "Sterol Lipids", "Bile acids", "Primary bile acids", "C24H40O4", "HMDB0000518", "Chenodeoxycholate|CDCA"),
    c("Deoxycholic acid", "Sterol Lipids", "Bile acids", "Secondary bile acids", "C24H40O4", "HMDB0000626", "Deoxycholate|DCA"),
    c("Lithocholic acid", "Sterol Lipids", "Bile acids", "Secondary bile acids", "C24H40O3", "HMDB0000761", "Lithocholate|LCA"),
    c("Ursodeoxycholic acid", "Sterol Lipids", "Bile acids", "Secondary bile acids", "C24H40O4", "HMDB0000946", "Ursodeoxycholate|UDCA"),
    c("Glycocholic acid", "Sterol Lipids", "Bile acids", "Conjugated bile acids", "C26H43NO6", "HMDB0000138", "Glycocholate|GCA"),
    c("Taurocholic acid", "Sterol Lipids", "Bile acids", "Conjugated bile acids", "C26H45NO7S", "HMDB0000036", "Taurocholate|TCA"),
    c("Cortisol", "Sterol Lipids", "Steroids", "Glucocorticoids", "C21H30O5", "HMDB0000063", "Hydrocortisone"),
    c("Corticosterone", "Sterol Lipids", "Steroids", "Glucocorticoids", "C21H30O4", "HMDB0001547", "17-Deoxycortisol"),
    c("Progesterone", "Sterol Lipids", "Steroids", "Progestogens", "C21H30O2", "HMDB0001830", "P4"),
    c("Testosterone", "Sterol Lipids", "Steroids", "Androgens", "C19H28O2", "HMDB0000234", "Androstanolone"),

    # --- Glycerophospholipids & Glycerolipids (23) ---
    c("PC 16:0_18:1", "Glycerophospholipids", "Glycerophosphocholines", "PC", "C42H82NO8P", "HMDB0007972", "POPC|1-palmitoyl-2-oleoyl-sn-glycero-3-phosphocholine"),
    c("PC 16:0_18:2", "Glycerophospholipids", "Glycerophosphocholines", "PC", "C42H80NO8P", "HMDB0007973", "PLPC"),
    c("PC 18:0_18:1", "Glycerophospholipids", "Glycerophosphocholines", "PC", "C44H86NO8P", "HMDB0008038", "SOPC"),
    c("PC 18:0_18:2", "Glycerophospholipids", "Glycerophosphocholines", "PC", "C44H84NO8P", "HMDB0008039", "SLPC"),
    c("PC 16:0_20:4", "Glycerophospholipids", "Glycerophosphocholines", "PC", "C44H80NO8P", "HMDB0007982", "PAPC"),
    c("PC 18:0_22:6", "Glycerophospholipids", "Glycerophosphocholines", "PC", "C48H84NO8P", "HMDB0008057", "SDPC"),
    c("LPC 16:0", "Glycerophospholipids", "Glycerophosphocholines", "LPC", "C24H50NO7P", "HMDB0010382", "1-Palmitoyl-LPC|LysoPC 16:0"),
    c("LPC 18:0", "Glycerophospholipids", "Glycerophosphocholines", "LPC", "C26H54NO7P", "HMDB0010384", "1-Stearoyl-LPC|LysoPC 18:0"),
    c("LPC 18:1", "Glycerophospholipids", "Glycerophosphocholines", "LPC", "C26H52NO7P", "HMDB0002815", "1-Oleoyl-LPC|LysoPC 18:1"),
    c("LPC 18:2", "Glycerophospholipids", "Glycerophosphocholines", "LPC", "C26H50NO7P", "HMDB0010386", "1-Linoleoyl-LPC|LysoPC 18:2"),
    c("LPC 20:4", "Glycerophospholipids", "Glycerophosphocholines", "LPC", "C28H50NO7P", "HMDB0010395", "1-Arachidonoyl-LPC|LysoPC 20:4"),
    c("PE 16:0_18:1", "Glycerophospholipids", "Glycerophosphoethanolamines", "PE", "C39H76NO8P", "HMDB0008927", "POPE"),
    c("PE 18:0_20:4", "Glycerophospholipids", "Glycerophosphoethanolamines", "PE", "C43H78NO8P", "HMDB0008991", "SAPE"),
    c("PE P-18:0_20:4", "Glycerophospholipids", "Glycerophosphoethanolamines", "PE-P", "C43H78NO7P", "HMDB0011376", "Plasmenyl-PE 18:0/20:4"),
    c("LPE 18:0", "Glycerophospholipids", "Glycerophosphoethanolamines", "LPE", "C23H48NO7P", "HMDB0011130", "1-Stearoyl-LPE|LysoPE 18:0"),
    c("LPE 18:1", "Glycerophospholipids", "Glycerophosphoethanolamines", "LPE", "C23H46NO7P", "HMDB0011506", "1-Oleoyl-LPE|LysoPE 18:1"),
    c("PS 18:0_18:1", "Glycerophospholipids", "Glycerophosphoserines", "PS", "C42H80NO10P", "HMDB0012379", "SOPS"),
    c("PI 18:0_20:4", "Glycerophospholipids", "Glycerophosphoinositols", "PI", "C47H83O13P", "HMDB0009789", "SAPI"),
    c("PG 16:0_18:1", "Glycerophospholipids", "Glycerophosphoglycerols", "PG", "C40H77O10P", "HMDB0010574", "POPG"),
    c("PA 16:0_18:1", "Glycerophospholipids", "Glycerophosphates", "PA", "C37H71O8P", "HMDB0007860", "POPA"),
    c("TG 16:0_18:1_18:1", "Glycerolipids", "Triacylglycerols", "TG", "C55H102O6", "HMDB0005377", "TAG 16:0_18:1_18:1|Triolein palmitate"),
    c("DG 16:0_18:1", "Glycerolipids", "Diacylglycerols", "DG", "C37H70O5", "HMDB0007102", "DAG 16:0_18:1"),
    c("MG 18:1", "Glycerolipids", "Monoacylglycerols", "MG", "C21H40O4", "HMDB0011567", "Monoolein|2-Oleoylglycerol|MAG 18:1"),

    # --- Sphingolipids (12) ---
    c("SPB 18:1;O2", "Sphingolipids", "Sphingoid bases", "Sphingosine", "C18H37NO2", "HMDB0000252", "Sphingosine|D-erythro-Sphingosine"),
    c("SPB 18:0;O2", "Sphingolipids", "Sphingoid bases", "Sphinganine", "C18H39NO2", "HMDB0000269", "Sphinganine|Dihydrosphingosine"),
    c("S1P d18:1", "Sphingolipids", "Sphingoid bases", "Sphingoid-1-phosphate", "C18H38NO5P", "HMDB0000277", "Sphingosine-1-phosphate|Sphingosine 1-phosphate|S1P"),
    c("Cer 18:1;O2/16:0", "Sphingolipids", "Ceramides", "Ceramide", "C34H67NO3", "HMDB0004949", "C16 Ceramide|Ceramide (d18:1/16:0)"),
    c("Cer 18:1;O2/18:0", "Sphingolipids", "Ceramides", "Ceramide", "C36H71NO3", "HMDB0004950", "C18 Ceramide|Ceramide (d18:1/18:0)"),
    c("Cer 18:1;O2/24:0", "Sphingolipids", "Ceramides", "Ceramide", "C42H83NO3", "HMDB0004956", "C24 Ceramide|Ceramide (d18:1/24:0)"),
    c("Cer 18:1;O2/24:1", "Sphingolipids", "Ceramides", "Ceramide", "C42H81NO3", "HMDB0004953", "C24:1 Ceramide|Nervonoyl ceramide"),
    c("SM 18:1;O2/16:0", "Sphingolipids", "Phosphosphingolipids", "Sphingomyelin", "C39H79N2O6P", "HMDB0010169", "C16 Sphingomyelin|SM(d18:1/16:0)"),
    c("SM 18:1;O2/18:0", "Sphingolipids", "Phosphosphingolipids", "Sphingomyelin", "C41H83N2O6P", "HMDB0001348", "C18 Sphingomyelin|SM(d18:1/18:0)"),
    c("SM 18:1;O2/24:1", "Sphingolipids", "Phosphosphingolipids", "Sphingomyelin", "C47H93N2O6P", "HMDB0012107", "C24:1 Sphingomyelin|SM(d18:1/24:1)"),
    c("HexCer 18:1;O2/16:0", "Sphingolipids", "Neutral glycosphingolipids", "HexCer", "C40H77NO8", "HMDB0004974", "Glucosylceramide (d18:1/16:0)|C16 GlcCer"),
    c("LacCer 18:1;O2/16:0", "Sphingolipids", "Neutral glycosphingolipids", "LacCer", "C46H87NO13", "HMDB0004866", "Lactosylceramide (d18:1/16:0)|C16 LacCer"),

    # --- Central Carbon: Carbohydrates, Glycolysis & TCA Cycle (19) ---
    c("D-Glucose", "Carbohydrates", "Monosaccharides", "Hexoses", "C6H12O6", "HMDB0000122", "Glucose|Dextrose|Glc"),
    c("D-Fructose", "Carbohydrates", "Monosaccharides", "Hexoses", "C6H12O6", "HMDB0000660", "Fructose|Levulose"),
    c("D-Galactose", "Carbohydrates", "Monosaccharides", "Hexoses", "C6H12O6", "HMDB0000143", "Galactose"),
    c("Glucose 6-phosphate", "Carbohydrates", "Monosaccharides", "Sugar phosphates", "C6H13O9P", "HMDB0001401", "D-Glucose 6-phosphate|G6P"),
    c("Fructose 6-phosphate", "Carbohydrates", "Monosaccharides", "Sugar phosphates", "C6H13O9P", "HMDB0000124", "D-Fructose 6-phosphate|F6P"),
    c("Fructose 1,6-bisphosphate", "Carbohydrates", "Monosaccharides", "Sugar phosphates", "C6H14O12P2", "HMDB0001058", "FBP|F1,6BP"),
    c("Pyruvic acid", "Organic Acids", "Keto acids", "Alpha-keto acids", "C3H4O3", "HMDB0000243", "Pyruvate|2-Oxopropanoic acid"),
    c("L-Lactic acid", "Organic Acids", "Hydroxy acids", "Alpha-hydroxy acids", "C3H6O3", "HMDB0000190", "Lactate|L-Lactate|Lactic acid"),
    c("Citric acid", "Organic Acids", "Tricarboxylic acids", "TCA acids", "C6H8O7", "HMDB0000094", "Citrate"),
    c("Isocitric acid", "Organic Acids", "Tricarboxylic acids", "TCA acids", "C6H8O7", "HMDB0000193", "Isocitrate|D-Isocitric acid"),
    c("alpha-Ketoglutaric acid", "Organic Acids", "Keto acids", "TCA acids", "C5H6O5", "HMDB0000208", "alpha-Ketoglutarate|2-Oxoglutarate|AKG|2-Oxoglutaric acid"),
    c("Succinic acid", "Organic Acids", "Dicarboxylic acids", "TCA acids", "C4H6O4", "HMDB0000254", "Succinate|Butanedioic acid"),
    c("Fumaric acid", "Organic Acids", "Dicarboxylic acids", "TCA acids", "C4H4O4", "HMDB0000134", "Fumarate"),
    c("L-Malic acid", "Organic Acids", "Hydroxy acids", "TCA acids", "C4H6O5", "HMDB0000156", "Malate|L-Malate|Malic acid"),
    c("Oxaloacetic acid", "Organic Acids", "Keto acids", "TCA acids", "C4H4O5", "HMDB0000223", "Oxaloacetate|OAA"),
    c("cis-Aconitic acid", "Organic Acids", "Tricarboxylic acids", "TCA acids", "C6H6O6", "HMDB0000072", "cis-Aconitate|Aconitate"),
    c("Glycerol", "Organic Oxygen Compounds", "Polyols", "Triols", "C3H8O3", "HMDB0000131", "Glycerine"),
    c("Glycerol 3-phosphate", "Organic Acids", "Organophosphates", "Glycerophosphates", "C3H9O6P", "HMDB0000126", "sn-Glycerol 3-phosphate|G3P"),
    c("myo-Inositol", "Organic Oxygen Compounds", "Polyols", "Cyclitols", "C6H12O6", "HMDB0000211", "Inositol"),

    # --- Amino Acids & Nitrogen Metabolites (35) ---
    c("L-Alanine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C3H7NO2", "HMDB0000161", "Alanine|Ala"),
    c("L-Arginine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C6H14N4O2", "HMDB0000517", "Arginine|Arg"),
    c("L-Asparagine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C4H8N2O3", "HMDB0000168", "Asparagine|Asn"),
    c("L-Aspartic acid", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C4H7NO4", "HMDB0000191", "Aspartate|L-Aspartate|Aspartic acid|Asp"),
    c("L-Cysteine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C3H7NO2S", "HMDB0000574", "Cysteine|Cys"),
    c("L-Glutamic acid", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C5H9NO4", "HMDB0000148", "Glutamate|L-Glutamate|Glutamic acid|Glu"),
    c("L-Glutamine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C5H10N2O3", "HMDB0000641", "Glutamine|Gln"),
    c("Glycine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C2H5NO2", "HMDB0000123", "Gly|Aminoacetic acid"),
    c("L-Histidine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C6H9N3O2", "HMDB0000177", "Histidine|His"),
    c("L-Isoleucine", "Amino Acids & Peptides", "Amino acids", "Branched-chain amino acids", "C6H13NO2", "HMDB0000172", "Isoleucine|Ile"),
    c("L-Leucine", "Amino Acids & Peptides", "Amino acids", "Branched-chain amino acids", "C6H13NO2", "HMDB0000687", "Leucine|Leu"),
    c("L-Lysine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C6H14N2O2", "HMDB0000182", "Lysine|Lys"),
    c("L-Methionine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C5H11NO2S", "HMDB0000696", "Methionine|Met"),
    c("L-Phenylalanine", "Amino Acids & Peptides", "Amino acids", "Aromatic amino acids", "C9H11NO2", "HMDB0000159", "Phenylalanine|Phe"),
    c("L-Proline", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C5H9NO2", "HMDB0000162", "Proline|Pro"),
    c("L-Serine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C3H7NO3", "HMDB0000187", "Serine|Ser"),
    c("L-Threonine", "Amino Acids & Peptides", "Amino acids", "Alpha amino acids", "C4H9NO3", "HMDB0000167", "Threonine|Thr"),
    c("L-Tryptophan", "Amino Acids & Peptides", "Amino acids", "Aromatic amino acids", "C11H12N2O2", "HMDB0000929", "Tryptophan|Trp"),
    c("L-Tyrosine", "Amino Acids & Peptides", "Amino acids", "Aromatic amino acids", "C9H11NO3", "HMDB0000158", "Tyrosine|Tyr"),
    c("L-Valine", "Amino Acids & Peptides", "Amino acids", "Branched-chain amino acids", "C5H11NO2", "HMDB0000883", "Valine|Val"),
    c("Taurine", "Organic Acids", "Sulfonic acids", "Amino sulfonic acids", "C2H7NO3S", "HMDB0000251", "2-Aminoethanesulfonic acid"),
    c("Ornithine", "Amino Acids & Peptides", "Amino acids", "Urea cycle amino acids", "C5H12N2O2", "HMDB0000214", "L-Ornithine|Orn"),
    c("L-Citrulline", "Amino Acids & Peptides", "Amino acids", "Urea cycle amino acids", "C6H13N3O3", "HMDB0000904", "Citrulline|Cit"),
    c("L-Kynurenine", "Amino Acids & Peptides", "Amino acids", "Tryptophan metabolites", "C10H12N2O3", "HMDB0000684", "Kynurenine|Kyn"),
    c("Glutathione", "Amino Acids & Peptides", "Peptides", "Tripeptides", "C10H17N3O6S", "HMDB0000125", "GSH|Reduced glutathione"),
    c("Glutathione disulfide", "Amino Acids & Peptides", "Peptides", "Disulfides", "C20H32N6O12S2", "HMDB0003337", "GSSG|Oxidized glutathione"),
    c("Betaine", "Amino Acids & Peptides", "Amino acids", "Trimethylamino acids", "C5H11NO2", "HMDB0000043", "Trimethylglycine|TMG"),
    c("Choline", "Organic Nitrogen Compounds", "Quaternary ammonium salts", "Cholines", "C5H14NO", "HMDB0000097", "Free choline"),
    c("Creatine", "Amino Acids & Peptides", "Amino acids", "Guanidino compounds", "C4H9N3O2", "HMDB0000064", "Cr"),
    c("Creatinine", "Amino Acids & Peptides", "Amino acids", "Imidazolones", "C4H7N3O", "HMDB0000562", "Crn"),
    c("Urea", "Organic Nitrogen Compounds", "Carbamides", "Ureas", "CH4N2O", "HMDB0000294", "Carbamide"),
    c("Uric acid", "Nucleic Acids", "Purines", "Oxypurines", "C5H4N4O3", "HMDB0000289", "Urate"),
    c("4-Aminobutyric acid", "Amino Acids & Peptides", "Amino acids", "Gamma amino acids", "C4H9NO2", "HMDB0000112", "GABA|gamma-Aminobutyric acid"),
    c("Dopamine", "Benzenoids", "Catecholamines", "Phenethylamines", "C8H11NO2", "HMDB0000073", "3-Hydroxytyramine|DA"),
    c("Serotonin", "Organoheterocyclic Compounds", "Indoles", "Tryptamines", "C10H12N2O", "HMDB0000259", "5-Hydroxytryptamine|5-HT"),

    # --- Nucleotides, Nucleosides & Cofactors (21) ---
    c("ATP", "Nucleic Acids", "Purine nucleotides", "Ribonucleotides", "C10H16N5O13P3", "HMDB0000538", "Adenosine triphosphate"),
    c("ADP", "Nucleic Acids", "Purine nucleotides", "Ribonucleotides", "C10H15N5O10P2", "HMDB0001341", "Adenosine diphosphate"),
    c("AMP", "Nucleic Acids", "Purine nucleotides", "Ribonucleotides", "C10H14N5O7P", "HMDB0000045", "Adenosine monophosphate"),
    c("GTP", "Nucleic Acids", "Purine nucleotides", "Ribonucleotides", "C10H16N5O14P3", "HMDB0001273", "Guanosine triphosphate"),
    c("NAD+", "Nucleic Acids", "Dinucleotides", "Pyridine nucleotides", "C21H28N7O14P2", "HMDB0000902", "NAD|Nicotinamide adenine dinucleotide"),
    c("NADH", "Nucleic Acids", "Dinucleotides", "Pyridine nucleotides", "C21H29N7O14P2", "HMDB0001487", "Reduced NAD"),
    c("NADP+", "Nucleic Acids", "Dinucleotides", "Pyridine nucleotides", "C21H29N7O17P3", "HMDB0000217", "NADP|Nicotinamide adenine dinucleotide phosphate"),
    c("NADPH", "Nucleic Acids", "Dinucleotides", "Pyridine nucleotides", "C21H30N7O17P3", "HMDB0000221", "Reduced NADP"),
    c("FAD", "Nucleic Acids", "Dinucleotides", "Flavin nucleotides", "C27H33N9O15P2", "HMDB0001248", "Flavin adenine dinucleotide"),
    c("Coenzyme A", "Nucleic Acids", "Coenzymes", "Pantetheine coenzymes", "C21H36N7O16P3S", "HMDB0001423", "CoA|CoASH"),
    c("Acetyl-CoA", "Fatty Acyls", "Fatty acyl thioesters", "Acyl-CoAs", "C23H38N7O17P3S", "HMDB0001206", "Acetyl coenzyme A"),
    c("Adenosine", "Nucleic Acids", "Purine nucleosides", "Ribonucleosides", "C10H13N5O4", "HMDB0000050", "Ado"),
    c("Inosine", "Nucleic Acids", "Purine nucleosides", "Ribonucleosides", "C10H12N4O5", "HMDB0000195", "Ino"),
    c("Hypoxanthine", "Nucleic Acids", "Purines", "Oxypurines", "C5H4N4O", "HMDB0000157", "6-Hydroxypurine"),
    c("Xanthine", "Nucleic Acids", "Purines", "Oxypurines", "C5H4N4O2", "HMDB0000292", "2,6-Dioxopurine"),
    c("Uracil", "Nucleic Acids", "Pyrimidines", "Pyrimidones", "C4H4N2O2", "HMDB0000300", "Ura"),
    c("Uridine", "Nucleic Acids", "Pyrimidine nucleosides", "Ribonucleosides", "C9H12N2O6", "HMDB0000296", "Urd"),
    c("Cytidine", "Nucleic Acids", "Pyrimidine nucleosides", "Ribonucleosides", "C9H13N3O5", "HMDB0000089", "Cyd"),
    c("Guanosine", "Nucleic Acids", "Purine nucleosides", "Ribonucleosides", "C10H13N5O5", "HMDB0000133", "Guo"),
    c("S-Adenosylmethionine", "Nucleic Acids", "Purine nucleosides", "Sulphonium nucleosides", "C15H22N6O5S", "HMDB0001185", "SAM|AdoMet"),
    c("S-Adenosylhomocysteine", "Nucleic Acids", "Purine nucleosides", "Thioether nucleosides", "C14H20N6O5S", "HMDB0000939", "SAH|AdoHcy")
  )

  mat <- do.call(rbind, rows)
  data.frame(
    canonical_refmet = as.character(mat[, 1L]),
    super_class = as.character(mat[, 2L]),
    main_class = as.character(mat[, 3L]),
    sub_class = as.character(mat[, 4L]),
    formula_hint = as.character(mat[, 5L]),
    hmdb_id = as.character(mat[, 6L]),
    synonyms = as.character(mat[, 7L]),
    stringsAsFactors = FALSE
  )
}

#' Harmonize metabolite and lipid shorthand identifiers to RefMet conventions (A-PM-17)
#'
#' Normalizes lipid class synonyms (`TAG->TG`, `DAG->DG`, `MAG->MG`,
#' `Ceramide->Cer`, `LysoPC->LPC`, `PC-O->PC O-`, `PE-P->PE P-`, etc.), lipid
#' shorthand formatting (`PC(16:0_18:1)` / `PC 16:0/18:1` -> `PC 16:0_18:1`,
#' `Cer(d18:1/16:0)` -> `Cer 18:1;O2/16:0`), curated metabolite synonyms, and
#' HMDB identifiers (`HMDB0000122 -> D-Glucose`), while tracking
#' `duplicate_group` collisions when multiple input IDs map to the same
#' canonical RefMet identifier.
#'
#' @param ids Atomic vector of input metabolite/lipid identifiers.
#' @return A list with `table` (`data.frame(input_id, canonical_refmet,
#'   match_type, confidence, super_class, main_class, sub_class,
#'   duplicate_group)`) and `summary` (`n_total`, `n_mapped`, `pct_mapped`,
#'   `n_collisions`, `by_match_type`, `by_super_class`).
ts_refmet_harmonize_ids <- function(ids) {
  if (is.null(ids) || !is.atomic(ids) || is.matrix(ids) || length(ids) == 0L) {
    stop(errorCondition(
      paste0("ts_refmet_harmonize_ids() exige un vecteur atomique non vide d'identifiants."),
      class = "refmet_harmonizer_error"
    ))
  }

  ids_chr <- as.character(ids)
  dict <- ts_refmet_curated_dictionary()

  # Exact & lowercase canonical dictionary maps
  exact_idx <- stats::setNames(seq_len(nrow(dict)), dict$canonical_refmet)
  lower_canon_idx <- stats::setNames(seq_len(nrow(dict)), tolower(dict$canonical_refmet))

  # HMDB lookup (normalized 11-char HMDB IDs)
  hmdb_valid <- !is.na(dict$hmdb_id) & nzchar(dict$hmdb_id)
  hmdb_idx <- stats::setNames(which(hmdb_valid), toupper(dict$hmdb_id[hmdb_valid]))

  # Synonym lookup (lowercase trimmed)
  syn_map <- integer(0)
  for (ri in seq_len(nrow(dict))) {
    syns <- trimws(strsplit(dict$synonyms[ri], "|", fixed = TRUE)[[1L]])
    syns <- syns[nzchar(syns)]
    for (sy in syns) {
      k <- tolower(sy)
      if (!k %in% names(syn_map)) syn_map[[k]] <- ri
    }
  }

  # Class-level RefMet taxonomy fallback for general lipid shorthand
  class_tax <- list(
    "PC"     = c("Glycerophospholipids", "Glycerophosphocholines", "PC"),
    "PC O-"  = c("Glycerophospholipids", "Glycerophosphocholines", "PC-O"),
    "PC P-"  = c("Glycerophospholipids", "Glycerophosphocholines", "PC-P"),
    "LPC"    = c("Glycerophospholipids", "Glycerophosphocholines", "LPC"),
    "LPC O-" = c("Glycerophospholipids", "Glycerophosphocholines", "LPC-O"),
    "LPC P-" = c("Glycerophospholipids", "Glycerophosphocholines", "LPC-P"),
    "PE"     = c("Glycerophospholipids", "Glycerophosphoethanolamines", "PE"),
    "PE O-"  = c("Glycerophospholipids", "Glycerophosphoethanolamines", "PE-O"),
    "PE P-"  = c("Glycerophospholipids", "Glycerophosphoethanolamines", "PE-P"),
    "LPE"    = c("Glycerophospholipids", "Glycerophosphoethanolamines", "LPE"),
    "LPE O-" = c("Glycerophospholipids", "Glycerophosphoethanolamines", "LPE-O"),
    "LPE P-" = c("Glycerophospholipids", "Glycerophosphoethanolamines", "LPE-P"),
    "PS"     = c("Glycerophospholipids", "Glycerophosphoserines", "PS"),
    "LPS"    = c("Glycerophospholipids", "Glycerophosphoserines", "LPS"),
    "PI"     = c("Glycerophospholipids", "Glycerophosphoinositols", "PI"),
    "LPI"    = c("Glycerophospholipids", "Glycerophosphoinositols", "LPI"),
    "PG"     = c("Glycerophospholipids", "Glycerophosphoglycerols", "PG"),
    "LPG"    = c("Glycerophospholipids", "Glycerophosphoglycerols", "LPG"),
    "BMP"    = c("Glycerophospholipids", "Glycerophosphoglycerols", "BMP"),
    "PA"     = c("Glycerophospholipids", "Glycerophosphates", "PA"),
    "LPA"    = c("Glycerophospholipids", "Glycerophosphates", "LPA"),
    "CL"     = c("Glycerophospholipids", "Glycerophosphoglycerophosphoglycerols", "CL"),
    "TG"     = c("Glycerolipids", "Triacylglycerols", "TG"),
    "DG"     = c("Glycerolipids", "Diacylglycerols", "DG"),
    "MG"     = c("Glycerolipids", "Monoacylglycerols", "MG"),
    "Cer"    = c("Sphingolipids", "Ceramides", "Ceramide"),
    "SM"     = c("Sphingolipids", "Phosphosphingolipids", "Sphingomyelin"),
    "HexCer" = c("Sphingolipids", "Neutral glycosphingolipids", "HexCer"),
    "LacCer" = c("Sphingolipids", "Neutral glycosphingolipids", "LacCer"),
    "SPB"    = c("Sphingolipids", "Sphingoid bases", "Sphingoid base"),
    "S1P"    = c("Sphingolipids", "Sphingoid bases", "Sphingoid-1-phosphate"),
    "FA"     = c("Fatty Acyls", "Fatty acids", "FA"),
    "CAR"    = c("Fatty Acyls", "Fatty esters", "Acylcarnitines"),
    "CE"     = c("Sterol Lipids", "Sterols", "Cholesteryl esters")
  )

  cls_syn_map <- c(
    "PC" = "PC", "LPC" = "LPC", "LYSOP" = "LPC", "LYSOPC" = "LPC", "LYSO-PC" = "LPC",
    "PE" = "PE", "LPE" = "LPE", "LYSOPE" = "LPE", "LYSO-PE" = "LPE",
    "PS" = "PS", "LPS" = "LPS", "LYSOPS" = "LPS", "LYSO-PS" = "LPS",
    "PI" = "PI", "LPI" = "LPI", "LYSOPI" = "LPI", "LYSO-PI" = "LPI",
    "PG" = "PG", "LPG" = "LPG", "LYSOPTG" = "LPG", "LYSOPG" = "LPG", "LYSO-PG" = "LPG",
    "PA" = "PA", "LPA" = "LPA", "LYSOPA" = "LPA", "LYSO-PA" = "LPA",
    "BMP" = "BMP", "CL" = "CL", "CARDIOLIPIN" = "CL",
    "PC-O" = "PC O-", "PCO" = "PC O-", "PC-P" = "PC P-", "PCP" = "PC P-",
    "PE-O" = "PE O-", "PEO" = "PE O-", "PE-P" = "PE P-", "PEP" = "PE P-",
    "LPC-O" = "LPC O-", "LPC-P" = "LPC P-", "LPE-O" = "LPE O-", "LPE-P" = "LPE P-",
    "TG" = "TG", "TAG" = "TG", "TRIACYLGLYCEROL" = "TG",
    "DG" = "DG", "DAG" = "DG", "DIACYLGLYCEROL" = "DG",
    "MG" = "MG", "MAG" = "MG", "MONOACYLGLYCEROL" = "MG",
    "CER" = "Cer", "CERAMIDE" = "Cer",
    "SM" = "SM", "SPHINGOMYELIN" = "SM",
    "HEXCER" = "HexCer", "HEXOSYLCERAMIDE" = "HexCer", "GLCCER" = "HexCer", "GALCER" = "HexCer",
    "LACCER" = "LacCer", "LACTOSYLCERAMIDE" = "LacCer",
    "SPB" = "SPB", "S1P" = "S1P",
    "FA" = "FA", "FFA" = "FA",
    "CAR" = "CAR", "AC" = "CAR", "ACYLCARNITINE" = "CAR",
    "CE" = "CE", "CHE" = "CE"
  )

  n <- length(ids_chr)
  canon_out <- rep(NA_character_, n)
  match_out <- rep("unmapped", n)
  conf_out <- rep(0.0, n)
  super_out <- rep(NA_character_, n)
  main_out <- rep(NA_character_, n)
  sub_out <- rep(NA_character_, n)

  for (i in seq_len(n)) {
    raw_s <- ids_chr[i]
    if (is.na(raw_s)) next
    s <- trimws(raw_s)
    if (!nzchar(s)) next

    # 1. Exact canonical match in curated dictionary
    if (s %in% names(exact_idx)) {
      ri <- exact_idx[[s]]
      canon_out[i] <- dict$canonical_refmet[ri]
      match_out[i] <- "exact_refmet"
      conf_out[i] <- 1.0
      super_out[i] <- dict$super_class[ri]
      main_out[i] <- dict$main_class[ri]
      sub_out[i] <- dict$sub_class[ri]
      next
    }

    # 2. HMDB ID lookup (supports 9-char legacy and 11-char canonical)
    xu <- toupper(s)
    hmdb_norm <- if (grepl("^HMDB\\d{5,7}$", xu, perl = TRUE)) {
      paste0("HMDB", sprintf("%07d", as.integer(sub("^HMDB", "", xu))))
    } else {
      NA_character_
    }
    if (!is.na(hmdb_norm) && hmdb_norm %in% names(hmdb_idx)) {
      ri <- hmdb_idx[[hmdb_norm]]
      canon_out[i] <- dict$canonical_refmet[ri]
      match_out[i] <- "hmdb_mapped"
      conf_out[i] <- 1.0
      super_out[i] <- dict$super_class[ri]
      main_out[i] <- dict$main_class[ri]
      sub_out[i] <- dict$sub_class[ri]
      next
    }

    # 3. Lipid shorthand normalization (before synonym fallback so FA(16:0) -> shorthand_normalized)
    sh <- NULL
    if (grepl("\\d+:\\d+", s, perl = TRUE)) {
      m <- regmatches(s, regexec(
        "^([A-Za-z][A-Za-z0-9-]*(?:\\s+[OP]-)?)(?:\\s*\\((.*)\\)|\\s+(.+)|(\\d+:\\d+.*))$",
        s, perl = TRUE
      ))[[1L]]
      if (length(m) >= 2L && nzchar(m[2L])) {
        raw_cls <- trimws(m[2L])
        raw_body <- trimws(paste0(m[3L], m[4L], m[5L]))
        if (nzchar(raw_body) && grepl("\\d+:\\d+", raw_body, perl = TRUE)) {
          cls_key <- toupper(gsub("\\s+", " ", raw_cls))
          ether_prefix <- ""
          if (grepl("^[A-Z]+\\s+[OP]-$", cls_key, perl = TRUE)) {
            base_cls <- sub("\\s+[OP]-$", "", cls_key)
            ether_prefix <- sub("^[A-Z]+\\s+", "", cls_key)
            cls_key <- base_cls
          }
          canon_cls <- unname(cls_syn_map[cls_key])
          if (!is.na(canon_cls)) {
            if (nzchar(ether_prefix) && !grepl(" [OP]-$", canon_cls)) {
              canon_cls <- paste0(canon_cls, " ", ether_prefix)
            }
            if (grepl("^[OP]-", raw_body, perl = TRUE) && !grepl(" [OP]-$", canon_cls)) {
              ether_tag <- substr(raw_body, 1L, 2L)
              raw_body <- sub("^[OP]-", "", raw_body, perl = TRUE)
              canon_cls <- paste0(canon_cls, " ", ether_tag)
            }
            clean_body <- trimws(gsub("\\(\\d+[ZE](?:,\\d+[ZE])*\\)", "", raw_body, perl = TRUE))
            parts <- strsplit(clean_body, "[/_]", perl = TRUE)[[1L]]
            parts <- trimws(parts)
            parts <- parts[nzchar(parts)]

            if (canon_cls %in% c("Cer", "SM", "HexCer", "LacCer", "SPB")) {
              if (length(parts) >= 1L && grepl("^[dtm]\\d+:\\d+", parts[1L], perl = TRUE)) {
                bcode <- substr(parts[1L], 1L, 1L)
                oh_tag <- if (identical(bcode, "d")) ";O2" else if (identical(bcode, "t")) ";O3" else ";O"
                parts[1L] <- paste0(sub("^[dtm]", "", parts[1L]), oh_tag)
                canon_body <- paste(parts, collapse = "/")
              } else if (length(parts) >= 2L && grepl(";O\\d*$", parts[1L], perl = TRUE)) {
                canon_body <- paste(parts, collapse = "/")
              } else {
                canon_body <- paste(parts, collapse = "_")
              }
              sh <- list(canonical = paste0(canon_cls, " ", canon_body), class_key = canon_cls)
            } else if (length(parts) >= 1L && all(grepl("^\\d+:\\d+(?:;O\\d*)?$", parts, perl = TRUE))) {
              canon_body <- paste(parts, collapse = "_")
              canon_id_sh <- if (grepl(" [OP]-$", canon_cls)) {
                paste0(canon_cls, canon_body)
              } else {
                paste0(canon_cls, " ", canon_body)
              }
              sh <- list(canonical = canon_id_sh, class_key = canon_cls)
            }
          }
        }
      }
    }
    if (!is.null(sh)) {
      canon_id <- sh$canonical
      canon_out[i] <- canon_id
      if (identical(s, canon_id)) {
        match_out[i] <- "exact_refmet"
        conf_out[i] <- 1.0
      } else {
        match_out[i] <- "shorthand_normalized"
        conf_out[i] <- 0.95
      }
      if (canon_id %in% names(exact_idx)) {
        ri <- exact_idx[[canon_id]]
        super_out[i] <- dict$super_class[ri]
        main_out[i] <- dict$main_class[ri]
        sub_out[i] <- dict$sub_class[ri]
      } else if (sh$class_key %in% names(class_tax)) {
        tx <- class_tax[[sh$class_key]]
        super_out[i] <- tx[1L]
        main_out[i] <- tx[2L]
        sub_out[i] <- tx[3L]
      }
      next
    }

    # 4. Curated dictionary case-insensitive canonical or synonym match
    sk <- tolower(gsub("\\s+", " ", s))
    ri <- NA_integer_
    if (sk %in% names(lower_canon_idx)) {
      ri <- lower_canon_idx[[sk]]
    } else if (sk %in% names(syn_map)) {
      ri <- syn_map[[sk]]
    }
    if (!is.na(ri)) {
      canon_out[i] <- dict$canonical_refmet[ri]
      match_out[i] <- "synonym"
      conf_out[i] <- 0.90
      super_out[i] <- dict$super_class[ri]
      main_out[i] <- dict$main_class[ri]
      sub_out[i] <- dict$sub_class[ri]
    }
  }

  # Track duplicate_group collisions among mapped canonical RefMet IDs
  dup_group <- rep(NA_integer_, n)
  mapped_idx <- which(!is.na(canon_out) & nzchar(canon_out))
  if (length(mapped_idx) > 0L) {
    counts <- table(canon_out[mapped_idx])
    colliding <- names(counts)[counts >= 2L]
    if (length(colliding) > 0L) {
      # Deterministic group IDs ordered by first appearance
      seen_colliding <- unique(canon_out[mapped_idx][canon_out[mapped_idx] %in% colliding])
      grp_lookup <- stats::setNames(seq_along(seen_colliding), seen_colliding)
      hit <- mapped_idx[canon_out[mapped_idx] %in% colliding]
      dup_group[hit] <- unname(grp_lookup[canon_out[hit]])
    }
  }

  tbl <- data.frame(
    input_id = ids_chr,
    canonical_refmet = canon_out,
    match_type = match_out,
    confidence = conf_out,
    super_class = super_out,
    main_class = main_out,
    sub_class = sub_out,
    duplicate_group = dup_group,
    stringsAsFactors = FALSE
  )

  match_levels <- c("exact_refmet", "shorthand_normalized", "synonym", "hmdb_mapped", "unmapped")
  by_match_type <- stats::setNames(
    vapply(match_levels, function(lvl) sum(tbl$match_type == lvl), integer(1)),
    match_levels
  )

  sc_vals <- tbl$super_class[!is.na(tbl$super_class) & nzchar(tbl$super_class)]
  by_super_class <- if (length(sc_vals) > 0L) {
    tb <- sort(table(sc_vals), decreasing = TRUE)
    stats::setNames(as.integer(tb), names(tb))
  } else {
    integer(0)
  }

  n_mapped <- sum(tbl$match_type != "unmapped")
  n_collisions <- length(unique(stats::na.omit(tbl$duplicate_group)))

  list(
    table = tbl,
    summary = list(
      n_total = n,
      n_mapped = n_mapped,
      pct_mapped = round(100 * n_mapped / n, 2),
      n_collisions = n_collisions,
      by_match_type = by_match_type,
      by_super_class = by_super_class
    )
  )
}

#' Apply RefMet harmonization to a matrix or data.frame with collision policy (A-PM-17)
#'
#' Remaps feature identifiers non-destructively using the output of
#' [ts_refmet_harmonize_ids()], resolving collisions where multiple input IDs
#' map to the same canonical RefMet ID via `"keep_first"`, `"suffix"`, or
#' `"aggregate_mean"`.
#'
#' @param mat_or_df Numeric `matrix` (with rownames) or `data.frame` (with
#'   `feature_id`/`feature`/`gene`/`id` column or rownames).
#' @param harmonization_res Result returned by [ts_refmet_harmonize_ids()] (or
#'   its `$table` data.frame).
#' @param collision_policy One of `"keep_first"` (default), `"suffix"`, or
#'   `"aggregate_mean"`.
#' @return A harmonized `matrix` or `data.frame` preserving input class, with
#'   `attr(, "refmet_apply_summary")` summarizing pre/post row counts and
#'   collision resolution.
ts_refmet_apply_harmonization <- function(mat_or_df,
                                          harmonization_res,
                                          collision_policy = c("keep_first", "suffix", "aggregate_mean")) {
  collision_policy <- match.arg(collision_policy)

  is_mat <- is.matrix(mat_or_df)
  is_df <- is.data.frame(mat_or_df)
  if ((!is_mat && !is_df) || nrow(mat_or_df) < 1L) {
    stop(errorCondition(
      paste0("ts_refmet_apply_harmonization() exige une matrice ou un data.frame non vide."),
      class = "refmet_harmonizer_error"
    ))
  }

  tbl <- if (is.list(harmonization_res) && !is.data.frame(harmonization_res) &&
             is.data.frame(harmonization_res$table)) {
    harmonization_res$table
  } else if (is.data.frame(harmonization_res)) {
    harmonization_res
  } else {
    NULL
  }
  if (is.null(tbl) || !all(c("input_id", "canonical_refmet") %in% colnames(tbl))) {
    stop(errorCondition(
      paste0("harmonization_res doit provenir de ts_refmet_harmonize_ids()."),
      class = "refmet_harmonizer_error"
    ))
  }

  id_col <- NA_character_
  row_ids <- NULL
  if (is_mat) {
    if (is.null(rownames(mat_or_df))) {
      stop(errorCondition(
        paste0("La matrice fournie à ts_refmet_apply_harmonization() doit posséder des rownames."),
        class = "refmet_harmonizer_error"
      ))
    }
    row_ids <- as.character(rownames(mat_or_df))
  } else {
    cand_cols <- intersect(c("feature_id", "feature", "gene", "metabolite", "id"), colnames(mat_or_df))
    if (length(cand_cols) > 0L && any(as.character(mat_or_df[[cand_cols[1L]]]) %in% tbl$input_id)) {
      id_col <- cand_cols[1L]
      row_ids <- as.character(mat_or_df[[id_col]])
    } else if (!is.null(rownames(mat_or_df)) && any(rownames(mat_or_df) %in% tbl$input_id)) {
      row_ids <- as.character(rownames(mat_or_df))
    } else if (length(cand_cols) > 0L) {
      id_col <- cand_cols[1L]
      row_ids <- as.character(mat_or_df[[id_col]])
    } else if (!is.null(rownames(mat_or_df))) {
      row_ids <- as.character(rownames(mat_or_df))
    } else {
      stop(errorCondition(
        paste0("Le data.frame fourni doit contenir une colonne d'identifiant ou des rownames."),
        class = "refmet_harmonizer_error"
      ))
    }
  }

  # Map each row ID to target canonical RefMet ID (keeping unmapped IDs intact)
  lookup_idx <- match(row_ids, tbl$input_id)
  target_ids <- row_ids
  has_canon <- !is.na(lookup_idx) & !is.na(tbl$canonical_refmet[lookup_idx]) &
    nzchar(tbl$canonical_refmet[lookup_idx])
  target_ids[has_canon] <- tbl$canonical_refmet[lookup_idx[has_canon]]

  n_before <- nrow(mat_or_df)
  n_collisions <- sum(duplicated(target_ids))

  out <- NULL
  if (identical(collision_policy, "keep_first")) {
    keep <- !duplicated(target_ids)
    kept_ids <- target_ids[keep]
    out <- mat_or_df[keep, , drop = FALSE]
    if (is_mat) {
      rownames(out) <- kept_ids
    } else {
      if (!is.na(id_col)) out[[id_col]] <- kept_ids
      rownames(out) <- make.unique(kept_ids, sep = "__")
    }
  } else if (identical(collision_policy, "suffix")) {
    uniq_ids <- make.unique(target_ids, sep = "__")
    out <- mat_or_df
    if (is_mat) {
      rownames(out) <- uniq_ids
    } else {
      if (!is.na(id_col)) out[[id_col]] <- uniq_ids
      rownames(out) <- uniq_ids
    }
  } else {
    # aggregate_mean
    if (is_mat && !is.numeric(mat_or_df)) {
      stop(errorCondition(
        paste0("La politique aggregate_mean exige une matrice numérique."),
        class = "refmet_harmonizer_error"
      ))
    }
    uniq_targets <- unique(target_ids)
    if (is_mat) {
      agg <- matrix(NA_real_, nrow = length(uniq_targets), ncol = ncol(mat_or_df),
                    dimnames = list(uniq_targets, colnames(mat_or_df)))
      for (gi in seq_along(uniq_targets)) {
        rows_g <- which(target_ids == uniq_targets[gi])
        if (length(rows_g) == 1L) {
          agg[gi, ] <- mat_or_df[rows_g, ]
        } else {
          cm <- colMeans(mat_or_df[rows_g, , drop = FALSE], na.rm = TRUE)
          cm[is.nan(cm)] <- NA_real_
          agg[gi, ] <- cm
        }
      }
      out <- agg
    } else {
      num_cols <- vapply(mat_or_df, is.numeric, logical(1))
      if (!any(num_cols)) {
        stop(errorCondition(
          paste0("La politique aggregate_mean exige au moins une colonne numérique dans le data.frame."),
          class = "refmet_harmonizer_error"
        ))
      }
      out_cols <- vector("list", ncol(mat_or_df))
      names(out_cols) <- colnames(mat_or_df)
      groups_idx <- lapply(uniq_targets, function(u) which(target_ids == u))
      for (cj in seq_len(ncol(mat_or_df))) {
        col_nm <- colnames(mat_or_df)[cj]
        if (!is.na(id_col) && identical(col_nm, id_col)) {
          out_cols[[cj]] <- uniq_targets
        } else if (num_cols[cj]) {
          vec <- as.numeric(mat_or_df[[cj]])
          out_cols[[cj]] <- vapply(groups_idx, function(idx) {
            if (length(idx) == 1L) return(vec[idx])
            mval <- mean(vec[idx], na.rm = TRUE)
            if (is.nan(mval)) NA_real_ else mval
          }, numeric(1))
        } else {
          raw_v <- mat_or_df[[cj]]
          first_idx <- vapply(groups_idx, function(idx) idx[1L], integer(1))
          out_cols[[cj]] <- raw_v[first_idx]
        }
      }
      out <- as.data.frame(out_cols, stringsAsFactors = FALSE, check.names = FALSE)
      rownames(out) <- uniq_targets
    }
  }

  attr(out, "refmet_apply_summary") <- list(
    collision_policy = collision_policy,
    n_before = n_before,
    n_after = nrow(out),
    n_collisions_detected = n_collisions,
    n_harmonized = sum(has_canon)
  )
  out
}

#' Plot RefMet harmonization coverage by match type and super class (A-PM-17)
#'
#' Builds a two-panel faceted `ggplot2` breakdown showing input ID mapping
#' coverage across match types (`exact_refmet`, `shorthand_normalized`,
#' `synonym`, `hmdb_mapped`, `unmapped`) and RefMet `super_class` categories.
#'
#' @param harmonization_res Result returned by [ts_refmet_harmonize_ids()].
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_refmet_coverage <- function(harmonization_res, title = NULL) {
  tbl <- if (is.list(harmonization_res) && !is.data.frame(harmonization_res) &&
             is.data.frame(harmonization_res$table)) {
    harmonization_res$table
  } else if (is.data.frame(harmonization_res)) {
    harmonization_res
  } else {
    NULL
  }
  if (is.null(tbl) || nrow(tbl) == 0L || !all(c("match_type", "super_class") %in% colnames(tbl))) {
    stop(errorCondition(
      paste0("ts_plot_refmet_coverage() exige un résultat non vide de ts_refmet_harmonize_ids()."),
      class = "refmet_harmonizer_error"
    ))
  }

  n_tot <- nrow(tbl)
  n_map <- sum(tbl$match_type != "unmapped")
  pct_map <- round(100 * n_map / n_tot, 1)
  n_coll <- if ("duplicate_group" %in% colnames(tbl)) {
    length(unique(stats::na.omit(tbl$duplicate_group)))
  } else {
    0L
  }

  mt_counts <- table(tbl$match_type)
  mt_df <- data.frame(
    panel = "Match Type",
    category = names(mt_counts),
    count = as.integer(mt_counts),
    stringsAsFactors = FALSE
  )

  sc_vals <- ifelse(is.na(tbl$super_class) | !nzchar(tbl$super_class), "Unmapped", tbl$super_class)
  sc_counts <- table(sc_vals)
  sc_df <- data.frame(
    panel = "RefMet Super Class",
    category = names(sc_counts),
    count = as.integer(sc_counts),
    stringsAsFactors = FALSE
  )

  plot_df <- rbind(mt_df, sc_df)
  plot_df$pct <- round(100 * plot_df$count / n_tot, 1)
  plot_df$lbl <- sprintf("%d (%.1f%%)", plot_df$count, plot_df$pct)
  plot_df$panel <- factor(plot_df$panel, levels = c("Match Type", "RefMet Super Class"))
  plot_df$category <- stats::reorder(plot_df$category, plot_df$count)

  ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$count, y = .data$category, fill = .data$panel)) +
    ggplot2::geom_col(width = 0.72, show.legend = FALSE) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$lbl),
      hjust = -0.08, size = 3.1, color = "#1F2937"
    ) +
    ggplot2::facet_wrap(~ panel, scales = "free") +
    ggplot2::scale_fill_manual(values = c("Match Type" = "#2563EB", "RefMet Super Class" = "#0D9488")) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.28))) +
    .lipid_core_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "RefMet & Lipid Shorthand ID Harmonization Coverage",
      subtitle = sprintf("%d/%d mapped (%.1f%%) | %d collision group(s)", n_map, n_tot, pct_map, n_coll),
      x = "Features",
      y = NULL
    )
}


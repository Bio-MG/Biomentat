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

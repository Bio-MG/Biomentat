# ==============================================================================
# tools/pkg_skeleton/R/drug_repurposing.R
# ==============================================================================
# P2.1 (Pilier #4): In-Silico Perturbation & Drug Repurposing (BYO-Parquet +
# local decoupleR/dorothea TF propagation).
# Strict offline GPL-3.0: ZERO proprietary drug databases bundled, ZERO network
# calls, ZERO new renv.lock dependencies (uses duckdb, nanoparquet, decoupleR,
# dorothea, ggplot2).
# ==============================================================================

DRUG_PARQUET_SCHEMA <- list(
  required = c("drug_id", "drug_name", "gene", "score"),
  optional = c("moa", "cell_line", "dose", "source")
)

#' Validate and normalize a BYO perturbation library data.frame
#' @param df data.frame with at least drug_id, drug_name, gene, score.
#' @return Cleaned data.frame with required and optional schema columns.
drug_validate_library_df <- function(df) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("Perturbation library must be a non-empty data.frame.", call. = FALSE)
  }
  req <- DRUG_PARQUET_SCHEMA$required
  missing_cols <- setdiff(req, colnames(df))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "Perturbation library is missing required column(s): %s. Expected schema: %s.",
      paste(missing_cols, collapse = ", "),
      paste(req, collapse = ", ")
    ), call. = FALSE)
  }

  out <- data.frame(
    drug_id   = trimws(as.character(df$drug_id)),
    drug_name = trimws(as.character(df$drug_name)),
    gene      = toupper(trimws(as.character(df$gene))),
    score     = suppressWarnings(as.numeric(df$score)),
    stringsAsFactors = FALSE
  )
  for (col in DRUG_PARQUET_SCHEMA$optional) {
    if (col %in% colnames(df)) {
      v <- as.character(df[[col]])
      v[is.na(v)] <- ""
      out[[col]] <- trimws(v)
    } else {
      out[[col]] <- ""
    }
  }

  keep <- !is.na(out$drug_id) & nzchar(out$drug_id) &
    !is.na(out$gene) & nzchar(out$gene) &
    is.finite(out$score)
  out <- out[keep, , drop = FALSE]
  rownames(out) <- NULL
  if (nrow(out) == 0L) {
    stop("Perturbation library has 0 valid rows after filtering NA/non-finite entries.", call. = FALSE)
  }
  out
}

#' Read a BYO perturbation library (.parquet, .csv, .tsv) with optional gene pushdown
#' @param path Path to a local .parquet, .csv, or .tsv file.
#' @param genes_filter Optional character vector of genes for DuckDB SQL pushdown.
#' @param max_rows Maximum rows allowed when reading without `genes_filter` (default `500000L`; `NULL`/`Inf` disables cap).
#' @return Validated data.frame matching DRUG_PARQUET_SCHEMA.
drug_read_parquet_library <- function(path, genes_filter = NULL, max_rows = 500000L) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop(errorCondition(sprintf("Perturbation library file not found: %s", as.character(path)),
                        class = "drug_repurposing_error"))
  }
  if (!is.null(max_rows) && (!is.numeric(max_rows) || length(max_rows) != 1L || is.na(max_rows) || max_rows < 1)) {
    stop(errorCondition("max_rows must be NULL or a positive numeric cap.",
                        class = "drug_repurposing_error"))
  }
  ext <- tolower(tools::file_ext(path))
  genes_clean <- NULL
  if (!is.null(genes_filter) && length(genes_filter) > 0L) {
    genes_clean <- unique(toupper(trimws(as.character(genes_filter))))
    genes_clean <- genes_clean[!is.na(genes_clean) & nzchar(genes_clean)]
    if (length(genes_clean) == 0L) genes_clean <- NULL
  }

  df <- NULL
  if (identical(ext, "parquet")) {
    path_norm <- gsub("'", "''", normalizePath(path, winslash = "/", mustWork = TRUE))
    has_np <- requireNamespace("nanoparquet", quietly = TRUE)
    has_dk <- requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)
    if (!has_np && !has_dk) {
      stop(errorCondition("Reading .parquet requires 'duckdb' or 'nanoparquet'.",
                          class = "drug_repurposing_error"))
    }

    # Upfront lazy schema & row-count check (prevents silent double-read and OOM)
    avail_cols <- NULL
    n_total_rows <- NA_real_
    if (has_np) {
      sch <- tryCatch(nanoparquet::read_parquet_schema(path), error = function(e) NULL)
      if (!is.null(sch) && "r_col" %in% colnames(sch)) {
        avail_cols <- as.character(sch$name[!is.na(sch$r_col)])
      }
      pinfo <- tryCatch(nanoparquet::read_parquet_info(path), error = function(e) NULL)
      if (!is.null(pinfo) && "num_rows" %in% colnames(pinfo)) {
        n_total_rows <- as.numeric(pinfo$num_rows[1L])
      }
    }
    if (is.null(avail_cols) && has_dk) {
      con_meta <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
      on.exit(try(DBI::dbDisconnect(con_meta, shutdown = TRUE), silent = TRUE), add = TRUE)
      desc <- tryCatch(DBI::dbGetQuery(con_meta, sprintf("DESCRIBE SELECT * FROM read_parquet('%s')", path_norm)),
                       error = function(e) NULL)
      if (is.data.frame(desc) && "column_name" %in% colnames(desc)) {
        avail_cols <- as.character(desc$column_name)
      }
      if (is.na(n_total_rows)) {
        cnt <- tryCatch(DBI::dbGetQuery(con_meta, sprintf("SELECT COUNT(*) AS n FROM read_parquet('%s')", path_norm)),
                        error = function(e) NULL)
        if (is.data.frame(cnt) && nrow(cnt) > 0L) n_total_rows <- as.numeric(cnt$n[1L])
      }
    }

    if (!is.null(avail_cols)) {
      missing_req <- setdiff(DRUG_PARQUET_SCHEMA$required, avail_cols)
      if (length(missing_req) > 0L) {
        stop(errorCondition(sprintf(
          "Perturbation library is missing required column(s): %s. Expected schema: %s.",
          paste(missing_req, collapse = ", "),
          paste(DRUG_PARQUET_SCHEMA$required, collapse = ", ")
        ), class = "drug_repurposing_error"))
      }
    }

    if (is.null(genes_clean) && !is.null(max_rows) && is.finite(max_rows) &&
        !is.na(n_total_rows) && n_total_rows > max_rows) {
      stop(errorCondition(sprintf(
        "Perturbation library has %.0f rows (> max_rows = %.0f). Supply genes_filter for SQL pushdown or increase max_rows.",
        n_total_rows, as.numeric(max_rows)
      ), class = "drug_repurposing_error"))
    }

    if (has_dk && !is.null(genes_clean)) {
      con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
      on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
      quoted <- paste(sprintf("'%s'", gsub("'", "''", genes_clean)), collapse = ", ")
      # Fast path: direct WHERE "gene" IN (...) enables DuckDB Parquet row-group pruning (2.5x faster on sorted files)
      sql_fast <- sprintf("SELECT * FROM read_parquet('%s') WHERE \"gene\" IN (%s)", path_norm, quoted)
      df <- DBI::dbGetQuery(con, sql_fast)
      if (is.data.frame(df) && nrow(df) == 0L) {
        # Case-insensitive fallback only when exact uppercase match yields 0 rows
        sql_ci <- sprintf("SELECT * FROM read_parquet('%s') WHERE upper(CAST(\"gene\" AS VARCHAR)) IN (%s)",
                          path_norm, quoted)
        df <- DBI::dbGetQuery(con, sql_ci)
      }
    } else if (has_np) {
      df <- as.data.frame(nanoparquet::read_parquet(path), stringsAsFactors = FALSE)
      if (!is.null(genes_clean) && "gene" %in% colnames(df)) {
        df <- df[toupper(trimws(as.character(df$gene))) %in% genes_clean, , drop = FALSE]
      }
    } else {
      con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
      on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
      df <- DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet('%s')", path_norm))
    }
  } else if (identical(ext, "tsv") || identical(ext, "txt")) {
    df <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!is.null(genes_clean) && "gene" %in% colnames(df)) {
      df <- df[toupper(trimws(as.character(df$gene))) %in% genes_clean, , drop = FALSE]
    }
  } else {
    df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!is.null(genes_clean) && "gene" %in% colnames(df)) {
      df <- df[toupper(trimws(as.character(df$gene))) %in% genes_clean, , drop = FALSE]
    }
  }

  if (is.null(genes_clean) && !is.null(max_rows) && is.finite(max_rows) &&
      is.data.frame(df) && nrow(df) > max_rows) {
    stop(errorCondition(sprintf(
      "Perturbation library has %d rows (> max_rows = %.0f). Supply genes_filter or increase max_rows.",
      nrow(df), as.numeric(max_rows)
    ), class = "drug_repurposing_error"))
  }

  drug_validate_library_df(as.data.frame(df, stringsAsFactors = FALSE))
}

#' Deterministic 20-gene signed signature for demo/testing
#' @return data.frame with columns gene, score.
drug_demo_signature <- function() {
  genes <- c(
    "IL6", "TNF", "CXCL8", "STAT3", "NFKB1",
    "JUN", "FOS", "MYC", "CCND1", "CDK4",
    "TP53", "CDKN1A", "BAX", "CASP3", "GADD45A",
    "PTEN", "BCL2L11", "DDIT3", "SOD2", "CAT"
  )
  scores <- c(
    2.8, 2.5, 2.4, 2.1, 2.0,
    1.8, 1.7, 1.6, 1.5, 1.3,
    -2.2, -2.0, -1.9, -1.8, -1.6,
    -1.5, -1.4, -1.2, -1.1, -1.0
  )
  data.frame(gene = genes, score = scores, stringsAsFactors = FALSE)
}

#' Deterministic synthetic 12-compound x 40-gene perturbation library (no proprietary data)
#' @param seed Integer RNG seed.
#' @return Validated data.frame matching DRUG_PARQUET_SCHEMA.
drug_demo_library <- function(seed = 42L) {
  set.seed(as.integer(seed))
  sig <- drug_demo_signature()
  extra_genes <- paste0("SYNTH_", seq_len(20L))
  all_genes <- c(sig$gene, extra_genes)
  base_vec <- c(sig$score, rep(0.0, length(extra_genes)))

  compounds <- data.frame(
    drug_id   = sprintf("DEMO_%02d", seq_len(12L)),
    drug_name = c(
      "DEMO_REV_01 (STAT/NFkB inh.)",
      "DEMO_REV_02 (JAK/IL6 inh.)",
      "DEMO_REV_03 (CDK4/6 inh.)",
      "DEMO_REV_04 (BET/MYC mod.)",
      "DEMO_NEU_01 (Vehicle-like)",
      "DEMO_NEU_02 (Metabolic A)",
      "DEMO_NEU_03 (Ion channel B)",
      "DEMO_NEU_04 (Control C)",
      "DEMO_NEU_05 (Control D)",
      "DEMO_MIM_01 (Inflam. agonist)",
      "DEMO_MIM_02 (Pro-prolif. stim.)",
      "DEMO_MIM_03 (Stress inducer)"
    ),
    coef = c(-0.95, -0.82, -0.68, -0.45, 0.02, -0.05, 0.08, -0.10, 0.12, 0.88, 0.72, 0.48),
    moa = c(
      "NFkB/STAT inhibitor", "IL6/JAK inhibitor", "CDK4/6 inhibitor", "BET inhibitor",
      "Neutral control", "Metabolic modulator", "Channel blocker", "Uncharacterized",
      "Uncharacterized", "Cytokine agonist", "MAPK/MYC activator", "ER stress inducer"
    ),
    stringsAsFactors = FALSE
  )

  rows <- lapply(seq_len(nrow(compounds)), function(i) {
    noise <- stats::rnorm(length(all_genes), mean = 0, sd = 0.35)
    sc <- round(compounds$coef[i] * base_vec + noise, 4)
    data.frame(
      drug_id   = compounds$drug_id[i],
      drug_name = compounds$drug_name[i],
      gene      = all_genes,
      score     = sc,
      moa       = compounds$moa[i],
      cell_line = "SYNTH_LINE",
      dose      = "10uM",
      source    = "synthetic_demo",
      stringsAsFactors = FALSE
    )
  })
  drug_validate_library_df(do.call(rbind, rows))
}

#' Write the synthetic demo perturbation library as a Parquet file
#' @param path Output .parquet path.
#' @param seed Integer RNG seed.
#' @return Invisibly returns `path`.
drug_write_demo_parquet <- function(path, seed = 42L) {
  if (!requireNamespace("nanoparquet", quietly = TRUE)) {
    stop("Writing .parquet template requires 'nanoparquet'.", call. = FALSE)
  }
  df <- drug_demo_library(seed = seed)
  nanoparquet::write_parquet(df, path)
  invisible(path)
}

.empty_drug_repurposing_df <- function() {
  data.frame(
    drug_id = character(0),
    drug_name = character(0),
    moa = character(0),
    n_overlap = integer(0),
    connectivity_score = numeric(0),
    cos_sim = numeric(0),
    spearman_rho = numeric(0),
    p_value = numeric(0),
    padj = numeric(0),
    direction = character(0),
    source = character(0),
    stringsAsFactors = FALSE
  )
}

#' Score signed disease/query signature against a BYO perturbation library
#' @param sig_df data.frame with columns gene, score.
#' @param lib_df Validated perturbation library data.frame.
#' @param min_overlap Minimum overlapping genes per compound (default 3L).
#' @return data.frame sorted ascending by connectivity_score (reversals first).
drug_score_connectivity <- function(sig_df, lib_df, min_overlap = 3L) {
  if (!is.data.frame(sig_df) || !all(c("gene", "score") %in% colnames(sig_df))) {
    stop("Signature must be a data.frame with columns 'gene' and 'score'.", call. = FALSE)
  }
  lib <- drug_validate_library_df(lib_df)
  min_ov <- max(2L, as.integer(min_overlap)[1L])

  s_gene <- toupper(trimws(as.character(sig_df$gene)))
  s_val <- suppressWarnings(as.numeric(sig_df$score))
  s_ok <- !is.na(s_gene) & nzchar(s_gene) & is.finite(s_val)
  if (!any(s_ok)) {
    stop("Signature contains no valid finite gene scores.", call. = FALSE)
  }
  sig_agg <- stats::aggregate(
    data.frame(sig_score = s_val[s_ok]),
    by = list(gene = s_gene[s_ok]),
    FUN = mean
  )
  sig_map <- stats::setNames(sig_agg$sig_score, sig_agg$gene)

  # Restrict to overlapping genes before per-compound aggregation
  lib_ov <- lib[lib$gene %in% names(sig_map), , drop = FALSE]
  if (nrow(lib_ov) == 0L) {
    return(.empty_drug_repurposing_df())
  }

  lib_agg <- stats::aggregate(
    data.frame(drug_score = lib_ov$score),
    by = list(drug_id = lib_ov$drug_id, gene = lib_ov$gene),
    FUN = mean
  )
  meta <- lib_ov[!duplicated(lib_ov$drug_id), c("drug_id", "drug_name", "moa", "source"), drop = FALSE]
  meta_idx <- stats::setNames(seq_len(nrow(meta)), meta$drug_id)

  split_ids <- split(seq_len(nrow(lib_agg)), lib_agg$drug_id)
  out_rows <- lapply(names(split_ids), function(did) {
    idx <- split_ids[[did]]
    if (length(idx) < min_ov) return(NULL)
    g <- lib_agg$gene[idx]
    x <- unname(sig_map[g])
    y <- lib_agg$drug_score[idx]
    denom <- sqrt(sum(x^2)) * sqrt(sum(y^2))
    cos_sim <- if (is.finite(denom) && denom > 0) sum(x * y) / denom else 0.0
    cos_sim <- max(-1.0, min(1.0, cos_sim))
    rho <- suppressWarnings(stats::cor(x, y, method = "spearman"))
    if (!is.finite(rho)) rho <- NA_real_

    pval <- NA_real_
    if (length(idx) >= 4L && stats::sd(x) > 0 && stats::sd(y) > 0) {
      ct <- suppressWarnings(try(stats::cor.test(x, y, method = "pearson"), silent = TRUE))
      if (!inherits(ct, "try-error") && is.finite(ct$p.value)) {
        pval <- as.numeric(ct$p.value)
      }
    }

    dir_lbl <- if (cos_sim <= -0.2) {
      "Reversal"
    } else if (cos_sim >= 0.2) {
      "Mimic"
    } else {
      "Neutral"
    }

    mi <- meta_idx[[did]]
    data.frame(
      drug_id = did,
      drug_name = meta$drug_name[mi],
      moa = meta$moa[mi],
      n_overlap = as.integer(length(idx)),
      connectivity_score = round(cos_sim, 4),
      cos_sim = round(cos_sim, 4),
      spearman_rho = round(rho, 4),
      p_value = pval,
      direction = dir_lbl,
      source = meta$source[mi],
      stringsAsFactors = FALSE
    )
  })

  res <- do.call(rbind, Filter(Negate(is.null), out_rows))
  if (is.null(res) || nrow(res) == 0L) {
    return(.empty_drug_repurposing_df())
  }
  res$padj <- if (any(is.finite(res$p_value))) {
    stats::p.adjust(res$p_value, method = "BH")
  } else {
    rep(NA_real_, nrow(res))
  }
  res <- res[order(res$connectivity_score, -res$n_overlap), , drop = FALSE]
  rownames(res) <- NULL
  res[, c("drug_id", "drug_name", "moa", "n_overlap", "connectivity_score",
          "cos_sim", "spearman_rho", "p_value", "padj", "direction", "source")]
}

#' Built-in compact synthetic regulon for offline TF propagation demo
#' @return data.frame with columns source, target, mor.
drug_demo_regulon <- function() {
  data.frame(
    source = c(
      rep("NFKB1", 5L),
      rep("STAT3", 5L),
      rep("MYC", 5L),
      rep("TP53", 5L)
    ),
    target = c(
      "IL6", "TNF", "CXCL8", "NFKB1", "SOD2",
      "IL6", "STAT3", "CCND1", "BCL2L11", "MYC",
      "MYC", "CCND1", "CDK4", "FOS", "JUN",
      "CDKN1A", "BAX", "CASP3", "GADD45A", "PTEN"
    ),
    mor = c(
      1, 1, 1, 1, 0.8,
      1, 1, 0.9, -0.8, 0.7,
      1, 1, 0.9, 0.8, 0.7,
      1, 1, 1, 0.9, 0.8
    ),
    stringsAsFactors = FALSE
  )
}

#' Infer TF activities (decoupleR::run_ulm or pure-R fallback) and propagate perturbation
#' @param sig_df data.frame with columns gene, score.
#' @param tf_name Optional transcription factor to perturb.
#' @param delta Numeric perturbation magnitude applied to `tf_name` (default -2.0).
#' @param net Optional regulon data.frame with columns source, target, mor.
#' @return Named list: tf_activities, selected_tf, delta, predicted_targets, regulon_source.
drug_propagate_tf_perturbation <- function(sig_df, tf_name = NULL, delta = -2.0, net = NULL) {
  if (!is.data.frame(sig_df) || !all(c("gene", "score") %in% colnames(sig_df))) {
    stop("Signature must be a data.frame with columns 'gene' and 'score'.", call. = FALSE)
  }
  s_gene <- toupper(trimws(as.character(sig_df$gene)))
  s_val <- suppressWarnings(as.numeric(sig_df$score))
  ok <- !is.na(s_gene) & nzchar(s_gene) & is.finite(s_val)
  if (!any(ok)) {
    stop("Signature contains no valid finite gene scores.", call. = FALSE)
  }
  sig_agg <- stats::aggregate(
    data.frame(score = s_val[ok]),
    by = list(gene = s_gene[ok]),
    FUN = mean
  )
  expr_mat <- matrix(sig_agg$score, ncol = 1L, dimnames = list(sig_agg$gene, "signature"))

  regulon_source <- "custom"
  net_use <- net
  if (is.null(net_use)) {
    if (requireNamespace("dorothea", quietly = TRUE)) {
      d_hs <- tryCatch(dorothea::dorothea_hs, error = function(e) NULL)
      if (is.data.frame(d_hs) && all(c("tf", "target", "mor", "confidence") %in% colnames(d_hs))) {
        sub_d <- d_hs[d_hs$confidence %in% c("A", "B"), c("tf", "target", "mor"), drop = FALSE]
        colnames(sub_d) <- c("source", "target", "mor")
        sub_d$target <- toupper(as.character(sub_d$target))
        if (sum(sub_d$target %in% rownames(expr_mat)) >= 3L) {
          net_use <- sub_d
          regulon_source <- "dorothea_hs (A/B, local)"
        }
      }
    }
    if (is.null(net_use)) {
      net_use <- drug_demo_regulon()
      regulon_source <- "synthetic_demo_regulon"
    }
  }
  net_use <- data.frame(
    source = as.character(net_use$source),
    target = toupper(as.character(net_use$target)),
    mor    = as.numeric(net_use$mor),
    stringsAsFactors = FALSE
  )

  tf_acts <- NULL
  if (requireNamespace("decoupleR", quietly = TRUE)) {
    raw_ulm <- tryCatch(
      decoupleR::run_ulm(mat = expr_mat, net = net_use, .source = "source", .target = "target", .mor = "mor", minsize = 2L),
      error = function(e) NULL
    )
    if (is.data.frame(raw_ulm) && nrow(raw_ulm) > 0L && all(c("source", "score", "p_value") %in% colnames(raw_ulm))) {
      tf_acts <- data.frame(
        source = as.character(raw_ulm$source),
        score = round(as.numeric(raw_ulm$score), 4),
        p_value = as.numeric(raw_ulm$p_value),
        stringsAsFactors = FALSE
      )
    }
  }

  # Pure-R weighted mean fallback if decoupleR unavailable or returned empty
  if (is.null(tf_acts) || nrow(tf_acts) == 0L) {
    ov <- net_use[net_use$target %in% rownames(expr_mat), , drop = FALSE]
    if (nrow(ov) == 0L) {
      tf_acts <- data.frame(source = character(0), score = numeric(0), p_value = numeric(0), stringsAsFactors = FALSE)
    } else {
      ov$expr <- expr_mat[ov$target, 1L]
      tfs <- unique(ov$source)
      tf_rows <- lapply(tfs, function(tf) {
        sub <- ov[ov$source == tf, , drop = FALSE]
        w_sum <- sum(abs(sub$mor))
        sc <- if (w_sum > 0) sum(sub$expr * sub$mor) / w_sum else 0.0
        data.frame(source = tf, score = round(sc, 4), p_value = NA_real_, stringsAsFactors = FALSE)
      })
      tf_acts <- do.call(rbind, tf_rows)
    }
  }

  if (nrow(tf_acts) > 0L) {
    tf_acts <- tf_acts[order(-abs(tf_acts$score)), , drop = FALSE]
    rownames(tf_acts) <- NULL
  }

  sel_tf <- if (!is.null(tf_name) && nzchar(as.character(tf_name)[1L]) &&
                as.character(tf_name)[1L] %in% net_use$source) {
    as.character(tf_name)[1L]
  } else if (nrow(tf_acts) > 0L) {
    tf_acts$source[1L]
  } else if (nrow(net_use) > 0L) {
    net_use$source[1L]
  } else {
    ""
  }

  pred_targets <- data.frame(
    target = character(0),
    mor = numeric(0),
    baseline_score = numeric(0),
    predicted_delta = numeric(0),
    predicted_score = numeric(0),
    stringsAsFactors = FALSE
  )
  if (nzchar(sel_tf)) {
    t_sub <- net_use[net_use$source == sel_tf, , drop = FALSE]
    if (nrow(t_sub) > 0L) {
      t_sub <- t_sub[!duplicated(t_sub$target), , drop = FALSE]
      m_idx <- match(t_sub$target, rownames(expr_mat))
      base_sc <- ifelse(is.na(m_idx), 0.0, expr_mat[m_idx, 1L])
      p_delta <- round(as.numeric(delta)[1L] * t_sub$mor, 4)
      pred_targets <- data.frame(
        target = t_sub$target,
        mor = round(t_sub$mor, 3),
        baseline_score = round(base_sc, 4),
        predicted_delta = p_delta,
        predicted_score = round(base_sc + p_delta, 4),
        stringsAsFactors = FALSE
      )
      pred_targets <- pred_targets[order(-abs(pred_targets$predicted_delta)), , drop = FALSE]
      rownames(pred_targets) <- NULL
    }
  }

  list(
    tf_activities = tf_acts,
    selected_tf = sel_tf,
    delta = as.numeric(delta)[1L],
    predicted_targets = pred_targets,
    regulon_source = regulon_source
  )
}

#' Plot diverging horizontal bar chart of compound connectivity scores
#' @param scores_df Output from drug_score_connectivity().
#' @param top_n Maximum compounds to display.
#' @param tr Optional translation function.
#' @return ggplot object.
plot_drug_connectivity <- function(scores_df, top_n = 15L, tr = identity) {
  if (!is.data.frame(scores_df) || nrow(scores_df) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 0, label = tr("Aucun compos\u00e9 scor\u00e9")) +
        ggplot2::theme_void()
    )
  }
  df <- utils::head(scores_df, as.integer(top_n)[1L])
  df$label <- factor(df$drug_name, levels = rev(df$drug_name))
  pal <- c(Reversal = "#198754", Neutral = "#6c757d", Mimic = "#dc3545")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$label, y = .data$connectivity_score, fill = .data$direction)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_hline(yintercept = 0, color = "#334155", linewidth = 0.6) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
    ggplot2::scale_y_continuous(limits = c(-1.05, 1.05)) +
    ggplot2::labs(
      x = NULL,
      y = tr("Score de connectivit\u00e9 (n\u00e9gatif = inversion)"),
      fill = tr("Direction"),
      title = tr("Connectivit\u00e9 des perturbations (BYO-Parquet)")
    )
  if (exists("ts_theme", mode = "function")) {
    p <- p + ts_theme()
  } else {
    p <- p + ggplot2::theme_minimal(base_size = 12)
  }
  p
}

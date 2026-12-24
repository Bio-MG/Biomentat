# ==============================================================================
# tools/pkg_skeleton/R/export_bio_standards.R
# OUT-4 Lot B (#5 & #6) : Pure offline bio-standard exporters (.rnk, .gmt,
# .parquet, .sif). Zero new dependencies, offline-strict.
# ==============================================================================

#' Write a GSEA-compatible pre-ranked .rnk file (2-column, tab-separated, no header)
#'
#' @param df data.frame with feature/gene symbols and ranking scores or logFC.
#' @param file Destination `.rnk` file path.
#' @param gene_col Optional gene column name (auto-detected if NULL).
#' @param score_col Optional ranking score column name (auto-detected if NULL).
#' @param p_col Optional p-value column used only when computing signed score.
#' @return Invisibly returns `file`.
ts_write_rnk <- function(df, file, gene_col = NULL, score_col = NULL, p_col = NULL) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("ts_write_rnk: `df` must be a non-empty data.frame.", call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
    stop("ts_write_rnk: `file` must be a non-empty file path.", call. = FALSE)
  }

  if (is.null(gene_col)) {
    cand_g <- intersect(c("gene", "feature", "feature_id", "symbol"), names(df))
    gene_col <- if (length(cand_g) > 0L) cand_g[1L] else NA_character_
  }
  genes <- if (!is.na(gene_col) && gene_col %in% names(df)) {
    as.character(df[[gene_col]])
  } else if (!is.null(rownames(df))) {
    rownames(df)
  } else {
    stop("ts_write_rnk: could not detect gene/feature column or rownames.", call. = FALSE)
  }

  if (is.null(score_col)) {
    cand_s <- intersect(c("stat", "t", "log2FoldChange", "avg_log2FC", "log2FC", "logFC"),
                        names(df))
    if (length(cand_s) == 0L) {
      stop("ts_write_rnk: could not auto-detect `score_col`.", call. = FALSE)
    }
    score_col <- cand_s[1L]
  } else if (!(score_col %in% names(df))) {
    stop(sprintf("ts_write_rnk: missing score column '%s'.", score_col), call. = FALSE)
  }

  scores <- suppressWarnings(as.numeric(df[[score_col]]))
  if (score_col %in% c("log2FoldChange", "avg_log2FC", "log2FC", "logFC")) {
    if (is.null(p_col)) {
      cand_p <- intersect(c("pvalue", "p_val", "padj", "p_val_adj"), names(df))
      if (length(cand_p) > 0L) p_col <- cand_p[1L]
    }
    if (!is.null(p_col) && p_col %in% names(df)) {
      pv <- suppressWarnings(as.numeric(df[[p_col]]))
      ok_p <- is.finite(pv) & pv >= 0 & pv <= 1
      signed_metric <- ifelse(ok_p, sign(scores) * (-log10(pmax(pv, 1e-300))), scores)
      scores <- ifelse(is.finite(signed_metric), signed_metric, scores)
    }
  }

  work <- data.frame(gene = trimws(genes), score = scores, stringsAsFactors = FALSE)
  work <- work[!is.na(work$gene) & nzchar(work$gene) & is.finite(work$score), , drop = FALSE]
  if (nrow(work) == 0L) {
    stop("ts_write_rnk: no finite gene/score rows remaining.", call. = FALSE)
  }

  # Deduplicate by maximum absolute score
  work <- work[order(-abs(work$score)), , drop = FALSE]
  work <- work[!duplicated(work$gene), , drop = FALSE]
  work <- work[order(-work$score), , drop = FALSE]

  utils::write.table(
    work,
    file = file,
    sep = "\t",
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE
  )
  invisible(file)
}

#' Write named gene sets to a standard .gmt file
#'
#' @param gene_sets Non-empty named list of character vectors.
#' @param file Destination `.gmt` file path.
#' @param descriptions Optional named or positional character vector of descriptions.
#' @return Invisibly returns `file`.
ts_write_gmt <- function(gene_sets, file, descriptions = NULL) {
  if (!is.list(gene_sets) || length(gene_sets) == 0L || is.null(names(gene_sets))) {
    stop("ts_write_gmt: `gene_sets` must be a non-empty named list.", call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
    stop("ts_write_gmt: `file` must be a non-empty file path.", call. = FALSE)
  }

  lines <- character(0)
  set_names <- names(gene_sets)
  for (i in seq_along(gene_sets)) {
    sn <- trimws(set_names[i])
    if (!nzchar(sn)) next
    genes <- unique(trimws(as.character(gene_sets[[i]])))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    if (length(genes) == 0L) next
    desc <- if (!is.null(descriptions)) {
      if (!is.null(names(descriptions)) && sn %in% names(descriptions)) {
        as.character(descriptions[[sn]])
      } else if (length(descriptions) >= i) {
        as.character(descriptions[[i]])
      } else {
        "Biomentat"
      }
    } else {
      "Biomentat"
    }
    lines <- c(lines, paste(c(sn, desc, genes), collapse = "\t"))
  }

  if (length(lines) == 0L) {
    stop("ts_write_gmt: no valid gene sets remaining to write.", call. = FALSE)
  }
  writeLines(lines, con = file, useBytes = TRUE)
  invisible(file)
}

#' Write a data.frame to Parquet using nanoparquet
#'
#' @param df data.frame to serialize.
#' @param file Destination `.parquet` file path.
#' @return Invisibly returns `file`.
ts_write_parquet_table <- function(df, file) {
  if (!requireNamespace("nanoparquet", quietly = TRUE)) {
    stop("ts_write_parquet_table: package 'nanoparquet' is required.", call. = FALSE)
  }
  if (!is.data.frame(df)) {
    stop("ts_write_parquet_table: `df` must be a data.frame.", call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
    stop("ts_write_parquet_table: `file` must be a non-empty file path.", call. = FALSE)
  }
  nanoparquet::write_parquet(df, file)
  invisible(file)
}

#' Write a Cytoscape-compatible .sif network file (source\tinteraction\ttarget)
#'
#' @param edges_df data.frame containing source and target node columns.
#' @param file Destination `.sif` file path.
#' @param from_col Optional source column name (auto-detected if NULL).
#' @param to_col Optional target column name (auto-detected if NULL).
#' @param interaction_col Optional interaction type column name (auto-detected if NULL).
#' @param default_interaction Default interaction label when `interaction_col` is absent.
#' @return Invisibly returns `file`.
ts_write_sif <- function(edges_df,
                         file,
                         from_col = NULL,
                         to_col = NULL,
                         interaction_col = NULL,
                         default_interaction = "interacts_with") {
  if (!is.data.frame(edges_df) || nrow(edges_df) == 0L) {
    stop("ts_write_sif: `edges_df` must be a non-empty data.frame.", call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
    stop("ts_write_sif: `file` must be a non-empty file path.", call. = FALSE)
  }

  if (is.null(from_col)) {
    cand_f <- intersect(c("from", "source", "ligand", "gene1"), names(edges_df))
    if (length(cand_f) == 0L) stop("ts_write_sif: could not auto-detect `from_col`.", call. = FALSE)
    from_col <- cand_f[1L]
  }
  if (is.null(to_col)) {
    cand_t <- intersect(c("to", "target", "receptor", "gene2"), names(edges_df))
    if (length(cand_t) == 0L) stop("ts_write_sif: could not auto-detect `to_col`.", call. = FALSE)
    to_col <- cand_t[1L]
  }
  if (is.null(interaction_col)) {
    cand_i <- intersect(c("interaction", "type", "pathway"), names(edges_df))
    if (length(cand_i) > 0L) interaction_col <- cand_i[1L]
  }

  inter <- if (!is.null(interaction_col) && interaction_col %in% names(edges_df)) {
    vals <- trimws(as.character(edges_df[[interaction_col]]))
    ifelse(is.na(vals) | !nzchar(vals), default_interaction, vals)
  } else {
    rep(default_interaction, nrow(edges_df))
  }

  out <- data.frame(
    from = trimws(as.character(edges_df[[from_col]])),
    interaction = inter,
    to = trimws(as.character(edges_df[[to_col]])),
    stringsAsFactors = FALSE
  )
  out <- out[!is.na(out$from) & nzchar(out$from) &
               !is.na(out$to) & nzchar(out$to), , drop = FALSE]
  if (nrow(out) == 0L) {
    stop("ts_write_sif: no valid edge rows remaining.", call. = FALSE)
  }

  utils::write.table(
    out,
    file = file,
    sep = "\t",
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE
  )
  invisible(file)
}

# =============================================================================
# tools/pkg_skeleton/R/import_contract.R — Gate #21
# =============================================================================
# Contrat d'entree canonique Salmon / matrices de comptage et validateurs
# diagnostiques FR/EN (SOTA Gate #21).
#
# ROLE :
#   - Documenter de maniere executable les schemas d'entree attendus pour
#     counts_matrix, salmon_quant et per_sample_tsv.
#   - Valider un fichier ou data.frame Salmon quant.sf(.gz), un repertoire
#     multi-echantillons <sample>/quant.sf, et une matrice de comptages brute
#     (+ concordance metadata optionnelle).
#   - Logique PURE R (C2 : ZERO appel Shiny).
# =============================================================================

TS_IMPORT_CONTRACT_VERSION <- "1.0.0"

#' Canonical input contract specification for Bulk / Salmon onboarding
#'
#' @param format One of `"counts_matrix"`, `"salmon_quant"`, or
#'   `"per_sample_tsv"`.
#' @return Named list describing `format`, `version`, `required_cols`,
#'   `optional_cols`, `value_rules`, and `example_header`.
ts_import_contract_spec <- function(format = c("counts_matrix", "salmon_quant", "per_sample_tsv")) {
  format <- match.arg(format)
  specs <- list(
    counts_matrix = list(
      format = "counts_matrix",
      version = TS_IMPORT_CONTRACT_VERSION,
      required_cols = c("gene_id (rownames or col 1)", "<sample_1>", "<sample_2>"),
      optional_cols = c("gene_symbol", "biotype"),
      value_rules = c(
        "numeric matrix with >= 1 gene and >= 2 samples",
        "non-empty unique gene IDs and sample IDs",
        "no NA, NaN, Inf, or negative values",
        "integer-like raw counts preferred (non-integers warn as TPM/FPKM/normalized)"
      ),
      example_header = "gene_id\tctrl_1\tctrl_2\ttreat_1\ttreat_2"
    ),
    salmon_quant = list(
      format = "salmon_quant",
      version = TS_IMPORT_CONTRACT_VERSION,
      required_cols = c("Name", "Length", "EffectiveLength", "TPM", "NumReads"),
      optional_cols = character(0),
      value_rules = c(
        "tab-separated quant.sf or quant.sf.gz (one directory per sample)",
        "non-empty unique transcript IDs in Name",
        "all Length, EffectiveLength, TPM, NumReads finite and >= 0",
        "sum(NumReads) > 0",
        "shared transcript IDs across samples in multi-sample directories"
      ),
      example_header = "Name\tLength\tEffectiveLength\tTPM\tNumReads"
    ),
    per_sample_tsv = list(
      format = "per_sample_tsv",
      version = TS_IMPORT_CONTRACT_VERSION,
      required_cols = c("gene_id", "count"),
      optional_cols = c("gene_symbol", "strand", "length"),
      value_rules = c(
        "tab- or comma-separated file (plain or .gz)",
        "one file per sample; unique sample IDs inferred or supplied",
        "finite non-negative numeric counts"
      ),
      example_header = "gene_id\tcount"
    )
  )
  specs[[format]]
}

.ts_contract_read_tsv <- function(path) {
  src <- if (grepl("\\.gz$", tolower(path))) gzfile(path, open = "rt") else path
  on.exit({
    if (inherits(src, "connection")) try(close(src), silent = TRUE)
  }, add = TRUE)
  utils::read.delim(
    file = src,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = ""
  )
}

.ts_contract_summaries <- function(ok, format, errors, warnings, detail_fr, detail_en) {
  if (isTRUE(ok) && length(warnings) == 0L) {
    list(
      fr = sprintf("[%s] OK — %s", format, detail_fr),
      en = sprintf("[%s] OK — %s", format, detail_en)
    )
  } else if (isTRUE(ok)) {
    list(
      fr = sprintf("[%s] OK avec %d avertissement(s) — %s", format, length(warnings), detail_fr),
      en = sprintf("[%s] OK with %d warning(s) — %s", format, length(warnings), detail_en)
    )
  } else {
    list(
      fr = sprintf("[%s] ECHEC (%d erreur(s)) — %s", format, length(errors), detail_fr),
      en = sprintf("[%s] FAILED (%d error(s)) — %s", format, length(errors), detail_en)
    )
  }
}

#' Validate a Salmon `quant.sf` table or file against the onboarding contract
#'
#' @param x A `data.frame` or path to a `quant.sf` / `quant.sf.gz` TSV file.
#' @param sample_id Optional sample identifier (inferred from parent directory
#'   when `x` is a file path).
#' @return Named list with `ok`, `format`, `sample_id`, `n_transcripts`,
#'   `total_reads`, `errors`, `warnings`, `summary_fr`, `summary_en`.
ts_validate_salmon_quant <- function(x, sample_id = NULL) {
  errors <- character(0)
  warnings <- character(0)
  req_cols <- c("Name", "Length", "EffectiveLength", "TPM", "NumReads")

  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) {
      msg <- sprintf("File not found: %s", x)
      s <- .ts_contract_summaries(FALSE, "salmon_quant", msg, warnings, msg, msg)
      return(list(
        ok = FALSE, format = "salmon_quant",
        sample_id = sample_id %||% basename(dirname(x)),
        n_transcripts = 0L, total_reads = 0,
        errors = msg, warnings = warnings,
        summary_fr = s$fr, summary_en = s$en
      ))
    }
    if (is.null(sample_id) || !nzchar(sample_id)) {
      sample_id <- basename(dirname(normalizePath(x, winslash = "/", mustWork = FALSE)))
    }
    df <- tryCatch(.ts_contract_read_tsv(x), error = function(e) e$message)
    if (is.character(df)) {
      msg <- sprintf("Failed to read Salmon file: %s", df)
      s <- .ts_contract_summaries(FALSE, "salmon_quant", msg, warnings, msg, msg)
      return(list(
        ok = FALSE, format = "salmon_quant", sample_id = sample_id,
        n_transcripts = 0L, total_reads = 0,
        errors = msg, warnings = warnings,
        summary_fr = s$fr, summary_en = s$en
      ))
    }
  } else if (is.data.frame(x)) {
    df <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
    if (is.null(sample_id) || !nzchar(sample_id)) sample_id <- "sample"
  } else {
    msg <- "x must be a data.frame or path to quant.sf(.gz)"
    s <- .ts_contract_summaries(FALSE, "salmon_quant", msg, warnings, msg, msg)
    return(list(
      ok = FALSE, format = "salmon_quant", sample_id = sample_id %||% NA_character_,
      n_transcripts = 0L, total_reads = 0,
      errors = msg, warnings = warnings,
      summary_fr = s$fr, summary_en = s$en
    ))
  }

  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols) > 0L) {
    errors <- c(errors, sprintf("Missing required column(s): %s", paste(missing_cols, collapse = ", ")))
    s <- .ts_contract_summaries(FALSE, "salmon_quant", errors, warnings,
                                paste(errors, collapse = "; "), paste(errors, collapse = "; "))
    return(list(
      ok = FALSE, format = "salmon_quant", sample_id = sample_id,
      n_transcripts = nrow(df), total_reads = NA_real_,
      errors = errors, warnings = warnings,
      summary_fr = s$fr, summary_en = s$en
    ))
  }

  n_tx <- nrow(df)
  if (n_tx == 0L) {
    errors <- c(errors, "Salmon table has 0 transcripts")
  }

  tx_names <- trimws(as.character(df$Name))
  if (any(is.na(tx_names) | !nzchar(tx_names))) {
    errors <- c(errors, "Name column contains empty or NA transcript IDs")
  }
  if (anyDuplicated(tx_names) > 0L) {
    errors <- c(errors, sprintf("Name column contains %d duplicate transcript ID(s)", sum(duplicated(tx_names))))
  }

  num_cols <- c("Length", "EffectiveLength", "TPM", "NumReads")
  parsed <- list()
  for (col in num_cols) {
    v <- suppressWarnings(as.numeric(df[[col]]))
    parsed[[col]] <- v
    if (any(is.na(v) | !is.finite(v))) {
      errors <- c(errors, sprintf("Column '%s' contains NA or non-finite values", col))
    } else if (any(v < 0)) {
      errors <- c(errors, sprintf("Column '%s' contains negative values", col))
    }
  }

  total_reads <- if (length(parsed$NumReads) > 0L && all(is.finite(parsed$NumReads))) {
    sum(parsed$NumReads)
  } else {
    NA_real_
  }
  if (is.finite(total_reads) && total_reads <= 0) {
    errors <- c(errors, "Total NumReads must be > 0")
  }

  if (n_tx > 0L &&
      all(is.finite(parsed$Length)) &&
      all(is.finite(parsed$EffectiveLength))) {
    frac_gt <- mean(parsed$EffectiveLength > parsed$Length * 1.05)
    if (frac_gt > 0.05) {
      warnings <- c(
        warnings,
        sprintf("EffectiveLength exceeds Length * 1.05 for %.1f%% of transcripts", frac_gt * 100)
      )
    }
  }

  ok <- length(errors) == 0L
  detail_fr <- sprintf("%s : %d transcrits, %.1f reads", sample_id, n_tx,
                       if (is.finite(total_reads)) total_reads else 0)
  detail_en <- sprintf("%s: %d transcripts, %.1f reads", sample_id, n_tx,
                       if (is.finite(total_reads)) total_reads else 0)
  s <- .ts_contract_summaries(ok, "salmon_quant", errors, warnings, detail_fr, detail_en)

  list(
    ok = ok,
    format = "salmon_quant",
    sample_id = sample_id,
    n_transcripts = as.integer(n_tx),
    total_reads = total_reads,
    errors = errors,
    warnings = warnings,
    summary_fr = s$fr,
    summary_en = s$en
  )
}

#' Validate a multi-sample Salmon output directory (`<sample>/quant.sf`)
#'
#' @param dir_path Directory containing one subdirectory per sample with
#'   `quant.sf` or `quant.sf.gz`.
#' @return Named list with `ok`, `n_samples`, `samples`, `shared_transcripts`,
#'   `errors`, `warnings`, `summary_fr`, `summary_en`.
ts_validate_salmon_dir <- function(dir_path) {
  errors <- character(0)
  warnings <- character(0)

  if (!is.character(dir_path) || length(dir_path) != 1L || !dir.exists(dir_path)) {
    msg <- sprintf("Directory not found: %s", as.character(dir_path)[1L])
    s <- .ts_contract_summaries(FALSE, "salmon_dir", msg, warnings, msg, msg)
    return(list(
      ok = FALSE, n_samples = 0L, samples = character(0),
      shared_transcripts = 0L, errors = msg, warnings = warnings,
      summary_fr = s$fr, summary_en = s$en
    ))
  }

  subdirs <- sort(list.dirs(dir_path, full.names = TRUE, recursive = FALSE))
  qfiles <- character(0)
  sample_ids <- character(0)
  for (sd in subdirs) {
    cand <- file.path(sd, c("quant.sf", "quant.sf.gz"))
    hit <- cand[file.exists(cand)]
    if (length(hit) > 0L) {
      qfiles <- c(qfiles, hit[1L])
      sample_ids <- c(sample_ids, basename(sd))
    }
  }

  if (length(qfiles) == 0L) {
    msg <- "No <sample>/quant.sf(.gz) files found in directory"
    s <- .ts_contract_summaries(FALSE, "salmon_dir", msg, warnings, msg, msg)
    return(list(
      ok = FALSE, n_samples = 0L, samples = character(0),
      shared_transcripts = 0L, errors = msg, warnings = warnings,
      summary_fr = s$fr, summary_en = s$en
    ))
  }

  tx_sets <- vector("list", length(qfiles))
  for (i in seq_along(qfiles)) {
    res <- ts_validate_salmon_quant(qfiles[i], sample_id = sample_ids[i])
    if (!res$ok) {
      errors <- c(errors, sprintf("[%s] %s", sample_ids[i], paste(res$errors, collapse = "; ")))
    }
    if (length(res$warnings) > 0L) {
      warnings <- c(warnings, sprintf("[%s] %s", sample_ids[i], paste(res$warnings, collapse = "; ")))
    }
    df_i <- tryCatch(.ts_contract_read_tsv(qfiles[i]), error = function(e) NULL)
    if (is.data.frame(df_i) && "Name" %in% names(df_i)) {
      tx_sets[[i]] <- unique(trimws(as.character(df_i$Name)))
    } else {
      tx_sets[[i]] <- character(0)
    }
  }

  union_tx <- unique(unlist(tx_sets, use.names = FALSE))
  shared_tx <- if (length(tx_sets) > 0L) Reduce(intersect, tx_sets) else character(0)
  n_shared <- length(shared_tx)
  if (length(union_tx) > 0L) {
    if (n_shared == 0L) {
      errors <- c(errors, "0 shared transcript IDs across Salmon samples")
    } else if (n_shared < length(union_tx)) {
      warnings <- c(
        warnings,
        sprintf("Only %d/%d transcripts (%.1f%%) are shared across all samples",
                n_shared, length(union_tx), n_shared / length(union_tx) * 100)
      )
    }
  }

  ok <- length(errors) == 0L
  detail_fr <- sprintf("%d echantillon(s), %d transcrits communs", length(sample_ids), n_shared)
  detail_en <- sprintf("%d sample(s), %d shared transcripts", length(sample_ids), n_shared)
  s <- .ts_contract_summaries(ok, "salmon_dir", errors, warnings, detail_fr, detail_en)

  list(
    ok = ok,
    n_samples = as.integer(length(sample_ids)),
    samples = sample_ids,
    shared_transcripts = as.integer(n_shared),
    errors = errors,
    warnings = warnings,
    summary_fr = s$fr,
    summary_en = s$en
  )
}

#' Validate a Bulk counts matrix (and optional sample metadata) against contract
#'
#' @param counts_mat Numeric matrix (or data.frame) with genes as rows and
#'   samples as columns.
#' @param metadata Optional data.frame describing samples.
#' @param id_col Column name in `metadata` containing sample IDs.
#' @param group_col Optional column name in `metadata` containing experimental
#'   condition/group labels for replicate-count checks.
#' @return Named list with `ok`, `format`, `n_genes`, `n_samples`,
#'   `integer_like`, `errors`, `warnings`, `summary_fr`, `summary_en`.
ts_validate_counts_contract <- function(counts_mat,
                                        metadata = NULL,
                                        id_col = "sample_id",
                                        group_col = "condition") {
  errors <- character(0)
  warnings <- character(0)

  if (is.data.frame(counts_mat)) {
    counts_mat <- as.matrix(counts_mat)
  }
  if (!is.matrix(counts_mat) || !is.numeric(counts_mat)) {
    msg <- "counts_mat must be a numeric matrix"
    s <- .ts_contract_summaries(FALSE, "counts_matrix", msg, warnings, msg, msg)
    return(list(
      ok = FALSE, format = "counts_matrix", n_genes = 0L, n_samples = 0L,
      integer_like = NA, errors = msg, warnings = warnings,
      summary_fr = s$fr, summary_en = s$en
    ))
  }

  n_genes <- nrow(counts_mat)
  n_samples <- ncol(counts_mat)
  if (n_genes < 1L || n_samples < 1L) {
    errors <- c(errors, "counts_mat must have at least 1 row and 1 column")
  } else if (n_samples < 2L) {
    warnings <- c(warnings, "counts_mat has fewer than 2 samples; DE requires replicates")
  }

  rn <- rownames(counts_mat)
  cn <- colnames(counts_mat)
  if (is.null(rn) || any(is.na(rn) | !nzchar(trimws(rn)))) {
    errors <- c(errors, "counts_mat rownames (gene IDs) must be present and non-empty")
  } else if (anyDuplicated(rn) > 0L) {
    errors <- c(errors, sprintf("counts_mat contains %d duplicate gene ID(s)", sum(duplicated(rn))))
  }
  if (is.null(cn) || any(is.na(cn) | !nzchar(trimws(cn)))) {
    errors <- c(errors, "counts_mat colnames (sample IDs) must be present and non-empty")
  } else if (anyDuplicated(cn) > 0L) {
    errors <- c(errors, sprintf("counts_mat contains %d duplicate sample ID(s)", sum(duplicated(cn))))
  }

  vals <- as.numeric(counts_mat)
  integer_like <- NA
  if (length(vals) > 0L) {
    if (any(is.na(vals) | !is.finite(vals))) {
      errors <- c(errors, "counts_mat contains NA, NaN, or non-finite values")
    } else if (any(vals < 0)) {
      errors <- c(errors, "counts_mat contains negative values")
    } else {
      integer_like <- all(abs(vals - round(vals)) < 1e-6)
      if (!isTRUE(integer_like)) {
        warnings <- c(
          warnings,
          "counts_mat contains non-integer values (looks like TPM/FPKM or normalized matrix; raw counts recommended for DESeq2/edgeR)"
        )
      }
    }
  }

  if (!is.null(metadata)) {
    if (!is.data.frame(metadata)) {
      errors <- c(errors, "metadata must be a data.frame")
    } else if (!(id_col %in% names(metadata))) {
      errors <- c(errors, sprintf("metadata is missing id_col '%s'", id_col))
    } else if (!is.null(cn)) {
      meta_ids <- trimws(as.character(metadata[[id_col]]))
      if (exists("bulk_concordance_summary", mode = "function")) {
        conc <- bulk_concordance_summary(cn, meta_ids)
        if (!is.null(conc$n_common) && conc$n_common == 0L) {
          errors <- c(errors, "0 matching sample IDs between counts_mat and metadata")
        } else if (length(conc$counts_only %||% character(0)) > 0L ||
                   length(conc$meta_only %||% character(0)) > 0L) {
          warnings <- c(
            warnings,
            sprintf("Sample ID mismatch: %d only in counts, %d only in metadata",
                    length(conc$counts_only %||% character(0)),
                    length(conc$meta_only %||% character(0)))
          )
        }
      } else {
        common <- intersect(cn, meta_ids)
        if (length(common) == 0L) {
          errors <- c(errors, "0 matching sample IDs between counts_mat and metadata")
        } else if (length(common) < length(union(cn, meta_ids))) {
          warnings <- c(
            warnings,
            sprintf("Partial sample ID overlap: %d shared out of %d",
                    length(common), length(union(cn, meta_ids)))
          )
        }
      }

      if (!is.null(group_col) && (group_col %in% names(metadata))) {
        matched <- metadata[meta_ids %in% cn, , drop = FALSE]
        if (nrow(matched) > 0L) {
          tbl <- table(as.character(matched[[group_col]]))
          if (any(tbl < 2L)) {
            small_grps <- names(tbl)[tbl < 2L]
            warnings <- c(
              warnings,
              sprintf("Group(s) with fewer than 2 replicates: %s",
                      paste(small_grps, collapse = ", "))
            )
          }
        }
      }
    }
  }

  ok <- length(errors) == 0L
  detail_fr <- sprintf("%d genes x %d echantillons (entiers=%s)", n_genes, n_samples,
                       if (is.na(integer_like)) "NA" else if (integer_like) "oui" else "non")
  detail_en <- sprintf("%d genes x %d samples (integer_like=%s)", n_genes, n_samples,
                       if (is.na(integer_like)) "NA" else if (integer_like) "yes" else "no")
  s <- .ts_contract_summaries(ok, "counts_matrix", errors, warnings, detail_fr, detail_en)

  list(
    ok = ok,
    format = "counts_matrix",
    n_genes = as.integer(n_genes),
    n_samples = as.integer(n_samples),
    integer_like = integer_like,
    errors = errors,
    warnings = warnings,
    summary_fr = s$fr,
    summary_en = s$en
  )
}

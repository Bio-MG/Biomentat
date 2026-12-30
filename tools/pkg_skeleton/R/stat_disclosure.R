# ==============================================================================
# stat_disclosure.R — E5 slice 1: shared statistical disclosure layer
# ==============================================================================
# Pure R helper (no shiny:: dependency) producing a uniform, auditable
# disclosure block for inferential outputs: method actually used, statistical
# test, multiple-testing adjustment, sample size n, fallbacks taken, and the
# validation regime of any performance estimate (apparent vs cross-validated vs
# nested).
#
# Reference: docs/audits/MODE_C_audit_2026-12-26.md §E5 (D5, extended).
# ==============================================================================

TS_DISCLOSURE_CV_TYPES <- c(
  "none",
  "apparent",
  "cross_validated",
  "nested",
  "external_validation"
)

TS_DISCLOSURE_SEVERITIES <- c("info", "warning", "caution")

.ts_disc_scalar_chr <- function(x, default = "") {
  if (is.null(x) || !length(x)) return(default)
  v <- as.character(x)[1L]
  if (is.na(v)) return(default)
  trimws(v)
}

#' Build a validated statistical disclosure record
#'
#' @param method Character scalar describing the method actually executed.
#' @param test Character scalar describing the statistical test (e.g. "Wald").
#' @param adjustment Character scalar for multiple-testing adjustment
#'   (e.g. "BH", "Bonferroni", "none", or NA_character_).
#' @param adjustment_na_reason Required non-empty explanation when `adjustment`
#'   is empty/NA/"none" or when `p_adjusted_has_na = TRUE`.
#' @param p_adjusted_has_na Logical scalar; TRUE if any reported `p_adjusted`
#'   value is NA.
#' @param n Optional sample/observation count (numeric/integer scalar or named
#'   vector).
#' @param fallbacks Optional character vector of fallbacks taken during
#'   computation.
#' @param cv_type Validation regime for any performance estimate. One of
#'   `TS_DISCLOSURE_CV_TYPES`.
#' @param notes Optional character vector of caveats.
#' @param severity Optional explicit severity override
#'   (`"info"`, `"warning"`, `"caution"`). When NULL, derived automatically.
#' @return A list of class `ts_stat_disclosure`.
ts_stat_disclosure <- function(method,
                               test = NA_character_,
                               adjustment = "BH",
                               adjustment_na_reason = NULL,
                               p_adjusted_has_na = FALSE,
                               n = NULL,
                               fallbacks = character(0),
                               cv_type = "none",
                               notes = character(0),
                               severity = NULL) {
  method_chr <- .ts_disc_scalar_chr(method, default = "")
  if (!nzchar(method_chr)) {
    stop("ts_stat_disclosure: 'method' must be a non-empty string.", call. = FALSE)
  }

  test_chr <- .ts_disc_scalar_chr(test, default = NA_character_)
  adj_chr <- .ts_disc_scalar_chr(adjustment, default = NA_character_)
  adj_reason <- .ts_disc_scalar_chr(adjustment_na_reason, default = NA_character_)
  has_na <- isTRUE(p_adjusted_has_na)

  cv_chr <- .ts_disc_scalar_chr(cv_type, default = "none")
  if (!(cv_chr %in% TS_DISCLOSURE_CV_TYPES)) {
    stop(
      "ts_stat_disclosure: invalid 'cv_type' ('", cv_chr, "'). Must be one of: ",
      paste(TS_DISCLOSURE_CV_TYPES, collapse = ", "),
      call. = FALSE
    )
  }

  fb <- as.character(fallbacks)
  fb <- trimws(fb[!is.na(fb) & nzchar(trimws(fb))])

  nt <- as.character(notes)
  nt <- trimws(nt[!is.na(nt) & nzchar(trimws(nt))])

  adj_missing_or_none <- is.na(adj_chr) || !nzchar(adj_chr) || tolower(adj_chr) == "none"
  if ((has_na || adj_missing_or_none) && (is.na(adj_reason) || !nzchar(adj_reason))) {
    stop(
      "ts_stat_disclosure: 'adjustment_na_reason' is required when adjustment is missing/'none' or p_adjusted contains NA.",
      call. = FALSE
    )
  }

  sev <- if (!is.null(severity)) {
    s <- .ts_disc_scalar_chr(severity, default = "")
    if (!(s %in% TS_DISCLOSURE_SEVERITIES)) {
      stop("ts_stat_disclosure: invalid 'severity' ('", s, "').", call. = FALSE)
    }
    s
  } else if (identical(cv_chr, "apparent") || length(fb) > 0L) {
    "caution"
  } else if (has_na || adj_missing_or_none) {
    "warning"
  } else {
    "info"
  }

  structure(
    list(
      method = method_chr,
      test = test_chr,
      adjustment = if (nzchar(adj_chr)) adj_chr else NA_character_,
      adjustment_na_reason = if (!is.na(adj_reason) && nzchar(adj_reason)) adj_reason else NULL,
      p_adjusted_has_na = has_na,
      n = n,
      fallbacks = fb,
      cv_type = cv_chr,
      notes = nt,
      severity = sev
    ),
    class = c("ts_stat_disclosure", "list")
  )
}

#' Validate that a results table never carries unexplained NA p_adjusted values
#'
#' @param df data.frame containing inferential results.
#' @param p_col Name of raw p-value column (optional presence).
#' @param padj_col Name of adjusted p-value column.
#' @param reason Character scalar explaining why `p_adjusted` is NA (if any).
#' @return Invisible list with `ok`, `n_total`, `n_na`, `reason`.
ts_validate_padj_disclosure <- function(df,
                                        p_col = "p_value",
                                        padj_col = "p_adjusted",
                                        reason = NULL) {
  if (!is.data.frame(df)) {
    stop("ts_validate_padj_disclosure: 'df' must be a data.frame.", call. = FALSE)
  }
  if (!(padj_col %in% colnames(df))) {
    return(invisible(list(
      ok = TRUE,
      n_total = nrow(df),
      n_na = 0L,
      reason = NULL
    )))
  }
  vals <- df[[padj_col]]
  n_total <- length(vals)
  n_na <- sum(is.na(vals))
  reason_chr <- .ts_disc_scalar_chr(reason, default = "")
  ok <- (n_na == 0L) || nzchar(reason_chr)
  invisible(list(
    ok = ok,
    n_total = n_total,
    n_na = as.integer(n_na),
    has_p_col = p_col %in% colnames(df),
    reason = if (nzchar(reason_chr)) reason_chr else NULL
  ))
}

#' Return Bootstrap/bslib alert class for a disclosure record
#'
#' @param disc A `ts_stat_disclosure` object.
#' @return Character scalar (`"alert-info"`, `"alert-warning"`, `"alert-danger"`).
ts_stat_disclosure_badge_class <- function(disc) {
  if (!inherits(disc, "ts_stat_disclosure")) {
    stop("ts_stat_disclosure_badge_class: expected a ts_stat_disclosure object.", call. = FALSE)
  }
  switch(disc$severity,
    info = "alert-info",
    warning = "alert-warning",
    caution = "alert-danger",
    "alert-info"
  )
}

.ts_disc_fmt_n <- function(n) {
  if (is.null(n) || !length(n)) return(NULL)
  if (!is.null(names(n)) && all(nzchar(names(n)))) {
    paste(sprintf("%s=%s", names(n), as.character(n)), collapse = ", ")
  } else {
    paste(as.character(n), collapse = ", ")
  }
}

#' Format a statistical disclosure block as plain text or markdown
#'
#' @param disc A `ts_stat_disclosure` object.
#' @param format Output format: `"text"` or `"markdown"`.
#' @return Character scalar.
ts_format_stat_disclosure <- function(disc, format = c("text", "markdown")) {
  if (!inherits(disc, "ts_stat_disclosure")) {
    stop("ts_format_stat_disclosure: expected a ts_stat_disclosure object.", call. = FALSE)
  }
  format <- match.arg(format)
  parts <- character(0)

  lbl <- function(k, v) {
    if (identical(format, "markdown")) sprintf("**%s:** %s", k, v) else sprintf("%s: %s", k, v)
  }

  parts <- c(parts, lbl("Method", disc$method))
  if (!is.na(disc$test) && nzchar(disc$test)) {
    parts <- c(parts, lbl("Test", disc$test))
  }
  adj_txt <- if (!is.na(disc$adjustment) && nzchar(disc$adjustment)) disc$adjustment else "none"
  if (!is.null(disc$adjustment_na_reason)) {
    adj_txt <- sprintf("%s (%s)", adj_txt, disc$adjustment_na_reason)
  }
  parts <- c(parts, lbl("Adjustment", adj_txt))

  n_txt <- .ts_disc_fmt_n(disc$n)
  if (!is.null(n_txt)) {
    parts <- c(parts, lbl("n", n_txt))
  }
  if (!identical(disc$cv_type, "none")) {
    cv_label <- gsub("_", " ", disc$cv_type, fixed = TRUE)
    if (identical(disc$cv_type, "apparent")) {
      cv_label <- paste0(cv_label, " (optimistic — no resampling)")
    }
    parts <- c(parts, lbl("Validation", cv_label))
  }
  if (length(disc$fallbacks)) {
    parts <- c(parts, lbl("Fallbacks", paste(disc$fallbacks, collapse = "; ")))
  }
  if (length(disc$notes)) {
    parts <- c(parts, lbl("Notes", paste(disc$notes, collapse = "; ")))
  }

  paste(parts, collapse = if (identical(format, "markdown")) " | " else " | ")
}

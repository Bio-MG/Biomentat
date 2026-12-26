# =============================================================================
# tools/pkg_skeleton/R/bio_ai_btw_adapter.R — Pilot B ([sapho] Hidden Gem)
# Read-only structured R object-summary context adapter for P2.2 Local Bio-AI
# =============================================================================
# Uses Posit's `btw` package when installed (strictly opt-in via
# requireNamespace("btw", quietly = TRUE)), with a deterministic pure-R
# fallback. Enforces zero network egress, strict class allowlist, PII column
# redaction, and character-length caps. Never executes arbitrary LLM code.
# =============================================================================

.bio_ai_btw_pii_pattern <- paste0(
  "(^|_|-)(email|e_mail|mail|phone|tel|mobile|ssn|sin|mrn|patient_id|",
  "subject_id|participant_id|dob|birth|birthdate|address|zip|postal|",
  "first_name|last_name|full_name|api_key|token|secret|password)($|_|-)"
)

#' Check whether optional btw backend is installed
#'
#' @return Logical scalar.
bio_ai_btw_available <- function() {
  requireNamespace("btw", quietly = TRUE)
}

.bio_ai_btw_redact_df <- function(df, max_rows = 5L, max_cols = 12L) {
  keep_cols <- colnames(df)[!grepl(.bio_ai_btw_pii_pattern, colnames(df), ignore.case = TRUE)]
  if (length(keep_cols) == 0L) {
    return(data.frame(.note = "[all columns redacted]", stringsAsFactors = FALSE))
  }
  if (length(keep_cols) > max_cols) {
    keep_cols <- keep_cols[seq_len(max_cols)]
  }
  utils::head(df[, keep_cols, drop = FALSE], n = max(0L, as.integer(max_rows)))
}

.bio_ai_btw_allowed_class <- function(x) {
  is.data.frame(x) ||
    is.matrix(x) ||
    inherits(x, "Matrix") ||
    inherits(x, "SummarizedExperiment") ||
    inherits(x, "Seurat") ||
    is.atomic(x) ||
    is.list(x)
}

#' Produce a bounded, PII-redacted, read-only summary of an R object
#'
#' @param x Object to summarize (strictly allowlisted classes only; functions,
#'   environments, connections, and formulas are rejected).
#' @param label Optional character label for the summary header.
#' @param use_btw Logical; prefer `btw::btw_this()` when installed (default `TRUE`).
#' @param max_chars Integer cap on returned text length (default `1200L`).
#' @return Character scalar summary (never throws on benign formatting quirks).
bio_ai_btw_summarize_object <- function(x,
                                        label = "object",
                                        use_btw = TRUE,
                                        max_chars = 1200L) {
  lbl <- as.character(label %||% "object")[1L]
  cap <- max(120L, as.integer(max_chars))

  # Reject unsafe runtime types that could leak closures, env vars, or handles
  if (is.function(x) || is.environment(x) || inherits(x, "connection") ||
      inherits(x, "formula") || typeof(x) %in% c("closure", "builtin", "special", "environment", "externalptr")) {
    return(sprintf("[%s] rejected: unsafe object class (%s)", lbl, paste(class(x), collapse = "/")))
  }
  if (is.null(x)) {
    return(sprintf("[%s] NULL", lbl))
  }
  if (!.bio_ai_btw_allowed_class(x)) {
    return(sprintf("[%s] class=%s (summary skipped: not in read-only allowlist)",
                   lbl, paste(class(x), collapse = "/")))
  }

  # Redact PII columns before sending data.frame to any formatter
  target <- x
  n_redacted <- 0L
  if (is.data.frame(x)) {
    all_cols <- colnames(x)
    pii_hits <- grepl(.bio_ai_btw_pii_pattern, all_cols, ignore.case = TRUE)
    n_redacted <- sum(pii_hits)
    target <- .bio_ai_btw_redact_df(x, max_rows = 5L, max_cols = 12L)
    if (nrow(x) > nrow(target) || ncol(x) > ncol(target)) {
      attr(target, "orig_dim") <- c(nrow(x), ncol(x))
    }
  }

  txt <- ""
  used_backend <- "fallback"
  if (isTRUE(use_btw) && bio_ai_btw_available() &&
      (is.data.frame(target) || is.matrix(target) || is.atomic(target))) {
    txt <- tryCatch({
      res <- btw::btw_this(target)
      out <- paste(as.character(res), collapse = "\n")
      if (nzchar(trimws(out))) {
        used_backend <- "btw"
        out
      } else {
        ""
      }
    }, error = function(e) "")
  }

  if (!nzchar(trimws(txt))) {
    if (is.data.frame(x)) {
      dims <- sprintf("%d rows x %d cols", nrow(x), ncol(x))
      shown_cols <- paste(colnames(target), collapse = ", ")
      red_note <- if (n_redacted > 0L) sprintf(" (%d PII col(s) redacted)", n_redacted) else ""
      txt <- sprintf("data.frame [%s]; cols: %s%s", dims, shown_cols, red_note)
    } else if (is.matrix(x) || inherits(x, "Matrix")) {
      txt <- sprintf("%s [%d rows x %d cols]", class(x)[1L], nrow(x), ncol(x))
    } else if (inherits(x, "SummarizedExperiment")) {
      assay_nms <- tryCatch(paste(SummarizedExperiment::assayNames(x), collapse = ", "), error = function(e) "?")
      txt <- sprintf("SummarizedExperiment [%d features x %d samples]; assays: %s",
                     nrow(x), ncol(x), assay_nms)
    } else if (inherits(x, "Seurat")) {
      txt <- sprintf("Seurat [%d features x %d cells]", nrow(x), ncol(x))
    } else if (is.list(x)) {
      nms <- names(x) %||% rep("", length(x))
      nms <- utils::head(nms[nzchar(nms)], 12L)
      txt <- sprintf("list [length=%d]; keys: %s", length(x),
                     if (length(nms)) paste(nms, collapse = ", ") else "(unnamed)")
    } else if (is.atomic(x)) {
      preview <- paste(utils::head(as.character(x), 6L), collapse = ", ")
      txt <- sprintf("%s [length=%d]: %s", class(x)[1L], length(x), preview)
    }
  }

  header <- sprintf("### %s (backend=%s)", lbl, used_backend)
  full <- paste(header, txt, sep = "\n")
  if (nchar(full) > cap) {
    full <- paste0(substr(full, 1L, cap - 15L), "\n...[truncated]")
  }
  full
}

#' Build a compact read-only session context string for P2.2 Local Bio-AI
#'
#' @param objects Named list of allowlisted R objects (e.g., `de_table`,
#'   `metadata`, `sc_obj`).
#' @param use_btw Logical; use `btw::btw_this()` when available (default `TRUE`).
#' @param max_total_chars Integer cap on total prompt context length (default `4000L`).
#' @return Character scalar combining redacted summaries of each object.
bio_ai_btw_build_session_context <- function(objects,
                                             use_btw = TRUE,
                                             max_total_chars = 4000L) {
  if (is.null(objects) || !is.list(objects) || length(objects) == 0L) {
    return("")
  }
  nms <- names(objects)
  if (is.null(nms)) nms <- paste0("obj_", seq_along(objects))
  per_cap <- max(200L, as.integer(floor(as.integer(max_total_chars) / max(1L, length(objects)))))
  parts <- vapply(seq_along(objects), function(i) {
    bio_ai_btw_summarize_object(
      objects[[i]],
      label = if (nzchar(nms[i])) nms[i] else paste0("obj_", i),
      use_btw = use_btw,
      max_chars = per_cap
    )
  }, character(1))
  combined <- paste(parts, collapse = "\n\n")
  cap <- max(200L, as.integer(max_total_chars))
  if (nchar(combined) > cap) {
    combined <- paste0(substr(combined, 1L, cap - 15L), "\n...[truncated]")
  }
  combined
}

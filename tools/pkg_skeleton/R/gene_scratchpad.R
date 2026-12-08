# tools/pkg_skeleton/R/gene_scratchpad.R
# =============================================================================
# BH-28 : Global Gene Scratchpad (Panier transversal de gènes)
#
# Pure, Shiny-free helpers for managing a cross-omics gene basket shared across
# Bulk, Single-Cell, and Spatial modules and persisted in session checkpoints.
#
# State contract (`ts_scratchpad_new()`):
#   list(
#     version      = integer(1),   # monotonically incremented on every mutation
#     genes        = character(),  # deduplicated ordered gene symbols
#     sources      = list(),       # provenance log: list(list(source, label, n_added, at))
#     active_label = character(1) or NULL,
#     updated_at   = POSIXct or character
#   )
# =============================================================================

TS_SCRATCHPAD_MAX_GENES <- 2000L

#' Create a new Global Gene Scratchpad state object
#'
#' @param genes Optional initial character vector of gene symbols.
#' @param source Provenance tag for initial genes (default `"manual"`).
#' @param label Optional human-readable label for the initial batch.
#' @return A canonical scratchpad state list.
ts_scratchpad_new <- function(genes = character(0),
                              source = "manual",
                              label = NULL) {
  clean <- ts_scratchpad_normalize_genes(genes)
  if (length(clean) > TS_SCRATCHPAD_MAX_GENES) {
    clean <- clean[seq_len(TS_SCRATCHPAD_MAX_GENES)]
  }
  now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  sources <- if (length(clean) > 0L) {
    list(list(
      source  = as.character(source %||% "manual")[1L],
      label   = if (!is.null(label) && nzchar(as.character(label)[1L])) as.character(label)[1L] else NULL,
      n_added = length(clean),
      at      = now
    ))
  } else {
    list()
  }
  list(
    version      = 1L,
    genes        = clean,
    sources      = sources,
    active_label = if (!is.null(label) && nzchar(as.character(label)[1L])) as.character(label)[1L] else NULL,
    updated_at   = now
  )
}

#' Normalize a character vector of gene symbols (trim, drop NA/empty, deduplicate)
#'
#' @param genes Character vector (or list/factor coercible to character).
#' @return Deduplicated non-empty character vector preserving first-seen order.
ts_scratchpad_normalize_genes <- function(genes) {
  if (is.null(genes) || length(genes) == 0L) return(character(0))
  v <- trimws(as.character(unlist(genes, use.names = FALSE)))
  v <- v[!is.na(v) & nzchar(v)]
  if (length(v) == 0L) return(character(0))
  v[!duplicated(v)]
}

#' Parse free-text gene input (comma, semicolon, whitespace, or R c(...))
#'
#' @param text Scalar character string pasted by the user.
#' @return Deduplicated character vector of gene symbols.
ts_scratchpad_parse <- function(text) {
  if (is.null(text) || length(text) == 0L) return(character(0))
  raw <- paste(as.character(text), collapse = "\n")
  if (!nzchar(trimws(raw))) return(character(0))
  # Strip optional R vector wrapper c(...) and quotes
  cleaned <- gsub("^\\s*c\\s*\\(|\\)\\s*$", "", raw)
  cleaned <- gsub("[\"']", "", cleaned)
  tokens <- unlist(strsplit(cleaned, "[,;[:space:]]+"))
  ts_scratchpad_normalize_genes(tokens)
}

#' Add genes to an existing scratchpad state
#'
#' @param pad Existing scratchpad state (or NULL to initialize).
#' @param genes Character vector of genes to add.
#' @param source Provenance tag (e.g., `"bulk_de"`, `"sc_viz"`, `"spatial_viz"`, `"manual"`).
#' @param label Optional batch label (e.g., contrast name).
#' @return Updated scratchpad state with incremented `version`.
ts_scratchpad_add <- function(pad, genes, source = "manual", label = NULL) {
  if (is.null(pad) || !is.list(pad) || is.null(pad$genes)) {
    pad <- ts_scratchpad_new()
  }
  incoming <- ts_scratchpad_normalize_genes(genes)
  if (length(incoming) == 0L) return(pad)

  existing <- ts_scratchpad_normalize_genes(pad$genes)
  new_only <- setdiff(incoming, existing)
  merged <- c(existing, new_only)
  if (length(merged) > TS_SCRATCHPAD_MAX_GENES) {
    merged <- merged[seq_len(TS_SCRATCHPAD_MAX_GENES)]
  }
  n_added <- max(0L, length(merged) - length(existing))
  now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  src_entry <- list(
    source  = as.character(source %||% "manual")[1L],
    label   = if (!is.null(label) && nzchar(as.character(label)[1L])) as.character(label)[1L] else NULL,
    n_added = n_added,
    at      = now
  )
  sources <- c(pad$sources %||% list(), list(src_entry))
  if (length(sources) > 50L) {
    sources <- utils::tail(sources, 50L)
  }
  list(
    version      = as.integer(pad$version %||% 0L) + 1L,
    genes        = merged,
    sources      = sources,
    active_label = src_entry$label %||% pad$active_label,
    updated_at   = now
  )
}

#' Remove specific genes from a scratchpad state
#'
#' @param pad Existing scratchpad state.
#' @param genes Character vector of gene symbols to remove.
#' @return Updated scratchpad state.
ts_scratchpad_remove <- function(pad, genes) {
  if (is.null(pad) || !is.list(pad) || is.null(pad$genes)) {
    return(ts_scratchpad_new())
  }
  drop <- ts_scratchpad_normalize_genes(genes)
  if (length(drop) == 0L) return(pad)
  kept <- setdiff(pad$genes, drop)
  if (length(kept) == length(pad$genes)) return(pad)
  list(
    version      = as.integer(pad$version %||% 0L) + 1L,
    genes        = kept,
    sources      = pad$sources %||% list(),
    active_label = pad$active_label,
    updated_at   = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
}

#' Clear all genes from a scratchpad state
#'
#' @param pad Existing scratchpad state.
#' @return Empty scratchpad state with incremented `version`.
ts_scratchpad_clear <- function(pad) {
  prev_v <- if (is.list(pad) && !is.null(pad$version)) as.integer(pad$version) else 0L
  list(
    version      = prev_v + 1L,
    genes        = character(0),
    sources      = list(),
    active_label = NULL,
    updated_at   = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
}

#' Intersect scratchpad genes with an omics object's feature universe
#'
#' @param pad Scratchpad state or character vector of genes.
#' @param universe Character vector of available gene/feature names in target dataset.
#' @param case_insensitive Logical; if TRUE, falls back to case-insensitive match while
#'   returning the target `universe` symbol casing.
#' @param limit Optional integer cap on returned genes (NULL = no cap).
#' @return Character vector of matched genes in `universe` casing, ordered by scratchpad order.
ts_scratchpad_intersect <- function(pad, universe, case_insensitive = TRUE, limit = NULL) {
  genes <- if (is.list(pad)) pad$genes else pad
  genes <- ts_scratchpad_normalize_genes(genes)
  if (length(genes) == 0L || is.null(universe) || length(universe) == 0L) {
    return(character(0))
  }
  univ <- as.character(universe)
  exact <- genes[genes %in% univ]
  if (isTRUE(case_insensitive) && length(exact) < length(genes)) {
    rem <- setdiff(genes, exact)
    univ_low <- tolower(univ)
    idx <- match(tolower(rem), univ_low)
    matched_ci <- univ[idx[!is.na(idx)]]
    out <- ts_scratchpad_normalize_genes(c(exact, matched_ci))
  } else {
    out <- exact
  }
  if (!is.null(limit) && is.finite(limit) && limit > 0L && length(out) > limit) {
    out <- out[seq_len(as.integer(limit))]
  }
  out
}

#' Format scratchpad genes as a copy-ready R character vector literal
#'
#' @param pad Scratchpad state or character vector of genes.
#' @return Scalar string like `c("CD4", "PTPRC")`.
ts_scratchpad_format_r <- function(pad) {
  genes <- if (is.list(pad)) pad$genes else pad
  genes <- ts_scratchpad_normalize_genes(genes)
  if (length(genes) == 0L) return("character(0)")
  quoted <- sprintf('"%s"', gsub('"', '\\"', genes, fixed = TRUE))
  paste0("c(", paste(quoted, collapse = ", "), ")")
}

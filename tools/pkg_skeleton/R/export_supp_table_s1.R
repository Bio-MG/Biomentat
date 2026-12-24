# ==============================================================================
# tools/pkg_skeleton/R/export_supp_table_s1.R
# OUT-4 #18 : Journal-Ready "Supplementary Table S1" Multi-Sheet Excel Generator
# Pure R (no Shiny calls, no set.seed()). Uses openxlsx (already in renv.lock).
# ==============================================================================

#' Compute SHA-256 hex digest of a file (safe fallback to md5sum).
#' @keywords internal
.ts_s1_sha256_file <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    return(NA_character_)
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    return(unname(digest::digest(file = path, algo = "sha256", serialize = FALSE)))
  }
  paste0("md5:", unname(tools::md5sum(path)))
}

#' Compute SHA-256 hex digest of an in-memory data.frame (safe fallback).
#' @keywords internal
.ts_s1_sha256_df <- function(df) {
  if (is.null(df) || !is.data.frame(df)) return(NA_character_)
  if (requireNamespace("digest", quietly = TRUE)) {
    return(unname(digest::digest(df, algo = "sha256")))
  }
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(df, tf)
  paste0("md5:", unname(tools::md5sum(tf)))
}

#' Sanitize and deduplicate Excel sheet names (<= 31 chars, no illegal chars).
#' @keywords internal
.ts_s1_sanitize_sheet_names <- function(names_vec) {
  if (length(names_vec) == 0L) return(character(0))
  clean <- gsub("[:*?\\\\/\\[\\]]", "_", as.character(names_vec), perl = TRUE)
  clean <- trimws(clean)
  clean[!nzchar(clean)] <- "Sheet"
  clean <- substr(clean, 1L, 31L)
  out <- make.unique(clean, sep = "_")
  # Re-trim if make.unique pushed past 31 chars
  too_long <- nchar(out) > 31L
  if (any(too_long)) {
    for (i in which(too_long)) {
      suffix <- sprintf("_%d", i)
      out[i] <- paste0(substr(clean[i], 1L, 31L - nchar(suffix)), suffix)
    }
  }
  out
}

#' Coerce gene/symbol/feature columns to strict character so Excel never turns
#' SEPT2 / MARCH1 / DEC1 into calendar dates.
#' @keywords internal
.ts_s1_protect_gene_cols <- function(df) {
  if (!is.data.frame(df) || ncol(df) == 0L) return(df)
  gene_re <- "(?i)^(gene|symbol|feature|gene_symbol|feature_id|id)$"
  idx <- grep(gene_re, names(df), perl = TRUE)
  for (j in idx) {
    df[[j]] <- as.character(df[[j]])
  }
  df
}

#' Safely coerce an object to a non-empty data.frame, or return NULL.
#' @keywords internal
.ts_s1_as_df <- function(x) {
  if (is.null(x)) return(NULL)
  df <- tryCatch(as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE),
                 error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0L || ncol(df) == 0L) return(NULL)
  .ts_s1_protect_gene_cols(df)
}

#' Collect available non-empty tables from explicit arguments and global_data
#' for Supplementary Table S1, Reviewer Dossier, and ReproCapsule exports.
#'
#' @param global_data ReactiveValues or plain list (optional).
#' @param bulk_de Optional Bulk DE data.frame.
#' @param pathways Optional pathways enrichment data.frame.
#' @param sc_markers Optional Single-Cell markers data.frame.
#' @param sc_da Optional Single-Cell differential abundance data.frame.
#' @param spatial_roi Optional Spatial ROI summary data.frame.
#' @param generic_omics Optional Generic Omics table data.frame.
#' @param extra_tables Optional named list of extra data.frames.
#' @return Named list of non-empty data.frames with gene columns typed as character.
ts_supp_s1_collect_tables <- function(global_data = NULL,
                                      bulk_de = NULL,
                                      pathways = NULL,
                                      sc_markers = NULL,
                                      sc_da = NULL,
                                      spatial_roi = NULL,
                                      generic_omics = NULL,
                                      extra_tables = NULL) {
  gd <- global_data %||% list()

  if (is.null(bulk_de)) {
    bulk_de <- gd$bulk_de_results %||%
      (if (is.list(gd$bulk_obj)) gd$bulk_obj$de_results else NULL)
  }
  if (is.null(pathways)) {
    pathways <- gd$bulk_pathway_results %||%
      (if (is.list(gd$bulk_obj)) gd$bulk_obj$pathway_results else NULL)
  }
  if (is.null(sc_markers)) {
    sc_markers <- (if (is.list(gd$sc_results)) gd$sc_results$markers else NULL) %||%
      (if (is.list(gd$sc_shared)) gd$sc_shared$markers_data else NULL)
  }
  if (is.null(sc_da)) {
    sc_da <- (if (is.list(gd$sc_results)) gd$sc_results$da_table %||% gd$sc_results$da else NULL)
  }
  if (is.null(spatial_roi)) {
    sp_cache <- gd$spatial_results_cache
    if (is.list(sp_cache)) {
      spatial_roi <- sp_cache$roi_summary %||% sp_cache$deconv_summary %||% sp_cache$niche_summary
    }
  }
  if (is.null(generic_omics)) {
    generic_omics <- gd$generic_omics_results %||% gd$generic_omics_table
  }

  candidates <- list(
    Bulk_DE       = bulk_de,
    Pathways      = pathways,
    SC_Markers    = sc_markers,
    SC_DA         = sc_da,
    Spatial_ROI   = spatial_roi,
    Generic_Omics = generic_omics
  )

  if (is.list(extra_tables) && length(extra_tables) > 0L) {
    ex_nms <- names(extra_tables)
    if (is.null(ex_nms)) ex_nms <- paste0("Extra_", seq_along(extra_tables))
    for (i in seq_along(extra_tables)) {
      nm <- ex_nms[i]
      if (!nzchar(nm)) nm <- paste0("Extra_", i)
      candidates[[nm]] <- extra_tables[[i]]
    }
  }

  out <- list()
  for (nm in names(candidates)) {
    df <- .ts_s1_as_df(candidates[[nm]])
    if (!is.null(df)) out[[nm]] <- df
  }
  out
}

#' Export a styled, publication-ready Supplementary Table S1 Excel workbook.
#'
#' @param file Output `.xlsx` file path.
#' @param tables Named list of data.frames (e.g. from `ts_supp_s1_collect_tables()`).
#' @param provenance Optional provenance list (e.g. from `ts_collect_session_provenance()`).
#' @param title Workbook title displayed on `Cover_Provenance`.
#' @param methods_text Optional Materials & Methods paragraph.
#' @param thumbnail_paths Optional named or unnamed character vector of `.png` paths.
#' @param max_rows_per_sheet Maximum data rows written per sheet (default 50000L).
#' @return Invisible list with `path`, `sheets`, `row_counts`, `sha256_file`, `table_hashes`.
ts_export_supp_table_s1 <- function(file,
                                    tables = list(),
                                    provenance = NULL,
                                    title = "Biomentat Supplementary Table S1",
                                    methods_text = NULL,
                                    thumbnail_paths = NULL,
                                    max_rows_per_sheet = 50000L) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("openxlsx is required for ts_export_supp_table_s1().", call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
    stop("file must be a single non-empty path.", call. = FALSE)
  }
  parent <- dirname(file)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)

  max_rows <- max(1L, as.integer(max_rows_per_sheet %||% 50000L))
  prov <- provenance %||% list(
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    biomentat_version = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.5",
    r_version = R.version.string,
    active_palette = "default",
    language = "en",
    modalities = list(),
    study_cart = list(genes = character(0), clusters = character(0),
                      rois = character(0), signatures = character(0))
  )

  # Keep only non-empty data.frames
  valid_tables <- list()
  raw_names <- names(tables)
  if (length(tables) > 0L) {
    if (is.null(raw_names)) raw_names <- paste0("Table_", seq_along(tables))
    for (i in seq_along(tables)) {
      df <- .ts_s1_as_df(tables[[i]])
      if (!is.null(df)) {
        if (nrow(df) > max_rows) df <- df[seq_len(max_rows), , drop = FALSE]
        nm <- if (nzchar(raw_names[i])) raw_names[i] else paste0("Table_", i)
        valid_tables[[nm]] <- df
      }
    }
  }

  data_sheet_names <- .ts_s1_sanitize_sheet_names(names(valid_tables))
  table_hashes <- stats::setNames(character(length(valid_tables)), data_sheet_names)
  row_counts <- stats::setNames(integer(length(valid_tables)), data_sheet_names)

  wb <- openxlsx::createWorkbook(title = title)

  # Shared styles
  st_title <- openxlsx::createStyle(
    fontSize = 14, fontColour = "#FFFFFF", fgFill = "#1F4E79",
    textDecoration = "bold", halign = "left", valign = "center"
  )
  st_header <- openxlsx::createStyle(
    fontSize = 11, fontColour = "#FFFFFF", fgFill = "#1F4E79",
    textDecoration = "bold", halign = "center", valign = "center",
    border = "Bottom", borderColour = "#0F2C4C"
  )
  st_section <- openxlsx::createStyle(
    fontSize = 11, fontColour = "#1F4E79", fgFill = "#EAF2F8",
    textDecoration = "bold", border = "Bottom", borderColour = "#1F4E79"
  )
  st_text <- openxlsx::createStyle(numFmt = "@")
  st_sci <- openxlsx::createStyle(numFmt = "0.00E+00")
  st_wrap <- openxlsx::createStyle(wrapText = TRUE, valign = "top")

  # Sheet 1: Cover_Provenance
  cover_name <- "Cover_Provenance"
  openxlsx::addWorksheet(wb, cover_name, gridLines = TRUE)
  openxlsx::writeData(wb, cover_name, x = title, startRow = 1L, startCol = 1L, colNames = FALSE)
  openxlsx::mergeCells(wb, cover_name, cols = 1:4, rows = 1L)
  openxlsx::addStyle(wb, cover_name, style = st_title, rows = 1L, cols = 1:4, gridExpand = TRUE)
  openxlsx::setRowHeights(wb, cover_name, rows = 1L, heights = 28)

  mod_str <- if (is.list(prov$modalities) && length(prov$modalities) > 0L) {
    parts <- vapply(names(prov$modalities), function(m) {
      info <- prov$modalities[[m]]
      if (is.list(info) && isTRUE(info$loaded)) {
        sprintf("%s (%s x %s)", m, info$n_features %||% 0L, info$n_obs %||% 0L)
      } else {
        sprintf("%s (not loaded)", m)
      }
    }, character(1))
    paste(parts, collapse = "; ")
  } else {
    "none"
  }
  cart <- prov$study_cart %||% list()
  cart_str <- sprintf("genes=%d, clusters=%d, rois=%d, signatures=%d",
                      length(cart$genes %||% character(0)),
                      length(cart$clusters %||% character(0)),
                      length(cart$rois %||% character(0)),
                      length(cart$signatures %||% character(0)))

  meta_df <- data.frame(
    Field = c("Generated (UTC)", "Biomentat Version", "R Version",
              "Active Palette", "Language", "Loaded Modalities", "Study Cart"),
    Value = c(
      as.character(prov$timestamp_utc %||% format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))[1L],
      as.character(prov$biomentat_version %||% (if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.5"))[1L],
      as.character(prov$r_version %||% R.version.string)[1L],
      as.character(prov$active_palette %||% "default")[1L],
      as.character(prov$language %||% "en")[1L],
      mod_str,
      cart_str
    ),
    stringsAsFactors = FALSE
  )
  openxlsx::writeData(wb, cover_name, x = "Provenance", startRow = 3L, startCol = 1L, colNames = FALSE)
  openxlsx::mergeCells(wb, cover_name, cols = 1:4, rows = 3L)
  openxlsx::addStyle(wb, cover_name, style = st_section, rows = 3L, cols = 1:4, gridExpand = TRUE)
  openxlsx::writeData(wb, cover_name, x = meta_df, startRow = 4L, startCol = 1L,
                      headerStyle = st_header)

  methods_row <- 4L + nrow(meta_df) + 2L
  default_methods <- paste0(
    "Tables were generated offline using Biomentat (GPL-3.0) in strict reproducibility mode. ",
    "Gene/feature identifiers are explicitly stored as text to prevent spreadsheet date conversion."
  )
  openxlsx::writeData(wb, cover_name, x = "Materials & Methods", startRow = methods_row, startCol = 1L, colNames = FALSE)
  openxlsx::mergeCells(wb, cover_name, cols = 1:4, rows = methods_row)
  openxlsx::addStyle(wb, cover_name, style = st_section, rows = methods_row, cols = 1:4, gridExpand = TRUE)
  openxlsx::writeData(wb, cover_name,
                      x = as.character(methods_text %||% default_methods)[1L],
                      startRow = methods_row + 1L, startCol = 1L, colNames = FALSE)
  openxlsx::mergeCells(wb, cover_name, cols = 1:4, rows = methods_row + 1L)
  openxlsx::addStyle(wb, cover_name, style = st_wrap, rows = methods_row + 1L, cols = 1:4, gridExpand = TRUE)
  openxlsx::setRowHeights(wb, cover_name, rows = methods_row + 1L, heights = 48)

  # Data sheets
  gene_re <- "(?i)^(gene|symbol|feature|gene_symbol|feature_id|id)$"
  pval_re <- "(?i)^(padj|p_val|p_val_adj|pvalue|fdr|qvalue|adj\\.p\\.val)$"
  lfc_re  <- "(?i)(log2?fc|avg_log2fc|lfc|effect_size|estimate)"

  for (i in seq_along(valid_tables)) {
    sname <- data_sheet_names[i]
    df <- valid_tables[[i]]
    table_hashes[sname] <- .ts_s1_sha256_df(df)
    row_counts[sname] <- nrow(df)

    openxlsx::addWorksheet(wb, sname)
    openxlsx::writeData(wb, sname, x = df, startRow = 1L, startCol = 1L, headerStyle = st_header)
    openxlsx::freezePane(wb, sname, firstRow = TRUE)
    openxlsx::addFilter(wb, sname, rows = 1L, cols = seq_len(ncol(df)))

    n_r <- nrow(df)
    if (n_r > 0L) {
      data_rows <- seq.int(2L, n_r + 1L)
      g_cols <- grep(gene_re, names(df), perl = TRUE)
      if (length(g_cols) > 0L) {
        openxlsx::addStyle(wb, sname, style = st_text, rows = data_rows,
                           cols = g_cols, gridExpand = TRUE, stack = TRUE)
      }
      p_cols <- grep(pval_re, names(df), perl = TRUE)
      for (col_j in p_cols) {
        if (is.numeric(df[[col_j]])) {
          openxlsx::addStyle(wb, sname, style = st_sci, rows = data_rows,
                             cols = col_j, gridExpand = TRUE, stack = TRUE)
        }
      }
      l_cols <- grep(lfc_re, names(df), perl = TRUE)
      for (col_j in l_cols) {
        vals <- df[[col_j]]
        if (is.numeric(vals)) {
          fin <- vals[is.finite(vals)]
          if (length(fin) >= 2L && length(unique(fin)) >= 2L) {
            lim <- max(abs(fin))
            openxlsx::conditionalFormatting(
              wb, sname, cols = col_j, rows = data_rows,
              type = "colourScale",
              rule = c(-lim, 0, lim),
              style = c("#2166AC", "#F7F7F7", "#B2182B")
            )
          }
        }
      }
    }
    openxlsx::setColWidths(wb, sname, cols = seq_len(ncol(df)), widths = "auto")
  }

  # Optional thumbnails sheet
  valid_thumbs <- character(0)
  if (!is.null(thumbnail_paths) && length(thumbnail_paths) > 0L) {
    tp <- as.character(thumbnail_paths)
    valid_thumbs <- tp[nzchar(tp) & file.exists(tp) & grepl("\\.png$", tp, ignore.case = TRUE)]
  }
  thumb_sheet <- character(0)
  if (length(valid_thumbs) > 0L) {
    thumb_sheet <- "Figures_Thumbnails"
    openxlsx::addWorksheet(wb, thumb_sheet)
    openxlsx::writeData(wb, thumb_sheet, x = "Embedded Figure Thumbnails",
                        startRow = 1L, startCol = 1L, colNames = FALSE)
    openxlsx::addStyle(wb, thumb_sheet, style = st_title, rows = 1L, cols = 1:6, gridExpand = TRUE)
    cur_row <- 3L
    th_names <- names(valid_thumbs)
    for (k in seq_along(valid_thumbs)) {
      lbl <- if (!is.null(th_names) && nzchar(th_names[k])) th_names[k] else basename(valid_thumbs[k])
      openxlsx::writeData(wb, thumb_sheet, x = lbl, startRow = cur_row, startCol = 1L, colNames = FALSE)
      openxlsx::addStyle(wb, thumb_sheet, style = st_section, rows = cur_row, cols = 1:6, gridExpand = TRUE)
      openxlsx::insertImage(wb, thumb_sheet, file = valid_thumbs[k],
                            startRow = cur_row + 1L, startCol = 1L,
                            width = 6, height = 4, units = "in")
      cur_row <- cur_row + 22L
    }
  }

  # Sheet index on Cover_Provenance
  idx_row <- methods_row + 3L
  openxlsx::writeData(wb, cover_name, x = "Sheet Index", startRow = idx_row, startCol = 1L, colNames = FALSE)
  openxlsx::mergeCells(wb, cover_name, cols = 1:4, rows = idx_row)
  openxlsx::addStyle(wb, cover_name, style = st_section, rows = idx_row, cols = 1:4, gridExpand = TRUE)

  if (length(valid_tables) > 0L) {
    idx_df <- data.frame(
      Sheet  = data_sheet_names,
      Rows   = as.integer(row_counts),
      Cols   = vapply(valid_tables, ncol, integer(1)),
      SHA256 = unname(table_hashes),
      stringsAsFactors = FALSE
    )
  } else {
    idx_df <- data.frame(
      Sheet  = "(no data tables loaded)",
      Rows   = 0L,
      Cols   = 0L,
      SHA256 = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  openxlsx::writeData(wb, cover_name, x = idx_df, startRow = idx_row + 1L, startCol = 1L,
                      headerStyle = st_header)
  openxlsx::setColWidths(wb, cover_name, cols = 1:4, widths = c(24, 14, 12, 68))

  openxlsx::saveWorkbook(wb, file = file, overwrite = TRUE)

  invisible(list(
    path         = normalizePath(file, mustWork = FALSE),
    sheets       = c(cover_name, data_sheet_names, thumb_sheet),
    row_counts   = row_counts,
    sha256_file  = .ts_s1_sha256_file(file),
    table_hashes = table_hashes
  ))
}

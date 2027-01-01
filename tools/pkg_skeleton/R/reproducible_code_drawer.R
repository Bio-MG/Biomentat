# ==============================================================================
# tools/pkg_skeleton/R/reproducible_code_drawer.R
# F-10 : Live Reproducible R Code & Provenance Drawer (iSEEid / microViz pattern).
# ==============================================================================

#' Collect live session provenance metadata safely (F-10)
#'
#' @param global_data ReactiveValues (or list in unit tests).
#' @return Named list of session provenance fields.
ts_collect_session_provenance <- function(global_data) {
  gd <- global_data %||% list()
  pad <- gd$gene_scratchpad %||% list(genes = character(0), clusters = character(0),
                                      rois = character(0), signatures = character(0))

  sc_loaded <- !is.null(gd$sc_obj)
  sc_feats <- if (sc_loaded) tryCatch(as.integer(nrow(gd$sc_obj)) %||% 0L, error = function(e) 0L) else 0L
  sc_cells <- if (sc_loaded) tryCatch(as.integer(ncol(gd$sc_obj)) %||% 0L, error = function(e) 0L) else 0L

  sp_loaded <- is.list(gd$spatial_obj) && (!is.null(gd$spatial_obj$sketch) || !is.null(gd$spatial_obj$full))
  sp_o <- if (sp_loaded) (gd$spatial_obj$sketch %||% gd$spatial_obj$full) else NULL
  sp_feats <- if (!is.null(sp_o)) tryCatch(as.integer(nrow(sp_o)) %||% 0L, error = function(e) 0L) else 0L
  sp_spots <- if (!is.null(sp_o)) tryCatch(as.integer(ncol(sp_o)) %||% 0L, error = function(e) 0L) else 0L

  bk_mat <- if (is.list(gd$bulk_obj) && !is.data.frame(gd$bulk_obj)) {
    gd$bulk_obj$counts %||% gd$bulk_obj$vst %||% gd$bulk_vst %||% gd$bulk_counts
  } else {
    gd$bulk_obj %||% gd$bulk_vst %||% gd$bulk_counts
  }
  bk_loaded <- !is.null(bk_mat) || is.list(gd$bulk_obj)
  bk_feats <- if (!is.null(bk_mat)) tryCatch(as.integer(nrow(bk_mat)) %||% 0L, error = function(e) 0L) else 0L
  bk_samps <- if (!is.null(bk_mat)) tryCatch(as.integer(ncol(bk_mat)) %||% 0L, error = function(e) 0L) else 0L

  de_method <- as.character(
    gd$bulk_de_method %||%
      gd$active_de_method %||%
      (if (is.list(gd$bulk_obj)) gd$bulk_obj$de_method else NULL) %||%
      "none"
  )[1L]
  pal <- as.character(gd$global_palette %||% "default")[1L]
  lang <- as.character(gd$language %||% "en")[1L]

  list(
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    biomentat_version = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.5",
    r_version = R.version.string,
    active_palette = pal,
    language = lang,
    active_bulk_de_method = de_method,
    modalities = list(
      single_cell = list(loaded = sc_loaded, n_features = sc_feats, n_obs = sc_cells),
      spatial     = list(loaded = sp_loaded, n_features = sp_feats, n_obs = sp_spots),
      bulk_rna    = list(loaded = bk_loaded, n_features = bk_feats, n_obs = bk_samps)
    ),
    study_cart = list(
      genes      = as.character(pad$genes %||% character(0)),
      clusters   = as.character(pad$clusters %||% character(0)),
      rois       = as.character(pad$rois %||% character(0)),
      signatures = as.character(pad$signatures %||% character(0))
    )
  )
}

#' Generate a parseable standalone R script reflecting the live Biomentat session (F-10)
#'
#' @param global_data ReactiveValues (or list in unit tests).
#' @return Single character string containing valid R code.
ts_generate_live_r_script <- function(global_data) {
  prov <- ts_collect_session_provenance(global_data)
  genes <- utils::head(prov$study_cart$genes, 20L)
  gene_vec_str <- if (length(genes) > 0L) {
    paste0("c(", paste(vapply(genes, function(g) deparse(g), character(1)), collapse = ", "), ")")
  } else {
    "character(0)"
  }

  # Collect executed provenance entries if present in session state (REP-01)
  gd <- global_data %||% list()
  prov_log <- tryCatch({
    sh <- gd$sc_shared %||% gd$bulk_shared_rv
    if (is.list(sh) && is.data.frame(sh$provenance)) sh$provenance
    else if (is.data.frame(gd$provenance)) gd$provenance
    else NULL
  }, error = function(e) NULL)
  prov_lines <- if (!is.null(prov_log) && nrow(prov_log) > 0L) {
    rows <- utils::head(seq_len(nrow(prov_log)), 25L)
    step_col <- intersect(c("step", "action", "domain", "operation", "module"), names(prov_log))[1L]
    id_col <- intersect(c("analysis_id", "id", "timestamp"), names(prov_log))[1L]
    c(
      "# 2b. Recorded Provenance Log (executed steps)",
      vapply(rows, function(i) {
        st <- if (!is.na(step_col)) as.character(prov_log[[step_col]][i]) else paste0("step_", i)
        aid <- if (!is.na(id_col)) as.character(prov_log[[id_col]][i]) else ""
        sprintf("#   - %s%s", st, if (nzchar(aid)) paste0(" [", aid, "]") else "")
      }, character(1)),
      ""
    )
  } else {
    character(0)
  }

  lines <- c(
    "# =============================================================================",
    sprintf("# Biomentat Reproducible Session Script (%s)", prov$biomentat_version),
    sprintf("# Generated (UTC): %s", prov$timestamp_utc),
    sprintf("# Runtime: %s", prov$r_version),
    "# =============================================================================",
    "",
    "# 1. Reproducibility Seed, Session Parameters & Active PiP Palette",
    "set.seed(42L)",
    sprintf("active_palette <- %s", deparse(prov$active_palette)),
    sprintf("active_language <- %s", deparse(prov$language)),
    sprintf("study_cart_genes <- %s", gene_vec_str),
    "",
    "# 2. Loaded Modalities Snapshot",
    sprintf("#   Single-Cell : loaded=%s (%s features x %s cells)",
            prov$modalities$single_cell$loaded,
            prov$modalities$single_cell$n_features,
            prov$modalities$single_cell$n_obs),
    sprintf("#   Spatial     : loaded=%s (%s features x %s spots)",
            prov$modalities$spatial$loaded,
            prov$modalities$spatial$n_features,
            prov$modalities$spatial$n_obs),
    sprintf("#   Bulk RNA    : loaded=%s (%s features x %s samples, DE=%s)",
            prov$modalities$bulk_rna$loaded,
            prov$modalities$bulk_rna$n_features,
            prov$modalities$bulk_rna$n_obs,
            prov$active_bulk_de_method),
    "",
    prov_lines,
    "# 3. Cross-Omics Marsilea Composable Heatmap (F-05)",
    "if (exists(\"build_cross_omics_marsilea_matrix\", mode = \"function\")) {",
    "  marsilea_bundle <- build_cross_omics_marsilea_matrix(",
    "    sc_obj = if (exists(\"sc_obj\")) sc_obj else NULL,",
    "    spatial_obj = if (exists(\"spatial_obj\")) spatial_obj else NULL,",
    "    bulk_de_df = if (exists(\"bulk_de_df\")) bulk_de_df else NULL,",
    "    bulk_vst = if (exists(\"bulk_vst\")) bulk_vst else NULL,",
    "    genes = if (length(study_cart_genes) > 0L) study_cart_genes else NULL,",
    "    max_genes = 20L",
    "  )",
    "  if (!is.null(marsilea_bundle)) {",
    "    ht <- plot_cross_omics_marsilea_heatmap(",
    "      marsilea_bundle,",
    "      tracks = c(\"bulk_lfc\", \"sc_pct\", \"spatial_mean\"),",
    "      palette = active_palette",
    "    )",
    "    ComplexHeatmap::draw(ht, merge_legend = TRUE)",
    "  }",
    "}",
    "",
    "# 4. Bulk -> Spatial Phenotype Transfer (F-04 SpacePhenotyper)",
    "if (exists(\"spatial_transfer_bulk_phenotype\", mode = \"function\") &&",
    "    exists(\"spatial_obj\") && exists(\"bulk_de_df\")) {",
    "  transfer_res <- spatial_transfer_bulk_phenotype(",
    "    expr_mat = SeuratObject::LayerData(spatial_obj$sketch, layer = \"data\"),",
    "    coords = spatial_obj$coords,",
    "    weights_df = bulk_de_df,",
    "    method = \"weighted_z\",",
    "    top_n = 100L",
    "  )",
    "  print(head(transfer_res$gene_contributions, 10L))",
    "}"
  )
  paste(lines, collapse = "\n")
}

# ==============================================================================
# A-PM-18 (MetaboAnalyst 6.0) — Reproducible R Command History Script Export
# ==============================================================================

.ts_rhist_stop <- function(msg) {
  errorCondition(msg, class = "repro_history_error")
}

.ts_rhist_confine <- function(path, allowed_roots = NULL) {
  if (!is.character(path) || length(path) != 1L || !nzchar(trimws(path))) {
    stop(.ts_rhist_stop("'path' must be a single non-empty file path."))
  }
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path)) {
    stop(.ts_rhist_stop("'path' must not contain '..' path traversal segments."))
  }
  p_norm <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    roots <- vapply(as.character(allowed_roots), function(r) {
      sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE))
    }, character(1L))
    cmp <- if (identical(.Platform$OS.type, "windows")) tolower else identity
    ok <- any(vapply(cmp(roots), function(r) {
      nzchar(r) && (identical(cmp(p_norm), r) || startsWith(cmp(p_norm), paste0(r, "/")))
    }, logical(1L)))
    if (!ok) stop(.ts_rhist_stop("'path' escapes allowed_roots confinement."))
  }
  p_norm
}

#' Initialize an ordered R command history ledger (A-PM-18)
#'
#' @param session_id Optional session identifier string.
#' @return A `ts_r_command_history` object (`schema = "biomentat-r-history/v1"`).
ts_r_history_init <- function(session_id = NULL) {
  sid <- as.character(session_id %||% paste0("session_", format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")))[1L]
  structure(
    list(
      schema = "biomentat-r-history/v1",
      session_id = sid,
      created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      entries = list()
    ),
    class = c("ts_r_command_history", "list")
  )
}

#' Append a validated, parseable R command entry to a command history ledger (A-PM-18)
#'
#' @param history Existing `ts_r_command_history` object (or `NULL` to auto-init).
#' @param step Short human-readable step title (e.g., `"Run DESeq2 contrast"`).
#' @param call_expr Either a complete R expression string OR a function name
#'   paired with `params` (named list of arguments safely deparsed into a call).
#' @param module Originating module tag (e.g., `"bulk_de"`, `"proteomics"`, `"sc"`).
#' @param params Optional named list of arguments formatted into `call_expr(...)`
#'   when `call_expr` is a bare function identifier.
#' @param comment Optional descriptive comment included above the command.
#' @param assign_to Optional target variable name (e.g., `"de_res"`) when
#'   building a call from `call_expr` + `params`.
#' @return Updated `ts_r_command_history` object (immutable copy).
ts_r_history_append <- function(history = NULL,
                                step,
                                call_expr,
                                module = "session",
                                params = NULL,
                                comment = NULL,
                                assign_to = NULL) {
  hist_obj <- if (is.null(history)) ts_r_history_init() else history
  if (!inherits(hist_obj, "ts_r_command_history") || !is.list(hist_obj$entries)) {
    stop(.ts_rhist_stop("'history' must be NULL or created by ts_r_history_init()."))
  }
  if (!is.character(step) || length(step) != 1L || !nzchar(trimws(step))) {
    stop(.ts_rhist_stop("'step' must be a non-empty character scalar."))
  }
  if (!is.character(call_expr) || length(call_expr) != 1L || !nzchar(trimws(call_expr))) {
    stop(.ts_rhist_stop("'call_expr' must be a non-empty character scalar."))
  }
  mod_tag <- gsub("[^A-Za-z0-9_.-]+", "_", trimws(as.character(module %||% "session")[1L]))
  if (!nzchar(mod_tag)) mod_tag <- "session"

  r_code <- trimws(call_expr)
  if (is.list(params) && grepl("^[A-Za-z.][A-Za-z0-9_.:]*$", r_code)) {
    arg_strs <- vapply(names(params), function(nm) {
      val_txt <- paste(deparse(params[[nm]], width.cutoff = 120L), collapse = " ")
      if (nzchar(nm)) sprintf("%s = %s", nm, val_txt) else val_txt
    }, character(1L))
    r_code <- sprintf("%s(%s)", r_code, paste(arg_strs, collapse = ", "))
    if (!is.null(assign_to) && is.character(assign_to) && length(assign_to) == 1L &&
        grepl("^[A-Za-z.][A-Za-z0-9_.]*$", trimws(assign_to))) {
      r_code <- sprintf("%s <- %s", trimws(assign_to), r_code)
    }
  }

  if (nchar(r_code) > 65536L) {
    stop(.ts_rhist_stop("Command entry exceeds 65536-character safety limit."))
  }
  parsed_ok <- tryCatch({ parse(text = r_code); TRUE }, error = function(e) FALSE)
  if (!isTRUE(parsed_ok)) {
    stop(.ts_rhist_stop(sprintf("Invalid R syntax in command history entry '%s'.", step)))
  }

  seq_num <- length(hist_obj$entries) + 1L
  entry <- list(
    seq = as.integer(seq_num),
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    module = mod_tag,
    step = gsub("[\r\n]+", " ", trimws(step)),
    comment = if (!is.null(comment) && nzchar(trimws(as.character(comment)[1L]))) {
      gsub("[\r\n]+", " ", trimws(as.character(comment)[1L]))
    } else NULL,
    r_code = r_code
  )
  hist_obj$entries[[seq_num]] <- entry
  hist_obj
}

#' Build a reproducible R command history ledger from live Biomentat session state (A-PM-18)
#'
#' Reuses any recorded `global_data$r_command_history` entries and augments
#' them cleanly with executable steps reflecting loaded modalities, active
#' palette/language, DE method, and Study Cart gene list.
#'
#' @param global_data ReactiveValues or plain list.
#' @param shared_bulk Optional Bulk shared state list (`contrasts`, `lfc_thresh`, `padj_thresh`).
#' @return A `ts_r_command_history` object.
ts_r_history_from_session <- function(global_data = NULL, shared_bulk = NULL) {
  gd <- global_data %||% list()
  if (inherits(gd$r_command_history, "ts_r_command_history")) {
    hist_obj <- gd$r_command_history
  } else {
    hist_obj <- ts_r_history_init()
  }

  prov <- ts_collect_session_provenance(gd)
  if (length(hist_obj$entries) == 0L) {
    hist_obj <- ts_r_history_append(
      hist_obj,
      step = "Initialize reproducible session environment",
      call_expr = sprintf(
        "set.seed(42L)\nactive_palette <- %s\nactive_language <- %s",
        deparse(prov$active_palette), deparse(prov$language)
      ),
      module = "session",
      comment = sprintf("Biomentat %s (%s)", prov$biomentat_version, prov$r_version)
    )

    if (length(prov$study_cart$genes) > 0L) {
      hist_obj <- ts_r_history_append(
        hist_obj,
        step = "Restore Study Cart gene selection",
        call_expr = "c",
        params = stats::setNames(as.list(utils::head(prov$study_cart$genes, 50L)),
                                 rep("", min(length(prov$study_cart$genes), 50L))),
        assign_to = "study_cart_genes",
        module = "study_cart"
      )
    }

    if (isTRUE(prov$modalities$bulk_rna$loaded)) {
      sb <- shared_bulk %||% (if (is.list(gd$bulk_shared_rv)) gd$bulk_shared_rv else list())
      lfc_t <- suppressWarnings(as.numeric(sb$lfc_thresh %||% 1)[1L])
      if (!is.finite(lfc_t)) lfc_t <- 1
      padj_t <- suppressWarnings(as.numeric(sb$padj_thresh %||% 0.05)[1L])
      if (!is.finite(padj_t)) padj_t <- 0.05
      hist_obj <- ts_r_history_append(
        hist_obj,
        step = "Record Bulk / Generic Omics analysis parameters",
        call_expr = "list",
        params = list(
          n_features = prov$modalities$bulk_rna$n_features,
          n_samples = prov$modalities$bulk_rna$n_obs,
          de_method = prov$active_bulk_de_method,
          lfc_thresh = lfc_t,
          padj_thresh = padj_t
        ),
        assign_to = "bulk_params",
        module = "bulk_de"
      )
    }

    if (isTRUE(prov$modalities$single_cell$loaded)) {
      hist_obj <- ts_r_history_append(
        hist_obj,
        step = "Record Single-Cell dataset dimensions",
        call_expr = "list",
        params = list(
          n_features = prov$modalities$single_cell$n_features,
          n_cells = prov$modalities$single_cell$n_obs
        ),
        assign_to = "sc_dims",
        module = "single_cell"
      )
    }

    if (isTRUE(prov$modalities$spatial$loaded)) {
      hist_obj <- ts_r_history_append(
        hist_obj,
        step = "Record Spatial dataset dimensions",
        call_expr = "list",
        params = list(
          n_features = prov$modalities$spatial$n_features,
          n_spots = prov$modalities$spatial$n_obs
        ),
        assign_to = "spatial_dims",
        module = "spatial"
      )
    }
  }

  hist_obj
}

#' Render a `ts_r_command_history` ledger as a standalone parseable R script (A-PM-18)
#'
#' @param history Object returned by `ts_r_history_init()` / `ts_r_history_from_session()`.
#' @param include_header Logical; include MetaboAnalyst-style header banner (default `TRUE`).
#' @param include_session_info Logical; append `utils::sessionInfo()` footer (default `TRUE`).
#' @param modules Optional character vector of module tags to filter entries.
#' @return Single character string guaranteed parseable by `parse(text = ...)`.
ts_r_history_render_script <- function(history,
                                       include_header = TRUE,
                                       include_session_info = TRUE,
                                       modules = NULL) {
  if (!inherits(history, "ts_r_command_history") || !is.list(history$entries)) {
    stop(.ts_rhist_stop("'history' must be created by ts_r_history_init()."))
  }
  entries <- history$entries
  if (!is.null(modules) && length(modules) > 0L) {
    keep <- vapply(entries, function(e) e$module %in% as.character(modules), logical(1L))
    entries <- entries[keep]
  }

  lines <- character(0)
  if (isTRUE(include_header)) {
    lines <- c(
      "# =============================================================================",
      "# Biomentat Reproducible R Command History (MetaboAnalyst-style Rhistory.R)",
      sprintf("# Schema     : %s", history$schema %||% "biomentat-r-history/v1"),
      sprintf("# Session ID : %s", history$session_id %||% "unknown"),
      sprintf("# Created UTC: %s", history$created_utc %||% format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
      sprintf("# Commands   : %d", length(entries)),
      "# =============================================================================",
      ""
    )
  }

  if (length(entries) == 0L) {
    lines <- c(lines, "# No commands recorded yet.", "")
  } else {
    for (i in seq_along(entries)) {
      e <- entries[[i]]
      lines <- c(lines, sprintf("# Step %d [%s] (%s): %s", i, e$module, e$timestamp_utc, e$step))
      if (!is.null(e$comment) && nzchar(e$comment)) {
        lines <- c(lines, sprintf("#   %s", e$comment))
      }
      lines <- c(lines, e$r_code, "")
    }
  }

  if (isTRUE(include_session_info)) {
    lines <- c(lines, "# Capture runtime environment", "invisible(utils::sessionInfo())")
  }

  script_txt <- paste(lines, collapse = "\n")
  parsed_ok <- tryCatch({ parse(text = script_txt); TRUE }, error = function(e) FALSE)
  if (!isTRUE(parsed_ok)) {
    stop(.ts_rhist_stop("Rendered R command history failed parse() validation."))
  }
  script_txt
}

#' Export a reproducible R command history script to disk with path confinement (A-PM-18)
#'
#' @param history Object returned by `ts_r_history_init()` / `ts_r_history_from_session()`.
#' @param path Destination `.R` file path.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @param include_session_info Logical; include `sessionInfo()` footer (default `TRUE`).
#' @param modules Optional module filter passed to `ts_r_history_render_script()`.
#' @return Named list with `path`, `n_commands`, `bytes`, and `sha256`.
ts_r_history_export <- function(history,
                                path,
                                allowed_roots = NULL,
                                include_session_info = TRUE,
                                modules = NULL) {
  dest <- .ts_rhist_confine(path, allowed_roots = allowed_roots)
  script_txt <- ts_r_history_render_script(
    history = history,
    include_header = TRUE,
    include_session_info = include_session_info,
    modules = modules
  )
  parent <- dirname(dest)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  raw_bytes <- charToRaw(paste0(script_txt, "\n"))
  writeBin(raw_bytes, dest)
  sha <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = dest, algo = "sha256", serialize = FALSE))
  } else {
    paste0("md5:", unname(tools::md5sum(dest)))
  }
  n_cmd <- length(if (!is.null(modules) && length(modules) > 0L) {
    Filter(function(e) e$module %in% as.character(modules), history$entries)
  } else {
    history$entries
  })
  list(
    path = dest,
    n_commands = as.integer(n_cmd),
    bytes = as.integer(length(raw_bytes)),
    sha256 = sha
  )
}

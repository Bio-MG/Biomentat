# ==============================================================================
# tools/pkg_skeleton/R/reviewer_dossier.R
# OUT-4 #19 : Self-Contained Offline Interactive Reviewer Dossier (.html)
# Pure R (no Shiny calls, no set.seed()). Uses rmarkdown + ggiraph + DT.
# ==============================================================================

#' Build an offline-safe payload for the Interactive Reviewer Dossier.
#'
#' @param global_data ReactiveValues or plain list (optional).
#' @param bulk_de Optional Bulk DE data.frame.
#' @param pathways Optional pathways enrichment data.frame.
#' @param sc_markers Optional Single-Cell markers data.frame.
#' @param meta_enrichment Optional meta-enrichment consensus data.frame.
#' @param title Report title.
#' @param subtitle Report subtitle.
#' @param language Language code ("en" or "fr").
#' @param max_rows_dt Row cap per interactive DT table (default 500L).
#' @return Named list ready to pass as `params` to `reviewer_dossier_template.Rmd`.
ts_reviewer_dossier_payload <- function(global_data = NULL,
                                        bulk_de = NULL,
                                        pathways = NULL,
                                        sc_markers = NULL,
                                        meta_enrichment = NULL,
                                        title = "Biomentat - Interactive Reviewer Dossier",
                                        subtitle = "",
                                        language = "en",
                                        max_rows_dt = 500L) {
  prov <- if (exists("ts_collect_session_provenance", mode = "function")) {
    ts_collect_session_provenance(global_data)
  } else {
    list(
      timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      biomentat_version = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.5",
      r_version = R.version.string,
      active_palette = "default",
      language = as.character(language)[1L],
      active_bulk_de_method = "none",
      modalities = list(),
      study_cart = list(genes = character(0), clusters = character(0),
                        rois = character(0), signatures = character(0))
    )
  }

  live_script <- if (exists("ts_generate_live_r_script", mode = "function")) {
    ts_generate_live_r_script(global_data)
  } else {
    "# Biomentat reproducible session script unavailable in isolated mode.\n"
  }

  tables <- if (exists("ts_supp_s1_collect_tables", mode = "function")) {
    ts_supp_s1_collect_tables(
      global_data = global_data,
      bulk_de = bulk_de,
      pathways = pathways,
      sc_markers = sc_markers,
      extra_tables = if (!is.null(meta_enrichment)) list(Meta_Enrichment = meta_enrichment) else NULL
    )
  } else {
    out <- list()
    if (is.data.frame(bulk_de) && nrow(bulk_de) > 0L) out$Bulk_DE <- bulk_de
    if (is.data.frame(pathways) && nrow(pathways) > 0L) out$Pathways <- pathways
    if (is.data.frame(sc_markers) && nrow(sc_markers) > 0L) out$SC_Markers <- sc_markers
    if (is.data.frame(meta_enrichment) && nrow(meta_enrichment) > 0L) out$Meta_Enrichment <- meta_enrichment
    out
  }

  cap <- max(1L, as.integer(max_rows_dt %||% 500L))
  cap_df <- function(df) {
    if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(NULL)
    if (nrow(df) > cap) df[seq_len(cap), , drop = FALSE] else df
  }

  loaded_mods <- character(0)
  if (is.list(prov$modalities)) {
    for (m in names(prov$modalities)) {
      if (is.list(prov$modalities[[m]]) && isTRUE(prov$modalities[[m]]$loaded)) {
        loaded_mods <- c(loaded_mods, m)
      }
    }
  }
  mods_txt <- if (length(loaded_mods) > 0L) paste(loaded_mods, collapse = ", ") else "table-only snapshot"
  lang <- tolower(as.character(language %||% prov$language %||% "en")[1L])
  methods_text <- if (identical(lang, "fr")) {
    sprintf(
      paste0(
        "Ce dossier interactif autonome a ete genere hors ligne avec Biomentat (%s) sous %s. ",
        "Modalites actives : %s. Palette active : %s. Methode DE Bulk : %s. ",
        "Aucun CDN ni appel reseau externe n'est requis pour consulter les figures et tableaux."
      ),
      prov$biomentat_version, prov$r_version, mods_txt,
      prov$active_palette, prov$active_bulk_de_method %||% "none"
    )
  } else {
    sprintf(
      paste0(
        "This self-contained interactive dossier was generated offline with Biomentat (%s) under %s. ",
        "Loaded modalities: %s. Active palette: %s. Bulk DE method: %s. ",
        "No external CDN or network access is required to inspect plots and tables."
      ),
      prov$biomentat_version, prov$r_version, mods_txt,
      prov$active_palette, prov$active_bulk_de_method %||% "none"
    )
  }

  list(
    title           = as.character(title)[1L],
    subtitle        = as.character(subtitle %||% "")[1L],
    language        = lang,
    provenance      = prov,
    methods_text    = methods_text,
    r_script        = as.character(live_script)[1L],
    bulk_de         = cap_df(tables$Bulk_DE),
    pathways        = cap_df(tables$Pathways),
    sc_markers      = cap_df(tables$SC_Markers),
    meta_enrichment = cap_df(tables$Meta_Enrichment),
    generic_omics   = cap_df(tables$Generic_Omics)
  )
}

#' Auto-detect pandoc from Quarto/RStudio installations when RSTUDIO_PANDOC is unset.
#' @keywords internal
.ts_ensure_pandoc <- function() {
  if (requireNamespace("rmarkdown", quietly = TRUE) && isTRUE(rmarkdown::pandoc_available())) {
    return(TRUE)
  }
  pd <- Sys.which("pandoc")
  if (nzchar(pd)) {
    Sys.setenv(RSTUDIO_PANDOC = dirname(pd))
    if (isTRUE(rmarkdown::pandoc_available())) return(TRUE)
  }
  local_app <- Sys.getenv("LOCALAPPDATA", unset = "")
  candidates <- c(
    "C:/Program Files/Quarto/bin/tools",
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
    if (nzchar(local_app)) file.path(local_app, "Programs/RStudio/resources/app/bin/quarto/bin/tools") else ""
  )
  candidates <- candidates[nzchar(candidates)]
  for (cand in candidates) {
    if (file.exists(file.path(cand, "pandoc.exe")) || file.exists(file.path(cand, "pandoc"))) {
      Sys.setenv(RSTUDIO_PANDOC = cand)
      if (isTRUE(rmarkdown::pandoc_available())) return(TRUE)
    }
  }
  FALSE
}

#' Render the Offline Interactive Reviewer Dossier (.html) via rmarkdown.
#'
#' @param output_file Destination `.html` path.
#' @param payload Payload list from `ts_reviewer_dossier_payload()`.
#' @param template_path Optional path to `reviewer_dossier_template.Rmd`.
#' @param quiet Logical; suppress rmarkdown render chatter.
#' @return Invisible list with `path`, `size_bytes`, `sha256`.
ts_render_reviewer_dossier <- function(output_file,
                                       payload,
                                       template_path = NULL,
                                       quiet = TRUE) {
  if (!requireNamespace("rmarkdown", quietly = TRUE)) {
    stop("rmarkdown is required for ts_render_reviewer_dossier().", call. = FALSE)
  }
  if (!isTRUE(.ts_ensure_pandoc())) {
    stop("pandoc is required for ts_render_reviewer_dossier().", call. = FALSE)
  }
  if (!is.character(output_file) || length(output_file) != 1L || !nzchar(output_file)) {
    stop("output_file must be a single non-empty path.", call. = FALSE)
  }
  if (is.null(template_path)) {
    candidates <- c(
      file.path(getwd(), "reports", "reviewer_dossier_template.Rmd"),
      file.path(tryCatch(ts_project_root(), error = function(e) getwd()),
                "reports", "reviewer_dossier_template.Rmd")
    )
    hits <- candidates[file.exists(candidates)]
    if (length(hits) == 0L) {
      stop("reviewer_dossier_template.Rmd not found.", call. = FALSE)
    }
    template_path <- hits[1L]
  }

  parent <- dirname(output_file)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  out_abs <- normalizePath(output_file, mustWork = FALSE)

  rmarkdown::render(
    input = normalizePath(template_path, mustWork = TRUE),
    output_file = basename(out_abs),
    output_dir = dirname(out_abs),
    params = list(
      dossier_title    = payload$title %||% "Biomentat - Interactive Reviewer Dossier",
      dossier_subtitle = payload$subtitle %||% "",
      dossier_language = payload$language %||% "en",
      provenance       = payload$provenance %||% list(),
      methods_text     = payload$methods_text %||% "",
      r_script         = payload$r_script %||% "",
      bulk_de          = payload$bulk_de,
      pathways         = payload$pathways,
      sc_markers       = payload$sc_markers,
      meta_enrichment  = payload$meta_enrichment,
      generic_omics    = payload$generic_omics
    ),
    output_format = rmarkdown::html_document(
      self_contained = TRUE,
      toc = TRUE,
      toc_float = TRUE,
      code_folding = "hide",
      theme = "flatly"
    ),
    envir = new.env(parent = globalenv()),
    intermediates_dir = tempdir(),
    knit_root_dir = tempdir(),
    quiet = isTRUE(quiet)
  )

  sha <- if (exists(".ts_s1_sha256_file", mode = "function")) {
    .ts_s1_sha256_file(out_abs)
  } else if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = out_abs, algo = "sha256", serialize = FALSE))
  } else {
    paste0("md5:", unname(tools::md5sum(out_abs)))
  }

  invisible(list(
    path = out_abs,
    size_bytes = as.numeric(file.info(out_abs)$size),
    sha256 = sha
  ))
}

# =============================================================================
# modules/import/mod_geo.R — GEO Import Module
# =============================================================================
# Step-3.6 fix: mod_geo_server(id, global_data) — was (id, shared_rv).
# On confirm: writes global_data$bulk_obj in standard bulk_obj list format,
# transparent to all downstream bulk modules (filter, DE, report, etc.).
# Internal GEO state (accession, suppl files, parsed counts) stays in rv.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# ── UI ────────────────────────────────────────────────────────────────────────

mod_geo_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(
      width = 400,
      title = i18n$t("Source publique (GEO)"),

      # LOT 6A (V1.x UX): orientation — GEO is a data SOURCE for Bulk/SC, not a
      # 4th analysis modality.
      div(class = "alert alert-info", style = "font-size:0.8rem;",
          bsicons::bs_icon("info-circle"), " ",
          i18n$t("GEO est une source de données publique (Bulk ou Single-Cell), pas une modalité d'analyse : importez ici, puis traitez vos données dans les onglets Analyse Bulk RNA ou Analyse Single-Cell.")),

      # LOT 4A (V1.x UX): GEO feeds the Bulk analysis — mapping stays there;
      # remind + native jump to the existing Bulk "0. Mapping IDs" panel.
      div(class = "alert alert-light", style = "font-size:0.8rem;",
          bsicons::bs_icon("info-circle"), " ",
          i18n$t("Identifiants non-symboles (Ensembl, Entrez, sondes Affymetrix) ? Le mapping d'IDs est disponible à l'étape 0 de l'analyse.")),
      actionButton(ns("goto_mapping"), i18n$t("Aller au mapping des IDs"),
                   class = "btn-outline-secondary btn-sm w-100 mb-2", icon = icon("arrow-right")),

      radioButtons(
        ns("mode"), label = i18n$t("Mode d'import"),
        choices = stats::setNames(c("online", "offline"),
                                  c(.tr_plain("Accession GEO (téléchargement automatique)"),
                                    .tr_plain("Fichiers locaux (hors-ligne)"))),
        selected = "online", inline = TRUE
      ),

      # ── Online mode ──────────────────────────────────────────────────────────
      conditionalPanel(
        condition = sprintf("input['%s'] == 'online'", ns("mode")),

        textInput(ns("accession"), i18n$t("Accession GEO (GSExxx)"),
                  placeholder = "ex: GSE52778"),
        actionButton(ns("btn_fetch"), i18n$t("Télécharger"),
                     icon = icon("download"), class = "btn-primary w-100 mb-2"),

        uiOutput(ns("ui_suppl_selector"))
      ),

      # ── Offline mode ─────────────────────────────────────────────────────────
      conditionalPanel(
        condition = sprintf("input['%s'] == 'offline'", ns("mode")),

        fileInput(ns("file_counts"),
                  i18n$t("Fichier de counts (tsv/csv/txt/xlsx)"),
                  accept = c(".tsv", ".csv", ".txt", ".xlsx"),
                  buttonLabel = i18n$t("Parcourir...")),

        fileInput(ns("file_meta"),
                  i18n$t("Fichier de métadonnées (optionnel) — series_matrix.txt ou csv/tsv"),
                  accept = c(".txt", ".csv", ".tsv", ".gz"),
                  buttonLabel = i18n$t("Parcourir..."))
      )
    ),

    tagList(
      card(
        fill = FALSE,
        card_header(i18n$t("Résumé de l'import GEO")),
        layout_columns(
          fill = FALSE,
          value_box(title = i18n$t("Source / Accession"), value = textOutput(ns("geo_kpi_source")),
                    showcase = bsicons::bs_icon("cloud-download"), theme = "primary", fill = FALSE),
          value_box(title = i18n$t("Gènes"), value = textOutput(ns("geo_kpi_genes")),
                    showcase = bsicons::bs_icon("diagram-3"), theme = "secondary", fill = FALSE),
          value_box(title = i18n$t("Échantillons"), value = textOutput(ns("geo_kpi_samples")),
                    showcase = bsicons::bs_icon("grid-3x3"), theme = "info", fill = FALSE)
        ),
        card_body(
          fillable = FALSE,
          tags$details(class = "ts-import-details", open = NA,
            tags$summary(i18n$t("Console de Log")),
            div(class = "ts-import-log-pre",
                verbatimTextOutput(ns("console_log"), placeholder = TRUE)))
        )
      ),
      card(
        fill = FALSE,
        card_header(i18n$t("Aperçu et validation GEO")),
        card_body(
          fillable = FALSE,
          uiOutput(ns("ui_online_status")),
          uiOutput(ns("ui_preview")),
          uiOutput(ns("ui_confirm"))
        )
      )
    )
  )
}

# ── Server ────────────────────────────────────────────────────────────────────

mod_geo_server <- function(id, global_data) {   # FIXED: was (id, shared_rv)
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # ── LOT 4A (V1.x UX): native jump to the EXISTING Bulk mapping panel ────
    # GEO produces a bulk_obj; its ID mapping lives in the Bulk analysis module.
    observeEvent(input$goto_mapping, {
      sess <- global_data$session
      req(!is.null(sess))
      nav_select(id = "main_nav", selected = "tab_bulk", session = sess)
      try(accordion_panel_open(id = "bulk-acc_bulk", values = "panel_mapping", session = sess), silent = TRUE)
    })

    observeEvent(global_data$language, {
      updateRadioButtons(session, "mode", label = .tr("Mode d'import"),
        choices = stats::setNames(c("online", "offline"),
                                  c(.tr("Accession GEO (téléchargement automatique)"),
                                    .tr("Fichiers locaux (hors-ligne)"))))
      updateTextInput(session, "accession", label = .tr("Accession GEO (GSExxx)"))
      updateActionButton(session, "btn_fetch", label = .tr("Télécharger"))
    }, ignoreInit = TRUE)

    # Internal GEO state — nothing leaves this rv except via global_data$bulk_obj
    rv <- reactiveValues(
      counts        = NULL,
      metadata      = NULL,
      suppl_files   = NULL,
      suppl_choices = NULL,
      fetch_msg     = NULL,
      fetch_ok      = FALSE,
      accession     = NULL   # was shared_rv$geo_accession
    )
    geo_logs <- reactiveVal("En attente d'import GEO...")
    add_geo_log <- function(msg) geo_logs(paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", msg, "\n", geo_logs()))

    output$geo_kpi_source <- renderText({
      rv$accession %||% (if (identical(input$mode, "offline") && !is.null(rv$counts)) "Local" else "—")
    })
    output$geo_kpi_genes <- renderText({
      if (is.null(rv$counts)) "—" else format(nrow(rv$counts), big.mark = " ")
    })
    output$geo_kpi_samples <- renderText({
      if (is.null(rv$counts)) "—" else as.character(ncol(rv$counts))
    })
    output$console_log <- renderText({
      global_data$language
      txt <- geo_logs()
      if (identical(txt, "En attente d'import GEO...")) .tr("En attente d'import GEO...") else txt
    })

    # ── ONLINE: fetch GEO ─────────────────────────────────────────────────────
    observeEvent(input$btn_fetch, {
      # Hardening: explicit, visible validation instead of a silent req() no-op
      acc_input <- trimws(input$accession %||% "")
      if (!nzchar(acc_input)) {
        rv$fetch_msg <- tags$span(icon("circle-xmark"), " ",
          .tr("Veuillez saisir une accession GEO (ex. GSE147507)."), class = "text-danger")
        return()
      }

      accession <- toupper(acc_input)
      if (!grepl("^GSE[0-9]+$", accession)) {
        rv$fetch_msg <- tags$span(icon("circle-xmark"), " ",
          .tr("Accession GEO invalide — format attendu : GSE suivi de chiffres (ex. GSE147507)."),
          class = "text-danger")
        return()
      }
      rv$accession <- accession             # store locally (was shared_rv$geo_accession)
      rv$fetch_ok  <- FALSE
      rv$fetch_msg <- tags$span(icon("spinner", class = "fa-spin"),
                                .tr(" Téléchargement en cours…"), class = "text-muted")

      result <- tryCatch(.geo_fetch(accession), error = function(e) list(ok = FALSE, msg = conditionMessage(e)))

      if (!result$ok) {
        rv$fetch_msg <- tags$span(icon("circle-xmark"), " ", result$msg, class = "text-danger")
        return()
      }

      rv$suppl_files   <- result$suppl_files
      rv$suppl_choices <- result$suppl_choices
      rv$metadata      <- result$metadata

      if (length(rv$suppl_choices) == 1) {
        loaded <- .load_counts_file(rv$suppl_choices[[1]])
        if (loaded$ok) {
          rv$counts   <- loaded$counts
          rv$fetch_ok <- TRUE
          rv$fetch_msg <- tags$span(icon("circle-check"),
                                    sprintf(" %s : %d gènes × %d échantillons",
                                            accession, nrow(rv$counts), ncol(rv$counts)),
                                    class = "text-success")
        } else {
          rv$fetch_msg <- tags$span(icon("circle-xmark"), " ", loaded$msg, class = "text-danger")
        }
      } else {
        rv$fetch_msg <- tags$span(icon("circle-check"),
                                  sprintf(" %s : %d fichiers supplémentaires trouvés — choisissez ci-dessous.",
                                          accession, length(rv$suppl_choices)),
                                  class = "text-warning")
      }
    })

    # ── Supplementary file selector ───────────────────────────────────────────
    output$ui_suppl_selector <- renderUI({
      req(length(rv$suppl_choices) > 1)
      tagList(
        selectInput(ns("suppl_file"), .tr("Choisir le fichier de counts :"), choices = rv$suppl_choices),
        actionButton(ns("btn_load_suppl"), .tr("Charger ce fichier"),
                     icon = icon("file-import"), class = "btn-outline-primary btn-sm")
      )
    })

    observeEvent(input$btn_load_suppl, {
      req(input$suppl_file)
      loaded <- .load_counts_file(input$suppl_file)
      if (loaded$ok) {
        rv$counts   <- loaded$counts
        rv$fetch_ok <- TRUE
        rv$fetch_msg <- tags$span(icon("circle-check"),
                                  sprintf(" Chargé : %d gènes × %d échantillons",
                                          nrow(rv$counts), ncol(rv$counts)),
                                  class = "text-success")
      } else {
        rv$fetch_msg <- tags$span(icon("circle-xmark"), " ", loaded$msg, class = "text-danger")
      }
    })

    output$ui_online_status <- renderUI({ rv$fetch_msg })

    # ── OFFLINE: local files ──────────────────────────────────────────────────
    observeEvent(input$file_counts, {
      req(input$file_counts)
      loaded <- .load_counts_file(input$file_counts$datapath, orig_name = input$file_counts$name)
      if (loaded$ok) {
        rv$counts   <- loaded$counts
        rv$fetch_ok <- TRUE
      } else {
        showNotification(loaded$msg, type = "error", duration = 8)
        rv$counts   <- NULL
        rv$fetch_ok <- FALSE
      }
    })

    observeEvent(input$file_meta, {
      req(input$file_meta)
      path <- input$file_meta$datapath
      name <- input$file_meta$name

      meta <- tryCatch({
        # Hardening: guard against empty/unreadable files — readLines on an empty
        # file returns character(0), l[1] is NA and `NA || …` would throw.
        hdr <- tryCatch({
          l <- readLines(path, n = 3, warn = FALSE)
          if (length(l) >= 1 && !is.na(l[1])) l[1] else ""
        }, error = function(e) "")
        if (grepl("series_matrix", name, ignore.case = TRUE) || grepl("!Sample_", hdr)) {
          parse_geo_series_matrix(path)
        } else {
          ext <- tolower(tools::file_ext(name))
          if (ext %in% c("csv", "tsv", "txt", "tab")) {
            sep <- if (ext == "csv") "," else "\t"
            df  <- read.delim(path, sep = sep, header = TRUE,
                              check.names = FALSE, stringsAsFactors = FALSE)
            .promote_id_column(df)
          } else NULL
        }
      }, error = function(e) {
        showNotification(paste(.tr("Erreur métadonnées :"), conditionMessage(e)), type = "warning", duration = 8)
        NULL
      })
      rv$metadata <- meta
    })

    # ── Preview ───────────────────────────────────────────────────────────────
    output$ui_preview <- renderUI({
      req(rv$counts)
      counts   <- rv$counts
      meta     <- rv$metadata
      id_type  <- tryCatch(detect_gene_id_type(rownames(counts)), error = function(e) "unknown")

      align_msg <- if (!is.null(meta)) {
        n_match <- sum(colnames(counts) %in% rownames(meta))
        if (n_match == ncol(counts)) {
          tags$span(icon("circle-check"),
                    .t_fmt(.tr(" Métadonnées alignées ({a}/{b})"), a = n_match, b = ncol(counts)),
                    class = "text-success small")
        } else {
          tags$span(icon("triangle-exclamation"),
                    .t_fmt(.tr(" {a}/{b} échantillons alignés"), a = n_match, b = ncol(counts)),
                    class = "text-warning small")
        }
      } else {
        tags$span(icon("circle-info"),
                  .tr(" Pas de métadonnées — inférées depuis les noms de colonnes."),
                  class = "text-muted small")
      }

      tagList(
        hr(),
        h5(.tr("Aperçu")),
        tags$p(tags$b(.tr("Dimensions : ")), sprintf("%d gènes × %d échantillons", nrow(counts), ncol(counts))),
        tags$p(tags$b(.tr("Type d'identifiants : ")), id_type),
        align_msg,
        tags$b(.tr("Counts (5×5) :")),
        tableOutput(ns("tbl_counts_preview"))
      )
    })

    output$tbl_counts_preview <- renderTable({
      req(rv$counts)
      m <- rv$counts[seq_len(min(5, nrow(rv$counts))),
                     seq_len(min(5, ncol(rv$counts))), drop = FALSE]
      as.data.frame(m)
    }, rownames = TRUE)

    # ── Confirm import → write global_data$bulk_obj ───────────────────────────
    output$ui_confirm <- renderUI({
      req(rv$fetch_ok || (!is.null(rv$counts) && input$mode == "offline"))
      tagList(hr(), actionButton(ns("btn_confirm"), .tr("Confirmer l'import"),
                                 icon = icon("check"), class = "btn-success"))
    })

    observeEvent(input$btn_confirm, {
      req(rv$counts)
      counts <- rv$counts
      meta   <- rv$metadata

      # Build/align metadata
      if (is.null(meta) || sum(colnames(counts) %in% rownames(meta)) < ncol(counts)) {
        meta <- data.frame(sample = colnames(counts), row.names = colnames(counts),
                           stringsAsFactors = FALSE)
        showNotification(
          .tr("Métadonnées auto-générées depuis les noms de colonnes. Complétez-les dans l'onglet QC."),
          type = "message", duration = 6
        )
      } else {
        meta <- meta[colnames(counts), , drop = FALSE]
      }
      if (!"sample" %in% colnames(meta)) meta$sample <- rownames(meta)

      # FIXED: write to global_data$bulk_obj (standard bulk_obj format)
      obj <- list(
        counts       = counts,
        metadata     = meta,
        project      = rv$accession %||% "GEO_import",
        type         = "bulk",
        timestamp    = Sys.time(),
        import_mode  = "geo",
        gene_id_type = tryCatch(detect_gene_id_type(rownames(counts)), error = function(e) "unknown")
      )
      global_data$bulk_obj <- obj
      global_data$bulk_obj_epoch <- (global_data$bulk_obj_epoch %||% 0L) + 1L  # purge résultats partagés (jeu remplacé)

      # MD-1: also register in the bulk_datasets container (producer "import",
      # contract BULK_MULTI_CONTRACT.md §6). Mirrors mod_import_bulk: a failure
      # (e.g. duplicate label) is a WARNING and never blocks the import.
      lbl <- obj$project
      reg <- tryCatch(
        bulk_multi_register(global_data$bulk_datasets, lbl, obj, producer = "import"),
        bulk_multi_error = function(e) e)
      if (inherits(reg, "bulk_multi_error")) {
        showNotification(
          sprintf(.tr("⚠️ Dataset non enregistré (multi-jeux) : %s"), reg$message),
          type = "warning", duration = 8)
      } else {
        global_data$bulk_datasets <- reg
        showNotification(
          sprintf(.tr("📦 Import enregistré pour la comparaison multi-jeux : « %s »."), lbl),
          type = "message", duration = 6)
      }

      showNotification(
        sprintf("✅ Import GEO confirmé : %d gènes × %d échantillons",
                nrow(counts), ncol(counts)),
        type = "message", duration = 5
      )
    })

  })
}

# =============================================================================
# Internal helpers (file-scoped, not exported)
# =============================================================================

# --- PC (2026-11-09) : la voie reseau des supplementaires passe par httr2 ----
# GEOquery::getGEOSuppFiles (download.file/curl interne) ne survivait pas aux
# 429/timeout NCBI : un rate-limit tuait l'import (tryCatch brut). Les trois
# helpers ci-dessous remplacent UNIQUEMENT le telechargement des fichiers
# supp (listing HTTPS du miroir FTP NCBI + telechargement avec retry
# 429/5xx/408, timeout par requete et throttle courtois) ; getGEO (series
# matrix) reste chez GEOquery. Zero nouvelle dependance : httr2 est deja au
# lock. Structure de retour IDENTIQUE a getGEOSuppFiles (data.frame, paths en
# rownames) : toute la logique aval (candidate_paths / candidate_exts) ne
# change pas d'un octet.

# Extensions plausibles pour un fichier supp tabulaire (meme liste que
# .geo_fetch — constante unique, le parseur du listing la partage).
.GEO_SUPP_EXTS <- c("tsv", "csv", "txt", "tab", "gz", "xlsx")

#' URL du listing supp NCBI (PC)
#'
#' Layout miroir HTTPS : series/GSE<...>nnn/<GSE>/supp/ — les 3 derniers
#' chiffres de l'accession sont remplaces par "nnn" (GSE164073 -> GSE164nnn,
#' GSE52778 -> GSE527nnn, GSE1234 -> GSE1nnn).
.geo_ncbi_url <- function(accession) {
  acc <- toupper(trimws(accession))
  if (!grepl("^GSE[0-9]{4,}$", acc)) {
    stop(errorCondition(sprintf("Accession GEO invalide : %s", accession),
                        class = "geo_import_error"))
  }
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/supp/",
          substr(acc, 1L, nchar(acc) - 3L), acc)
}

#' Parse le listing HTML du miroir NCBI (PC)
#'
#' Extrait les hrefs plausibles (nom de fichier avec une extension connue,
#' pas de repertoire). Un listing vide est une ERREUR : un supp NCBI sans
#' fichier tabulaire est deja refuse par la logique aval, mais un listing
#' 404/anti-abuse vide doit echouer ICI avec un message clair.
.geo_parse_supp_index <- function(html_body, exts = .GEO_SUPP_EXTS) {
  hrefs <- regmatches(html_body, gregexpr('href="[^"]+"', html_body))[[1]]
  hrefs <- substr(hrefs, 7L, nchar(hrefs) - 1L)
  hrefs <- hrefs[!hrefs %in% c("../", "/")]
  hrefs <- hrefs[!grepl("/$", hrefs)]
  hrefs[tolower(tools::file_ext(hrefs)) %in% exts]
}

#' Configuration reseau commune des requetes supp (PC) — pure, testee.
#'
#' retry 3 essais (httr2 retry le 408/429/5xx par defaut et respecte
#' Retry-After), timeout par requete, throttle courtois (3 req/s NCBI).
.geo_supp_request <- function(url, timeout_s = 300, max_tries = 3L) {
  httr2::request(url) |>
    httr2::req_retry(max_tries = max_tries) |>
    httr2::req_timeout(timeout_s) |>
    httr2::req_throttle(rate = 3) |>
    httr2::req_user_agent("biomentat (R httr2)")
}

#' Telecharge les supplementaires d'un GSE via httr2 (PC)
#'
#' Remplacement contractuel de GEOquery::getGEOSuppFiles : meme forme de
#' retour (data.frame, rownames = chemins locaux) — la logique aval de
#' .geo_fetch ne change pas. Echec du listing ou d'un fichier = erreur
#' condition geo_import_error, survit aux 429 (retry interne).
.geo_fetch_supp <- function(accession, destdir, timeout_s = 300, max_tries = 3L) {
  if (exists("ts_require_online", mode = "function")) {
    ts_require_online("geo_ncbi", accession)
  }
  index_url <- .geo_ncbi_url(accession)
  index_resp <- httr2::req_perform(
    .geo_supp_request(index_url, timeout_s = timeout_s, max_tries = max_tries))
  if (httr2::resp_status(index_resp) != 200L) {
    # req_perform() fait deja echouer les 4xx/5xx (req_error par defaut) ;
    # garde defensive explicite.
    stop(errorCondition(sprintf("Listing supp %s inaccessible (HTTP %s).",
                                index_url, httr2::resp_status(index_resp)),
                        class = "geo_import_error"))
  }
  files <- .geo_parse_supp_index(httr2::resp_body_string(index_resp))
  if (length(files) == 0L) {
    stop(errorCondition(sprintf(
      "Aucun fichier supplementaire plausible dans le listing de %s (accession inconnue ou reseau filtre ?).",
      index_url), class = "geo_import_error"))
  }
  local_paths <- vapply(files, function(fn) {
    dest <- file.path(destdir, fn)
    httr2::req_perform(
      .geo_supp_request(paste0(index_url, fn),
                        timeout_s = timeout_s, max_tries = max_tries),
      path = dest)
    dest
  }, character(1), USE.NAMES = FALSE)
  stats::setNames(data.frame(row.names = local_paths), NULL)
}

#' Fetch GEO supplementary files + series_matrix via GEOquery
.geo_fetch <- function(accession) {
  if (exists("ts_require_online", mode = "function")) {
    ts_require_online("geo_ncbi", accession)
  }
  if (!requireNamespace("GEOquery", quietly = TRUE))
    stop(errorCondition("Package 'GEOquery' requis. Installez via BiocManager::install('GEOquery').", class = "geo_import_error"))

  destdir <- file.path(tempdir(), accession)
  dir.create(destdir, showWarnings = FALSE, recursive = TRUE)

  gse <- tryCatch(
    GEOquery::getGEO(accession, destdir = destdir, GSEMatrix = TRUE,
                     AnnotGPL = FALSE, getGPL = FALSE),
    error = function(e) stop(errorCondition(paste0("Impossible de récupérer ", accession, " : ", conditionMessage(e)), class = "geo_import_error"))
  )

  meta <- tryCatch({
    gse_list <- if (is.list(gse)) gse else list(gse)
    # Filter to "informative" pData columns per platform, then combine across
    # platforms (multi-platform GSE: samples of other platforms keep metadata).
    filt <- lapply(gse_list, function(x) {
      pheno <- Biobase::pData(x)
      informative <- vapply(pheno, function(col) {
        n_uniq <- length(unique(col))
        n_uniq > 1 && n_uniq < nrow(pheno) && !all(grepl("^ftp|^http", col))
      }, logical(1))
      pheno[, informative, drop = FALSE]
    })
    if (length(filt) == 1L) {
      filt[[1]]
    } else {
      common <- Reduce(intersect, lapply(filt, colnames))
      if (length(common) > 0) {
        do.call(rbind, lapply(filt, function(f) f[, common, drop = FALSE]))
      } else filt[[1]]  # fallback: first platform only (previous behavior)
    }
  }, error = function(e) NULL)

  # PC (2026-11-09) : voie reseau httr2 (retry 429/5xx + timeout + throttle)
  # — remplacement direct de GEOquery::getGEOSuppFiles, forme de retour
  # identique (data.frame, paths en rownames).
  supp_files <- tryCatch(
    .geo_fetch_supp(accession, destdir),
    error = function(e) stop(errorCondition(paste0("Impossible de télécharger les supplémentaires : ", conditionMessage(e)), class = "geo_import_error"))
  )

  # Hardening: GEOquery shifted return formats across versions — paths are
  # normally in rownames, but fall back to the first character column.
  candidate_paths <- rownames(supp_files)
  candidate_paths <- candidate_paths[!is.na(candidate_paths)]
  if (!any(nzchar(candidate_paths))) {
    chr_col <- which(vapply(supp_files, is.character, logical(1)))[1]
    if (!is.na(chr_col)) candidate_paths <- as.character(supp_files[[chr_col]])
  }
  candidate_paths <- candidate_paths[!is.na(candidate_paths) & nzchar(candidate_paths)]

  candidate_exts <- c("tsv", "csv", "txt", "tab", "gz", "xlsx")
  candidate_paths <- candidate_paths[
    tolower(tools::file_ext(candidate_paths)) %in% candidate_exts
  ]

  if (length(candidate_paths) == 0)
    stop(errorCondition(paste0("Aucun fichier tabulaire trouvé dans les supplémentaires de ", accession, ". Utilisez le mode hors-ligne."), class = "geo_import_error"))

  choices <- setNames(candidate_paths, basename(candidate_paths))
  list(ok = TRUE, suppl_files = candidate_paths, suppl_choices = choices,
       metadata = meta, msg = NULL)
}

#' Promote the first column to row names when it carries identifiers
#'
#' 🔴 Un identifiant n'est pas forcément du TEXTE. Les matrices GEO/Entrez ont
#' une 1re colonne NUMÉRIQUE d'IDs. La condition historique
#' `!is.numeric(df[[1]])` ne promouvait donc que les IDs textuels : la colonne
#' Entrez restait une colonne de données, devenait un « échantillon » de plus,
#' et `rownames` tombait sur 1..n.
#'
#' Discriminant : un ID est ENTIER **et** UNIQUE. Les deux tests doivent passer
#' ensemble — une colonne de comptages est entière mais RÉPÈTE ses valeurs, et
#' la promouvoir détruirait un échantillon réel.
#'
#' @param df data.frame issu de la lecture d'un fichier.
#' @return `df` sans sa 1re colonne si elle porte des IDs, sinon `df` inchangé.
.promote_id_column <- function(df) {
  if (is.null(df) || ncol(df) < 2L) return(df)
  x <- df[[1]]

  promote <- FALSE
  if (is.character(x) || is.factor(x)) {
    promote <- TRUE
  } else if (is.numeric(x)) {
    ok_integer <- all(is.finite(x)) && all(x == round(x))
    ok_unique  <- anyDuplicated(x) == 0L
    promote    <- ok_integer && ok_unique
  }

  if (!promote) return(df)
  rownames(df) <- make.unique(as.character(x))
  df[, -1, drop = FALSE]
}

#' Load a counts file (auto-detect sep, handle .gz)
.load_counts_file <- function(path, orig_name = NULL) {
  name <- if (!is.null(orig_name)) orig_name else basename(path)

  # Hardening: actionable French error instead of a raw read failure
  if (!file.exists(path) || file.size(path) == 0) {
    return(list(ok = FALSE, counts = NULL,
                msg = sprintf("Fichier vide ou introuvable : %s", basename(path))))
  }

  if (grepl("\\.gz$", name, ignore.case = TRUE)) {
    inner_name <- sub("\\.gz$", "", name, ignore.case = TRUE)
    inner_ext  <- tolower(tools::file_ext(inner_name))
    tmp <- tempfile(fileext = if (nzchar(inner_ext)) paste0(".", inner_ext) else "")
    tryCatch(
      R.utils::gunzip(path, destname = tmp, overwrite = TRUE, remove = FALSE),
      error = function(e) {
        con_in  <- gzcon(file(path, "rb"))
        con_out <- file(tmp, "wb")
        # stream the whole archive (single readBin(n=1e8) truncated big files)
        repeat {
          chunk <- readBin(con_in, "raw", n = 1e8)
          if (length(chunk) == 0) break
          writeBin(chunk, con_out)
        }
        close(con_in); close(con_out)
      }
    )
    path <- tmp
    name <- inner_name
  }

  result <- tryCatch({
    ext <- tolower(tools::file_ext(name))
    # Hardening: GEO archives like GSE52778_All_Sample_FPKM_Matrix.txt.gz keep a
    # usable inner extension, but e.g. GSE123_counts_rpkm.gz has none — sniff
    # the separator instead of failing with an empty extension.
    if (!nzchar(ext)) ext <- .sniff_delim_ext(path)
    df <- switch(ext,
      "csv"  = read.csv(path,  header = TRUE, check.names = FALSE, stringsAsFactors = FALSE),
      "tsv"  = ,
      "txt"  = ,
      "tab"  = read.delim(path, header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE),
      "xlsx" = {
        if (!requireNamespace("readxl", quietly = TRUE))
          stop(errorCondition("Package 'readxl' requis pour lire les fichiers .xlsx", class = "geo_import_error"))
        as.data.frame(readxl::read_excel(path, col_names = TRUE))
      },
      stop(errorCondition(paste0("Extension non supportée : ", ext), class = "geo_import_error"))
    )

    # Hardening: whitespace-delimited tables (Cuffdiff-style GEO files) read as
    # a single column under an explicit sep — retry with sep="" (whitespace).
    if (ncol(df) == 1L) {
      df_ws <- tryCatch(
        read.table(path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE),
        error = function(e) NULL)
      if (!is.null(df_ws) && ncol(df_ws) > 1L) df <- df_ws
    }

    if (nrow(df) == 0 || ncol(df) == 0)
      stop(errorCondition("Fichier illisible ou vide (0 ligne ou 0 colonne après lecture). Vérifiez que ce fichier est bien une matrice de counts.", class = "geo_import_error"))
    if (anyDuplicated(colnames(df)) > 0) colnames(df) <- make.unique(colnames(df), sep = "_")

    # 🔴 ID textuel OU numérique (Entrez) : la règle vit dans le helper, pour
    # que les deux chargeurs (métadonnées + counts) ne divergent pas.
    df <- .promote_id_column(df)

    num_cols <- vapply(df, is.numeric, logical(1))
    if (!all(num_cols)) {
      df[!num_cols] <- lapply(df[!num_cols], function(col) {
        v <- suppressWarnings(as.numeric(col))
        if (sum(is.na(v)) > sum(is.na(col))) col else v
      })
      num_cols2 <- vapply(df, is.numeric, logical(1))
      if (!all(num_cols2)) {
        bad_cols <- utils::head(names(df)[!num_cols2], 5)
        stop(errorCondition(sprintf("%d colonne(s) non numérique(s) (%s). Ce fichier n'est pas une matrice de counts pure — choisissez un autre fichier ou utilisez le mode hors-ligne.",
                     sum(!num_cols2), paste(bad_cols, collapse = ", ")), class = "geo_import_error"))
      }
    }

    mat <- as.matrix(df)
    list(ok = TRUE, counts = mat, msg = NULL)
  }, error = function(e) list(ok = FALSE, counts = NULL, msg = conditionMessage(e)))

  result
}

#' Sniff the delimiter of a header-less-extension table ("csv" or "tsv")
.sniff_delim_ext <- function(path) {
  l <- tryCatch(readLines(path, n = 1, warn = FALSE), error = function(e) "")
  if (!length(l) || is.na(l)) return("tsv")
  if (grepl(",", l, fixed = TRUE) && !grepl("\t", l, fixed = TRUE)) "csv" else "tsv"
}

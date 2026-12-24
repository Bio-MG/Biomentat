# =============================================================================
# modules/spatial/mod_spatial_report.R — Rapport HTML/PDF (multi-echantillons)
# =============================================================================
# i18n Phase 5 : labels statiques via i18n$t()/.tr_plain(), contenu dynamique
#    serveur via le proxy .tr() + .t_fmt(). Le template Rmd recoit ses chaines
#    traduites via le parametre i18n_strings (dictionnaire cle -> traduction,
#    resolu au moment du clic) + report_language.
#
# NEW (feedback biologiste — "ajoute de quoi generer un rapport html/pdf...
# DOIT GERER le multi echantillonnage... sc_report_template prend exemple").
# Meme architecture de rendu que modules/bulk/mod_bulk_report.R (repris a
# l'identique : output_format en STRING pour laisser le YAML du .Rmd choisir
# les options html_document/pdf_document, tempdir() par rendu, zip si
# plusieurs formats) ; meme conventions de structure Rmd (params, sections,
# render_plot() pour l'enrobage plotly, tables DT/kable) que
# modules/sc/sc_report_template.Rmd (fourni comme reference explicite).
#
# Multi-échantillons : shared_rv ne contient QUE les resultats de
# l'echantillon ACTIF (voir mod_spatial.R) ; les autres echantillons deja
# analyses dans la session ont leur dernier etat dans
# global_data$spatial_results_cache[[nom]] (ecrit par mod_spatial.R au
# changement d'echantillon). .gather_datasets() ci-dessous fusionne les
# deux sources pour batir, pour CHAQUE echantillon importe, le meme snapshot
# leger (build_spatial_report_dataset(), R/utils_spatial_report.R) que le
# Rmd consomme -- qu'il soit actif ou non au moment du clic.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

mod_spatial_report_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
      div(class = "alert alert-light", style = "font-size:0.8rem;",
          bsicons::bs_icon("file-earmark-text"),
          i18n$t("Genere un rapport HTML et/ou PDF à partir de TOUS les résultats DEJA CALCULES (QC, clustering, deconvolution, Moran's I, niches, UMAP) -- une section n'apparaît que si le calcul correspondant a déjà ete lance au moins une fois, MÊME si vous ne consultez pas cet onglet actuellement.")),

      uiOutput(ns("scope_status_ui")),
      radioButtons(ns("report_scope"), i18n$t("Portee"),
                   choices = stats::setNames(
                     c("active", "all"),
                     c(.tr_plain("Échantillon actif uniquement"),
                       .tr_plain("Tous les échantillons analyses (multi-échantillons)"))),
                   selected = "active"),

      checkboxGroupInput(ns("sections"), i18n$t("Sections a inclure"),
        choices = stats::setNames(
          c("overview", "qc", "cluster", "deconv", "moran",
            "niche", "hoodscan", "voyager", "lr", "hotspot", "umap", "custom_viz", "multi"),
          c(.tr_plain("Aperçu"), .tr_plain("QC"), .tr_plain("Clustering"),
            .tr_plain("Deconvolution"), .tr_plain("Moran's I / SVG"),
            .tr_plain("Niches"),
            .tr_plain("Co-localisation probabiliste (hoodscanR)"),
            .tr_plain("Autocorrélation spatiale (Voyager)"),
            .tr_plain("Ligand-Récepteur (spatial)"),
            .tr_plain("Hotspots (Gi*)"), .tr_plain("UMAP (sketch)"),
            .tr_plain("Vues sauvegardees (onglet 4)"),
            .tr_plain("Multi-échantillons (intégration conjointe)"))),
        selected = c("overview", "qc", "cluster", "deconv", "moran", "niche", "hoodscan", "voyager", "lr", "hotspot", "umap", "custom_viz", "multi")),

      checkboxInput(ns("interactive_plots"), i18n$t("Graphiques interactifs (HTML uniquement, plus lourd)"), value = TRUE),

      textInput(ns("report_title"), i18n$t("Titre"), value = .tr_plain("Analyse Spatiale")),
      textInput(ns("report_subtitle"), i18n$t("Sous-titre (optionnel)"), value = ""),
      textAreaInput(ns("report_notes"), i18n$t("Notes (optionnel, markdown supporte)"), rows = 3, value = ""),

      hr(),
      checkboxGroupInput(ns("formats"), i18n$t("Format(s) de sortie"),
                         choices = c("HTML" = "html", "PDF" = "pdf"), selected = "html"),
      div(class = "text-muted", style = "font-size:0.8rem;",
          if (exists("ts_latex_pdf_available", mode = "function") && ts_latex_pdf_available()) {
            i18n$t("\u2705 LaTeX d\u00e9tect\u00e9 sur cette machine \u2014 export PDF pr\u00eat.")
          } else {
            i18n$t("PDF nécessite une distribution LaTeX (ex: tinytex::install_tinytex()) sur la machine qui heberge l'app -- en son absence le rendu PDF echoue proprement avec un message clair (notification), sans bloquer un eventuel export HTML demande en parallele.")
          }),

      downloadButton(ns("dl_report"), i18n$t("\U0001f4c4 G\u00e9n\u00e9rer le Rapport"), class = "btn-success w-100 mt-2"),
      div(class = "small text-muted mt-1", textOutput(ns("report_status")))
  )
}

mod_spatial_report_ui <- function(id) {
  ns <- NS(id)
  uiOutput(ns("report_preview_ui"))
}

mod_spatial_report_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {

    # ── i18n proxy ──────────────────────────────────────────────────────────
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # Push translated labels/choices on every language change (values stay ASCII).
    observeEvent(global_data$language, {
      updateRadioButtons(session, "report_scope",
                         label = .tr("Portee"),
                         choices = stats::setNames(
                           c("active", "all"),
                           c(.tr("Échantillon actif uniquement"),
                             .tr("Tous les échantillons analyses (multi-échantillons)"))))
      updateCheckboxGroupInput(session, "sections",
                               label = .tr("Sections a inclure"),
                               choices = stats::setNames(
                                 c("overview", "qc", "cluster", "deconv", "moran",
                                   "niche", "hoodscan", "voyager", "lr", "hotspot", "umap", "custom_viz", "multi"),
                                 c(.tr("Aperçu"), .tr("QC"), .tr("Clustering"),
                                   .tr("Deconvolution"), .tr("Moran's I / SVG"),
                                   .tr("Niches"),
                                   .tr("Co-localisation probabiliste (hoodscanR)"),
                                   .tr("Autocorrélation spatiale (Voyager)"),
                                   .tr("Ligand-Récepteur (spatial)"),
                                   .tr("Hotspots (Gi*)"), .tr("UMAP (sketch)"),
                                   .tr("Vues sauvegardees (onglet 4)"),
                                   .tr("Multi-échantillons (intégration conjointe)"))))
      updateCheckboxInput(session, "interactive_plots",
                          label = .tr("Graphiques interactifs (HTML uniquement, plus lourd)"))
      cur_title <- isolate(input$report_title)
      new_val <- if (is.null(cur_title) || !nzchar(trimws(cur_title)) || cur_title %in% c("Analyse Spatiale", "Spatial Analysis")) .tr("Analyse Spatiale") else NULL
      updateTextInput(session, "report_title", label = .tr("Titre"), value = new_val)
      updateTextInput(session, "report_subtitle", label = .tr("Sous-titre (optionnel)"))
      updateTextAreaInput(session, "report_notes", label = .tr("Notes (optionnel, markdown supporte)"))
      updateCheckboxGroupInput(session, "formats", label = .tr("Format(s) de sortie"))
    }, ignoreInit = TRUE)

    observe({
      shinyjs::toggleState("dl_report", condition = !is.null(global_data$spatial_obj))
    })

    output$report_status <- renderText({
      global_data$language  # re-render on language switch
      base <- if (is.null(global_data$spatial_obj)) .tr("Importez d'abord un echantillon spatial.")
              else .tr("Prêt -- sélectionnez les sections puis cliquez sur 'Générer le rapport'.")
      # Chantier 7 : registre live du dernier artefact généré (cf. dl_report).
      last <- shared_rv$last_report
      if (is.list(last) && !is.null(last$name)) {
        base <- paste0(base, " — ", .tr("dernier export : "), last$name,
                       " (", last$kind, " ", last$at, ")")
      }
      base
    })

    .snapshot_results <- function() {
      list(
        qc_metrics = shared_rv$qc_metrics, qc_pass_idx = shared_rv$qc_pass_idx, qc_params = shared_rv$qc_params,
        cluster_labels = shared_rv$cluster_labels, cluster_params = shared_rv$cluster_params,
        cluster_markers = shared_rv$cluster_markers,
        deconv_props = shared_rv$deconv_props, deconv_params = shared_rv$deconv_params,
        moran_results = shared_rv$moran_results, moran_params = shared_rv$moran_params,
        niche_labels = shared_rv$niche_labels, niche_composition = shared_rv$niche_composition,
        niche_params = shared_rv$niche_params, umap_df = shared_rv$umap_df,
        saved_viz_list = shared_rv$saved_viz_list,
        enrichment_result = shared_rv$enrichment_result, enrichment_params = shared_rv$enrichment_params,
        ripley_result = shared_rv$ripley_result, ripley_params = shared_rv$ripley_params,
        hoodscan_result = shared_rv$hoodscan_result, voyager_result = shared_rv$voyager_result,
        lr_result = shared_rv$lr_result, lr_params = shared_rv$lr_params,
        hotspot_result = shared_rv$hotspot_result, hotspot_params = shared_rv$hotspot_params,
        imaging_qc_result = shared_rv$imaging_qc_result,
        rankmap_result = shared_rv$rankmap_result
      )
    }

    # ── Fusionne l'etat LIVE (shared_rv, echantillon actif) avec le cache
    # par-echantillon (global_data$spatial_results_cache, voir mod_spatial.R)
    # pour donner au rapport une vue de TOUT ce qui a ete calcule dans la
    # session, pas seulement l'onglet actuellement affiche. ────────────────
    .gather_datasets <- function() {
      req(global_data$spatial_obj)
      scope <- input$report_scope %||% "active"
      active_name <- global_data$active_spatial_dataset

      if (identical(scope, "active") || length(global_data$spatial_datasets) < 2) {
        nm <- active_name %||% (global_data$spatial_obj$project %||% "Échantillon")
        return(stats::setNames(
          list(build_spatial_report_dataset(global_data$spatial_obj, .snapshot_results())), nm
        ))
      }

      ds_names <- names(global_data$spatial_datasets)
      cache <- global_data$spatial_results_cache %||% list()
      stats::setNames(lapply(ds_names, function(nm) {
        res <- if (identical(nm, active_name)) .snapshot_results() else (cache[[nm]] %||% list())
        build_spatial_report_dataset(global_data$spatial_datasets[[nm]], res)
      }), ds_names)
    }

    output$scope_status_ui <- renderUI({
      global_data$language  # re-render on language switch
      n_ds <- length(global_data$spatial_datasets)
      if (n_ds < 2) {
        return(div(class = "text-muted", style = "font-size:0.8rem; margin-bottom:6px;",
                   .tr("Un seul échantillon chargé -- la portée \"multi-échantillons\" sera ignorée.")))
      }
      div(class = "text-muted", style = "font-size:0.8rem; margin-bottom:6px;",
          .t_fmt(.tr("{n} échantillons disponibles : {names}."), n = n_ds,
                 names = paste(names(global_data$spatial_datasets), collapse = ", ")))
    })

    output$report_preview_ui <- renderUI({
      global_data$language  # re-render on language switch
      ds <- tryCatch(.gather_datasets(), error = function(e) NULL)
      if (is.null(ds) || length(ds) == 0) {
        return(div(class = "alert alert-info",
                    .tr("Aucune donnée spatiale chargée. Allez dans l'onglet 'Import Données > Spatial'.")))
      }
      ok <- function(x) if (!is.null(x) && length(x) > 0) "\u2705" else "\u2014"
      rows <- lapply(names(ds), function(nm) {
        r <- ds[[nm]]$results
        tags$tr(
          tags$td(strong(nm)), tags$td(ok(r$qc_pass_idx)), tags$td(ok(r$cluster_labels)),
          tags$td(ok(r$deconv_props)), tags$td(ok(r$moran_results)), tags$td(ok(r$niche_labels)),
          tags$td(ok(r$hoodscan_result)), tags$td(ok(r$voyager_result)),
          tags$td(ok(r$umap_df)), tags$td(ok(r$saved_viz_list))
        )
      })
      tagList(
        h6(.tr("Aperçu (ce qui sera inclus dans le rapport)"), style = "font-weight:bold;"),
        tags$table(class = "table table-sm table-striped",
          tags$thead(tags$tr(tags$th(.tr("Échantillon")), tags$th(.tr("QC")), tags$th(.tr("Cluster")),
                              tags$th(.tr("Deconv")), tags$th(.tr("Moran")), tags$th(.tr("Niches")),
                              tags$th("hoodscanR"), tags$th("Voyager"), tags$th(.tr("UMAP")),
                              tags$th(.tr("Vues sauv.")))),
          tags$tbody(rows)
        ),
        if (!is.null(global_data$spatial_multi_integration) && "multi" %in% (input$sections %||% character(0))) {
          div(class = "alert alert-info small",
              sprintf(.tr("Integration multi-échantillons disponible (%s, %s) -- incluse."),
                      global_data$spatial_multi_integration$reduction_used %||% "?",
                      paste(global_data$spatial_multi_integration$datasets %||% character(0), collapse = ", ")))
        } else if ("multi" %in% (input$sections %||% character(0)) && length(ds) > 1) {
          div(class = "alert alert-light small",
              .tr("Aucune intégration conjointe calculée (onglet \"5. Multi-échantillons\") -- section omise."))
        }
      )
    })

    output$dl_report <- downloadHandler(
      filename = function() {
        fmt <- input$formats %||% "html"
        ext <- if (length(fmt) > 1) "zip" else fmt[1]
        paste0("rapport_spatial_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".", ext)
      },
      content = function(file) {
        # P1-21 (fix 2026-11-06) : un abort dans un downloadHandler est
        # INVISIBLE (SP14 : 8 tentatives, 0 octet, 0 message — le couple
        # tryCatch(...)/validate() avale l'échec). Chaque abort est précédé
        # d'une notification nommant la donnée manquante ET l'endroit qui
        # la fournit (règle chantier 5).
        if (!length(input$formats %||% character(0))) {
          showNotification(.tr("❌ Rapport impossible : sélectionnez au moins un format (case « HTML ») avant de générer."), type = "error", duration = 12)
          validate(.tr("Aucun format sélectionné."))
          return()
        }
        nid <- showNotification(.tr("⏳ Génération du rapport spatial en cours — le knit peut prendre quelques dizaines de secondes…"), type = "message", duration = NULL, closeButton = FALSE)
        on.exit(try(removeNotification(nid), silent = TRUE), add = TRUE)
        # P1-21 (fix 2026-11-06) : pandoc absent => knit mort — refus immédiat
        # livré DANS le fichier téléchargé (les notifications pendant un
        # download n'atteignent pas le client — mesuré).
        if (!rmarkdown::pandoc_available()) {
          msg_lines <- c("⚠️ Rapport impossible : Pandoc est introuvable dans cet environnement R.",
                         "Correctif : installer RStudio (fournit pandoc) ou définir RSTUDIO_PANDOC,",
                         "puis relancer l'application.")
          # PC-4 (2026-11-10, hint pré-vol PASSIF — fiche GEMS §PC) : si le format
          # demandé inclut le PDF et que le paquet tinytex est présent sans
          # installation TinyTeX, on AJOUTE une ligne au message actionnable
          # ci-dessus. Aucun refus de plus que le garde P1-21 lui-même : ce bloc
          # ne s'exécute que si le refus pandoc a déjà tiré.
          if ("pdf" %in% (input$formats %||% character(0)) &&
              requireNamespace("tinytex", quietly = TRUE) &&
              !tinytex::is_tinytex()) {
            msg_lines <- c(msg_lines, "PDF : LaTeX (TinyTeX) absent — installer via tinytex::install_tinytex()")
          }
          writeLines(msg_lines, file)
          return()
        }
        ds_list <- tryCatch(.gather_datasets(), error = function(e) {
          showNotification(.t_fmt(.tr("❌ Rapport impossible — collecte des données : {m}. Vérifiez qu'un échantillon spatial est importé (onglet « Import Données > Spatial ») et qu'il est ACTIF dans cette session."), m = conditionMessage(e)), type = "error", duration = 20)
          NULL
        })
        if (is.null(ds_list) || !length(ds_list)) {
          showNotification(.tr("❌ Aucun échantillon à inclure dans le rapport — importez un échantillon spatial puis lancez le pipeline (bouton « Lancer le pipeline » de l'onglet 2)."), type = "error", duration = 20)
          validate(.tr("Aucun échantillon à inclure dans le rapport."))
          return()
        }

        template_path <- tryCatch(find_spatial_report_template(), error = function(e) {
          showNotification(conditionMessage(e), type = "error", duration = 15)
          NULL
        })
        req(template_path)

        tmp_dir <- tempfile("spatial_report_"); dir.create(tmp_dir)
        on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
        tmp_rmd <- file.path(tmp_dir, "spatial_report_template.Rmd")
        file.copy(template_path, tmp_rmd, overwrite = TRUE)
        child_src <- file.path("reports", "spatial_report_dataset_child.Rmd")
        # Fallback to dirname(template_path) for legacy locations
        if (!file.exists(child_src)) child_src <- file.path(dirname(template_path), "spatial_report_dataset_child.Rmd")
        if (file.exists(child_src)) {
          file.copy(child_src, file.path(tmp_dir, "spatial_report_dataset_child.Rmd"), overwrite = TRUE)
        }

        # ── i18n Phase 5 : chaines du template Rmd resolues dans la langue
        # courante au moment du clic, injectees au Rmd via params.
        report_lang <- global_data$language %||% "fr"
        rmd_keys <- c("Aperçu", "QC", "Clustering", "Deconvolution", "Moran's I",
                      "Niches", "UMAP", "Visualisations sauvegardees",
                      "Multi-échantillons", "Par échantillon",
                      "Aucune integration conjointe calculee pour cette session (onglet \"5. Multi-échantillons\").",
                      "Aucune section calculée pour cet échantillon au moment de l'export.",
                      "Seuils appliques :", "elements retenus", "clusters",
                      "Méthode :", "gènes testes", "niches",
                      "Rapport genere automatiquement par Biomentat - module Spatial.",
                      "Multi-échantillons - Integration conjointe",
                      "Reduction utilisee : **%s** - %s elements sur %d échantillon(s) : %s.",
                      "Colore par échantillon (effet de lot)",
                      "Colore par cluster integre",
                      "Échantillon", "Technologie", "Elements (total)", "Sketch (RAM)",
                      "Elements (sketch)", "Effectif",
                      "*{tech} -- {n} elements (total) -- {sk} en sketch RAM*",
                      "non enregistrés",
                      "Clustering (BANKSY-lite)",
                      "**{n} clusters** sur {total} elements.{extra}",
                      "Clusters spatiaux", "Cluster", "Type",
                      "Marqueurs différentiels (top 30, |log2FC| decroissant) :",
                      "Moran's I / Gènes spatialement variables",
                      "mark variogram", "indice de Moran",
                      "Niches spatiales",
                      "**{n} niches** sur {total} elements.",
                      "Composition par niche", "Proportion\nmoyenne", "Proportion",
                      "Spots/cellules (échantillon)",
                      "UMAP (sketch, non-spatial)",
                      "Vues ajoutees depuis l'onglet \"4. Visualisation\" (bouton \"Ajouter cette vue au rapport\") -- reconstruites a partir des DERNIERS resultats disponibles au moment du rendu de ce rapport.",
                      "colore par : {x}",
                      "*(données indisponibles pour reconstruire cette vue -- relancez le calcul correspondant puis re-sauvegardez la vue depuis l'onglet 4)*",
                      "Hotspots (Gi*)", "Ligand-Récepteur (spatial)",
                      "Métadonnées (extrait)", "Top gènes spatialement variables",
                      "Table de composition des niches", "Effectifs par niche",
                      "Enrichissement de voisinage", "Ripley's K",
                      "Co-localisation probabiliste (hoodscanR)", "Entropie & perplexité de voisinage",
                      "Autocorrélation spatiale (Voyager)", "Paires Ligand-Récepteur spatiales",
                      "Score spatial L-R", "Distribution z-score L-R",
                      "Hotspots locaux (Getis-Ord Gi*)", "Distribution du Gi*",
                      "Composition différentielle multi-échantillons",
                      "Section non exécutée — aucun résultat disponible au moment de l'export.",
                      "Diagramme non disponible :",
                      "RankMap (SC -> Spatial)",
                      "RankMap — Annotation spatiale (SC -> Spatial)",
                      "RankMap — Distribution & confiance par type cellulaire",
                      "RankMap — Résumé par type cellulaire")
        i18n_strings <- stats::setNames(
          vapply(rmd_keys, .tr, character(1)), rmd_keys
        )
        # D10 i18n parity: clean English fallbacks for keys not yet translated in translation.json
        if (identical(report_lang, "en")) {
          .en_fallback <- c(
            "Aperçu" = "Overview",
            "Multi-échantillons" = "Multi-sample",
            "Par échantillon" = "Per sample",
            "Multi-échantillons - Integration conjointe" = "Multi-sample — Joint integration",
            "Reduction utilisee : **%s** - %s elements sur %d échantillon(s) : %s." = "Reduction used: **%s** — %s elements across %d sample(s): %s.",
            "Colore par échantillon (effet de lot)" = "Colored by sample (batch effect)",
            "Colore par cluster integre" = "Colored by integrated cluster",
            "Échantillon" = "Sample",
            "Technologie" = "Technology",
            "Elements (total)" = "Elements (total)",
            "Elements (sketch)" = "Elements (sketch)",
            "Effectif" = "Count",
            "*{tech} -- {n} elements (total) -- {sk} en sketch RAM*" = "*{tech} -- {n} elements (total) -- {sk} in RAM sketch*",
            "Aucune integration conjointe calculee pour cette session (onglet \"5. Multi-échantillons\")." = "No joint integration computed for this session (tab \"5. Multi-sample\").",
            "Aucune section calculée pour cet échantillon au moment de l'export." = "No section computed for this sample at export time.",
            "Seuils appliques :" = "Applied thresholds:",
            "non enregistrés" = "not recorded",
            "elements retenus" = "elements retained",
            "Méthode :" = "Method:",
            "gènes testes" = "genes tested",
            "Visualisations sauvegardees" = "Saved visualizations",
            "Section non exécutée — aucun résultat disponible au moment de l'export." = "Not run — no results available at export time.",
            "Rapport genere automatiquement par Biomentat - module Spatial." = "Report automatically generated by Biomentat — Spatial module.",
            "Diagramme non disponible :" = "Chart unavailable:",
            "RankMap (SC -> Spatial)" = "RankMap (SC -> Spatial)",
            "RankMap — Annotation spatiale (SC -> Spatial)" = "RankMap — Spatial annotation (SC -> Spatial)",
            "RankMap — Distribution & confiance par type cellulaire" = "RankMap — Cell-type distribution & confidence",
            "RankMap — Résumé par type cellulaire" = "RankMap — Cell-type summary"
          )
          for (k in intersect(names(.en_fallback), names(i18n_strings))) {
            if (identical(i18n_strings[[k]], k)) i18n_strings[[k]] <- .en_fallback[[k]]
          }
        }

        render_params <- list(
          datasets           = ds_list,
          active_dataset     = global_data$active_spatial_dataset,
          multi_integration  = if ("multi" %in% (input$sections %||% character(0))) global_data$spatial_multi_integration else NULL,
          sections           = input$sections %||% character(0),
          report_title       = input$report_title %||% .tr("Analyse Spatiale"),
          report_subtitle    = input$report_subtitle %||% "",
          report_notes       = input$report_notes %||% "",
          interactive        = isTRUE(input$interactive_plots),
          fig_width          = 9,
          fig_height         = 7,
          i18n_strings       = i18n_strings,
          report_language    = report_lang
        )

        withProgress(message = .tr("Generation du rapport..."), value = 0.15, {
          formats_needed <- if ("pdf" %in% (input$formats %||% "html")) {
            if ("html" %in% input$formats) c("html_document", "pdf_document") else "pdf_document"
          } else "html_document"

          out_files <- character(0)
          for (fmt in formats_needed) {
            incProgress(0.3, detail = sprintf(.tr("Rendu %s..."), fmt))
            ext_i <- if (fmt == "pdf_document") "pdf" else "html"
            out_path <- file.path(tmp_dir, paste0("rapport_spatial_", ext_i, ".", ext_i))
            res <- tryCatch(
              rmarkdown::render(input = tmp_rmd, output_format = fmt, output_file = out_path,
                                params = render_params, envir = new.env(parent = globalenv()), quiet = TRUE),
              error = function(e) {
                showNotification(paste0("\u274c ", fmt, " : ", conditionMessage(e)), type = "error", duration = 15)
                NULL
              }
            )
            if (!is.null(res) && file.exists(res)) out_files <- c(out_files, res)
          }

          validate(need(length(out_files) > 0, .tr("Aucun format n'a pu etre genere -- voir les notifications d'erreur.")))

          if (length(out_files) == 1) {
            file.copy(out_files[1], file, overwrite = TRUE)
          } else {
            zip::zip(file, files = out_files, mode = "cherry-pick")
          }
          # Chantier 7 (2026-11-08) : registre live — même règle que le module
          # bulk (le succès d'un download ne peut pas notifier : R-6 mesuré ;
          # la ligne report_status porte le dernier artefact).
          shared_rv$last_report <- list(name = basename(file),
                                        kind = .tr("Rapport spatial"),
                                        at   = format(Sys.time(), "%H:%M:%S"))
        })
      }
    )
  })
}

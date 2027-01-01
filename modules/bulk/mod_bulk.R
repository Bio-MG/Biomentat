# mod_bulk.R — Bulk RNA-seq Parent Router (i18n Phase 3.1)
# i18n: static labels via i18n$t(); accordion panels get explicit value= so
# `open=` still matches once titles become JS-shim tags. Dynamic strings via
# global_data$i18n + global_data$language trigger.

.BULK_TAB_STEP_MAP <- list(
  tab_pca          = list(step = "1",  panel = "panel_filter",     key = "1. Pipeline Bulk — Contrôle qualité & filtrage"),
  tab_qc           = list(step = "1",  panel = "panel_filter",     key = "1. Pipeline Bulk — Contrôle qualité & filtrage"),
  tab_batch_qc     = list(step = "1",  panel = "panel_filter",     key = "1. Pipeline Bulk — Contrôle qualité & filtrage"),
  tab_volcano      = list(step = "2",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_ma           = list(step = "2",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_de_diag      = list(step = "2",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_heatmap      = list(step = "2",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_table        = list(step = "2",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_updown       = list(step = "2",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_dtu          = list(step = "2",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_multimethod  = list(step = "3",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_venn         = list(step = "3",  panel = "panel_de",         key = "2. Design & Contrastes"),
  tab_pathway      = list(step = "3",  panel = "panel_pathways",   key = "3. Pathway Enrichment"),
  tab_signatures   = list(step = "4a", panel = "panel_signatures", key = "4a. Signatures cellulaires"),
  tab_wgcna        = list(step = "4b", panel = "panel_wgcna",      key = "4b. Réseau de co-expression (WGCNA)"),
  tab_survival     = list(step = "4c", panel = "panel_survival",   key = "4c. Survie & association clinique"),
  tab_pattern      = list(step = "4d", panel = "panel_pattern",    key = "4d. Clustering de profils"),
  tab_dose         = list(step = "4e", panel = "panel_dose",       key = "4e. Dose–réponse / série temporelle"),
  tab_bulk_network = list(step = "5",  panel = "panel_network",       key = "5. Réseau PCSF (interactome)"),
  tab_bulk_multi   = list(step = "6c", panel = "panel_multi_compare", key = "6c. Multi-jeux — Comparaison multi-jeux"),
  tab_bulk_merge   = list(step = "6b", panel = "panel_merge",         key = "6b. Multi-jeux — Fusion de jeux"),
  tab_resume       = list(step = "7",  panel = "panel_report",     key = "7. Livrables — Rapport & Script R")
)
# P2-ÉTAPE 2 (proposal PROPOSAL_UX_UI_HARMONISATION_WORKFLOW_2026-11-15,
# arbitrage opérateur) : la sidebar SUIT la numérotation des résultats
# (1·QC … 7·Résumé, déjà affichée dans le navset). Les sous-étapes d'un même
# groupe de résultats portent le numéro du groupe en partie entière :
# 4a-4e (Signatures & profils), 6a-6b (Multi-jeux). La barre de synchro
# (badge = `step`) devient cohérente : cliquer « 5 · Réseau PCSF » affiche
# l'étape 5, plus « 3g ». Les `panel`/values et TS_DRIVE_BULK_TABS sont
# INTANGIBLES — seuls les libellés et ce map changent.

.bulk_tab_step_meta <- function(tab) {
  if (is.null(tab) || !is.character(tab) || length(tab) != 1L || !nzchar(tab)) return(NULL)
  .BULK_TAB_STEP_MAP[[tab]]
}

.bulk_wf_mode_css <- function(acc_id, open) {
  sprintf(
    "#%1$s > .accordion-item:not([data-value='%2$s']):not([data-value='0_autopipeline']):not([data-value='panel_mapping']) { display: none; }",
    acc_id, open
  )
}

.bulk_signatures_ready <- function(shared_rv) {
  has_vst <- !is.null(shared_rv$vst_mat)
  ac <- shared_rv$active_contrast
  has_contrast <- !is.null(ac) && length(ac) > 0L && nzchar(as.character(ac)[1L])
  list(ready = has_vst && has_contrast, has_vst = has_vst, has_contrast = has_contrast)
}

# Pure helper: compact pipeline progress items derived from existing shared_rv
# completion signals (no Shiny dependency, no re-inference).
.bulk_pipeline_progress_items <- function(state_list) {
  if (is.null(state_list) || !is.list(state_list)) state_list <- list()
  has_val <- function(x) {
    if (is.null(x)) return(FALSE)
    if (is.data.frame(x) || is.matrix(x)) return(nrow(x) > 0L)
    length(x) > 0L
  }
  mk <- function(code, step, short, label, done, locked = FALSE, i18n_key = TRUE) {
    done <- isTRUE(done)
    locked <- !done && isTRUE(locked)
    sym <- if (done) "\u2705" else if (locked) "\U0001f512" else "\u26aa"
    list(
      code     = code,
      step     = step,
      short    = short,
      label    = label,
      done     = done,
      locked   = locked,
      symbol   = sym,
      i18n_key = isTRUE(i18n_key)
    )
  }
  has_filtered  <- has_val(state_list$filtered_counts)
  has_contrasts <- has_val(state_list$contrasts)
  has_vst       <- has_val(state_list$vst_mat)
  list(
    mk("map",     "0", "Map",     "Map",     isTRUE(state_list$mapping_applied)),
    mk("filter",  "1", "Filtre",  "Filtre",  has_filtered),
    mk("de",      "2", "DE",      "DE",      has_contrasts, locked = !has_filtered),
    mk("pathway", "3", "Pathway", "Pathway", has_val(state_list$pathway_results), locked = !has_contrasts),
    mk("report",  "7", "Rapport", "Rapport", FALSE, locked = !has_vst)
  )
}

mod_bulk_ui <- function(id) {
  ns <- NS(id)
  # BULK-9 (fix 2026-11-06) : layout_sidebar est rendu ENFANT UNIQUE direct du
  # nav_panel (gabarit spatial, app.R tab_spatial) — le wrapper
  # tagList(useShinyjs(), …) plaçait des enfants multiples dans le nav_panel,
  # rompait la chaîne fill bslib (panneau non fillable => ligne de grille à 0 :
  # sidebar 0×0 inerte, 14 panneaux inaccessibles, outputs suspendus classe
  # BULK-7, signature offsetParent:null mesurée 2026-11-05/06). useShinyjs()
  # est désormais appelé UNE fois au niveau page (app.R, header=).
  layout_sidebar(
      class = "ts-bulk-sidebar-layout",
      sidebar = sidebar(
        width = 420,
        title = i18n$t("RNA Bulk \u2014 Analyse"),
        tags$style(HTML(sprintf(
          "#%s .accordion-body { padding: 0.5rem 0.65rem; }\n#%1$s .accordion-button { padding: 0.45rem 0.75rem; }\n.ts-bulk-side-head { position: sticky; top: 0; z-index: 10; background: var(--bs-body-bg, #fff); margin: 0 -0.5rem 0.35rem -0.5rem; padding: 0.4rem 0.5rem 0.35rem 0.5rem; box-shadow: 0 2px 6px rgba(0,0,0,0.04); box-sizing: border-box; }\n.ts-bulk-side-head .shiny-input-container { margin-bottom: 0; width: auto !important; max-width: 100%%; }\n.ts-bulk-side-head .checkbox { margin: 0.12rem 0 0 0.12rem; }\n.ts-bulk-side-head .checkbox label { display: inline-flex; align-items: center; gap: 0.35rem; margin-bottom: 0; line-height: 1.25; }\n.ts-bulk-side-head .checkbox input[type=\"checkbox\"] { position: static; margin: 0; flex-shrink: 0; }\n.ts-bulk-side-head::after { content: \"\"; display: block; position: absolute; left: 0; right: 0; bottom: 0; height: 1px; background: var(--bs-border-color, #dee2e6); }\n.ts-bulk-step-bar { display: flex; align-items: center; justify-content: space-between; gap: 0.35rem; padding: 0.12rem 0.5rem; min-height: 26px; background: #f8f9fa; border-bottom: 1px solid #e9ecef; font-size: 0.76rem; }",
          ns("acc_bulk")
        ))),
        div(class = "ts-bulk-side-head",
            # LOT 1 (V1.x UX): paradigm badge — guided manual pipeline is the norm here.
            div(class = "alert alert-warning", style = "font-size:0.8rem;padding:5px;margin-bottom:5px;",
                icon("list-check"), " ", i18n$t("Mode guidé — suivez les étapes numérotées dans l'ordre")),
            uiOutput(ns("bulk_import_hint_ui")),
            uiOutput(ns("bulk_progress_ribbon_ui")),
            div(class = "d-flex align-items-center justify-content-between flex-wrap gap-1 mt-1",
                style = "font-size:0.74rem;padding-top:2px;",
                checkboxInput(ns("bulk_data_aware_tabs"),
                              i18n$t("Masquer les onglets non applicables aux données"),
                              value = TRUE),
                uiOutput(ns("bulk_tab_visibility_badge_ui")))),
        # Mutualized auto-pipeline paradigm (V1.x UX): in EVERY domain the
        # 1-click auto pipeline is the FIRST accordion panel (0.).
        accordion(
          id = ns("acc_bulk"), open = "panel_filter",
          accordion_panel(i18n$t("0. Pipeline auto"), value = "0_autopipeline",
                          icon = icon("bolt"),
                          div(class = "grp_0_preparation", `data-ts-step` = "panel_0_preparation",
                              actionButton(ns("btn_auto_pipeline"),
                                           tagList(icon("play-circle"), i18n$t("Lancer Pipeline Complet")),
                                           class = "btn-outline-success w-100 mb-1"),
                              uiOutput(ns("bulk_ap_inline_ui")),
                              div(class = "mt-2", uiOutput(ns("bulk_ap_status_ui"))),
                              div(class = "bg-light border rounded p-2 mt-1",
                                  style = "max-height:220px; overflow-y:auto; white-space:pre-wrap; font-family:monospace; font-size:0.8rem;",
                                  verbatimTextOutput(ns("auto_pipeline_log"), placeholder = TRUE)))),
          accordion_panel(i18n$t("0. Mapping IDs (Optionnel)"), value = "panel_mapping",
                          icon = icon("arrows-rotate"), mod_bulk_mapping_ui(ns("mapping"))),
          accordion_panel(i18n$t("1. Pipeline Bulk — Contrôle qualité & filtrage"), value = "panel_filter",
                          icon = icon("filter"), mod_bulk_filter_ui(ns("filter"))),
          accordion_panel(i18n$t("2. Design & Contrastes"), value = "panel_de",
                          icon = icon("sliders"), mod_bulk_de_ui(ns("de"))),
          accordion_panel(i18n$t("3. Pathway Enrichment"), value = "panel_pathways",
                          icon = icon("dna"), mod_bulk_pathways_ui(ns("pathways"))),
          # Bulk V2 M3 : signatures cellulaires (Hallmark/PROGENy/DoRothEA/RDS local).
          # P2-ÉTAPE 2 : titres renumérotés selon les groupes de résultats
          # (4 · Signatures & profils, 5 · PCSF, 6 · Multi-jeux, 7 · Résumé) —
          # cf. .BULK_TAB_STEP_MAP ci-dessus.
          accordion_panel(i18n$t("4a. Signatures cellulaires"), value = "panel_signatures",
                          icon = icon("fingerprint"), mod_bulk_signatures_ui(ns("signatures"))),
          # Bulk V2 M4 : réseaux de co-expression WGCNA (safe-mode).
          # B3-C (round 5) : les trois panneaux GARDÉS du verrouillage
          # intelligent portent un badge 🔒 — concaténation UI APRÈS i18n$t()
          # (clé de traduction intacte, garde C7) ; la garde fonctionnelle
          # vit côté calcul (bulk_wgcna.R:169-176), présentation seule ici.
          # i18n (fix 2026-11-07, signalement opérateur) : paste0() coerce le
          # HTML du span i18n en texte brut -> htmltools l'échappe et le titre
          # affiche le markup littéral (mesuré live sur 3c/3d/3f). HTML() est
          # l'idiome du dépôt (mod_sc_velocity.R:68).
          # Sémantique visuelle (demande opérateur 2026-11-08) : le TEXTE du
          # titre est GRISÉ (look désactivé = « pas utilisable pour l'instant,
          # faites d'abord l'étape 1 / ayez les bonnes données ») ; le cadenas
          # 🔒 reste normal, HORS du span grisé.
          accordion_panel(HTML(paste0('<span style="color:#8a8f98">', i18n$t("4b. R\u00e9seau de co-expression (WGCNA)"), '</span>',
                                      ' 🔒')),
                          value = "panel_wgcna",
                          icon = icon("project-diagram"), mod_bulk_wgcna_ui(ns("wgcna"))),
          # Bulk V2 M5 : survie & associations cliniques (KM + Cox).
          accordion_panel(HTML(paste0('<span style="color:#8a8f98">', i18n$t("4c. Survie & association clinique"), '</span>',
                                      ' 🔒')),
                          value = "panel_survival",
                          icon = icon("heart-pulse"), mod_bulk_survival_ui(ns("survival"))),
          # STAT-S3 : clustering de profils d'expression (kmeans MVP, descriptif).
          accordion_panel(HTML(paste0('<span style="color:#8a8f98">', i18n$t("4d. Clustering de profils"), '</span>',
                                      ' 🔒')),
                          value = "panel_pattern",
                          icon = icon("chart-line"), mod_bulk_pattern_ui(ns("pattern"))),
          # NEW-1 : dose-réponse / time-course (drc, descriptif).
          accordion_panel(HTML(paste0('<span style="color:#8a8f98">', i18n$t("4e. Dose–réponse / série temporelle"), '</span>',
                                      ' 🔒')),
                          value = "panel_dose",
                          icon = icon("chart-area"), mod_bulk_dose_response_ui(ns("dose"))),
          # NEW-3 : réseau PCSF / interactome dérivé des voies Reactome
          # (heuristique, hors ligne ; N'EST PAS un PPI).
          # B1-D (O21, 2026-10-28) : le réseau remonte avant les livrables.
          # P2-ÉTAPE 2 : l'ORDRE de la sidebar suit les résultats — 5 · PCSF →
          # 6a/6b · Multi-jeux → 7 · Livrables (comme dans le navset de
          # résultats) ; values INTACTES.
          accordion_panel(HTML(paste0('<span style="color:#8a8f98">', i18n$t("5. Réseau PCSF (interactome)"), '</span>',
                                      ' 🔒')),
                          value = "panel_network",
                          icon = icon("share-nodes"), mod_bulk_network_ui(ns("network"))),
          # MD-1 : conteneur bulk_datasets — enregistrement/gestion des jeux
          # nommés (producteur "pipeline_save") ; la comparaison est MD-2.
          accordion_panel(i18n$t("6a. Multi-jeux — Datasets enregistr\u00e9s"), value = "panel_datasets",
                          icon = icon("layer-group"), mod_bulk_datasets_ui(ns("datasets"))),
          # NEW-2 : fusion de jeux enregistrés (gènes communs + ComBat-seq
          # optionnel, produit chargé comme jeu actif).
          accordion_panel(i18n$t("6b. Multi-jeux — Fusion de jeux"), value = "panel_merge",
                          icon = icon("object-group"), mod_bulk_merge_ui(ns("merge"))),
          # MD-2 : comparaison multi-jeux (contrôles déplacés dans la sidebar principale).
          accordion_panel(i18n$t("6c. Multi-jeux \u2014 Comparaison multi-jeux"), value = "panel_multi_compare",
                          icon = icon("code-compare"), mod_bulk_multi_controls_ui(ns("multi"))),
          # LOT 3A (V1.x UX): deliverables come after the analysis steps
          # (B1-D : report + reproducible R script already live together in
          # mod_bulk_report.R — renamed only).
          accordion_panel(i18n$t("7. Livrables — Rapport & Script R"), value = "panel_report",
                          icon = icon("file-export"), mod_bulk_report_ui(ns("report")))
        ),
        # P1-ÉTAPE 3 : style réactif du mode d'affichage (cf. serveur) —
        # renderUI survit aux reconnect client.
        uiOutput(ns("wf_mode_style"))
      ),
      navset_card_underline(
        id = ns("main_tabs"), title = NULL,
        # B2-D (round 5) : sélecteur persistant du contraste actif — la barre
        # sticky se monte EN TÊTE des onglets de visualisation DE (slot header
        # du navset). Miroir bidirectionnel de `active_contrast_view` (sidebar
        # Étape 2, source de vérité) — synchro dans mod_bulk_de_run.R.
        # FIX UX (2026-11-29, « panel way thinner ») : la barre de sync
        # (`bulk_step_sync_bar`) est SUPPRIMÉE du header — elle dupliquait le
        # libellé de l'étape déjà affiché par le fil d'Ariane juste au-dessus.
        # Sa fonction (ouvrir le panneau sidebar correspondant) vit désormais
        # dans le bouton icône du fil d'Ariane (input `sync_sidebar_step`,
        # observateur inchangé). Header ≈ 215 px → ≈ 85 px.
        header = bslib::card_body(
          fill = FALSE,
          class = "p-0 m-0",
          style = "overflow:visible;flex:0 0 auto;margin-top:0;margin-bottom:0;",
          mod_bulk_de_contrast_bar_ui(ns("de")),
          uiOutput(ns("active_step_breadcrumb_ui")),
          uiOutput(ns("bulk_signatures_guard_ui"))
        ),
        # Chantier 4 (PROPOSAL_UIUX_HARMONIZATION 2026-11-06) : 20 onglets à
        # plat sur 3-4 rangées → gabarit Spatial généralisé, ≤9 items de
        # 1er niveau numérotés par étape. Les groupes sont des `nav_menu()` —
        # PANNEAUX ET `value` INCHANGÉS : l'input `bulk-main_tabs`, la liste
        # figée `TS_DRIVE_BULK_TABS` (drive_allowlist.R) et `nav_select` du
        # watcher (drive_watcher.R:2563) continuent de viser les mêmes
        # valeurs — zéro changement serveur/drive. Effet mesuré attendu :
        # barre ≈ 1 rangée (le header replié à 457px qui écrasait le
        # tab-content à 53px — R-3bis-ter — disparaît structurellement).
        nav_menu(HTML(paste("1 \u00b7", i18n$t("QC"))),
          nav_panel("PCA",             value = "tab_pca",         mod_bulk_filter_pca_ui(ns("filter"))),
          nav_panel(i18n$t("QC \u00c9chantillons"), value = "tab_qc",  mod_bulk_filter_qc_ui(ns("filter"))),
          nav_panel(i18n$t("QC Batch"), value = "tab_batch_qc", mod_bulk_filter_batch_ui(ns("filter")))
        ),
        nav_menu(HTML(paste("2 \u00b7", i18n$t("Analyse diff\u00e9rentielle"))),
          nav_panel("Volcano Plot",    value = "tab_volcano",     mod_bulk_de_volcano_ui(ns("de"))),
          nav_panel("MA-Plot",         value = "tab_ma",          mod_bulk_de_ma_ui(ns("de"))),
          nav_panel(i18n$t("Diagnostics DE"), value = "tab_de_diag", mod_bulk_de_diag_ui(ns("de"))),
          nav_panel("Heatmap",         value = "tab_heatmap",     mod_bulk_de_heatmap_ui(ns("de"))),
          nav_panel(i18n$t("Table DE"), value = "tab_table",      mod_bulk_de_table_ui(ns("de"))),
          nav_panel(i18n$t("R\u00e9sum\u00e9 Up/Down"), value = "tab_updown", mod_bulk_de_summary_ui(ns("de"))),
          nav_panel(i18n$t("DTU (Isoformes)"), value = "tab_dtu", mod_bulk_de_dtu_ui(ns("de")))
        ),
        nav_menu(HTML(paste("3 \u00b7", i18n$t("Enrichissement"))),
          nav_panel(i18n$t("Multi-m\u00e9thodes"), value = "tab_multimethod", mod_bulk_de_multimethod_ui(ns("de"))),
          nav_panel("Venn / UpSet",    value = "tab_venn",        mod_bulk_de_venn_ui(ns("de"))),
          nav_panel("Pathway",         value = "tab_pathway",     mod_bulk_pathways_output_ui(ns("pathways")))
        ),
        nav_menu(HTML(paste("4 \u00b7", i18n$t("Signatures & profils"))),
          # Bulk V2 M3 : signatures cellulaires.
          nav_panel(i18n$t("Signatures cellulaires"), value = "tab_signatures",
                    mod_bulk_signatures_output_ui(ns("signatures"))),
          # Bulk V2 M4 : WGCNA.
          nav_panel("WGCNA", value = "tab_wgcna", mod_bulk_wgcna_output_ui(ns("wgcna"))),
          # STAT-S3 : clustering de profils (descriptif).
          nav_panel(i18n$t("Clustering de profils"), value = "tab_pattern",
                    mod_bulk_pattern_output_ui(ns("pattern"))),
          # NEW-1 : dose-réponse (descriptif).
          nav_panel(i18n$t("Dose–réponse"), value = "tab_dose",
                    mod_bulk_dose_response_output_ui(ns("dose"))),
          # Bulk V2 M5 : survie.
          nav_panel(i18n$t("Survie"), value = "tab_survival",
                    mod_bulk_survival_output_ui(ns("survival")))
        ),
        # NEW-3 : sous-réseau PCSF (heuristique ; réseau DÉRIVÉ DES VOIES, pas
        # un PPI — la mise en garde est portée par l'UI du module).
        nav_panel(HTML(paste("5 \u00b7", i18n$t("R\u00e9seau PCSF"))), value = "tab_bulk_network",
                  mod_bulk_network_output_ui(ns("network"))),
        nav_menu(HTML(paste("6 \u00b7", i18n$t("Multi-jeux"))),
          # MD-2 : comparaison multi-jeux (consomme global_data$bulk_datasets,
          # n'écrit que global_data$bulk_multi_comparison).
          nav_panel(i18n$t("Comparaison multi-jeux"), value = "tab_bulk_multi",
                    mod_bulk_multi_output_ui(ns("multi"))),
          # NEW-2 : fusion de jeux (consomme global_data$bulk_datasets,
          # n'écrit que global_data$bulk_obj — comportement d'un import).
          nav_panel(i18n$t("Fusion de jeux"), value = "tab_bulk_merge",
                    mod_bulk_merge_output_ui(ns("merge")))
        ),
        # LOT 3A (V1.x UX): compact pipeline summary — reads EXISTING shared_rv
        # fields only (no new computation, no new QC).
        nav_panel(HTML(paste("7 \u00b7", i18n$t("R\u00e9sum\u00e9"))), value = "tab_resume",
                  card(card_header(i18n$t("Résumé Pipeline Bulk")),
                       uiOutput(ns("bulk_resume_panel"))))
      )
    )
}

mod_bulk_server <- function(id, global_data) {
  moduleServer(id, function(input, output, session) {

    # Session-scoped translation proxy (Phase-2 pattern).
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    shared_rv <- create_bulk_shared_state()

    # Pont global_data (2026-11-02, décision coordination jalon M4 BIOSTAT) :
    # consommateur lecture-seule : mod_biostat_tree_server (app.R) — I1 : le
    # module assistant n'écrit JAMAIS dans ce handle (patron
    # global_data$biostat_decision, M3).
    global_data$bulk_shared_rv <- shared_rv

    # ── Invalidation des résultats quand le JEU DE DONNÉES est remplacé ──────
    # (parité SC, audit 2026-09-27 §1.5 — handoff §4 : sans purge, un jeu B
    # héritait des contrastes/voies/mapping du jeu A). L'epoch n'est
    # incrémentée QUE par les remplacements de dataset (imports
    # mod_import_bulk.R, GEO mod_geo.R, fusion mod_bulk_merge.R, activation
    # d'un dataset enregistré) — les re-commits de même lignée (filtrage,
    # ComBat, signatures, WGCNA, survie) ne purgent PAS, sinon chaque étape
    # effacerait les résultats qu'elle vient de calculer.
    observeEvent(global_data$bulk_obj_epoch, {
      bulk_purge_shared_results(shared_rv)
      .activate_bulk_step("panel_filter")
    }, ignoreInit = TRUE)

    observeEvent(global_data$language, {
      updateCheckboxInput(session, "bulk_data_aware_tabs",
                          label = .tr("Masquer les onglets non applicables aux données"))
    }, ignoreInit = TRUE)

    # ── A-BE-04 (exploreDE): data-aware dynamic Bulk tab visibility ─────────
    bulk_tab_vis_rv <- reactive({
      if (!exists("ts_bulk_tab_visibility", mode = "function")) return(NULL)
      ts_bulk_tab_visibility(
        bulk_obj = global_data$bulk_obj,
        shared_rv = list(
          batch_qc_res = shared_rv$batch_qc_res,
          dtu_results  = shared_rv$dtu_results,
          wgcna_res    = shared_rv$wgcna_res,
          survival_res = shared_rv$survival_res,
          pattern_res  = shared_rv$pattern_res,
          dose_res     = shared_rv$dose_res,
          multi_res    = shared_rv$multi_res
        ),
        bulk_datasets = global_data$bulk_datasets
      )
    })

    observe({
      vis <- bulk_tab_vis_rv()
      req(is.list(vis), is.data.frame(vis$table))
      if (!requireNamespace("bslib", quietly = TRUE)) return()
      enabled <- isTRUE(input$bulk_data_aware_tabs %||% TRUE)
      tbl <- vis$table
      if (!enabled || !isTRUE(vis$dataset_loaded)) {
        for (tb in tbl$tab) {
          try(bslib::nav_show(id = "main_tabs", target = tb, select = FALSE, session = session), silent = TRUE)
        }
        return()
      }
      cur_tab <- isolate(input$main_tabs)
      if (!is.null(cur_tab) && cur_tab %in% vis$hidden_tabs) {
        try(bslib::nav_select(id = "main_tabs", selected = "tab_pca", session = session), silent = TRUE)
      }
      for (i in seq_len(nrow(tbl))) {
        tb <- tbl$tab[i]
        if (isTRUE(tbl$visible[i])) {
          try(bslib::nav_show(id = "main_tabs", target = tb, select = FALSE, session = session), silent = TRUE)
        } else {
          try(bslib::nav_hide(id = "main_tabs", target = tb, session = session), silent = TRUE)
        }
      }
    })

    output$bulk_tab_visibility_badge_ui <- renderUI({
      global_data$language
      vis <- bulk_tab_vis_rv()
      if (is.null(vis) || !isTRUE(vis$dataset_loaded) || !isTRUE(input$bulk_data_aware_tabs %||% TRUE)) {
        return(NULL)
      }
      n_hid <- vis$n_hidden
      if (is.null(n_hid) || n_hid <= 0L) return(NULL)
      hid_df <- vis$table[!vis$table$visible, , drop = FALSE]
      tip_txt <- paste(sprintf("%s (%s)", hid_df$tab, hid_df$reason), collapse = " | ")
      lbl <- if (n_hid == 1L) .tr("onglet masqué (données)") else .tr("onglets masqués (données)")
      tags$span(
        class = "badge bg-light text-muted border",
        style = "font-size:0.68rem;cursor:help;",
        title = tip_txt,
        sprintf("%d %s", n_hid, lbl)
      )
    })

    auto_log_rv <- reactiveVal("")
    bulk_ap_status_rv <- reactiveVal("idle")
    output$bulk_ap_status_ui <- renderUI({
      global_data$language
      switch(bulk_ap_status_rv(),
        "idle"    = tags$span(class = "text-muted small", .tr("En attente.")),
        "running" = tags$span(class = "text-info small", .tr("\u23f3 Pipeline en cours... (voir le journal ci-dessous)")),
        "done"    = tags$span(class = "text-success small", .tr("\u2705 Pipeline termine.")),
        "error"   = tags$span(class = "text-danger small", .tr("\u274c Erreur \u2014 voir le journal ci-dessous.")),
        tags$span(class = "text-muted small", .tr("En attente."))
      )
    })
    # Lane 2 (2026-11-14, §H.0) : le log sidebar est le VECTEUR EXACT du crash
    # NUL (19:06:57, « embedded nul in string ») — démaillage au rendu, après
    # la défense .tr() (global.R .strip_i18n_html), au cas où un message non-
    # i18n (sprintf/conditionMessage) porterait aussi des NULs.
    output$auto_pipeline_log <- renderText({
      global_data$language
      txt <- .ts_nul_free_text(auto_log_rv())
      if (!nzchar(txt)) return(.tr("En attente..."))
      txt
    })

    observeEvent(shared_rv$active_tab, {
      req(shared_rv$active_tab)
      nav_select(id = "main_tabs", selected = shared_rv$active_tab, session = session)
    })

    # R-3bis (fix 2026-11-06) : miroir de l'onglet actif du navset — consommé
    # par les renders des panneaux de résultats pour se RE-EXÉCUTER au moment
    # où leur onglet devient VISIBLE. Mesuré en app minimale (Shiny 1.14 +
    # DT 0.34 + bslib) : une DT invalidée PENDANT que son panneau est caché
    # ne livre JAMAIS son payload ensuite (même avec suspendWhenHidden=FALSE) ;
    # une invalidation pendant VISIBLE la débloque. C'est le clan
    # « DT jamais rendue » (Up/Down table, tables multi/venn…).
    .step_results <- c(
      panel_filter     = "tab_pca",
      panel_de         = "tab_volcano",
      panel_pathways   = "tab_pathway",
      panel_signatures = "tab_signatures",
      panel_wgcna      = "tab_wgcna",
      panel_survival   = "tab_survival",
      panel_pattern    = "tab_pattern",
      panel_dose       = "tab_dose",
      panel_network    = "tab_bulk_network",
      panel_datasets      = "tab_bulk_multi",
      panel_merge         = "tab_bulk_merge",
      panel_multi_compare = "tab_bulk_multi",
      panel_report        = "tab_resume"
    )
    .step_labels <- c(
      panel_filter     = "1. Pipeline Bulk — Contrôle qualité & filtrage",
      panel_de         = "2. Design & Contrastes",
      panel_pathways   = "3. Pathway Enrichment",
      panel_signatures = "4a. Signatures cellulaires",
      panel_wgcna      = "4b. Réseau de co-expression (WGCNA)",
      panel_survival   = "4c. Survie & association clinique",
      panel_pattern    = "4d. Clustering de profils",
      panel_dose       = "4e. Dose–réponse / série temporelle",
      panel_network    = "5. Réseau PCSF (interactome)",
      panel_datasets      = "6a. Multi-jeux — Datasets enregistrés",
      panel_merge         = "6b. Multi-jeux — Fusion de jeux",
      panel_multi_compare = "6c. Multi-jeux — Comparaison multi-jeux",
      panel_report        = "7. Livrables — Rapport & Script R"
    )
    .step_order <- names(.step_results)
    current_step_rv <- reactiveVal("panel_filter")

    .activate_bulk_step <- function(panel, sync_accordion = TRUE, sync_results = TRUE) {
      if (is.null(panel) || !panel %in% .step_order) return(invisible(NULL))
      current_step_rv(panel)
      .ts_wf_last_panel(panel)
      sel <- .step_results[[panel]]
      if (isTRUE(sync_results) && !is.null(sel) && !identical(isolate(input$main_tabs), sel)) {
        shared_rv$active_tab <- sel
        try(nav_select(id = "main_tabs", selected = sel, session = session), silent = TRUE)
      }
      if (isTRUE(sync_accordion)) {
        try(bslib::accordion_panel_open(id = "acc_bulk", values = panel, session = session), silent = TRUE)
      }
      invisible(NULL)
    }

    observeEvent(input$main_tabs, {
      if (identical(input$main_tabs, shared_rv$main_tabs_current)) return(invisible(NULL))
      shared_rv$main_tabs_current <- input$main_tabs
      meta <- .bulk_tab_step_meta(input$main_tabs)
      if (!is.null(meta) && meta$panel %in% .step_order) {
        current_step_rv(meta$panel)
        .ts_wf_last_panel(meta$panel)
      }
      # P1-ÉTAPE 3 (proposal 2026-11-15) : en mode SPÉCIALISÉ, l'onglet de
      # résultats ouvre son étape dans la sidebar (miroir de la synchro
      # bidirectionnelle spatiale) — la visibilité ne laisse voir QUE cette
      # étape. En COMPLET, comportement historique (aucune ouverture forcée).
      if (identical(global_data$workflow_display_mode %||% "specialise", "specialise")) {
        if (!is.null(meta)) {
          try(bslib::accordion_panel_open(id = "acc_bulk", values = meta$panel,
                                          session = session), silent = TRUE)
        }
      }
    }, ignoreNULL = TRUE)

    # P1-ÉTAPE 3 : visibilité du workflow { Spécialisé | Complet } — STYLE
    # CSS RÉACTIF (renderUI, re-envoyé à chaque connexion client — les
    # messages shinyjs envoyés avant connect sont perdus, MEASURÉ boot33)
    # masquant les .accordion-item portant data-value != étape ouverte ;
    # AUCUN id/value changé (garde drive). Une étape est TOUJOURS visible :
    # si toutes sont refermées, la dernière connue est rouverte.
    .ts_wf_last_panel <- shiny::reactiveVal("panel_filter")
    observeEvent(input$acc_bulk, {
      panels <- input$acc_bulk
      if (!is.null(panels) && length(panels) > 0) {
        p <- utils::tail(panels, 1)
        if (length(p) == 1L && !is.na(p) && nzchar(p)) {
          if (p %in% .step_order) {
            .ts_wf_last_panel(p)
            current_step_rv(p)
          }
        }
      } else if (identical(global_data$workflow_display_mode %||% "specialise", "specialise")) {
        # P1-FLICKER parity : open() (idempotent) au lieu de set() (toggle).
        try(bslib::accordion_panel_open(id = "acc_bulk", values = .ts_wf_last_panel(),
                                        session = session), silent = TRUE)
      }
      invisible(NULL)
    }, ignoreNULL = FALSE)
    # ⚠️ mod_bulk_server n'a PAS de `ns <- session$ns` (les appels inline
    # utilisent session$ns(...)) — utiliser session$ns ICI (MEASURÉ boot33e :
    # « could not find function "ns" » sinon).
    output$wf_mode_style <- renderUI({
      global_data$wf_mode_version  # re-rendu À CHAQUE émission client du radio (MEASURÉ boot33)
      mode <- global_data$workflow_display_mode %||% "specialise"
      if (identical(mode, "complet")) return(NULL)
      open <- .ts_wf_last_panel()
      tags$style(HTML(.bulk_wf_mode_css(session$ns("acc_bulk"), open)))
    })
    # P1-ÉTAPE 3 (MEASURÉ boot34c) : sortie de suspension (cf. mod_spatial.R).
    outputOptions(output, "wf_mode_style", suspendWhenHidden = FALSE)

    output$bulk_import_hint_ui <- renderUI({
      global_data$language
      if (!is.null(global_data$bulk_obj)) return(NULL)
      div(class = "alert alert-info", style = "font-size:0.8rem;padding:5px;margin-bottom:4px;",
          bsicons::bs_icon("info-circle"),
          " ", .tr("Importez d'abord vos donn\u00e9es dans l'onglet 'Import Donn\u00e9es > RNA Bulk'."))
    })

    # FIX UX (2026-11-29, « panel way thinner ») : l'ancienne barre de sync
    # dédiée (renderUI `bulk_step_sync_bar`) est supprimée — elle doublait le
    # libellé d'étape déjà présent dans le fil d'Ariane. La fonction de sync
    # (input `sync_sidebar_step` → ouverture du panneau sidebar) est portée
    # par le bouton icône du fil d'Ariane ci-dessous ; l'observateur est
    # INCHANGÉ.

    observeEvent(input$sync_sidebar_step, {
      meta <- .bulk_tab_step_meta(input$main_tabs)
      if (!is.null(meta)) {
        if (meta$panel %in% .step_order) {
          current_step_rv(meta$panel)
          .ts_wf_last_panel(meta$panel)
        }
        if (requireNamespace("bslib", quietly = TRUE)) {
          try(bslib::accordion_panel_open(id = "acc_bulk", values = meta$panel, session = session),
              silent = TRUE)
        }
      }
    }, ignoreInit = TRUE)

    output$active_step_breadcrumb_ui <- renderUI({
      global_data$language
      cur <- current_step_rv()
      idx <- match(cur, .step_order)
      if (is.na(idx)) idx <- 1L
      step_key <- .step_order[idx]
      lbl <- .tr(.step_labels[[step_key]])
      div(
        class = "ts-bulk-step-bar",
        div(
          class = "d-flex align-items-center gap-2 text-truncate",
          span(class = "small text-muted", .tr("Bulk RNA")),
          span(class = "small fw-semibold text-truncate", lbl)
        ),
        div(
          class = "d-flex align-items-center gap-1 flex-shrink-0",
          actionLink(session$ns("sync_sidebar_step"),
                     label = span(class = "small", .tr("Panneau")),
                     icon = icon("sliders"),
                     title = .tr("Ouvrir cette \u00e9tape dans la barre lat\u00e9rale"),
                     class = "btn btn-sm btn-outline-secondary py-0 px-2 text-body"),
          actionButton(session$ns("btn_prev_step"), NULL, icon = icon("chevron-left"),
                       class = paste("btn-sm btn-outline-secondary py-0 px-2",
                                     if (idx <= 1L) "disabled")),
          span(class = "text-muted small px-1", sprintf("%d / %d", idx, length(.step_order))),
          actionButton(session$ns("btn_next_step"), NULL, icon = icon("chevron-right"),
                       class = paste("btn-sm btn-outline-secondary py-0 px-2",
                                     if (idx >= length(.step_order)) "disabled"))
        )
      )
    })

    observeEvent(input$btn_prev_step, {
      idx <- match(isolate(current_step_rv()), .step_order)
      if (!is.na(idx) && idx > 1L) .activate_bulk_step(.step_order[idx - 1L])
    }, ignoreInit = TRUE)

    observeEvent(input$btn_next_step, {
      idx <- match(isolate(current_step_rv()), .step_order)
      if (!is.na(idx) && idx < length(.step_order)) .activate_bulk_step(.step_order[idx + 1L])
    }, ignoreInit = TRUE)

    output$bulk_signatures_guard_ui <- renderUI({
      global_data$language
      tab <- input$main_tabs
      if (is.null(tab) || !(tab %in% c("tab_signatures", "tab_wgcna", "tab_pattern",
                                       "tab_dose", "tab_survival"))) {
        return(NULL)
      }
      st <- .bulk_signatures_ready(shared_rv)
      if (isTRUE(st$ready)) return(NULL)
      msgs <- c(
        if (!st$has_vst) .tr("Lancez d'abord l'étape 1 (Filtrage & VST)."),
        if (!st$has_contrast) .tr("⚠️ Lancez d'abord l'étape 2 (Analyse Différentielle).")
      )
      div(
        class = "alert alert-warning d-flex align-items-center gap-2 mx-3 mt-2 mb-1 py-2 small",
        role = "alert",
        span("\U0001f512"),
        span(paste(msgs, collapse = " "))
      )
    })

    # ── Compact pipeline progress ribbon (sticky head, Part B) ─────────────
    output$bulk_progress_ribbon_ui <- renderUI({
      global_data$language
      items <- .bulk_pipeline_progress_items(list(
        mapping_applied = shared_rv$mapping_applied,
        filtered_counts = shared_rv$filtered_counts,
        contrasts       = shared_rv$contrasts,
        pathway_results = shared_rv$pathway_results,
        vst_mat         = shared_rv$vst_mat
      ))
      div(
        class = "ts-bulk-progress-ribbon",
        style = paste0(
          "display:flex;align-items:center;justify-content:space-between;gap:2px;",
          "font-size:0.7rem;line-height:1.2;background:#f8f9fa;",
          "border:1px solid #e3e6e8;border-radius:6px;padding:3px 5px;margin-top:4px;",
          "flex-wrap:wrap;"
        ),
        lapply(items, function(it) {
          tip_lbl <- if (isTRUE(it$i18n_key)) .tr(it$label) else it$label
          short_lbl <- if (isTRUE(it$i18n_key)) .tr(it$short) else it$short
          tags$span(
            class = "ts-bulk-progress-step",
            `data-step` = it$code,
            `data-done` = if (isTRUE(it$done)) "true" else "false",
            `data-locked` = if (isTRUE(it$locked)) "true" else "false",
            title = paste0(tip_lbl, " : ", it$symbol),
            style = "padding:1px 2px;cursor:default;",
            it$symbol, " ", short_lbl
          )
        })
      )
    })

    # Pipeline status bar — language-aware.
    output$pipeline_status_bar <- renderUI({
      global_data$language
      s0 <- if (isTRUE(shared_rv$mapping_applied))   "\u2705" else "\u26aa"
      s1 <- if (!is.null(shared_rv$filtered_counts)) "\u2705" else "\u26aa"
      s2 <- if (length(shared_rv$contrasts) > 0)     "\u2705"
            else if (is.null(shared_rv$filtered_counts)) "\U0001f512" else "\u26aa"
      s3 <- if (!is.null(shared_rv$pathway_results)) "\u2705"
            else if (length(shared_rv$contrasts) == 0) "\U0001f512" else "\u26aa"
      s4 <- if (!is.null(shared_rv$vst_mat)) "\u26aa" else "\U0001f512"
      div(style="display:flex;justify-content:space-around;font-size:0.72em;background:#f8f9fa;border:1px solid #e3e6e8;border-radius:6px;padding:4px 2px;margin-bottom:8px;",
          tags$span(style="padding:2px 4px;", s0, " ", .tr("Map")),
          tags$span(style="padding:2px 4px;", s1, " ", .tr("Filtre")),
          tags$span(style="padding:2px 4px;", s2, " ", .tr("DE")),
          tags$span(style="padding:2px 4px;", s3, " ", .tr("Pathway")),
          tags$span(style="padding:2px 4px;", s4, " ", .tr("Rapport")))
    })

    # ── LOT 3A (V1.x UX): compact pipeline summary (right navset). ───────────
    # Reads EXISTING shared_rv fields only — zero new computation.
    output$bulk_resume_panel <- renderUI({
      global_data$language  # re-render on language switch
      obj    <- global_data$bulk_obj
      counts <- shared_rv$counts_mapped %||% obj$counts
      status <- if (!is.null(shared_rv$pathway_results)) paste("\u2705", .tr("Complet"))
                else if (length(shared_rv$contrasts) > 0) paste("\U0001F7E1", .tr("Partiel (DE pr\u00eat, Pathways en attente)"))
                else if (!is.null(shared_rv$filtered_counts)) paste("\U0001F7E1", .tr("Partiel (Filtrage/VST pr\u00eat)"))
                else paste("\u26aa", .tr("En attente"))
      row <- function(label, value) tags$tr(tags$td(strong(label)), tags$td(value))
      # B1-E (round 5, §2.3) : trois lectures de PLUS, toutes dans des champs
      # DÉJÀ calculés — le contrat affiché ci-dessus reste vrai mot pour mot :
      #  • WGCNA — power choisi + nb de modules (champs écrits par
      #    mod_bulk_wgcna.R ~L273 / ~L327, jamais recalculés ici) ;
      #  • Signatures — banque ($resource), méthode ($method) et nrow($scores)
      #    = sets scorés (record écrit par .bulk_signatures_store,
      #    mod_bulk_signatures.R) ;
      #  • contrastes — n_up/n_down ne sont PAS portés par shared_rv$contrasts :
      #    la mini-matrice réutilise la source unique EXISTANTE
      #    summarize_contrasts_updown() (bulk_helpers.R, déjà consommée par
      #    l'onglet Résumé Up/Down et le rapport) sur les champs existants
      #    (contrasts, seuils lfc/padj, active_contrast). Aucun nouveau bloc
      #    réactif, aucun champ écrit, aucune computation stockée.
      wgcna_pw <- shared_rv$wgcna_power
      wgcna_md <- shared_rv$wgcna_modules
      wgcna_txt <- if (is.null(wgcna_pw) && is.null(wgcna_md)) "⚪" else
        paste(c(
          if (!is.null(wgcna_pw)) paste0("✅ power ", format(wgcna_pw$chosen$power),
                                         " (R2 ", round(wgcna_pw$chosen$r2, 2), ")"),
          if (!is.null(wgcna_md)) paste0(wgcna_md$n_modules, " modules")),
          collapse = " · ")
      sig_rec <- shared_rv$signature_scores
      sig_txt <- if (is.null(sig_rec)) "⚪"
        else paste0("✅ ", sig_rec$resource %||% "?", " (", sig_rec$method %||% "?",
                    ") · ", nrow(sig_rec$scores), " sets")
      dedup_c <- .bulk_dedup_reverse_contrasts(shared_rv$contrasts, shared_rv$active_contrast)
      cons <- if (length(dedup_c) > 0)
        summarize_contrasts_updown(dedup_c,
                                   lfc_thresh      = shared_rv$lfc_thresh,
                                   padj_thresh     = shared_rv$padj_thresh,
                                   active_contrast = shared_rv$active_contrast)
      else NULL
      tbl <- tags$table(class = "table table-sm table-striped m-3",
        row(.tr("Statut pipeline"), status),
        row(.tr("Échantillons"), if (!is.null(obj)) as.character(ncol(counts)) else .tr("aucun")),
        row(.tr("Mapping IDs appliqué"),
            if (isTRUE(shared_rv$mapping_applied)) paste("✅", shared_rv$mapping_summary %||% "") else "⚪"),
        row(.tr("Gènes après filtrage"),
            if (!is.null(shared_rv$filtered_counts)) format(nrow(shared_rv$filtered_counts), big.mark = ",") else .tr("aucun")),
        row(.tr("Normalisation (VST)"),
            if (!is.null(shared_rv$vst_mat)) "✅ VST" else "⚪"),
        row(.tr("Contraste actif"),
            if (!is.null(shared_rv$active_contrast))
              paste0(shared_rv$active_contrast, " (", length(dedup_c), ")")
            else .tr("aucun")),
        row(.tr("Seuils (|Log2FC| / P-adj)"),
            paste0(shared_rv$lfc_thresh, " / ", shared_rv$padj_thresh)),
        row(.tr("Pathway Enrichment"),
            if (!is.null(shared_rv$pathway_results))
              paste0(nrow(shared_rv$pathway_results), " (", shared_rv$pathway_mode %||% "ora", ")")
            else .tr("aucun")),
        # B1-E : deux lignes supplémentaires, lues depuis les champs
        # WGCNA / Signatures déjà calculés (⚪ tant que l'étape correspondante
        # n'a pas tourné — aucune valeur inventée).
        row(.tr("WGCNA (power / modules)"), wgcna_txt),
        row(.tr("Signatures cellulaires"), sig_txt))
      # Mini-matrice des contrastes pairwise calculés (B1-E) — le contraste
      # actif est marqué d'un ▶ ; sans contraste calculé, la section est
      # omise (honnêteté d'affichage : aucune ligne inventée).
      if (is.null(cons)) tbl else tagList(
        tbl,
        tags$h6(class = "m-3 mb-1", .tr("Contrastes calculés:")),
        tags$table(class = "table table-sm table-bordered m-3",
          tags$thead(tags$tr(
            tags$th(.tr("Contraste")), tags$th(.tr("Testés")),
            tags$th("Up"), tags$th("Down"))),
          tags$tbody(lapply(seq_len(nrow(cons)), function(i) tags$tr(
            tags$td(if (isTRUE(cons$actif[i])) paste0("▶ ", cons$Contraste[i])
                    else cons$Contraste[i]),
            tags$td(format(cons$n_testes[i])),
            tags$td(format(cons$n_up[i]),   style = "color:#b02a37;font-weight:600;"),
            tags$td(format(cons$n_down[i]), style = "color:#0d6efd;font-weight:600;")
          ))))
      )
    })

    bulk_ap_panel_open <- reactiveVal(TRUE)

    # ── Auto-pipeline inline panel (matches Spatial) ─────────────────────
    observeEvent(input$btn_auto_pipeline, {
      bulk_ap_panel_open(!isTRUE(bulk_ap_panel_open()))
    })

    observeEvent(input$ap_cancel, {
      bulk_ap_panel_open(FALSE)
    }, ignoreInit = TRUE)

    output$bulk_ap_inline_ui <- renderUI({
      global_data$language
      if (!isTRUE(bulk_ap_panel_open())) return(NULL)
      ns_m   <- session$ns
      has_bulk <- !is.null(global_data$bulk_obj)
      cat_cols <- if (has_bulk) {
        meta <- global_data$bulk_obj$metadata
        cc <- names(meta)[sapply(meta, function(x) is.character(x) || is.factor(x))]
        if (!length(cc)) cc <- names(meta)
        cc
      } else {
        character(0)
      }

      div(
        class = "pt-1 pb-1 small",
        style = "overflow-x: hidden;",
        if (!has_bulk) {
          div(class = "alert alert-info py-1 px-2 mb-2", style = "font-size:0.78rem;",
              icon("info-circle"), " ",
              .tr("Importez d'abord vos donn\u00e9es dans l'onglet 'Import Donn\u00e9es > RNA Bulk'."))
        },
        fluidRow(
          column(12,
            h6(.tr("0. Mapping IDs (auto)"), style="font-weight:bold;"),
            checkboxInput(ns_m("ap_map_ids"),
                          .tr("D\u00e9tecter + convertir Ensembl/Entrez/Affy \u2192 Symbol"), value = TRUE),
            selectInput(ns_m("ap_map_organism"), .tr("Organisme (mapping)"),
                        stats::setNames(c("human","mouse"), c(.tr("Humain"), .tr("Souris")))),
            helpText(style="font-size:0.78em;",
                     .tr("Ignor\u00e9 automatiquement si vos identifiants sont d\u00e9j\u00e0 des symboles."))
          )
        ),
        hr(class = "my-2"),
        fluidRow(
          column(12,
            h6(.tr("1. Filtrage"), style="font-weight:bold;"),
            fluidRow(
              column(6, numericInput(ns_m("ap_min_count"),   .tr("Counts min / g\u00e8ne"), 10, min=0)),
              column(6, numericInput(ns_m("ap_min_samples"), .tr("Nb \u00e9chantillons min"), 1, min=1))
            )
          )
        ),
        hr(class = "my-2"),
        fluidRow(
          column(12,
            h6(.tr("2. DE"), style="font-weight:bold;"),
            selectInput(ns_m("ap_condition"), .tr("Colonne condition"), choices = cat_cols),
            checkboxInput(ns_m("ap_pairwise"),
                          .tr("Calculer TOUTES les paires (pairwise) si > 2 groupes"), value = FALSE),
            helpText(style="font-size:0.78em;",
                     .tr("Sinon, seuls les 2 groupes les plus repr\u00e9sent\u00e9s sont compar\u00e9s.")),
            selectInput(ns_m("ap_engine"), .tr("Moteur"),
                        choices = c("DESeq2"="deseq2","edgeR"="edger","limma-voom"="limma",
                                    "PolySTest MNAR/MAR (NAs)"="mnar",
                                    "Generic Omics (limma / Welch)"="generic_omics"),
                        selected = if (identical(global_data$bulk_obj$data_type, "generic_omics")) {
                          if (anyNA(global_data$bulk_obj$counts)) "mnar" else "generic_omics"
                        } else "deseq2"),
            uiOutput(ns_m("ap_no_rep_ui")),
            uiOutput(ns_m("ap_mono_cond_ui")),
            numericInput(ns_m("ap_lfc"),  .tr("|Log2FC| seuil"), 1,    min=0, step=0.1),
            numericInput(ns_m("ap_padj"), .tr("P-adj seuil"),    0.05, min=0, max=1, step=0.01)
          )
        ),
        fluidRow(
          column(12,
            h6(.tr("Options suppl\u00e9mentaires"), style="font-weight:bold;"),
            checkboxInput(ns_m("ap_multimethod"),
                          .tr("Multi-m\u00e9thodes (DESeq2 + edgeR + limma) apr\u00e8s contraste principal (ignor\u00e9 si pairwise)"),
                          value = FALSE),
            checkboxInput(ns_m("ap_run_pathway"), .tr("Pathway Enrichment apr\u00e8s DE"), value = FALSE),
            conditionalPanel(
              condition = sprintf("input['%s'] == true", ns_m("ap_run_pathway")),
              radioButtons(ns_m("ap_pathway_mode"), .tr("M\u00e9thode"),
                           stats::setNames(c("ora","gsea"),
                             c(.tr("ORA \u2014 g\u00e8nes significatifs (seuil)"),
                               .tr("GSEA \u2014 tous les g\u00e8nes class\u00e9s (sans seuil)"))),
                           selected = "ora"),
              fluidRow(
                column(6, selectInput(ns_m("ap_pathway_db"), .tr("Base"),
                           c("GO BP"="GOBP","KEGG"="KEGG","Reactome"="Reactome"))),
                column(6, selectInput(ns_m("ap_pathway_org"), .tr("Organisme"),
                           stats::setNames(c("human","mouse"), c(.tr("Humain"), .tr("Souris")))))
              )
            ),
            # B1-F (§2.4, round 5) : élargissement OPT-IN du pipeline — tout
            # reste DÉCOCHÉ par défaut (jamais d'élargissement silencieux).
            # L'itération multi-contrastes du bloc pathway, elle, est
            # automatique dès que des contrastes pairwise existent.
            checkboxInput(ns_m("ap_run_pca"),
                          .tr("PCA en fin de pipeline (projection des \u00e9chantillons sur la matrice VST)"),
                          value = FALSE),
            checkboxInput(ns_m("ap_run_ssgsea"),
                          .tr("Signatures cellulaires ssGSEA (Hallmark) sur la matrice VST"),
                          value = FALSE),
            checkboxInput(ns_m("ap_run_wgcna"),
                          .tr("WGCNA \u2014 co-expression (power + modules) sur la matrice VST"),
                          value = FALSE),
            checkboxInput(ns_m("ap_run_pattern"),
                          .tr("Clustering de profils d'expression (g\u00e8nes DE significatifs)"),
                          value = FALSE),
            checkboxInput(ns_m("ap_run_network"),
                          .tr("Sous-r\u00e9seau PCSF (Reactome) sur les g\u00e8nes DE significatifs"),
                          value = FALSE),
            checkboxInput(ns_m("ap_run_report"),
                          .tr("G\u00e9n\u00e9rer le rapport HTML automatique"),
                          value = FALSE),
            helpText(style="font-size:0.78em;",
                     .tr("Le rapport HTML est \u00e9crit dans le dossier temporaire de la session ; le chemin complet est affich\u00e9 dans les notifications et le journal."))
          )
        ),
        helpText(.tr("Par d\u00e9faut, seuls les 2 groupes les plus repr\u00e9sent\u00e9s sont compar\u00e9s (case pairwise ci-dessus d\u00e9coch\u00e9e). Le Venn/UpSet multi-contrastes reste disponible manuellement (onglet d\u00e9di\u00e9) d\u00e8s que \u2265 2 contrastes existent.")),
        div(class = "d-flex gap-1 mt-2",
            actionButton(ns_m("ap_cancel"), .tr("Annuler"), class = "btn-sm btn-outline-secondary flex-fill"),
            actionButton(ns_m("ap_confirm"), tagList("\u25b6", .tr("Lancer")), class = "btn-sm btn-success flex-fill"))
      )
    })

    # ── Plan sans réplicat (n = p) : même diagnostic que l'onglet DE ────────
    # Voir mod_bulk_de_run.R::output$no_rep_bypass_ui pour le détail mesuré des
    # trois moteurs. Le pipeline auto n'avait AUCUNE garde avant (son seul
    # filtre était `length(tab) < 2`) : il laissait remonter le message brut
    # de DESeq2 jusqu'à la notification « Erreur pipeline: ».
    output$ap_no_rep_ui <- renderUI({
      ns_m <- session$ns
      req(input$ap_condition)
      meta <- global_data$bulk_obj$metadata
      if (is.null(meta) || !input$ap_condition %in% colnames(meta)) return(NULL)
      sat <- design_saturation(meta, input$ap_condition)
      if (!sat$saturated) return(NULL)

      on <- isTRUE(input$ap_no_rep_enable)
      tagList(
        div(class="alert alert-danger", style="font-size:0.76em;padding:6px 10px;",
            tags$strong(.tr("Plan sans r\u00e9plicat d\u00e9tect\u00e9")),
            tags$div(.t_fmt(.tr("{n} \u00e9chantillon(s) pour {p} coefficient(s) : aucun degr\u00e9 de libert\u00e9 r\u00e9siduel. Le calcul sera bascul\u00e9 sur edgeR avec une dispersion impos\u00e9e."),
                            n = sat$n, p = sat$p))),
        checkboxInput(ns_m("ap_no_rep_enable"),
                      .tr("Activer le mode exploratoire sans r\u00e9plicat (dispersion impos\u00e9e)"),
                      value = on),
        if (on) tagList(
          numericInput(ns_m("ap_no_rep_bcv"), .tr("BCV impos\u00e9 (dispersion = BCV\u00b2)"),
                       value = 0.4, min = 0.01, max = 2, step = 0.05),
          checkboxInput(ns_m("ap_no_rep_attest"),
                        .tr("J'atteste comprendre que ces p-values reposent sur une dispersion imposée et ne sont PAS inférentielles."),
                        value = isTRUE(input$ap_no_rep_attest))
        )
      )
    })

    # IMP-B3-C (O26, 2026-10-29) — consomme le slot orphelin de_allowed (mod_import_bulk.R:1474) ;
    # legacy sans le slot = NULL ⇒ comportement inchangé.
    output$ap_mono_cond_ui <- renderUI({
      obj <- global_data$bulk_obj
      req(!is.null(obj))
      if (!isFALSE(obj$de_allowed)) return(NULL)
      tagList(
        div(class = "alert alert-warning",
            style = "font-size:0.76em;padding:6px 10px;",
            tags$strong(.tr("Mono-condition détectée à l'import")),
            tags$div(.tr("Le jeu n'expose qu'un seul groupe : QC/PCA actifs, DE/pathway désactivés. Configurez une variable d'intérêt à au moins 2 groupes ci-dessus pour débloquer l'analyse différentielle."))))
    })

    # Auto-pipeline execution — logic unchanged; all user-facing strings via .tr()/.t_fmt().
    observeEvent(input$ap_confirm, {
      if (exists("bulk_ap_panel_open", inherits = TRUE) && is.function(bulk_ap_panel_open)) bulk_ap_panel_open(FALSE)
      removeModal()
      if (is.null(global_data$bulk_obj)) {
        showNotification(.tr("Chargez d'abord un jeu de données Bulk avant de lancer le pipeline."), type = "warning", duration = 6)
        return()
      }
      if (is.null(input$ap_condition) || !nzchar(as.character(input$ap_condition))) {
        showNotification(.tr("Sélectionnez une colonne condition avant de lancer le pipeline."), type = "warning", duration = 6)
        return()
      }
      counts   <- shared_rv$counts_mapped %||% global_data$bulk_obj$counts
      meta     <- global_data$bulk_obj$metadata
      cond_col <- input$ap_condition
      tab      <- sort(table(as.character(meta[[cond_col]])), decreasing = TRUE)
      if (length(tab) < 2) { showNotification(.tr("Au moins 2 groupes requis."), type="error"); return() }
      grp_target <- names(tab)[1]; grp_ref <- names(tab)[2]

      # HARD BLOCK : plan saturé (n = p) — aucun degré de liberté résiduel,
      # donc aucune dispersion estimable (DESeq2 refuse, edgeR rend NA, limma
      # échoue). Passage autorisé uniquement en mode exploratoire attesté.
      sat    <- design_saturation(meta, cond_col)
      bypass <- FALSE
      if (sat$saturated) {
        if (!isTRUE(input$ap_no_rep_enable) || !isTRUE(input$ap_no_rep_attest)) {
          showNotification(
            .t_fmt(.tr("\u274c Plan sans r\u00e9plicat : {n} \u00e9chantillon(s) pour {p} coefficient(s) \u2014 aucune dispersion estimable. Activez le mode exploratoire ET cochez l'attestation pour continuer."),
                   n = sat$n, p = sat$p),
            type="error", duration=12)
          return()
        }
        bypass <- TRUE
      }
      fixed_disp <- if (bypass) (input$ap_no_rep_bcv %||% 0.4)^2 else NULL

      # DSTV-1b (§8.4) : « running » au point de non-retour (les validations
      # au-dessus peuvent sortir tôt sans run — pas de faux « running » collé).
      # Le module publie, la couche drive décide (gap « idle » seulement).
      global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "running", step = "")
      global_data$business_state <- ts_drive_feed_business_state(
        has_data = !is.null(global_data$bulk_obj), object_class = class(global_data$bulk_obj)[1],
        n_elements = tryCatch(ncol(counts), error = function(e) NULL),
        n_clusters = NULL, deconv_done = FALSE)

      p <- shiny::Progress$new(); on.exit(p$close())
      ll <- character(0)
      log <- function(msg) {
        ll <<- c(ll, paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", msg))
        auto_log_rv(paste(ll, collapse = "\n"))
      }

      # DSTV-1b (§8.4) : le pas gelé « 0_autopipeline » (valeur de panneau,
      # mod_bulk.R:24) publié au démarrage du travail proprement dit (§8.3 :
      # l'étape ne figure que lorsque le statut EST une étape).
      bulk_ap_status_rv("running")
      global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "step", step = "0_autopipeline")

      tryCatch({
        if (bypass) {
          # `log()` n'existe qu'à partir d'ici — ne pas remonter cet appel plus haut.
          log(.t_fmt(.tr("\u26a0\ufe0f Mode exploratoire sans r\u00e9plicat : dispersion impos\u00e9e (BCV = {b}), p-values NON inf\u00e9rentielles \u2014 \u00e0 ne pas publier comme une DE classique."),
                     b = sprintf("%.2f", sqrt(fixed_disp))))
        }
        if (isTRUE(input$ap_map_ids) && is.null(shared_rv$counts_mapped)) {
          detected <- tryCatch(detect_gene_id_type(rownames(counts)), error = function(e) "unknown")
          if (detected %in% c("ensembl", "entrez", "affy_probe")) {
            p$set(0.02, .tr("Mapping IDs..."))
            log(.t_fmt(.tr("Mapping IDs auto d\u00e9tect\u00e9 ({type})..."), type = detected))
            ids <- rownames(counts)
            if (detected == "ensembl") ids <- gsub("\\.[0-9]+$", "", ids)
            counts_work <- counts
            rownames(counts_work) <- ids
            map_res <- tryCatch(
              remap_gene_ids_to_symbol(counts_work, from_type = detected,
                                       organism = input$ap_map_organism %||% "human",
                                       collapse_method = "sum"),
              error = function(e) { log(paste("\u26a0\ufe0f", .tr("Mapping ignor\u00e9 :"), e$message)); NULL }
            )
            if (!is.null(map_res)) {
              shared_rv$counts_mapped   <- map_res$matrix
              shared_rv$mapping_applied <- TRUE
              shared_rv$mapping_summary <- sprintf(
                "\u2713 %d mapped, %d unmapped \u2192 %d final genes (auto pipeline).",
                map_res$n_mapped, map_res$n_unmapped, nrow(map_res$matrix))
              counts <- map_res$matrix
              log(.t_fmt(.tr("\u2713 Mapping : {n} g\u00e8nes finaux"), n = nrow(counts)))
            }
          } else {
            log(.tr("Mapping IDs : symboles d\u00e9j\u00e0 d\u00e9tect\u00e9s (ou type inconnu) \u2014 \u00e9tape ignor\u00e9e."))
          }
        }

        p$set(0.05, .tr("Filtrage...")); log(.tr("Filtrage & VST..."))
        is_generic_ap <- identical(global_data$bulk_obj$data_type, "generic_omics") ||
                         isFALSE(global_data$bulk_obj$is_count_matrix)
        if (is_generic_ap && exists("ts_prepare_generic_viz_matrix", mode = "function")) {
          min_frac <- min(1, max(0, (input$ap_min_samples %||% 1) / max(1L, ncol(counts))))
          prep_res <- ts_prepare_generic_viz_matrix(counts, min_present_frac = min_frac)
          filtered <- prep_res$filtered
          dds_b    <- NULL
          vst_m    <- prep_res$vst_mat
          shared_rv$filtered_counts <- filtered; shared_rv$dds_blind <- NULL
          shared_rv$vst_mat         <- vst_m
          shared_rv$contrasts <- list(); shared_rv$active_contrast <- NULL
          if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
            provenance_append(shared_rv, new_provenance_entry(
              analysis_id = paste0("bulk-ap-generic-", format(Sys.time(), "%Y%m%d%H%M%S")),
              method = "generic_omics::continuous_prep",
              parameters = list(modality = global_data$bulk_obj$modality %||% "generic",
                                min_present_frac = round(min_frac, 3),
                                n_features_kept = nrow(filtered), n_samples = ncol(filtered)),
              dataset = filtered
            ))
          }
          log(.t_fmt(.tr("\u2713 {n} entit\u00e9s \u00d7 {m} \u00e9chantillons (mode continu)"), n = nrow(filtered), m = ncol(filtered)))
        } else {
          filtered  <- filter_bulk_counts(counts, min_count=input$ap_min_count,
                                           min_samples=input$ap_min_samples, min_count_per_sample=1)
          dds_b     <- build_dds(filtered, meta, "~1", run_deseq=FALSE)
          dds_b     <- DESeq2::estimateSizeFactors(dds_b)
          vst_m     <- get_vst_matrix(dds_b)
          shared_rv$filtered_counts <- filtered; shared_rv$dds_blind <- dds_b
          shared_rv$vst_mat         <- vst_m
          shared_rv$contrasts <- list(); shared_rv$active_contrast <- NULL
          if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
            provenance_append(shared_rv, new_provenance_entry(
              analysis_id = paste0("bulk-ap-vst-", format(Sys.time(), "%Y%m%d%H%M%S")),
              method = "DESeq2::vst",
              parameters = list(min_count = input$ap_min_count, min_samples = input$ap_min_samples,
                                n_genes_kept = nrow(filtered), n_samples = ncol(filtered)),
              dataset = filtered
            ))
          }
          log(.t_fmt(.tr("\u2713 {n} g\u00e8nes \u00d7 {m} \u00e9chantillons"), n = nrow(filtered), m = ncol(filtered)))
        }

        lvls <- names(tab)
        pairwise_mode <- isTRUE(input$ap_pairwise) && length(lvls) > 2
        design_str <- paste0("~ ", cond_col)

        if (pairwise_mode) {
          p$set(0.4, .tr("DE pairwise..."))
          log(.t_fmt(.tr("Pairwise : {g} groupes \u2192 {p} paires..."),
                     g = length(lvls), p = choose(length(lvls), 2)))
          dds_full <- NULL
          if (!bypass && input$ap_engine == "deseq2") {
            dds_full <- build_dds(filtered, meta, design_str, run_deseq = TRUE)
            shared_rv$dds_full <- dds_full
          }
          pairs <- utils::combn(lvls, 2, simplify = FALSE)
          ok <- 0; failed <- character(0)
          for (i in seq_along(pairs)) {
            ref_i <- pairs[[i]][1]; target_i <- pairs[[i]][2]
            name_i <- sprintf("%s_vs_%s", target_i, ref_i)
            p$set(0.4 + 0.2 * i / length(pairs),
                  .t_fmt(.tr("Pairwise {i}/{n}..."), i = i, n = length(pairs)))
            res_i <- tryCatch({
              r <- if (bypass) {
                run_bulk_de_dispatch("edger", filtered, meta, cond_col, target_i, ref_i,
                                     fixed_dispersion = fixed_disp)
              } else if (input$ap_engine == "deseq2") {
                run_bulk_de_dispatch("deseq2", filtered, meta, cond_col, target_i, ref_i,
                                     dds = dds_full, shrink = TRUE)
              } else {
                run_bulk_de_dispatch(input$ap_engine, filtered, meta, cond_col, target_i, ref_i)
              }
              .normalize_de_cols(r, counts_for_basemean = filtered)
            }, error = function(e) { failed <<- c(failed, name_i); NULL })
            if (!is.null(res_i)) {
              # M13 : ce panneau dispatche sur `ap_engine`, PAS sur `de_engine`
              # du module DE. Le moteur est donc estampillé sur le résultat,
              # sinon le sous-titre des onglets DE décrirait l'autre select.
              res_i <- bulk_de_stamp_engine(res_i, if (bypass) "edger" else input$ap_engine)
              cur_c <- shared_rv$contrasts; cur_c[[name_i]] <- res_i; shared_rv$contrasts <- cur_c
              ok <- ok + 1
            }
          }
          if (ok == 0) stop(errorCondition(.tr("Aucune paire n'a pu \u00eatre calcul\u00e9e (voir \u00e9checs)."), class = "mod_bulk_error"))
          shared_rv$active_contrast <- names(shared_rv$contrasts)[1]
          shared_rv$lfc_thresh  <- input$ap_lfc; shared_rv$padj_thresh <- input$ap_padj
          shared_rv$active_condition_col <- cond_col
          log(.t_fmt(.tr("\u2713 {ok}/{n} paires calcul\u00e9es \u2014 actif: {c}"),
                     ok = ok, n = length(pairs), c = shared_rv$active_contrast))
        } else {
          p$set(0.4, .tr("DE..."))
          log(paste(.tr("DE:"), grp_target, "vs", grp_ref, "/", input$ap_engine))
          res <- if (bypass) {
            # edgeR avec dispersion imposée : les autres moteurs ne peuvent PAS
            # fonctionner ici (DESeq2 refuse, limma échoue dans eBayes()).
            run_bulk_de_dispatch("edger", filtered, meta, cond_col, grp_target, grp_ref,
                                 fixed_dispersion = fixed_disp)
          } else if (input$ap_engine == "deseq2") {
            dds_full <- build_dds(filtered, meta, design_str, run_deseq=TRUE)
            shared_rv$dds_full <- dds_full
            run_bulk_de_dispatch("deseq2", filtered, meta, cond_col, grp_target, grp_ref,
                                 dds=dds_full, shrink=TRUE)
          } else {
            run_bulk_de_dispatch(input$ap_engine, filtered, meta, cond_col, grp_target, grp_ref)
          }
          res   <- .normalize_de_cols(res, counts_for_basemean=filtered)
          res   <- bulk_de_stamp_engine(res, if (bypass) "edger" else input$ap_engine)  # M13
          cname <- paste0(grp_target, "_vs_", grp_ref)
          cur_c <- shared_rv$contrasts; cur_c[[cname]] <- res; shared_rv$contrasts <- cur_c
          shared_rv$active_contrast <- cname
          shared_rv$lfc_thresh <- input$ap_lfc; shared_rv$padj_thresh <- input$ap_padj
          shared_rv$active_condition_col <- cond_col
          log(.t_fmt(.tr("\u2713 {n} sig. ({a} vs {b})"),
                     n = sum(res$padj < input$ap_padj & abs(res$log2FoldChange) > input$ap_lfc, na.rm=TRUE),
                     a = grp_target, b = grp_ref))
        }
        shared_rv$de_decl_valid <- TRUE
        if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
          provenance_append(shared_rv, new_provenance_entry(
            analysis_id = paste0("bulk-ap-de-", format(Sys.time(), "%Y%m%d%H%M%S")),
            method = if (bypass) "edger" else input$ap_engine,
            parameters = list(
              condition_col = cond_col,
              n_contrasts = length(shared_rv$contrasts),
              pairwise = isTRUE(pairwise_mode),
              lfc_thresh = input$ap_lfc,
              padj_thresh = input$ap_padj
            ),
            dataset = filtered
          ))
        }

        # B1-F (§2.4, round 5) : le bloc pathway ci-dessous itère sur TOUS les
        # contrastes calculés de shared_rv$contrasts — exactement 1 en mode
        # non-pairwise (comportement ancien préservé), N en pairwise. Mêmes
        # appels run_gsea_enrichment / run_pathway_enrichment par contraste :
        # zéro méthode statistique nouvelle, on ENCHAÎNE des étapes existantes.

        # Traçabilité du contournement — voyage avec le résultat (rapport,
        # export, provenance) pour qu'il ne puisse pas être lu comme une DE
        # ordinaire.
        shared_rv$de_bypass <- if (bypass) {
          list(engine = "edger", bcv = sqrt(fixed_disp), dispersion = fixed_disp,
               condition_col = cond_col, n = sat$n, p = sat$p,
               attested = TRUE, timestamp = Sys.time(),
               pairwise = isTRUE(pairwise_mode))
        } else NULL

        if (isTRUE(input$ap_multimethod) && pairwise_mode) {
          log(.tr("Multi-m\u00e9thodes ignor\u00e9 en mode pairwise (n\u00e9cessite un contraste unique \u2014 utilisez l'onglet d\u00e9di\u00e9 manuellement)."))
        } else if (isTRUE(input$ap_multimethod) && !is.null(shared_rv$dds_full)) {
          p$set(0.6, .tr("Multi-m\u00e9thodes..."))
          log(.tr("Multi-m\u00e9thodes (DESeq2 + edgeR + limma)..."))
          dl <- tryCatch(
            getAllDE(filtered, meta, cond_col, grp_target, grp_ref,
                     dds_full=shared_rv$dds_full, shrink=TRUE),
            error=function(e) { log(paste("\u26a0\ufe0f", .tr("Multi-m\u00e9thodes:"), e$message)); NULL }
          )
          if (!is.null(dl) && length(dl) >= 2) {
            shared_rv$multimethod_de <- dl
            log(.t_fmt(.tr("\u2713 {n} m\u00e9thodes ({m})"), n = length(dl), m = paste(names(dl), collapse=", ")))
          }
        }

        # B1-F : itération multi-contrastes. Un seul contraste productif =>
        # table stockée TELLE QUE (chemin 1-contraste inchangé, attribut
        # gsea_obj préservé) ; plusieurs => tables agrégées avec une colonne
        # `contraste` (l'attribut gsea_obj, ambigu sur un agrégat, est omis —
        # l'onglet GSEA affiche alors son alerte « résultats GSEA uniquement »,
        # déjà prévue pour un attribut absent).
        pw_par_contraste <- list()
        if (isTRUE(input$ap_run_pathway) && identical(input$ap_pathway_mode, "gsea")) {
          p$set(0.85, .tr("GSEA...")); log(.tr("GSEA (tous les g\u00e8nes class\u00e9s)..."))
          for (c_ap in names(shared_rv$contrasts)) {
            pw_c <- tryCatch(
              run_gsea_enrichment(shared_rv$contrasts[[c_ap]],
                                  organism=input$ap_pathway_org,
                                  database=input$ap_pathway_db, pval_cutoff=0.05),
              error=function(e) { log(paste("\u26a0\ufe0f GSEA (", c_ap, "):", e$message)); NULL }
            )
            if (!is.null(pw_c) && nrow(pw_c) > 0) pw_par_contraste[[c_ap]] <- pw_c
            else log(paste("\u26a0\ufe0f GSEA :", c_ap, "\u2014 aucun pathway enrichi."))
          }
        } else if (isTRUE(input$ap_run_pathway)) {
          p$set(0.85, .tr("Pathway ORA...")); log(.tr("Pathway ORA..."))
          for (c_ap in names(shared_rv$contrasts)) {
            res_c <- shared_rv$contrasts[[c_ap]]
            sig_g <- res_c$gene[!is.na(res_c$padj) & res_c$padj < input$ap_padj &
                                abs(res_c$log2FoldChange) > input$ap_lfc]
            if (length(sig_g) >= 10) {
              pw_c <- tryCatch(
                run_pathway_enrichment(sig_g, organism=input$ap_pathway_org,
                                       database=input$ap_pathway_db, pval_cutoff=0.05,
                                       universe = rownames(filtered)),
                error=function(e) { log(paste("\u26a0\ufe0f", .tr("Pathway:"), c_ap, ":", e$message)); NULL }
              )
              if (!is.null(pw_c) && nrow(pw_c) > 0) pw_par_contraste[[c_ap]] <- pw_c
            } else log(paste("\u26a0\ufe0f", .tr("Pathway ignor\u00e9:"), length(sig_g),
                             .tr("g\u00e8nes"), "\u2014", c_ap))
          }
        }
        n_pw_contr <- length(pw_par_contraste)
        if (n_pw_contr == 1L) {
          # Chemin 1-contraste : stockage ANCIEN préservé à l'identique.
          pw <- pw_par_contraste[[1]]
          shared_rv$pathway_results <- pw; shared_rv$pathway_db <- input$ap_pathway_db
          shared_rv$pathway_mode    <- if (identical(input$ap_pathway_mode, "gsea")) "gsea" else "ora"
          log(.t_fmt(.tr("\u2713 {n} pathways enrichis{s}"),
                     n = nrow(pw), s = if (identical(input$ap_pathway_mode, "gsea")) " (GSEA)" else ""))
        } else if (n_pw_contr > 1L) {
          agg_pw <- do.call(rbind, lapply(names(pw_par_contraste), function(cn) {
            df_c <- pw_par_contraste[[cn]]; df_c$contraste <- cn; df_c }))
          shared_rv$pathway_results <- agg_pw; shared_rv$pathway_db <- input$ap_pathway_db
          shared_rv$pathway_mode    <- if (identical(input$ap_pathway_mode, "gsea")) "gsea" else "ora"
          log(.t_fmt(.tr("\u2713 {n} pathways enrichis sur {m} contrastes{s}"),
                     n = nrow(agg_pw), m = n_pw_contr,
                     s = if (identical(input$ap_pathway_mode, "gsea")) " (GSEA)" else ""))
        } else if (isTRUE(input$ap_run_pathway)) {
          log(.tr("\u26a0\ufe0f Pathway : aucun pathway enrichi sur l'ensemble des contrastes."))
        }
        if (!is.null(shared_rv$pathway_results) &&
            exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
          provenance_append(shared_rv, new_provenance_entry(
            analysis_id = paste0("bulk-ap-pathway-", format(Sys.time(), "%Y%m%d%H%M%S")),
            method = paste0("pathway_", shared_rv$pathway_mode %||% "ora"),
            parameters = list(
              db = shared_rv$pathway_db %||% input$ap_pathway_db,
              n_terms = nrow(shared_rv$pathway_results)
            ),
            dataset = shared_rv$vst_mat
          ))
        }

        # ── B1-F : étapes optionnelles OPT-IN (défaut FALSE dans la modal) ───
        # Chaque étape est tryCatch-ée INDIVIDUELLEMENT et journalisée
        # (log_fn + showNotification) : un échec optionnel n'annule JAMAIS le
        # pipeline (seules les étapes obligatoires relèvent du tryCatch
        # externe, en bas de ce bloc). Ordre : PCA -> ssGSEA -> rapport.
        if (isTRUE(input$ap_run_pca)) {
          p$set(0.90, .tr("PCA...")); log(.tr("PCA (auto)..."))
          tryCatch({
            # L'étape PCA existante (même plot_bulk_pca que l'onglet dédié).
            plot_bulk_pca(shared_rv$vst_mat, global_data$bulk_obj$metadata,
                          color_by = cond_col, tr = .tr_fn(global_data))
            log(.t_fmt(.tr("\u2713 PCA \u2014 {n} \u00e9chantillons projet\u00e9s"),
                       n = ncol(shared_rv$vst_mat)))
          }, error = function(e) {
            log(paste("\u26a0\ufe0f", .tr("PCA ignor\u00e9e:"), e$message))
            showNotification(paste(.tr("PCA ignor\u00e9e:"), e$message),
                             type = "warning", duration = 8)
          })
        }
        if (isTRUE(input$ap_run_ssgsea)) {
          p$set(0.93, .tr("Signatures (ssGSEA Hallmark)..."))
          log(.tr("Signatures cellulaires ssGSEA (Hallmark, auto)..."))
          tryCatch({
            # Même wrapper que la voie humaine ET la voie drive MCP
            # (run_signatures, ressource GELÉE hallmark/human/ssgsea)...
            sig_res <- run_signatures(shared_rv$vst_mat)
            # ...puis LE même écrivain unique du slot signature_scores.
            .bulk_signatures_store(sig_res$record, global_data, shared_rv)
            log(.t_fmt(.tr("\u2713 {n} signatures scor\u00e9es (Hallmark)"),
                       n = sig_res$n_results %||% 0L))
          }, error = function(e) {
            log(paste("\u26a0\ufe0f", .tr("Signatures ignor\u00e9es:"), e$message))
            showNotification(paste(.tr("Signatures ignor\u00e9es:"), e$message),
                             type = "warning", duration = 8)
          })
        }
        if (isTRUE(input$ap_run_wgcna)) {
          p$set(0.94, .tr("WGCNA (power + modules)..."))
          log(.tr("WGCNA (co-expression, auto)..."))
          tryCatch({
            pw <- bulk_wgcna_pick_power(shared_rv$vst_mat)
            shared_rv$wgcna_power <- pw
            md <- bulk_wgcna_build_modules(shared_rv$vst_mat, power = pw$chosen$power)
            shared_rv$wgcna_modules <- md
            if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
              provenance_append(shared_rv, new_provenance_entry(
                analysis_id = paste0("bulk-ap-wgcna-", format(Sys.time(), "%Y%m%d%H%M%S")),
                method = md$provenance$method %||% "WGCNA::blockwiseModules",
                parameters = list(power = md$power, n_modules = md$n_modules, n_genes_used = md$n_genes_used),
                dataset = shared_rv$vst_mat
              ))
            }
            log(.t_fmt(.tr("\u2713 WGCNA \u2014 power {p}, {k} modules"),
                       p = format(md$power), k = md$n_modules))
          }, error = function(e) {
            log(paste("\u26a0\ufe0f", .tr("WGCNA ignor\u00e9:"), e$message))
            showNotification(paste(.tr("WGCNA ignor\u00e9:"), e$message),
                             type = "warning", duration = 8)
          })
        }
        if (isTRUE(input$ap_run_pattern)) {
          p$set(0.95, .tr("Clustering de profils..."))
          log(.tr("Clustering de profils (auto)..."))
          tryCatch({
            de_res <- shared_rv$contrasts[[shared_rv$active_contrast]]
            pat_res <- run_pattern_profile(
              vst_mat = shared_rv$vst_mat,
              metadata = global_data$bulk_obj$metadata,
              de_result = de_res,
              group_column = cond_col
            )
            shared_rv$pattern_result <- pat_res$record
            if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
              provenance_append(shared_rv, new_provenance_entry(
                analysis_id = paste0("bulk-ap-pattern-", format(Sys.time(), "%Y%m%d%H%M%S")),
                method = "kmeans_pattern_clustering",
                parameters = list(k = pat_res$k, n_clusters = pat_res$n_results),
                dataset = shared_rv$vst_mat
              ))
            }
            log(.t_fmt(.tr("\u2713 Clustering de profils \u2014 {n} clusters"),
                       n = pat_res$n_results %||% 0L))
          }, error = function(e) {
            log(paste("\u26a0\ufe0f", .tr("Profils ignor\u00e9s:"), e$message))
            showNotification(paste(.tr("Profils ignor\u00e9s:"), e$message),
                             type = "warning", duration = 8)
          })
        }
        if (isTRUE(input$ap_run_network)) {
          p$set(0.955, .tr("R\u00e9seau PCSF..."))
          log(.tr("Sous-r\u00e9seau PCSF (Reactome, auto)..."))
          tryCatch({
            de_res <- shared_rv$contrasts[[shared_rv$active_contrast]]
            if (is.null(de_res) || !is.data.frame(de_res) || !nrow(de_res)) {
              stop(errorCondition(.tr("Aucun r\u00e9sultat DE actif."), class = "bulk_network_error"))
            }
            padj_t <- input$ap_padj %||% 0.05
            lfc_t  <- input$ap_lfc  %||% 1
            sig <- !is.na(de_res$padj) & de_res$padj < padj_t &
              !is.na(de_res$log2FoldChange) & abs(de_res$log2FoldChange) > lfc_t
            genes <- unique(trimws(as.character(de_res$gene[sig])))
            genes <- genes[nzchar(genes)]
            if (!length(genes)) {
              stop(errorCondition(.tr("Aucun g\u00e8ne significatif pour PCSF."), class = "bulk_network_error"))
            }
            pri <- bulk_network_prize_from_padj(de_res$padj[match(genes, as.character(de_res$gene))])
            prizes <- stats::setNames(pri, genes)
            prizes <- prizes[!is.na(prizes)]
            net <- load_bulk_network(species = "hsapiens")
            out <- run_bulk_network_pcsf(
              prizes = prizes,
              network = net,
              species = "hsapiens",
              threshold = 1.3,
              params = list(omega = 10, beta = 1, mu = 1),
              convert_ids = TRUE
            )
            assert_bulk_network_result(out, context = "auto-pipeline PCSF")
            shared_rv$network_result <- out
            if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
              provenance_append(shared_rv, new_provenance_entry(
                analysis_id = paste0("bulk-ap-network-", format(Sys.time(), "%Y%m%d%H%M%S")),
                method = "PCSF_Reactome",
                parameters = list(n_nodes = out$qc$n_nodes %||% 0L, species = "hsapiens"),
                dataset = shared_rv$vst_mat
              ))
            }
            log(.t_fmt(.tr("\u2713 R\u00e9seau PCSF \u2014 {n} n\u0153uds"),
                       n = out$qc$n_nodes %||% 0L))
          }, error = function(e) {
            log(paste("\u26a0\ufe0f", .tr("R\u00e9seau PCSF ignor\u00e9:"), e$message))
            showNotification(paste(.tr("R\u00e9seau PCSF ignor\u00e9:"), e$message),
                             type = "warning", duration = 8)
          })
        }
        if (isTRUE(input$ap_run_report)) {
          p$set(0.96, .tr("Rapport HTML...")); log(.tr("Rapport HTML (auto)..."))
          tryCatch({
            # La FONCTION du module rapport (bulk_render_report_file,
            # mod_bulk_report.R) est réutilisée — jamais dupliquée. Défauts du
            # widget rapport : toutes les sections, HTML.
            out_files <- bulk_render_report_file(
              global_data, shared_rv,
              sections        = c("pca", "qc", "volcano", "heatmap", "table", "pathway"),
              report_format   = "html",
              interactive     = TRUE,
              pairwise_layout = "grid",
              tr              = .tr, tr_fn = .tr_fn,
              show_notification = showNotification,
              with_progress   = withProgress,
              find_template   = .find_bulk_report_template,
              file_copy       = file.copy)
            if (length(out_files) == 0)
              stop(errorCondition(.tr("Aucun format g\u00e9n\u00e9r\u00e9."), class = "bulk_report_error"))
            rep_path <- file.path(tempdir(), paste0("rapport_bulk_auto_",
                                                    format(Sys.time(), "%Y%m%d_%H%M%S"), ".html"))
            file.copy(out_files[1], rep_path, overwrite = TRUE)
            log(.t_fmt(.tr("\u2713 Rapport : {f}"), f = rep_path))
            showNotification(.t_fmt(.tr("\u2713 Rapport g\u00e9n\u00e9r\u00e9 : {f}"), f = rep_path),
                             type = "message", duration = 12)
          }, error = function(e) {
            log(paste("\u26a0\ufe0f", .tr("Rapport ignor\u00e9:"), e$message))
            showNotification(paste(.tr("Rapport ignor\u00e9:"), e$message),
                             type = "warning", duration = 8)
          })
        }

        shared_rv$active_tab <- if (pairwise_mode) "tab_updown" else "tab_pca"
        showNotification(
          if (pairwise_mode)
            .t_fmt(.tr("\u2713 Pipeline termin\u00e9 \u2014 {n} contraste(s) pairwise calcul\u00e9(s)."),
                   n = length(shared_rv$contrasts))
          else .tr("\u2713 Pipeline termin\u00e9 \u2014 PCA disponible."),
          type="message", duration=6)

        # DSTV-1b (§8.4) : « done » + rafraîchissement business_state —
        # counts (remappés le cas échéant) et résultats DE posés.
        bulk_ap_status_rv("done")
        global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "done", step = "")
        global_data$business_state <- ts_drive_feed_business_state(
          has_data = !is.null(global_data$bulk_obj), object_class = class(global_data$bulk_obj)[1],
          n_elements = tryCatch(ncol(counts), error = function(e) NULL),
          n_clusters = NULL, deconv_done = FALSE)
        if (is.function(global_data$session_checkpoint_publish)) global_data$session_checkpoint_publish("pipeline_step_complete")  # ASR-WIRING : point de pose (contrat SESSION_CHECKPOINT_RESTORE_CONTRACT.md §3.1)

      }, error=function(e) {
        log(paste("\u274c", .tr("Erreur:"), e$message))
        showNotification(paste(.tr("Erreur pipeline:"), e$message), type="error", duration=10)
        # DSTV-1b (§8.4) : terminaison en erreur publiée (le module publie,
        # la couche drive décide — gap « idle », récence O18 inchangée).
        bulk_ap_status_rv("error")
        global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "error", step = "")
        global_data$business_state <- ts_drive_feed_business_state(
          has_data = !is.null(global_data$bulk_obj), object_class = class(global_data$bulk_obj)[1],
          n_elements = tryCatch(ncol(counts), error = function(e) NULL),
          n_clusters = NULL, deconv_done = FALSE)
      })
    })

    # ── Child servers ────────────────────────────────────────────────────
    mod_bulk_mapping_server( "mapping",  global_data, shared_rv)
    mod_bulk_filter_server(  "filter",   global_data, shared_rv)
    mod_bulk_de_server(      "de",       global_data, shared_rv)
    mod_bulk_pathways_server("pathways", global_data, shared_rv)
    mod_bulk_signatures_server("signatures", global_data, shared_rv)
    mod_bulk_wgcna_server("wgcna", global_data, shared_rv)
    mod_bulk_pattern_server("pattern", global_data, shared_rv)  # STAT-S3
    mod_bulk_dose_response_server("dose", global_data, shared_rv)  # NEW-1
    mod_bulk_survival_server("survival", global_data, shared_rv)
    mod_bulk_datasets_server("datasets", global_data, shared_rv)  # MD-1
    mod_bulk_multi_server("multi", global_data)                   # MD-2
    mod_bulk_merge_server("merge", global_data)                   # NEW-2
    mod_bulk_network_server("network", global_data, shared_rv)    # NEW-3
    mod_bulk_report_server(  "report",   global_data, shared_rv)

  }) # /moduleServer
}

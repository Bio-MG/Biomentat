# =============================================================================
# modules/spatial/mod_spatial.R — Parent Module (router)
# =============================================================================
# i18n Phase 5 : tous les labels statiques passent par i18n$t() (HTML, traduits
#    cote client par le shim JS), le contenu dynamique serveur passe par le
#    proxy .tr() (traducteur de session) + .t_fmt() pour l'interpolation.
#    Chaque renderUI lit global_data$language en premiere ligne pour se
#    re-rendre au changement de langue.
#
# v13 (vague 5 — Phase 6 stats) : shared_rv gagne 6 nouveaux champs pour les
#    sous-onglets B1 (enrichissement de voisinage) et B6 (Ripley's K) de
#    mod_spatial_niche.R : enrichment_result/enrichment_params,
#    hotspot_result/hotspot_params (B4, mod_spatial_qc.R),
#    ripley_result/ripley_params (B6, mod_spatial_niche.R) -- ajoutes a
#    .cacheable_fields pour beneficier GRATUITEMENT du meme cache par-
#    echantillon que qc_metrics/cluster_labels/etc. (voir v9/v10 ci-dessous).
#    B3 (composition differentielle, mod_spatial_multi.R) N'EST PAS ajoute
#    ici deliberement : comme l'integration multi-echantillons elle-meme
#    (global_data$spatial_multi_integration), c'est un resultat CROSS-
#    dataset, pas un resultat de l'echantillon actif -- il vit dans son
#    propre reactive local a mod_spatial_multi.R et n'a pas besoin d'etre
#    snapshot/restaure au changement d'echantillon actif.
#
# v11 (moyen terme — export/auto-pipeline, voir handoff_spatial_bio-mg.md) :
#    2 nouveaux onglets additifs, zero changement de logique existante :
#      - "Pipeline auto" (mod_spatial_pipeline.R) : QC -> Clustering ->
#        Deconvolution (si reference partagee) -> Niches, en 1 clic, memes
#        resultats/memes champs shared_rv que si chaque etape avait ete
#        lancee manuellement depuis son propre onglet.
#      - "7. Export" (mod_spatial_export.R) : paquet .zip (CSV/PNG deja
#        calcules) + script R reproductible.
#    shared_rv gagne 5 champs *_params (miroir des parametres utilises pour
#    chaque resultat, ecrits par chaque onglet au moment du clic sur son
#    propre bouton) -- lus par mod_spatial_export.R pour le script
#    reproductible ; caches/restaures comme le reste au changement
#    d'echantillon (voir .cacheable_fields ci-dessous).
#
# v12 (feedback biologiste, session suivante) :
#    - "8. Rapport" (mod_spatial_report.R) : rapport HTML/PDF multi-
#      echantillons (voir handoff pour details).
#    - shared_rv$umap_df AJOUTE et rendu cacheable : le sketch-UMAP (onglet
#      4) etait un reactiveVal LOCAL a mod_spatial_viz.R, perdu a chaque
#      changement d'echantillon en multi-echantillons -- deplace ici pour
#      beneficier du meme cache par-echantillon que le reste.
#    - Selecteur "Actif" : fix CSS (debordement sur le menu "Session" avec
#      un nom d'echantillon long).
#
# v10 (backlog court-terme #2, session "puck_01 bugfix + backlog" — voir
#    handoff_spatial_bio-mg.md) : le cache par-echantillon (v9 ci-dessous)
#    est deplace de reactiveVal(list()) local vers
#    global_data$spatial_results_cache -- app.R n'a aucun acces direct au
#    reactiveVal INTERNE d'un module Shiny, alors que global_data est deja
#    le bus partage que app.R serialise dans save_session_btn/restaure dans
#    load_session_file. Zero changement de logique de cache, uniquement de
#    "conteneur" -- rend une session Spatial multi-echantillon veritablement
#    resumable apres sauvegarde/rechargement (voir app.R pour la partie
#    serialisation).
#
# v9 (Chantier 3 round-2 — per-dataset result cache). Switching the active
# dataset used to unconditionally NULL every derived result (QC/clusters/
# deconv/niche) -- correct the first time a dataset is visited, but wasteful
# every time the user just wants to flip BACK to a sample already analyzed
# earlier in the session (reported: "le clustering doit etre recalcule quand
# on a un multi echantillon quand on veut visualiser"). results_cache() now
# snapshots shared_rv into an in-memory, SESSION-SCOPED cache keyed by
# dataset name right before switching away from it, and restores it if
# present when switching back -- a fresh dataset (never analyzed) still
# gets the same clean-slate NULLs as before. ROI state (roi_ids/roi_bbox/
# roi_markers) is deliberately NEVER cached/restored: it is tightly coupled
# to mod_spatial_viz.R's own local reactive state (umap_df, linked
# selections), which is not safely restorable from here, so ROI is always
# reset on a dataset switch, same as before this change. This cache does
# NOT persist across app restarts / session save-load (out of scope for
# this round -- see handoff note).
#
# v8 (Chantier 3 refonte — daemon badge honesty): 3-state daemon badge
# (ready/degraded/inactive) + diagnostics.
#
# v6 (Phase 4 — "Working with multiple slices"): 5th top-level tab,
# "Multi-échantillons" (mod_spatial_multi.R), active-dataset switcher.
#
# v6.1 (audit step 3.9b — multi-sample bugfix): `ns <- session$ns` fix.
#
# v5 (Phase 3 — ROI/crop): shared_rv gained roi_ids / roi_bbox / roi_markers.
#
# v4 (UX feedback): daemon status/reset row AND dataset banner folded into
# the tab strip itself.
#
# v2 (post-test-3): "Reinitialiser les daemons" button.
#
# v7 (Phase 5 — niches spatiales): 6th top-level tab, "Niches spatiales".
# =============================================================================

# Pure helper: compact pipeline progress items derived from existing shared_rv
# completion signals (no Shiny dependency, no re-inference).
.spatial_pipeline_progress_items <- function(state_list) {
  if (is.null(state_list) || !is.list(state_list)) state_list <- list()
  has_val <- function(x) {
    if (is.null(x)) return(FALSE)
    if (is.data.frame(x)) return(nrow(x) > 0L)
    length(x) > 0L
  }
  mk <- function(code, step, short, label, done, i18n_key = TRUE) {
    done <- isTRUE(done)
    list(
      code     = code,
      step     = step,
      short    = short,
      label    = label,
      done     = done,
      symbol   = if (done) "\u2705" else "\u26aa",
      i18n_key = isTRUE(i18n_key)
    )
  }
  list(
    mk("qc",      "1a", "QC",     "1. QC & Autocorrelation",
       has_val(state_list$qc_metrics)),
    mk("moran",   "1b", "Moran",  "Autocorr\u00e9lation spatiale (Moran) \u2014 g\u00e8nes spatialement variables",
       has_val(state_list$moran_results)),
    mk("cluster", "2",  "Clust",  "2. Clustering (BANKSY-lite)",
       has_val(state_list$cluster_labels)),
    mk("deconv",  "3",  "Deconv", "3. Deconvolution",
       has_val(state_list$deconv_props)),
    mk("niche",   "6",  "Niches", "6. Niches spatiales \u2014 micro-environnements cellulaires",
       has_val(state_list$niche_composition)),
    mk("stats",   "S",  "Stats",  "Hotspots (Gi*) / Ripley's K",
       has_val(state_list$hotspot_result) || has_val(state_list$ripley_result),
       i18n_key = FALSE)
  )
}

mod_spatial_ui <- function(id) {
  ns <- NS(id)
  # ── V1.x UX: standard container (LEFT = workflow steps, RIGHT = results) ──
  # The old top-level horizontal navset_card_underline of peer stages is
  # replaced by the project-wide skeleton: layout_sidebar(sidebar = numbered
  # accordion, navset_card_underline = results).
  #
  # AUDIT EXTERNE (2026-11-18, BRAIN-one) : le commentaire historique
  # ci-dessous était PÉRIMÉ — les child UIs n'embarquent PLUS de
  # layout_sidebar depuis dcb6ec7 (contrat split gellé par
  # test-mod-spatial-layout.R:224-245) ; c'est ce faux diagnostic qui a
  # nourri le « résiduel Option B » des handoffs §S/§V (corrigés).
  # The child UIs ship controls-only variants (mod_spatial_*_controls_ui)
  # mounted in the sidebar accordion; the full UIs live in the right navset.
  layout_sidebar(
    sidebar = sidebar(
      width = 340,
      title = i18n$t("Workflow Spatial"),
      tags$style(HTML(sprintf(
        "#%s { display: none; }\n.ts-spatial-step-bar { display: flex; align-items: center; justify-content: space-between; gap: 0.35rem; padding: 0.08rem 0.45rem; min-height: 24px; background: transparent; border-bottom: 1px solid var(--bs-border-color, #e9ecef); font-size: 0.74rem; }",
        ns("results")
      ))),
      # SPATIAL-SIDEBAR-A (proposal 2026-11-14 — option A, suite) :
      # (a) la bande toujours-visible (badge mirai + sélecteur dataset +
      #     statut daemons + reset) devient STICKY dans la région de scroll
      #     indépendante (.sidebar a overflow:auto natif bslib dès que la
      #     hauteur du layout est définie — fillable = "tab_spatial" dans
      #     app.R) : point d'ancrage visuel permanent pendant le scroll.
      # (b) paddings d'accordéon réduits — la pile 9 panneaux retombe
      #     mécaniquement (l'option C, accordéon 2 niveaux, reste dispo
      #     si ça ne suffit pas).
      # Garde-fou : wrappers/pures classes CSS — AUCUN id renommé.
      tags$style(HTML(sprintf(
        "#%s .accordion-body { padding: 0.5rem 0.65rem; }\n#%1$s .accordion-button { padding: 0.45rem 0.75rem; }\n.ts-spatial-side-head { position: sticky; top: 0; z-index: 3; background: var(--bs-body-bg, #fff); padding-bottom: 0.35rem; margin-bottom: 0.35rem; }\n.ts-spatial-side-head::after { content: \"\"; display: block; position: absolute; left: -0.5rem; right: -0.5rem; bottom: 0; height: 1px; background: var(--bs-border-color, #dee2e6); }",
        ns("steps")
      ))),
      # Status placement (v4 status row relocated from the tab strip): dataset
      # selector + daemon status stay ALWAYS VISIBLE in the sidebar header —
      # SPATIAL-SIDEBAR-A : enrobés pour sticky (cf. tags$style ci-dessus).
      div(class = "ts-spatial-side-head",
          # RETOUR OPÉRATEUR (2026-11-18) : la longue phrase pédagogique
          # n'occupe plus la bande sticky — texte court visible, phrase
          # complète au survol (tooltip). Le statut daemons reste TOUJOURS
          # visible (préférence opérateur : « it's the best we have »).
          div(class = "alert alert-success", style = "font-size:0.8rem;padding:5px;margin-bottom:5px;",
              bslib::tooltip(
                span(icon("bolt"), " ", i18n$t("Pipeline automatique (mirai)"),
                     icon("circle-info", class = "text-muted small ms-1")),
                i18n$t("Pipeline automatique asynchrone (mirai) — le statut reste visible ci-dessous. Les étapes lourdes tournent hors de la session R ; en cas de blocage, réinitialisez les daemons.")
              )),
          uiOutput(ns("active_dataset_ui")),
          uiOutput(ns("daemon_status_ui")),
          actionButton(ns("btn_reset_daemons"), i18n$t("Reinitialiser les daemons"),
                       class = "btn-outline-warning btn-sm w-100 mt-1", icon = icon("rotate")),
          uiOutput(ns("spatial_progress_ribbon_ui"))),
      hr(),
      accordion(
        id = ns("steps"),
        open = "panel_pipeline",
        # multiple = FALSE: one workflow step open at a time (same semantics as
        # the old horizontal navset). bslib's accordion input binding returns a
        # vector of ALL open panels when multiple=TRUE, which crashes single-
        # value indexing in the sync observer below (crash reported 2026-09-05).
        multiple = FALSE,

        accordion_panel(i18n$t("0. Pipeline auto"), icon = icon("bolt"),
                        value = "panel_pipeline",
                        # Step-0 marker harmonised with Bulk/SC (metadata only).
                        div(class = "grp_0_preparation",
                            `data-ts-step` = "panel_0_preparation",
                            mod_spatial_pipeline_ui(ns("pipeline")))),

        # LOT 5 (V1.x UX): tooltip demystifies "Moran" on the QC step.
        accordion_panel(uiOutput(ns("step_title_qc"), inline = TRUE),
                        icon = icon("filter"),
                        value = "panel_qc",
                        mod_spatial_qc_controls_ui(ns("qc"))),

        accordion_panel(uiOutput(ns("step_title_cluster"), inline = TRUE),
                        icon = icon("shapes"),
                        value = "panel_cluster",
                        mod_spatial_cluster_controls_ui(ns("cluster"))),

        accordion_panel(uiOutput(ns("step_title_deconv"), inline = TRUE),
                        icon = icon("puzzle-piece"),
                        value = "panel_deconv",
                        mod_spatial_deconv_controls_ui(ns("deconv"))),

        accordion_panel(uiOutput(ns("step_title_viz"), inline = TRUE),
                        icon = icon("eye"),
                        value = "panel_viz",
                        mod_spatial_viz_controls_ui(ns("viz"))),

        accordion_panel(uiOutput(ns("step_title_multi"), inline = TRUE),
                        icon = icon("layer-group"),
                        value = "panel_multi",
                        mod_spatial_multi_controls_ui(ns("multi"))),

        # LOT 5 (V1.x UX glossary): dual label — what "spatial niches" means.
        # FIX 2026-11-08 (harmonisation opérateur) : numérotée « 6. » comme les
        # autres étapes (le trou 6 dans la séquence 0-5-7 venait du label
        # non numéroté ; mod_spatial_pipeline.R:216 référençait déjà
        # « l'onglet "6. Niches spatiales" »).
        accordion_panel(uiOutput(ns("step_title_niche"), inline = TRUE),
                        icon = icon("diagram-project"),
                        value = "panel_niche",
                        navset_pill(
                          id = ns("niche_lr_controls_tabs"),
                          nav_panel(i18n$t("Niches & stats"), value = "niche",
                                    mod_spatial_niche_controls_ui(ns("niche"))),
                          nav_panel(i18n$t("Ligand-Récepteur (CellChatDB)"), value = "lr",
                                    mod_spatial_lr_controls_ui(ns("lr"))),
                          nav_panel(i18n$t("Transfert Phénotype / NMF"), value = "transfer",
                                    mod_spatial_transfer_controls_ui(ns("transfer")))
                        )),

        accordion_panel(uiOutput(ns("step_title_export"), inline = TRUE),
                        icon = icon("file-export"),
                        value = "panel_export",
                        navset_pill(
                          id = ns("export_report_controls_tabs"),
                          nav_panel(i18n$t("Paquet & Script"), value = "export",
                                    mod_spatial_export_controls_ui(ns("export"))),
                          nav_panel(i18n$t("Rapport HTML/PDF"), value = "report",
                                    mod_spatial_report_controls_ui(ns("report")))
                        ))
      ),
      # P1-ÉTAPE 3 : style réactif du mode d'affichage { Spécialisé | Complet }
      # (cf. observer côté serveur) — rendu ICI pour être re-envoyé à chaque
      # connexion client (renderUI survit aux reconnect, contrairement aux
      # messages shinyjs envoyés avant connect).
      uiOutput(ns("wf_mode_style"))
    ),
    navset_card_underline(
      id = ns("results"), title = NULL,
      header = bslib::card_body(fill = FALSE, class = "p-0",
                                uiOutput(ns("active_step_breadcrumb_ui"))),

      # Pipeline step: results/summary on the right (controls live in the
      # accordion). Same "spatial-pipeline" namespace => server untouched.
      nav_panel(i18n$t("Résumé Pipeline"), value = "results_pipeline",
                mod_spatial_pipeline_summary_ui(ns("pipeline"))),

      nav_panel(i18n$t("1. QC"), icon = icon("filter"),
                value = "results_qc",
                mod_spatial_qc_ui(ns("qc"))),

      nav_panel(i18n$t("2. Clustering"), icon = icon("shapes"),
                value = "results_cluster",
                mod_spatial_cluster_ui(ns("cluster"))),

      nav_panel(i18n$t("3. Deconvolution"), icon = icon("puzzle-piece"),
                value = "results_deconv",
                mod_spatial_deconv_ui(ns("deconv"))),

      nav_panel(i18n$t("4. Visualisation"), icon = icon("eye"),
                value = "results_viz",
                mod_spatial_viz_ui(ns("viz"))),

      nav_panel(i18n$t("5. Multi-échantillons"), icon = icon("layer-group"),
                value = "results_multi",
                mod_spatial_multi_ui(ns("multi"))),

      nav_panel(i18n$t("6. Niches & LR"), icon = icon("diagram-project"),
                value = "results_niche",
                navset_pill(
                  id = ns("niche_lr_tabs"),
                  nav_panel(i18n$t("Niches & stats"), value = "niche",
                            mod_spatial_niche_ui(ns("niche"))),
                  nav_panel(i18n$t("Ligand-Récepteur (CellChatDB)"), value = "lr",
                            mod_spatial_lr_ui(ns("lr"))),
                  nav_panel(i18n$t("Transfert Phénotype / NMF"), value = "transfer",
                            mod_spatial_transfer_ui(ns("transfer")))
                )),

      nav_panel(i18n$t("7. Export & Rapport"), icon = icon("file-export"),
                value = "results_export_report",
                navset_pill(
                  id = ns("export_report_tabs"),
                  nav_panel(i18n$t("Paquet & Script"), value = "export",
                            mod_spatial_export_ui(ns("export"))),
                  nav_panel(i18n$t("Rapport HTML/PDF"), value = "report",
                            mod_spatial_report_ui(ns("report")))
                ))
    )
  )
}

mod_spatial_server <- function(id, global_data) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # ── i18n proxy ──────────────────────────────────────────────────────────
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # Chantier #5 : NE PAS passer de compte ici. `n_daemons = 6` court-circuitait
    # TS_MIRAI_N_DAEMONS / options(ts.mirai.n_daemons) : le pool démarrait à 6
    # quel que soit le réglage. Le défaut de init_spatial_daemons() résout la
    # config (option > constante > 6L).
    if (!spatial_daemons_ready()) init_spatial_daemons()

    shared_rv <- reactiveValues(
      active_tab       = "qc",
      qc_metrics       = NULL,
      qc_pass_idx      = NULL,
      qc_params        = NULL,
      moran_results    = NULL,
      moran_params     = NULL,
      cluster_labels   = NULL,
      cluster_params   = NULL,
      deconv_props     = NULL,
      deconv_params    = NULL,
      cluster_markers  = NULL,
      current_fov_crop = NULL,
      roi_ids          = NULL,
      roi_bbox          = NULL,
      roi_markers       = NULL,
      niche_labels      = NULL,
      niche_composition = NULL,
      niche_params      = NULL,
      umap_df           = NULL,
      saved_viz_list    = list(),
      # v13 (vague 5 — Phase 6 stats) : voir changelog en tete de fichier.
      #   - enrichment_result = list(enrichment=, matrix=, levels=,
      #     k_neighbors=, n_perm=) — mod_spatial_niche.R (B1).
      #   - hotspot_result = data.frame(id,value,gi_star,p_value,hotspot)
      #     — mod_spatial_qc.R (B4).
      #   - ripley_result = list(curve=, target_level=, n_target=, n_total=,
      #     n_perm=, subsampled=) — mod_spatial_niche.R (B6).
      enrichment_result = NULL,
      enrichment_params = NULL,
      hotspot_result     = NULL,
      hotspot_params     = NULL,
      ripley_result      = NULL,
      ripley_params      = NULL,
      hoodscan_result    = NULL,
      voyager_result     = NULL,
      lr_result          = NULL,
      lr_params          = NULL,
      # Palette PARTAGEE (vague 6) — reglages UTILISATEUR, pas des resultats
      # de calcul : volontairement HORS .cacheable_fields (persiste entre
      # changements d'echantillon actif, contrairement a qc_metrics/etc.).
      color_palette   = "default",
      manual_gradient = list(low = "#2166AC", mid = "white", high = "#B2182B"),
      manual_discrete = list()   # list(cluster=c(...), niche=c(...), celltype=c(...), dataset=c(...))
    )
    global_data$spatial_shared_rv <- shared_rv

    # ── v10 (backlog court-terme #2): per-dataset result cache, backed by
    # global_data$spatial_results_cache (see v10 changelog above).
    .get_cache <- function() global_data$spatial_results_cache %||% list()
    .set_cache <- function(cache) { global_data$spatial_results_cache <- cache }

    .cacheable_fields <- c("qc_metrics", "qc_pass_idx", "qc_params", "moran_results", "moran_params",
                           "cluster_labels", "cluster_params", "deconv_props", "deconv_params",
                           "cluster_markers", "niche_labels", "niche_composition", "niche_params",
                           "umap_df", "saved_viz_list",
                           # v13 (vague 5 — Phase 6 stats)
                           "enrichment_result", "enrichment_params",
                           "hotspot_result", "hotspot_params",
                           "ripley_result", "ripley_params",
                           "hoodscan_result", "voyager_result",
                           "lr_result", "lr_params")

    .snapshot_shared_rv <- function() {
      stats::setNames(lapply(.cacheable_fields, function(f) shared_rv[[f]]), .cacheable_fields)
    }
    .restore_shared_rv <- function(snap) {
      for (f in .cacheable_fields) shared_rv[[f]] <- snap[[f]] %||% NULL
    }
    .clear_shared_rv <- function() {
      for (f in .cacheable_fields) shared_rv[[f]] <- NULL
    }

    # ── Compact pipeline progress ribbon (sticky head, Part B) ─────────────
    output$spatial_progress_ribbon_ui <- renderUI({
      global_data$language
      items <- .spatial_pipeline_progress_items(list(
        qc_metrics        = shared_rv$qc_metrics,
        moran_results     = shared_rv$moran_results,
        cluster_labels    = shared_rv$cluster_labels,
        deconv_props      = shared_rv$deconv_props,
        niche_composition = shared_rv$niche_composition,
        hotspot_result    = shared_rv$hotspot_result,
        ripley_result     = shared_rv$ripley_result
      ))
      div(
        class = "ts-spatial-progress-ribbon",
        style = paste0(
          "display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:4px;",
          "font-size:0.7rem;line-height:1.2;background:#f8f9fa;",
          "border:1px solid #e3e6e8;border-radius:6px;padding:3px 5px;margin-top:4px;"
        ),
        lapply(items, function(it) {
          tip_lbl <- if (isTRUE(it$i18n_key)) .tr(it$label) else it$label
          tags$span(
            class = "ts-spatial-progress-step",
            `data-step` = it$code,
            `data-done` = if (isTRUE(it$done)) "true" else "false",
            title = paste0(tip_lbl, " : ", it$symbol),
            style = "padding:1px 2px;cursor:default;white-space:nowrap;",
            it$symbol, it$short
          )
        })
      )
    })

    # ── Daemon status (i18n-aware) ─────────────────────────────────────────
    output$daemon_status_ui <- renderUI({
      global_data$language  # re-render trigger
      input$btn_reset_daemons
      status <- tryCatch(spatial_daemon_status(), error = function(e) "inactive")
      label <- switch(status,
                      "ready"    = .tr("\u2705 daemons actifs (v\u00e9rifi\u00e9s)"),
                      "degraded" = .tr("\u26a0\ufe0f daemons actifs -- preload degrade"),
                      .tr("\u26aa daemons inactifs")
      )
      css_class <- switch(status, "ready" = "text-success", "degraded" = "text-warning", "text-muted")
      tagList(
        tags$span(class = paste("small", css_class), style = "align-self:center;", label),
        if (identical(status, "degraded")) {
          tags$details(
            style = "font-size:0.8rem; margin-top:2px;",
            tags$summary("Diagnostic"),
            tags$pre(style = "white-space:pre-wrap; max-width:260px;",
                     tryCatch(spatial_daemon_diagnostics_text(), error = function(e) conditionMessage(e)))
          )
        }
      )
    })

    observeEvent(input$btn_reset_daemons, {
      global_data$language  # notification language
      ok <- tryCatch(reset_spatial_daemons(6), error = function(e) FALSE)
      if (isTRUE(ok)) {
        st <- tryCatch(spatial_daemon_status(), error = function(e) "inactive")
        msg <- if (identical(st, "ready")) {
          .tr("\U0001f504 Daemons mirai r\u00e9initialis\u00e9s et v\u00e9rifi\u00e9s \u2014 relancez votre tache.")
        } else {
          .tr("\U0001f504 Daemons mirai r\u00e9initialis\u00e9s, mais la verification reste en \u00e9chec \u2014 voir le diagnostic.")
        }
        showNotification(msg, type = if (identical(st, "ready")) "message" else "warning", duration = 6)
      } else {
        showNotification(.tr("Échec de la reinitialisation des daemons — voir la console R."),
                         type = "error", duration = 8)
      }
    })

    # ── Active dataset selector ─────────────────────────────────────────────
    output$active_dataset_ui <- renderUI({
      global_data$language
      ds_names <- names(global_data$spatial_datasets)
      if (length(ds_names) < 2) return(NULL)
      tags$span(
        style = "display:flex; align-items:center; gap:6px; max-width:240px; min-width:0;",
        tags$style(HTML(sprintf(
          "#%s { text-overflow: ellipsis; overflow: hidden; white-space: nowrap; }",
          ns("active_dataset_select")
        ))),
        tags$span(class = "small text-muted", style = "flex-shrink:0;", .tr("Actif :")),
        div(style = "min-width:0; flex:1 1 auto;",
            title = global_data$active_spatial_dataset %||% ds_names[1],
            selectInput(ns("active_dataset_select"), NULL, choices = ds_names,
                        selected = global_data$active_spatial_dataset %||% ds_names[1],
                        width = "100%"))
      )
    })

    observeEvent(input$active_dataset_select, {
      req(input$active_dataset_select %in% names(global_data$spatial_datasets))
      if (identical(input$active_dataset_select, global_data$active_spatial_dataset)) return()
      global_data$active_spatial_dataset <- input$active_dataset_select
    })

    observeEvent(list(global_data$active_spatial_dataset, global_data$spatial_datasets), {
      nm <- global_data$active_spatial_dataset
      if (!is.null(nm) && nm %in% names(global_data$spatial_datasets)) {
        ds <- global_data$spatial_datasets[[nm]]
        has_disk_backing <- !is.null(ds) && (
          (!is.null(ds$lazy_snapshot_path) && is.character(ds$lazy_snapshot_path) &&
             length(ds$lazy_snapshot_path) == 1L && nzchar(ds$lazy_snapshot_path)) ||
          (!is.null(ds$bpcells_dir) && is.character(ds$bpcells_dir) &&
             length(ds$bpcells_dir) == 1L && nzchar(ds$bpcells_dir) && dir.exists(ds$bpcells_dir))
        )
        needs_reload <- !is.null(ds) && (isTRUE(ds$unloaded) || (is.null(ds$sketch) && has_disk_backing))
        if (needs_reload && exists("ts_spatial_reload_dataset", mode = "function")) {
          reload_res <- tryCatch(
            ts_spatial_reload_dataset(global_data$spatial_datasets, nm),
            error = function(e) e
          )
          if (!inherits(reload_res, "error")) {
            global_data$spatial_datasets <- reload_res$spatial_datasets
            ds <- reload_res$spatial_datasets[[nm]]
            showNotification(
              .t_fmt(.tr("Échantillon '{name}' rechargé automatiquement en RAM ({src})."),
                     name = nm, src = reload_res$source),
              type = "message", duration = 4
            )
          } else {
            showNotification(
              sprintf(.tr("Rechargement automatique impossible pour '%s' : %s"),
                      nm, conditionMessage(reload_res)),
              type = "error", duration = 8
            )
          }
        }
        global_data$spatial_obj <- ds
      }
    }, ignoreNULL = FALSE, ignoreInit = TRUE)

    prev_active_dataset <- reactiveVal(NULL)

    observeEvent(global_data$active_spatial_dataset, {
      global_data$language  # for notification language
      new_name <- global_data$active_spatial_dataset
      old_name <- prev_active_dataset()

      if (!is.null(old_name) && !identical(old_name, new_name) &&
          old_name %in% names(global_data$spatial_datasets)) {
        cache <- .get_cache()
        cache[[old_name]] <- .snapshot_shared_rv()
        .set_cache(cache)
      }

      shared_rv$roi_ids     <- NULL
      shared_rv$roi_bbox    <- NULL
      shared_rv$roi_markers <- NULL

      if (!is.null(new_name)) {
        cached <- .get_cache()[[new_name]]
        if (!is.null(cached)) {
          .restore_shared_rv(cached)
          if (!is.null(old_name)) {
            showNotification(
              .t_fmt(.tr("Échantillon actif : {name} (résultats précédents restaurés)."), name = new_name),
              type = "message", duration = 4)
          }
        } else {
          .clear_shared_rv()
          if (!is.null(old_name)) {
            showNotification(
              .t_fmt(.tr("Échantillon actif : {name}"), name = new_name),
              type = "message", duration = 4)
          }
        }
      }

      prev_active_dataset(new_name)
    }, ignoreNULL = FALSE, ignoreInit = TRUE)

    observeEvent(global_data$spatial_reimport_signal, {
      global_data$language
      sig <- global_data$spatial_reimport_signal
      req(sig, identical(sig$name, global_data$active_spatial_dataset))
      .clear_shared_rv()
      cache <- .get_cache()
      cache[[sig$name]] <- NULL
      .set_cache(cache)
      showNotification(
        .t_fmt(.tr("Échantillon '{name}' ré-importé (déjà actif) : résultats précédents réinitialisés."),
               name = sig$name),
        type = "message", duration = 5)
    }, ignoreInit = TRUE)

    # ── Sub-module servers (unchanged wiring) ──────────────────────────────
    mod_spatial_qc_server("qc", global_data, shared_rv)
    mod_spatial_cluster_server("cluster", global_data, shared_rv)
    mod_spatial_deconv_server("deconv", global_data, shared_rv)
    mod_spatial_viz_server("viz", global_data, shared_rv)
    mod_spatial_multi_server("multi", global_data, shared_rv)
    mod_spatial_niche_server("niche", global_data, shared_rv)
    mod_spatial_lr_server("lr", global_data, shared_rv)
    mod_spatial_transfer_server("transfer", global_data, shared_rv)
    mod_spatial_pipeline_server("pipeline", global_data, shared_rv)
    mod_spatial_export_server("export", global_data, shared_rv)
    mod_spatial_report_server("report", global_data, shared_rv)

    # ── P3.1 UX container: Option A breadcrumb + bidirectional sync ──────────
    .step_results <- c(
      panel_pipeline = "results_pipeline", panel_qc      = "results_qc",
      panel_cluster  = "results_cluster",  panel_deconv  = "results_deconv",
      panel_viz      = "results_viz",      panel_multi   = "results_multi",
      panel_niche    = "results_niche",
      panel_export   = "results_export_report"
    )
    .step_tab <- c(
      panel_pipeline = "pipeline", panel_qc = "qc",       panel_cluster = "cluster",
      panel_deconv   = "deconv",   panel_viz = "viz",     panel_multi   = "multi",
      panel_niche    = "niche",    panel_export = "export_report"
    )
    .step_labels <- c(
      panel_pipeline = "0. Pipeline auto",
      panel_qc       = "1. QC & Autocorrelation",
      panel_cluster  = "2. Clustering (BANKSY-lite)",
      panel_deconv   = "3. Deconvolution",
      panel_viz      = "4. Visualisation",
      panel_multi    = "5. Multi-échantillons",
      panel_niche    = "6. Niches & Ligand-Récepteur",
      panel_export   = "7. Export & Rapport"
    )
    .step_order <- names(.step_results)
    .results_to_step <- stats::setNames(.step_order, unname(.step_results))
    current_step_rv <- reactiveVal("panel_pipeline")

    .step_lock_reason <- function(panel) {
      if (identical(panel, "panel_pipeline")) return(NULL)
      if (is.null(global_data$spatial_obj)) {
        return("Importez d'abord un echantillon spatial.")
      }
      if (identical(panel, "panel_multi") && length(global_data$spatial_datasets) < 2L) {
        return("Importez au moins 2 échantillons spatiaux (onglet Import > Spatial).")
      }
      NULL
    }

    .render_step_title <- function(panel, extra = NULL) {
      global_data$language
      lbl <- .tr(.step_labels[[panel]])
      reason_key <- .step_lock_reason(panel)
      if (is.null(reason_key)) {
        if (is.null(extra)) return(lbl)
        return(tagList(lbl, " ", extra))
      }
      title_span <- tags$span(style = "color:#8a8f98;", lbl)
      lock_badge <- bslib::tooltip(tags$span("\U0001F512"), .tr(reason_key))
      if (is.null(extra)) {
        tagList(title_span, " ", lock_badge)
      } else {
        tagList(title_span, " ", extra, " ", lock_badge)
      }
    }

    output$step_title_qc <- renderUI({
      .render_step_title(
        "panel_qc",
        extra = bslib::tooltip(
          icon("circle-info"),
          .tr("Autocorrélation spatiale (Moran) — gènes spatialement variables")
        )
      )
    })
    output$step_title_cluster <- renderUI({ .render_step_title("panel_cluster") })
    output$step_title_deconv  <- renderUI({ .render_step_title("panel_deconv") })
    output$step_title_viz     <- renderUI({ .render_step_title("panel_viz") })
    output$step_title_multi   <- renderUI({ .render_step_title("panel_multi") })
    output$step_title_niche   <- renderUI({ .render_step_title("panel_niche") })
    output$step_title_export  <- renderUI({ .render_step_title("panel_export") })
    for (.st_nm in paste0("step_title_", c("qc", "cluster", "deconv", "viz", "multi", "niche", "export"))) {
      outputOptions(output, .st_nm, suspendWhenHidden = FALSE)
    }

    .ts_wf_last_panel <- shiny::reactiveVal("panel_pipeline")
    .spatial_sync_guard <- new.env(parent = emptyenv())
    .spatial_sync_guard$target <- NULL
    .spatial_sync_guard$until <- 0

    .activate_spatial_step <- function(panel, sync_accordion = TRUE, sync_results = TRUE) {
      if (is.null(panel) || !panel %in% .step_order) return(invisible(NULL))
      current_step_rv(panel)
      .ts_wf_last_panel(panel)
      shared_rv$active_tab <- .step_tab[[panel]] %||% panel
      sel <- .step_results[[panel]]
      arm_guard <- FALSE
      if (isTRUE(sync_results) && !is.null(sel) && !identical(isolate(input$results), sel)) {
        arm_guard <- TRUE
        try(nav_select(id = "results", selected = sel, session = session), silent = TRUE)
      }
      if (isTRUE(sync_accordion)) {
        arm_guard <- TRUE
        # P1-FLICKER FIX (retour opérateur 2026-11-18, mesuré sonde
        # scratch_p1_flicker_replay.R) : accordion_panel_set se comporte en
        # TOGGLE côté client sur ce multiple=FALSE — set(panneau déjà ouverte)
        # la FERME, et combiné au rouvreur P1 (ci-dessous) le couple
        # résultats↔étape oscillait en boucle (« Résumé pipeline » ↔ « 1. QC »
        # à l'infini en Spécialisé). open() est idempotent : rouvrir une
        # panneau déjà ouverte est un no-op, l'oscillateur converge.
        try(bslib::accordion_panel_open(id = "steps", values = panel, session = session), silent = TRUE)
      }
      if (arm_guard) {
        .spatial_sync_guard$target <- panel
        .spatial_sync_guard$until <- proc.time()[["elapsed"]] + 0.6
      }
      invisible(NULL)
    }

    observeEvent(input$steps, {
      # Defensive: bslib returns a vector of ALL open panels (or NULL). Take
      # the LAST one (most recently opened step) so a multiple-open regression
      # can never crash single-value indexing again.
      panels <- input$steps
      now_s <- proc.time()[["elapsed"]]
      if (is.null(panels) || length(panels) == 0) {
        if (identical(global_data$workflow_display_mode %||% "specialise", "specialise") &&
            now_s > .spatial_sync_guard$until) {
          try(bslib::accordion_panel_open(id = "steps", values = .ts_wf_last_panel(),
                                          session = session), silent = TRUE)
        }
        return(invisible(NULL))
      }
      panel <- utils::tail(panels, 1)
      if (length(panel) != 1 || is.na(panel) || !nzchar(panel)) return(invisible(NULL))
      if (now_s <= .spatial_sync_guard$until && !identical(panel, .spatial_sync_guard$target)) {
        return(invisible(NULL))
      }
      .ts_wf_last_panel(panel)
      # P1-FLICKER FIX : si l'accordéon affiche DÉJÀ l'étape courante, la
      # synchro résultats est déjà faite — ne renvoie AUCUN message client
      # (chaque message redondant est une source de course).
      if (identical(panel, isolate(current_step_rv())) &&
          identical(isolate(input$results), .step_results[[panel]])) {
        return(invisible(NULL))
      }
      .activate_spatial_step(panel, sync_accordion = FALSE, sync_results = TRUE)
    }, ignoreNULL = FALSE)

    observeEvent(input$results, {
      res_tab <- input$results
      if (is.null(res_tab) || length(res_tab) != 1L || is.na(res_tab)) return(invisible(NULL))
      panel <- .results_to_step[[res_tab]]
      if (is.null(panel) || identical(panel, isolate(current_step_rv()))) return(invisible(NULL))
      now_s <- proc.time()[["elapsed"]]
      if (now_s <= .spatial_sync_guard$until && !identical(panel, .spatial_sync_guard$target)) {
        return(invisible(NULL))
      }
      # P1-FLICKER FIX : l'accordéon affiche déjà la cible → ne le touche PAS
      # (le set/open redondant était le déclencheur de l'oscillation).
      open_now <- isolate(input$steps)
      acc_sync <- !(identical(utils::tail(open_now %||% character(0), 1), panel))
      .activate_spatial_step(panel, sync_accordion = acc_sync, sync_results = FALSE)
    }, ignoreInit = TRUE)

    observeEvent(input$niche_lr_controls_tabs, {
      sub_tab <- input$niche_lr_controls_tabs
      if (!is.null(sub_tab) && !identical(sub_tab, isolate(input$niche_lr_tabs))) {
        try(nav_select(id = "niche_lr_tabs", selected = sub_tab, session = session), silent = TRUE)
      }
    }, ignoreInit = TRUE)

    observeEvent(input$niche_lr_tabs, {
      sub_tab <- input$niche_lr_tabs
      if (!is.null(sub_tab) && !identical(sub_tab, isolate(input$niche_lr_controls_tabs))) {
        try(nav_select(id = "niche_lr_controls_tabs", selected = sub_tab, session = session), silent = TRUE)
      }
    }, ignoreInit = TRUE)

    observeEvent(input$export_report_controls_tabs, {
      sub_tab <- input$export_report_controls_tabs
      if (!is.null(sub_tab) && !identical(sub_tab, isolate(input$export_report_tabs))) {
        try(nav_select(id = "export_report_tabs", selected = sub_tab, session = session), silent = TRUE)
      }
    }, ignoreInit = TRUE)

    observeEvent(input$export_report_tabs, {
      sub_tab <- input$export_report_tabs
      if (!is.null(sub_tab) && !identical(sub_tab, isolate(input$export_report_controls_tabs))) {
        try(nav_select(id = "export_report_controls_tabs", selected = sub_tab, session = session), silent = TRUE)
      }
    }, ignoreInit = TRUE)

    # ── P1-ÉTAPE 3 (proposal 2026-11-15, défaut SPÉCIALISÉ — arbitrage
    # opérateur) : mode d'affichage { Spécialisé | Complet } du workflow
    # latéral. SPÉCIALISÉ = l'ancien Spatial (« je clique déconvolution,
    # il n'ouvre QUE déconvolution »). MÉCANIQUE : un style CSS RÉACTIF
    # (renderUI → re-envoyé au client à CHAQUE connexion, donc sans perte
    # au boot headless — MEASURÉ boot33 : les messages shinyjs envoyés
    # avant la connexion client sont PERDUS) masque les .accordion-item
    # portant data-value != étape ouverte ; AUCUN id/value changé (garde
    # drive) et la synchro bidirectionnelle résultats↔étape ci-dessus
    # garantit la navigation. COMPLET = style vide (statu quo option A).
    # Si TOUTES les étapes sont refermées, la dernière connue est
    # rouverte en Spécialisé — une étape est TOUJOURS visible.
    output$wf_mode_style <- renderUI({
      global_data$wf_mode_version  # re-rendu À CHAQUE émission client du radio (MEASURÉ boot33)
      mode <- global_data$workflow_display_mode %||% "specialise"
      if (identical(mode, "complet")) return(NULL)
      open <- .ts_wf_last_panel()
      tags$style(HTML(sprintf(
        "#%1$s > .accordion-item:not([data-value='%2$s']) { display: none; }",
        ns("steps"), open)))
    })
    # P1-ÉTAPE 3 (MEASURÉ boot34c) : l'output reste EN RECALCULING pour
    # toujours quand suspendu au boot (pane Spatial caché à la création de
    # session) — il ne s'exécute JAMAIS, même après resume. Sortie de
    # suspension : le style doit vivre à CHAQUE flush.
    outputOptions(output, "wf_mode_style", suspendWhenHidden = FALSE)

    output$active_step_breadcrumb_ui <- renderUI({
      global_data$language
      cur <- current_step_rv()
      idx <- match(cur, .step_order)
      if (is.na(idx)) idx <- 1L
      step_key <- .step_order[idx]
      lbl <- .tr(.step_labels[[step_key]])
      reason_key <- .step_lock_reason(step_key)
      div(
        class = "ts-spatial-step-bar",
        div(
          class = "d-flex align-items-center gap-2 text-truncate",
          span(class = "fw-semibold text-muted small text-truncate", lbl),
          if (!is.null(reason_key)) {
            span(class = "badge bg-warning-subtle text-warning-emphasis border border-warning-subtle text-truncate",
                 "\U0001F512 ", .tr(reason_key))
          }
        ),
        div(
          class = "d-flex align-items-center gap-1 flex-shrink-0",
          actionButton(ns("btn_prev_step"), NULL, icon = icon("chevron-left"),
                       class = paste("btn-sm btn-outline-secondary py-0 px-2",
                                     if (idx <= 1L) "disabled")),
          span(class = "text-muted small px-1", sprintf("%d / %d", idx, length(.step_order))),
          actionButton(ns("btn_next_step"), NULL, icon = icon("chevron-right"),
                       class = paste("btn-sm btn-outline-secondary py-0 px-2",
                                     if (idx >= length(.step_order)) "disabled"))
        )
      )
    })

    observeEvent(input$btn_prev_step, {
      idx <- match(isolate(current_step_rv()), .step_order)
      if (!is.na(idx) && idx > 1L) .activate_spatial_step(.step_order[idx - 1L])
    }, ignoreInit = TRUE)

    observeEvent(input$btn_next_step, {
      idx <- match(isolate(current_step_rv()), .step_order)
      if (!is.na(idx) && idx < length(.step_order)) .activate_spatial_step(.step_order[idx + 1L])
    }, ignoreInit = TRUE)
  })
}

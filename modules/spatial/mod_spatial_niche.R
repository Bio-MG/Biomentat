# =============================================================================
# modules/spatial/mod_spatial_niche.R — Niches spatiales (BuildNicheAssay-lite)
# =============================================================================
# v3 (vague 5 — Phase 6 stats, CORRIGE) : deux nouveaux sous-onglets,
#    additifs, zero changement de comportement pour "Composition par niche"/
#    "Effectifs par niche" ci-dessous :
#      - "Enrichissement (co-occurrence)" (B1) — squidpy nhood_enrichment()-
#        like : z-score de co-occurrence spatiale par paire de labels
#        (cluster/type cellulaire dominant/niche), via
#        R/utils_spatial_stats.R::spatial_neighborhood_enrichment().
#      - "Ripley's K (etiquetage aleatoire)" (B6) — pour UN label cible,
#        compare l'agregation spatiale observee a une enveloppe nulle
#        construite par randomisation des labels, via
#        R/utils_spatial_stats.R::ripley_k_random_labeling(). Le flag
#        `subsampled` est toujours affiche dans le titre du graphe (voir
#        handoff — important sur un cluster tres majoritaire).
#    Les DEUX fonctions sont deja pures et preloadees dans les daemons (voir
#    R/utils_spatial_async.R) -- ce module se contente de les appeler
#    directement depuis l'interieur du mirai::mirai(), meme pattern que ce
#    module utilise deja pour `compute_spatial_niches()`.
#    CORRECTIF (cette session) : la 1ere version livree de ce module
#    appelait des noms de fonction INVENTES (spatial_hotspots_gi,
#    spatial_ripley_k, arguments n_perms/target_label...) qui ne
#    correspondaient PAS a R/utils_spatial_stats.R -- fichier confirme par
#    l'utilisateur comme etant le bon (noms reels : n_perm, target_level,
#    ripley_k_random_labeling(), retour $curve/$enrichment/$matrix, etc.).
#    Corrige ici pour appeler EXACTEMENT ces noms/signatures.
#
# v2 (moyen terme — export/auto-pipeline, voir handoff_spatial_bio-mg.md) :
#    shared_rv$niche_params ecrit au moment du clic sur "Calculer les
#    niches" (miroir des parametres UI utilises) -- purement additif, lu
#    uniquement par mod_spatial_export.R (script R reproductible) ; zero
#    changement de comportement pour cet onglet.
#
# NEW (Phase 5 — seurat5_spatial_vignette_2.Rmd parity, section "Niche
# analysis", BuildNicheAssay()). See R/utils_spatial_niche.R for the full
# rationale and the compute_spatial_niches() implementation this module
# wires up.
#
# Input: a categorical group label the user already computed elsewhere in
# the app — either shared_rv$cluster_labels (tab 2, BANKSY-lite), a
# dominant-cell-type call derived from shared_rv$deconv_props (tab 3,
# RCTD/Label Transfer/STdeconvolve), or (for the 2 new sub-tabs only)
# shared_rv$niche_labels itself once computed.
#
# Output contract: shared_rv$niche_labels is a named character vector
# (id -> "N1".."N<k>"), DELIBERATELY the same shape as shared_rv$cluster_labels
# — this lets tab 4 (mod_spatial_viz.R) treat "niche" as just another
# color_by option, reusing 100% of its existing map/PNG/CSV/ROI machinery
# with a two-line addition there (dropdown entry + plot_df() branch) rather
# than duplicating any plotting code here. This module owns only the
# computation + the composition summary (interpretation aid).
# =============================================================================

mod_spatial_niche_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
      # SPATIAL-SIDEBAR-A (proposal 2026-11-14 — option A) : les 3 blocs
      # pédagogiques longs de ce panneau (le plus haut de la sidebar) sont
      # repliés en <details> (motif identique aux « Options avancees » du QC)
      # — contenu MOT POUR MOT inchangé, seul le conteneur change ; aucun
      # id de contrôle touché (garde-fou allowlist drive respecté).
      tags$details(
        tags$summary(style = "cursor:pointer; font-size:0.8rem; color:#666;",
                     bsicons::bs_icon("info-circle"), " ",
                     i18n$t("Qu'est-ce qu'une niche spatiale ?")),
        div(class = "alert alert-light mt-1", style = "font-size:0.8rem;",
            i18n$t("Regroupe les spots/cellules selon la COMPOSITION de leur voisinage spatial (quels clusters ou types cellulaires sont a proximite), pas selon leur propre expression — revele des regions definies par la coexistence de plusieurs populations (ex: interface tumeur/stroma, bordure d'un centre germinatif). Équivalent de Seurat::BuildNicheAssay()."))),

      uiOutput(ns("group_by_ui")),

      numericInput(ns("k_neighbors"), i18n$t("Voisins spatiaux (neighbors.k)"), 30, min = 5, max = 200, step = 5),
      numericInput(ns("n_niches"), i18n$t("Nombre de niches (niches.k)"), 5, min = 2, max = 20, step = 1),
      selectInput(
        ns("niche_method"),
        i18n$t("Méthode de segmentation des niches"),
        choices = c(
          "k-means (BuildNicheAssay)" = "kmeans",
          "MRF Bayésien (Potts / Visium HD)" = "mrf"
        ),
        selected = "kmeans"
      ),
      conditionalPanel(
        condition = sprintf("input['%s'] == 'mrf'", ns("niche_method")),
        numericInput(ns("mrf_beta"), i18n$t("Lissage spatial MRF (beta)"), value = 1.5, min = 0, max = 5, step = 0.25)
      ),

      bslib::input_task_button(ns("btn_niches"), i18n$t("Calculer les niches"),
                                icon = icon("diagram-project")),
      verbatimTextOutput(ns("niche_progress_text"), placeholder = TRUE),

      hr(),
      div(class = "alert alert-light", style = "font-size:0.8rem;",
          bsicons::bs_icon("eye"),
          " ",
          i18n$t("Une fois calculees, les niches sont disponibles comme option de coloration (\"Niche spatiale\") dans l'onglet \"4. Visualisation\" — fond histologique, export PNG/CSV et ROI fonctionnent avec, exactement comme pour un cluster.")),

      hr(),
      h6(i18n$t("Enrichissement de voisinage (co-occurrence)"), style = "font-weight:bold;"),
      tags$details(
        tags$summary(style = "cursor:pointer; font-size:0.8rem; color:#666;",
                     bsicons::bs_icon("hash"), " ",
                     i18n$t("Comment lire le z-score de co-occurrence ?")),
        div(class = "alert alert-light mt-1", style = "font-size:0.8rem;",
            i18n$t("Pour chaque paire de labels (cluster, type cellulaire dominant ou niche), compare le nombre de voisinages observes a une enveloppe nulle obtenue en melangeant les labels au hasard -- un z-score positif signale une co-occurrence spatiale (ex: interface tumeur/stroma), negatif une exclusion mutuelle."))),
      uiOutput(ns("group_by_enrich_ui")),
      numericInput(ns("k_neighbors_enrich"), i18n$t("Voisins spatiaux (k)"), 30, min = 5, max = 200, step = 5),
      numericInput(ns("n_perm_enrich"), i18n$t("Permutations (enveloppe nulle)"), 200, min = 50, max = 1000, step = 50),
      bslib::input_task_button(ns("btn_enrichment"), i18n$t("Calculer l'enrichissement"),
                                icon = icon("hashtag")),
      verbatimTextOutput(ns("enrichment_progress_text"), placeholder = TRUE),

      hr(),
      h6(i18n$t("Ripley's K (etiquetage aleatoire)"), style = "font-weight:bold;"),
      tags$details(
        tags$summary(style = "cursor:pointer; font-size:0.8rem; color:#666;",
                     bsicons::bs_icon("bullseye"), " ",
                     i18n$t("Qu'est-ce que l'etiquetage aleatoire (Ripley's K) ?")),
        div(class = "alert alert-light mt-1", style = "font-size:0.8rem;",
            i18n$t("Pour UN label cible, compare son agregation spatiale observee a une enveloppe nulle obtenue en reshufflant QUI porte ce label parmi les mêmes positions (etiquetage aleatoire) -- adaptation usuelle en transcriptomique spatiale (le tissu entier est la fenetre, pas un processus de Poisson) plutot qu'un vrai test CSR/spatstat."))),
      uiOutput(ns("group_by_ripley_ui")),
      uiOutput(ns("ripley_target_ui")),
      tags$details(
        tags$summary(style = "cursor:pointer; font-size:0.8rem; color:#666;",
                     i18n$t("Options avancees (permutations / sous-échantillonnage RAM)")),
        div(class = "mt-2",
            numericInput(ns("n_perm_ripley"), i18n$t("Permutations (enveloppe nulle)"), 199, min = 49, max = 499, step = 10),
            numericInput(ns("max_total_ripley"), i18n$t("Max elements consideres (RAM)"), 6000, min = 1000, max = 20000, step = 500),
            numericInput(ns("max_target_ripley"), i18n$t("Max points cible testes"), 2000, min = 500, max = 10000, step = 500),
            div(class = "text-muted", style = "font-size:0.8rem;",
                i18n$t("Le calcul des distances par paires est en O(n^2) -- ces plafonds evitent une explosion RAM/temps sur un cluster très majoritaire ou un gros jeu de données. Le titre du graphe indique si un sous-échantillonnage a ete applique."))
        )
      ),
      bslib::input_task_button(ns("btn_ripley"), i18n$t("Calculer Ripley's K"),
                                icon = icon("chart-line")),
      verbatimTextOutput(ns("ripley_progress_text"), placeholder = TRUE),

      hr(),
      h6(i18n$t("Voisinage probabiliste (hoodscanR)"), style = "font-weight:bold;"),
      uiOutput(ns("group_by_hood_ui")),
      numericInput(ns("k_hoodscan"), i18n$t("Voisins spatiaux (k) — hoodscanR"), 30, min = 5, max = 200, step = 5),
      numericInput(ns("n_clusters_hoodscan"), i18n$t("Nombre de clusters (k)"), 5, min = 2, max = 20, step = 1),
      bslib::input_task_button(ns("btn_hoodscan"), i18n$t("Analyser avec hoodscanR"),
                                icon = icon("braille")),
      div(class = "mt-2",
          actionButton(ns("btn_hoodscan_push_viz"), i18n$t("Projeter sur la carte (onglet 4)"),
                       icon = icon("map-pin"), class = "btn-sm btn-outline-primary w-100")),
      verbatimTextOutput(ns("hoodscan_progress_text"), placeholder = TRUE),

      hr(),
      h6(i18n$t("Autocorrélation spatiale (Voyager)"), style = "font-weight:bold;"),
      selectInput(
        ns("voyager_method"),
        i18n$t("Métrique spatiale (Voyager)"),
        choices = c(
          "Moran's I (global)" = "moran",
          "Local Moran / LISA" = "localmoran",
          "Geary's C" = "geary",
          "Lee's L (bivarié)" = "lee"
        ),
        selected = "moran"
      ),
      selectizeInput(ns("voyager_features"), i18n$t("Gènes (vide = top 8 variables)"),
                     choices = character(0), multiple = TRUE, width = "100%"),
      numericInput(ns("k_voyager"), i18n$t("Voisins spatiaux (k) — Voyager"), 15, min = 4, max = 100, step = 1),
      bslib::input_task_button(ns("btn_voyager"), i18n$t("Calculer (Voyager)"),
                               icon = icon("wave-square")),
      verbatimTextOutput(ns("voyager_progress_text"), placeholder = TRUE)
  )
}

mod_spatial_niche_ui <- function(id) {
  ns <- NS(id)
    navset_card_underline(
      nav_panel(i18n$t("Composition par niche"),
                card_body(
                  fillable = FALSE,
                  div(class = "alert alert-light small mb-2",
                      i18n$t("Composition moyenne (proportion de chaque cluster/type cellulaire) au sein du voisinage de chaque niche — utilisez ceci pour interpreter biologiquement chaque niche (ex: \"Niche 2 = frontiere tumeur/immun\").")),
                  div(class = "d-flex justify-content-end mb-2",
                      downloadButton(ns("dl_niche_comp_png"), i18n$t("Export PNG"), class = "btn-sm btn-outline-primary")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("niche_composition_plot"), height = "420px"))),
                  DT::DTOutput(ns("niche_composition_table"))
                )),

      nav_panel(i18n$t("Effectifs par niche"),
                DT::DTOutput(ns("niche_sizes_table"))),

      nav_panel(i18n$t("Enrichissement (co-occurrence)"),
                card_body(
                  fillable = FALSE,
                  div(class = "alert alert-light small mb-2",
                      i18n$t("z-score de co-occurrence spatiale par paire de labels -- positif = co-occurrence (voisinage frequent), negatif = exclusion mutuelle.")),
                  div(class = "d-flex justify-content-end mb-2",
                      downloadButton(ns("dl_enrichment_png"), i18n$t("Export PNG"), class = "btn-sm btn-outline-primary")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("enrichment_heatmap"), height = "500px"))),
                  DT::DTOutput(ns("enrichment_table"))
                )),

      nav_panel(i18n$t("Ripley's K (agregation spatiale)"),
                card_body(
                  fillable = FALSE,
                  div(class = "alert alert-light small mb-2",
                      i18n$t("Ligne + points = K(r) observe pour le label cible (couleur = significativite). Bande grise = enveloppe a 95% sous etiquetage aleatoire. Au-dessus = agregation spatiale ; en-dessous = dispersion.")),
                  div(class = "d-flex justify-content-end mb-2",
                      downloadButton(ns("dl_ripley_png"), i18n$t("Export PNG"), class = "btn-sm btn-outline-primary")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("ripley_plot"), height = "500px")))
                )),

      nav_panel(i18n$t("Voisinage probabiliste (hoodscanR)"),
                card_body(
                  fillable = FALSE,
                  div(class = "d-flex justify-content-end mb-2",
                      downloadButton(ns("dl_hoodscan_csv"), i18n$t("Exporter CSV"), class = "btn-sm btn-outline-secondary")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("hoodscan_colocal_plot"), height = "460px"))),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("hoodscan_entropy_plot"), height = "340px"))),
                  DT::DTOutput(ns("hoodscan_table"))
                )),

      nav_panel(i18n$t("Autocorrélation spatiale (Voyager)"),
                card_body(
                  fillable = FALSE,
                  div(class = "d-flex justify-content-end gap-1 mb-2",
                      downloadButton(ns("dl_voyager_png"), i18n$t("Export PNG"), class = "btn-sm btn-outline-primary"),
                      downloadButton(ns("dl_voyager_csv"), i18n$t("Exporter CSV"), class = "btn-sm btn-outline-secondary")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("voyager_plot"), height = "460px"))),
                  DT::DTOutput(ns("voyager_table"))
                )),

      nav_panel(i18n$t("Proximité cellulaire (Giotto)"),
                card_body(
                  fillable = FALSE,
                  div(class = "alert alert-light small mb-2",
                      i18n$t("Enrichissement de proximité par permutation entre paires de types cellulaires (k plus proches voisins).")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("spatial_proximity_plot"), height = "460px"))),
                  DT::DTOutput(ns("spatial_proximity_table"))
                )),

      nav_panel(i18n$t("Échelles & Variogrammes"),
                card_body(
                  fillable = FALSE,
                  div(class = "alert alert-light small mb-2",
                      i18n$t("Quadrant local LISA Moran (HH/LL/HL/LH) et semivariogramme empirique isotrope/anisotrope (4 secteurs directionnels).")),
                  div(class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                      uiOutput(ns("lit10_feature_ui")),
                      numericInput(ns("lit10_k"), i18n$t("Voisins (k)"), value = 8L, min = 3L, max = 30L, step = 1L, width = "110px"),
                      numericInput(ns("lit10_bins"), i18n$t("Classes distance"), value = 12L, min = 5L, max = 25L, step = 1L, width = "130px")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("lit10_lisa_plot"), height = "420px"))),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("lit10_variogram_plot"), height = "520px")))
                )),

      nav_panel(i18n$t("Gradients d'interface & Cross-L(r)"),
                card_body(
                  fillable = FALSE,
                  div(class = "alert alert-light small mb-2",
                      i18n$t("Cross-L(r) multi-échelle & co-occurrence conditionnelle entre deux populations cellulaires, et profils de gradients géniques le long de la distance signée à la frontière.")),
                  div(class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                      uiOutput(ns("lit12_type_a_ui")),
                      uiOutput(ns("lit12_type_b_ui"))),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("lit12_cross_l_plot"), height = "420px"))),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("lit12_gradient_plot"), height = "420px")))
                ))
    )
}

mod_spatial_niche_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Session-scoped scalar translation (plain strings, never HTML spans).
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # i18n: push translated labels on every language change (values never
    # change; task buttons & static HTML switch via the client-side JS shim;
    # the group-by dropdowns below are renderUI-built and rebuild themselves).
    observeEvent(global_data$language, {
      updateNumericInput(session, "k_neighbors",
                         label = .tr("Voisins spatiaux (neighbors.k)"))
      updateNumericInput(session, "n_niches",
                         label = .tr("Nombre de niches (niches.k)"))
      updateSelectInput(session, "niche_method",
                        label = .tr("Méthode de segmentation des niches"))
      updateNumericInput(session, "mrf_beta",
                         label = .tr("Lissage spatial MRF (beta)"))
      updateNumericInput(session, "k_neighbors_enrich",
                         label = .tr("Voisins spatiaux (k)"))
      updateNumericInput(session, "n_perm_enrich",
                         label = .tr("Permutations (enveloppe nulle)"))
      updateNumericInput(session, "n_perm_ripley",
                         label = .tr("Permutations (enveloppe nulle)"))
      updateNumericInput(session, "max_total_ripley",
                         label = .tr("Max elements consideres (RAM)"))
      updateNumericInput(session, "max_target_ripley",
                         label = .tr("Max points cible testes"))
      updateNumericInput(session, "k_hoodscan",
                         label = .tr("Voisins spatiaux (k) — hoodscanR"))
      updateNumericInput(session, "n_clusters_hoodscan",
                         label = .tr("Nombre de clusters (k)"))
      updateSelectInput(session, "voyager_method",
                        label = .tr("Métrique spatiale (Voyager)"))
      updateSelectizeInput(session, "voyager_features",
                           label = .tr("Gènes (vide = top 8 variables)"))
      updateNumericInput(session, "k_voyager",
                         label = .tr("Voisins spatiaux (k) — Voyager"))
    }, ignoreInit = TRUE)

    log_file <- spatial_log_path(session, "niche")
    tracker  <- create_reactive_tracker(session, log_file)

    # ── Which categorical grouping can we build niches from? (unchanged --
    # niches themselves are never grouped by an existing niche) ───────────
    output$group_by_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      choices <- c()
      if (!is.null(shared_rv$cluster_labels)) choices[.tr("Cluster spatial (BANKSY-lite, onglet 2)")] <- "cluster"
      if (!is.null(shared_rv$deconv_props))    choices[.tr("Type cellulaire dominant (deconvolution, onglet 3)")] <- "deconv"
      if (length(choices) == 0) {
        return(div(class = "alert alert-warning", style = "font-size:0.8rem;",
                    .tr("Calculez d'abord un clustering (onglet 2) ou une deconvolution (onglet 3) pour disposer d'un regroupement categoriel utilisable comme base des niches.")))
      }
      selectInput(ns("group_by"), .tr("Regroupement de base"), choices = choices)
    })

    niche_task <- ExtendedTask$new(function(coords, group_labels, k_neighbors, n_niches,
                                            method = "kmeans", mrf_beta = 1.5, log_file = NULL) {
      mirai::mirai(
        {
          if (identical(method, "mrf")) {
            compute_spatial_niches_mrf(coords = coords, group_labels = group_labels,
                                       k_neighbors = k_neighbors, n_niches = n_niches,
                                       beta = mrf_beta, log_file = log_file)
          } else {
            compute_spatial_niches(coords = coords, group_labels = group_labels,
                                   k_neighbors = k_neighbors, n_niches = n_niches,
                                   log_file = log_file)
          }
        },
        coords = coords, group_labels = group_labels, k_neighbors = k_neighbors,
        n_niches = n_niches, method = method, mrf_beta = mrf_beta,
        log_file = log_file, .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(niche_task, "btn_niches")

    observeEvent(input$btn_niches, {
      req(global_data$spatial_obj$coords, input$group_by)

      group_labels <- if (identical(input$group_by, "cluster")) {
        req(shared_rv$cluster_labels)
        shared_rv$cluster_labels
      } else {
        req(shared_rv$deconv_props)
        dominant_group_labels(shared_rv$deconv_props)
      }

      method <- input$niche_method %||% "kmeans"
      mrf_beta <- input$mrf_beta %||% 1.5
      reset_log(log_file)
      # v2 (export/script reproductible) : miroir des parametres UTILISES,
      # lu uniquement par mod_spatial_export.R -- purement additif.
      shared_rv$niche_params <- list(
        group_by = input$group_by,
        k_neighbors = input$k_neighbors,
        n_niches = input$n_niches,
        method = method,
        mrf_beta = mrf_beta
      )
      niche_task$invoke(
        coords       = global_data$spatial_obj$coords,
        group_labels = group_labels,
        k_neighbors  = input$k_neighbors,
        n_niches     = input$n_niches,
        method       = method,
        mrf_beta     = mrf_beta,
        log_file     = log_file
      )
    })

    observeEvent(niche_task$status(), {
      if (niche_task$status() == "success") {
        res <- niche_task$result()
        shared_rv$niche_labels      <- stats::setNames(res$assignments$niche, res$assignments$id)
        shared_rv$niche_composition <- res$niche_composition
        msg <- .t_fmt(.tr("Niches calculées : {n} niches sur {total} elements."),
                      n = length(unique(shared_rv$niche_labels)),
                      total = length(shared_rv$niche_labels))
        if (identical(res$method, "bayesian_mrf") && !is.null(res$spatial_coherence)) {
          msg <- paste0(msg, sprintf(" (MRF coherence=%.3f)", res$spatial_coherence))
        }
        showNotification(msg, type = "message", duration = 5)
      } else if (niche_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(niche_task)
        showNotification(
          .tr("Erreur pendant le calcul des niches — voir le log. Essayez 'Reinitialiser les daemons' dans l'entete Spatial puis relancez."),
          type = "error", duration = 10)
      }
    })

    output$niche_progress_text <- renderText({
      global_data$language  # i18n: re-render on language switch
      lines <- tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })

    # ── Composition heatmap (niche x groupe, proportion moyenne) ──────────
    .make_niche_comp_plot <- function() {
      req(shared_rv$niche_composition)
      df <- shared_rv$niche_composition
      long <- reshape2::melt(df, id.vars = "niche", variable.name = "groupe", value.name = "proportion")
      ggplot2::ggplot(long, ggplot2::aes(x = groupe, y = niche, fill = proportion)) +
        ggplot2::geom_tile() +
        spatial_continuous_scale(shared_rv, aesthetic = "fill", limits = c(0, 1)) +
        ts_theme("minimal", 12) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(x = NULL, y = NULL, fill = .tr("Proportion\nmoyenne"))
    }
    output$niche_composition_plot <- renderPlot({
      global_data$language  # i18n: re-render on language switch
      .make_niche_comp_plot()
    })
    output$dl_niche_comp_png <- downloadHandler(
      filename = function() sprintf("spatial_niche_composition_%s.png", format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        p <- .make_niche_comp_plot()
        ggplot2::ggsave(file, plot = p, width = 9, height = 6, dpi = 300)
      }
    )

    output$niche_composition_table <- DT::renderDT({
      req(shared_rv$niche_composition)
      df <- shared_rv$niche_composition
      val_cols <- setdiff(colnames(df), "niche")
      if (length(val_cols) > 1L) {
        num_vals <- suppressWarnings(as.numeric(val_cols))
        val_cols <- val_cols[order(is.na(num_vals), num_vals, val_cols)]
        df <- df[, c("niche", val_cols), drop = FALSE]
      }
      # §H.10b (qualification 2026-11-14) : UNE colonne PAR cluster/type
      # cellulaire (dynamique) — 2e table la plus large. scroll_x = TRUE est
      # le combo DOCUMENTÉ SÛR (le glitch 2H/O28 exige filter = "top", ici
      # "none").
      ts_datatable(df, page_length = 15L,
                   filename_base = "spatial_niche_composition", filter = "none",
                   scroll_x = TRUE) |>
        DT::formatRound(val_cols, 3)
    })

    output$niche_sizes_table <- DT::renderDT({
      global_data$language  # i18n: re-render on language switch
      req(shared_rv$niche_labels)
      tab <- as.data.frame(table(niche = shared_rv$niche_labels), stringsAsFactors = FALSE)
      colnames(tab) <- c(.tr("Niche"), .tr("Effectif"))
      ts_datatable(tab, page_length = 15L, filename_base = "spatial_niche_sizes",
                   filter = "none", scroll_x = FALSE)
    })

    # =========================================================================
    # B1/B6 (vague 5) — shared "which categorical grouping is available"
    # helper, extended to ALSO offer niches themselves (unlike group_by_ui
    # above, on purpose -- testing enrichment/aggregation OF the niches you
    # just computed is a natural next question once they exist).
    # =========================================================================
    .group_choices <- function() {
      choices <- c()
      if (!is.null(shared_rv$cluster_labels)) choices[.tr("Cluster spatial (BANKSY-lite, onglet 2)")] <- "cluster"
      if (!is.null(shared_rv$deconv_props))    choices[.tr("Type cellulaire dominant (deconvolution, onglet 3)")] <- "deconv"
      if (!is.null(shared_rv$niche_labels))    choices[.tr("Niche spatiale (ci-dessus)")] <- "niche"
      choices
    }
    .resolve_group_labels <- function(key) {
      switch(key,
        "cluster" = shared_rv$cluster_labels,
        "deconv"  = if (!is.null(shared_rv$deconv_props)) dominant_group_labels(shared_rv$deconv_props) else NULL,
        "niche"   = shared_rv$niche_labels,
        NULL)
    }

    # -------------------------------------------------------------------------
    # B1. Neighborhood enrichment (co-occurrence) —
    # spatial_neighborhood_enrichment(coords, group_labels, k_neighbors, n_perm,
    # log_file) -> list(enrichment = data.frame(from, to, observed, z_score),
    # matrix =, levels =, k_neighbors =, n_perm =)
    # -------------------------------------------------------------------------
    output$group_by_enrich_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      choices <- .group_choices()
      if (length(choices) == 0) {
        return(div(class = "alert alert-warning", style = "font-size:0.8rem;",
                    .tr("Calculez d'abord un clustering, une deconvolution ou des niches pour disposer d'un regroupement categoriel.")))
      }
      selectInput(ns("group_by_enrich"), .tr("Regroupement"), choices = choices)
    })

    enrich_log_file <- spatial_log_path(session, "enrichment")
    enrich_tracker  <- create_reactive_tracker(session, enrich_log_file)

    enrichment_task <- ExtendedTask$new(function(coords, group_labels, k_neighbors, n_perm, log_file) {
      mirai::mirai(
        {
          spatial_neighborhood_enrichment(coords = coords, group_labels = group_labels,
                                           k_neighbors = k_neighbors, n_perm = n_perm,
                                           log_file = log_file)
        },
        coords = coords, group_labels = group_labels, k_neighbors = k_neighbors,
        n_perm = n_perm, log_file = log_file, .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(enrichment_task, "btn_enrichment")

    observeEvent(input$btn_enrichment, {
      req(global_data$spatial_obj$coords, input$group_by_enrich)
      group_labels <- .resolve_group_labels(input$group_by_enrich)
      req(group_labels)

      reset_log(enrich_log_file)
      shared_rv$enrichment_params <- list(group_by = input$group_by_enrich,
                                          k_neighbors = input$k_neighbors_enrich,
                                          n_perm = input$n_perm_enrich)
      enrichment_task$invoke(
        coords = global_data$spatial_obj$coords, group_labels = group_labels,
        k_neighbors = input$k_neighbors_enrich, n_perm = input$n_perm_enrich,
        log_file = enrich_log_file
      )
    })

    observeEvent(enrichment_task$status(), {
      if (enrichment_task$status() == "success") {
        shared_rv$enrichment_result <- enrichment_task$result()
        showNotification(.tr("Enrichissement de voisinage calcule."), type = "message", duration = 4)
      } else if (enrichment_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(enrichment_task)
        showNotification(
          .tr("Erreur pendant le calcul de l'enrichissement — voir le log. Essayez 'Reinitialiser les daemons' puis relancez."),
          type = "error", duration = 10)
      }
    })

    output$enrichment_progress_text <- renderText({
      global_data$language  # i18n: re-render on language switch
      lines <- enrich_tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })

    .make_enrichment_heatmap <- function() {
      req(shared_rv$enrichment_result)
      df <- shared_rv$enrichment_result$enrichment
      ggplot2::ggplot(df, ggplot2::aes(x = to, y = from, fill = z_score)) +
        ggplot2::geom_tile() +
        ggplot2::geom_text(ggplot2::aes(label = ifelse(is.na(z_score), "", sprintf("%.1f", z_score))), size = 3) +
        spatial_diverging_scale(shared_rv, aesthetic = "fill", na.value = "grey85") +
        ts_theme("minimal", 12) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(x = .tr("Voisin"), y = .tr("Origine"), fill = "z-score",
                      title = sprintf(.tr("Enrichissement de voisinage (k=%d, %d permutations)"),
                                       shared_rv$enrichment_result$k_neighbors,
                                       shared_rv$enrichment_result$n_perm))
    }
    output$enrichment_heatmap <- renderPlot({
      global_data$language  # i18n: re-render on language switch
      .make_enrichment_heatmap()
    })
    output$dl_enrichment_png <- downloadHandler(
      filename = function() sprintf("spatial_niche_enrichment_%s.png", format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        p <- .make_enrichment_heatmap()
        ggplot2::ggsave(file, plot = p, width = 9, height = 7, dpi = 300)
      }
    )

    output$enrichment_table <- DT::renderDT({
      req(shared_rv$enrichment_result)
      df <- shared_rv$enrichment_result$enrichment
      df <- df[order(-abs(df$z_score)), ]
      ts_datatable(df, page_length = 15L, filename_base = "spatial_niche_enrichment",
                   filter = "none") |>
        DT::formatRound("z_score", 2)
    })

    # -------------------------------------------------------------------------
    # B6. Ripley's K (etiquetage aleatoire) —
    # ripley_k_random_labeling(coords, group_labels, target_level, n_perm,
    # max_total, max_target, log_file) -> list(curve = data.frame(r,
    # k_observed, k_perm_mean, k_perm_lo, k_perm_hi, signif), target_level =,
    # n_target =, n_total =, n_perm =, subsampled =)
    # -------------------------------------------------------------------------
    output$group_by_ripley_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      choices <- .group_choices()
      if (length(choices) == 0) {
        return(div(class = "alert alert-warning", style = "font-size:0.8rem;",
                    .tr("Calculez d'abord un clustering, une deconvolution ou des niches pour disposer d'un regroupement categoriel.")))
      }
      selectInput(ns("group_by_ripley"), .tr("Regroupement"), choices = choices)
    })

    output$ripley_target_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      req(input$group_by_ripley)
      labs <- .resolve_group_labels(input$group_by_ripley)
      req(labs)
      lv <- sort(unique(as.character(labs)))
      validate(need(length(lv) > 0, .tr("Aucun niveau disponible pour ce regroupement.")))
      selectInput(ns("ripley_target"), .tr("Cluster / type cible"), choices = lv)
    })

    ripley_log_file <- spatial_log_path(session, "ripley")
    ripley_tracker  <- create_reactive_tracker(session, ripley_log_file)

    ripley_task <- ExtendedTask$new(function(coords, group_labels, target_level, n_perm,
                                              max_total, max_target, log_file) {
      mirai::mirai(
        {
          ripley_k_random_labeling(coords = coords, group_labels = group_labels,
                                   target_level = target_level, n_perm = n_perm,
                                   max_total = max_total, max_target = max_target,
                                   log_file = log_file)
        },
        coords = coords, group_labels = group_labels, target_level = target_level,
        n_perm = n_perm, max_total = max_total, max_target = max_target,
        log_file = log_file, .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(ripley_task, "btn_ripley")

    observeEvent(input$btn_ripley, {
      req(global_data$spatial_obj$coords, input$group_by_ripley, input$ripley_target)
      group_labels <- .resolve_group_labels(input$group_by_ripley)
      req(group_labels)

      reset_log(ripley_log_file)
      shared_rv$ripley_params <- list(group_by = input$group_by_ripley, target = input$ripley_target,
                                      n_perm = input$n_perm_ripley, max_total = input$max_total_ripley,
                                      max_target = input$max_target_ripley)
      ripley_task$invoke(
        coords = global_data$spatial_obj$coords, group_labels = group_labels,
        target_level = input$ripley_target, n_perm = input$n_perm_ripley,
        max_total = as.integer(input$max_total_ripley), max_target = as.integer(input$max_target_ripley),
        log_file = ripley_log_file
      )
    })

    observeEvent(ripley_task$status(), {
      if (ripley_task$status() == "success") {
        shared_rv$ripley_result <- ripley_task$result()
        showNotification(.tr("Ripley's K calcule."), type = "message", duration = 4)
      } else if (ripley_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(ripley_task)
        showNotification(
          .tr("Erreur pendant le calcul de Ripley's K — voir le log. Essayez 'Reinitialiser les daemons' puis relancez."),
          type = "error", duration = 10)
      }
    })

    output$ripley_progress_text <- renderText({
      global_data$language  # i18n: re-render on language switch
      lines <- ripley_tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })

    .make_ripley_plot <- function() {
      req(shared_rv$ripley_result)
      res <- shared_rv$ripley_result
      df  <- res$curve
      title_txt <- sprintf(.tr("Ripley's K -- '%s' (%s/%s elements)%s"),
                           res$target_level, format(res$n_target, big.mark = ","),
                           format(res$n_total, big.mark = ","),
                           if (isTRUE(res$subsampled)) .tr("-- SOUS-ECHANTILLONNE") else "")
      rip_cols <- spatial_ripley_colors(shared_rv)
      ggplot2::ggplot(df, ggplot2::aes(x = r)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = k_perm_lo, ymax = k_perm_hi), fill = "grey80", alpha = 0.6) +
        ggplot2::geom_line(ggplot2::aes(y = k_perm_mean), color = "grey40", linetype = "dashed") +
        ggplot2::geom_line(ggplot2::aes(y = k_observed), color = unname(rip_cols[1] %||% "#D55E00"), linewidth = 1) +
        ggplot2::geom_point(ggplot2::aes(y = k_observed, color = signif), size = 2.8) +
        ggplot2::scale_color_manual(values = rip_cols) +
        ts_theme("minimal", 12) +
        ggplot2::labs(x = .tr("Rayon r"), y = "K(r)", color = .tr("Significativite"), title = title_txt,
                      subtitle = .tr("Bande grise = enveloppe 95% (etiquetage aleatoire)"))
    }
    output$ripley_plot <- renderPlot({
      global_data$language  # i18n: re-render on language switch
      .make_ripley_plot()
    })
    output$dl_ripley_png <- downloadHandler(
      filename = function() sprintf("spatial_ripley_k_%s.png", format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        p <- .make_ripley_plot()
        ggplot2::ggsave(file, plot = p, width = 9, height = 6, dpi = 300)
      }
    )

    # ── H-10 : hoodscanR Probabilistic Neighborhood Scanning ─────────────────
    output$group_by_hood_ui <- renderUI({
      global_data$language
      choices <- .group_choices()
      if (length(choices) == 0) {
        return(div(class = "alert alert-warning", style = "font-size:0.8rem;",
                    .tr("Calculez d'abord un clustering, une deconvolution ou des niches pour disposer d'un regroupement categoriel.")))
      }
      selectInput(ns("group_by_hood"), .tr("Regroupement"), choices = choices)
    })

    hoodscan_log_file <- spatial_log_path(session, "hoodscan")
    hoodscan_tracker  <- create_reactive_tracker(session, hoodscan_log_file)

    hoodscan_task <- ExtendedTask$new(function(coords, group_labels, k, n_clusters, log_file) {
      mirai::mirai(
        {
          compute_spatial_hoodscan(
            coords = coords,
            group_labels = group_labels,
            k = k,
            n_clusters = n_clusters,
            log_file = log_file
          )
        },
        coords = coords, group_labels = group_labels,
        k = k, n_clusters = n_clusters, log_file = log_file,
        .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(hoodscan_task, "btn_hoodscan")

    observeEvent(input$btn_hoodscan, {
      req(global_data$spatial_obj$coords, input$group_by_hood)
      group_labels <- .resolve_group_labels(input$group_by_hood)
      req(group_labels)
      reset_log(hoodscan_log_file)
      hoodscan_task$invoke(
        coords = global_data$spatial_obj$coords,
        group_labels = group_labels,
        k = as.integer(input$k_hoodscan %||% 30L),
        n_clusters = as.integer(input$n_clusters_hoodscan %||% 5L),
        log_file = hoodscan_log_file
      )
    })

    observeEvent(hoodscan_task$status(), {
      if (hoodscan_task$status() == "success") {
        shared_rv$hoodscan_result <- hoodscan_task$result()
        showNotification(.tr("Analyse hoodscanR terminée."), type = "message", duration = 4)
      } else if (hoodscan_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(hoodscan_task)
        showNotification(
          .tr("Erreur pendant hoodscanR — voir le log. Essayez 'Reinitialiser les daemons' puis relancez."),
          type = "error", duration = 10)
      }
    })

    observeEvent(input$btn_hoodscan_push_viz, {
      res <- shared_rv$hoodscan_result
      req(res, is.data.frame(res$assignments), nrow(res$assignments) > 0L)
      shared_rv$niche_labels <- stats::setNames(res$assignments$hood_cluster, res$assignments$id)
      showNotification(.tr("Clusters hoodscanR projetés sur l'onglet 4 (Niche spatiale)."),
                       type = "message", duration = 4)
    })

    output$hoodscan_progress_text <- renderText({
      global_data$language
      lines <- hoodscan_tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })

    output$hoodscan_colocal_plot <- renderPlot({
      global_data$language
      req(shared_rv$hoodscan_result)
      plot_spatial_hoodscan_colocal(
        shared_rv$hoodscan_result$colocal_matrix,
        title = .tr("Co-localisation probabiliste (hoodscanR)")
      )
    })

    output$hoodscan_entropy_plot <- renderPlot({
      global_data$language
      req(shared_rv$hoodscan_result)
      plot_spatial_hoodscan_entropy(
        shared_rv$hoodscan_result$assignments,
        title = .tr("Entropie & perplexité de voisinage")
      )
    })

    output$hoodscan_table <- DT::renderDT({
      req(shared_rv$hoodscan_result)
      ts_datatable(shared_rv$hoodscan_result$cluster_summary, page_length = 10L)
    })

    output$dl_hoodscan_csv <- downloadHandler(
      filename = function() sprintf("hoodscanr_assignments_%s.csv", format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        req(shared_rv$hoodscan_result)
        utils::write.csv(shared_rv$hoodscan_result$assignments, file, row.names = FALSE)
      }
    )

    # ── H-11 : Voyager Spatial Autocorrelation ──────────────────────────────
    observe({
      sk <- global_data$spatial_obj$sketch
      genes <- if (!is.null(sk)) rownames(sk) else character(0)
      updateSelectizeInput(session, "voyager_features", choices = utils::head(genes, 500L), server = TRUE)
    })

    voyager_log_file <- spatial_log_path(session, "voyager")
    voyager_tracker  <- create_reactive_tracker(session, voyager_log_file)

    voyager_task <- ExtendedTask$new(function(coords, expr_mat, features, k_neighbors, method, log_file) {
      mirai::mirai(
        {
          compute_spatial_voyager_autocorr(
            coords = coords,
            expr_mat = expr_mat,
            features = features,
            k_neighbors = k_neighbors,
            method = method,
            log_file = log_file
          )
        },
        coords = coords, expr_mat = expr_mat, features = features,
        k_neighbors = k_neighbors, method = method, log_file = log_file,
        .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(voyager_task, "btn_voyager")

    voyager_req_feats <- reactiveVal(character(0))
    observeEvent(input$btn_voyager, {
      req(global_data$spatial_obj$coords, global_data$spatial_obj$sketch)
      sk <- global_data$spatial_obj$sketch
      lyr <- if ("data" %in% SeuratObject::Layers(sk)) "data" else SeuratObject::Layers(sk)[1L]
      mat_full <- SeuratObject::LayerData(sk, layer = lyr)
      feats <- input$voyager_features
      if (is.null(feats) || length(feats) == 0L) {
        varg <- tryCatch(SeuratObject::VariableFeatures(sk), error = function(e) character(0))
        if (length(varg) >= 2L) {
          feats <- utils::head(intersect(varg, rownames(mat_full)), 8L)
        } else {
          cand <- utils::head(rownames(mat_full), 150L)
          sub_cand <- mat_full[cand, , drop = FALSE]
          if (inherits(sub_cand, "sparseMatrix") &&
              ("x" %in% methods::slotNames(sub_cand)) && !anyNA(sub_cand@x)) {
            n_col <- ncol(sub_cand)
            if (n_col <= 1L) {
              vars <- stats::setNames(rep(NA_real_, nrow(sub_cand)), rownames(sub_cand))
            } else {
              mu <- Matrix::rowMeans(sub_cand)
              vars <- (Matrix::rowSums(sub_cand^2) - n_col * mu^2) / (n_col - 1L)
              vars[vars < 0 & vars > -1e-12] <- 0
              names(vars) <- rownames(sub_cand)
            }
          } else {
            vars <- apply(sub_cand, 1L, stats::var, na.rm = TRUE)
          }
          feats <- names(utils::head(sort(vars[is.finite(vars) & vars > 0], decreasing = TRUE), 8L))
        }
      }
      req(length(feats) > 0L)
      sub_mat <- as.matrix(mat_full[intersect(feats, rownames(mat_full)), , drop = FALSE])
      voyager_req_feats(as.character(feats))
      reset_log(voyager_log_file)
      voyager_task$invoke(
        coords = global_data$spatial_obj$coords,
        expr_mat = sub_mat,
        features = rownames(sub_mat),
        k_neighbors = as.integer(input$k_voyager %||% 15L),
        method = input$voyager_method %||% "moran",
        log_file = voyager_log_file
      )
    })

    observeEvent(voyager_task$status(), {
      if (voyager_task$status() == "success") {
        res <- voyager_task$result()
        shared_rv$voyager_result <- res
        req_f <- isolate(voyager_req_feats())
        analysed_f <- if (is.data.frame(res$summary) && "feature" %in% names(res$summary)) {
          unique(as.character(res$summary$feature))
        } else if (is.list(res$local_results)) {
          names(res$local_results)
        } else {
          character(0)
        }
        dropped <- setdiff(req_f, analysed_f)
        if (length(dropped) > 0L) {
          showNotification(
            sprintf(.tr("Voyager : %d gène(s) ignoré(s) (absent ou variance nulle) : %s"),
                    length(dropped), paste(utils::head(dropped, 5L), collapse = ", ")),
            type = "warning", duration = 8
          )
        }
        showNotification(.tr("Analyse Voyager terminée."), type = "message", duration = 4)
      } else if (voyager_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(voyager_task)
        showNotification(
          .tr("Erreur pendant Voyager — voir le log. Essayez 'Reinitialiser les daemons' puis relancez."),
          type = "error", duration = 10)
      }
    })

    output$voyager_progress_text <- renderText({
      global_data$language
      lines <- voyager_tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })

    .make_voyager_plot <- function() {
      req(shared_rv$voyager_result)
      res <- shared_rv$voyager_result
      if (identical(res$method, "localmoran")) {
        plot_spatial_voyager_local(res)
      } else {
        plot_spatial_voyager_global(res)
      }
    }
    output$voyager_plot <- renderPlot({
      global_data$language
      .make_voyager_plot()
    })
    output$dl_voyager_png <- downloadHandler(
      filename = function() sprintf("voyager_%s_%s.png",
                                    shared_rv$voyager_result$method %||% "stats",
                                    format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        p <- .make_voyager_plot()
        ggplot2::ggsave(file, plot = p, width = 9, height = 6, dpi = 300)
      }
    )

    output$voyager_table <- DT::renderDT({
      req(shared_rv$voyager_result)
      res <- shared_rv$voyager_result
      df <- if (identical(res$method, "lee") && nrow(res$lee_df) > 0L) {
        res$lee_df
      } else {
        res$global_stats
      }
      ts_datatable(df, page_length = 10L)
    })

    output$dl_voyager_csv <- downloadHandler(
      filename = function() sprintf("voyager_%s_%s.csv",
                                    shared_rv$voyager_result$method %||% "stats",
                                    format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        req(shared_rv$voyager_result)
        res <- shared_rv$voyager_result
        df <- if (identical(res$method, "localmoran") && nrow(res$local_df) > 0L) {
          res$local_df
        } else if (identical(res$method, "lee") && nrow(res$lee_df) > 0L) {
          res$lee_df
        } else {
          res$global_stats
        }
        utils::write.csv(df, file, row.names = FALSE)
      }
    )

    spatial_prox_res <- reactive({
      so <- global_data$spatial_obj
      if (is.null(so) || is.null(so$coords)) {
        return(list(.empty = TRUE, msg = .tr("Chargez d'abord un objet Spatial avec coordonnées.")))
      }
      if (!exists("ts_spatial_proximity_enrichment", mode = "function")) {
        return(list(.empty = TRUE, msg = .tr("Fonction ts_spatial_proximity_enrichment indisponible.")))
      }
      coords_df <- as.data.frame(so$coords)
      meta_df <- so$meta_data %||% so$metadata %||% so$obs
      if (!is.null(meta_df) && is.data.frame(meta_df) && nrow(meta_df) == nrow(coords_df)) {
        extra <- setdiff(colnames(meta_df), colnames(coords_df))
        if (length(extra) > 0L) coords_df <- cbind(coords_df, meta_df[, extra, drop = FALSE])
      }
      lbl_key <- input$group_by_enrich %||% input$group_by
      if (is.null(lbl_key) || !nzchar(as.character(lbl_key))) {
        return(list(.empty = TRUE, msg = .tr("Exécutez d'abord le clustering spatial (onglet 2) ou la déconvolution (onglet 3).")))
      }
      grp_vec <- .resolve_group_labels(lbl_key)
      lbl_col <- NULL
      if (!is.null(grp_vec) && length(grp_vec) > 0L) {
        if (!is.null(names(grp_vec)) && !is.null(rownames(coords_df)) &&
            any(rownames(coords_df) %in% names(grp_vec))) {
          coords_df$.giotto_group <- as.character(grp_vec[rownames(coords_df)])
        } else if (length(grp_vec) == nrow(coords_df)) {
          coords_df$.giotto_group <- as.character(grp_vec)
        }
        if (".giotto_group" %in% colnames(coords_df) &&
            length(unique(stats::na.omit(coords_df$.giotto_group))) >= 2L) {
          lbl_col <- ".giotto_group"
        }
      } else if (lbl_key %in% colnames(coords_df)) {
        lbl_col <- lbl_key
      }
      if (is.null(lbl_col)) {
        return(list(.empty = TRUE, msg = .tr("Aucun regroupement valide (≥ 2 groupes) trouvé pour la proximité cellulaire.")))
      }
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), colnames(coords_df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), colnames(coords_df))[1L]
      if (is.na(x_c) || is.na(y_c)) {
        return(list(.empty = TRUE, msg = .tr("Colonnes de coordonnées spatiales (x/y) introuvables.")))
      }
      coords_df <- coords_df[!is.na(coords_df[[lbl_col]]), , drop = FALSE]
      tryCatch(
        ts_spatial_proximity_enrichment(coords_df, label_col = lbl_col, x_col = x_c, y_col = y_c,
                                        k = as.integer(input$k_neighbors_enrich %||% 6L),
                                        n_perm = 100L),
        error = function(e) e
      )
    })

    output$spatial_proximity_plot <- renderPlot({
      res <- spatial_prox_res()
      validate(need(!isTRUE(res$.empty), if (isTRUE(res$.empty)) res$msg else ""))
      validate(need(!inherits(res, "error"), if (inherits(res, "error")) conditionMessage(res) else ""))
      validate(need(is.data.frame(res) && nrow(res) > 0L, .tr("Aucune paire de proximité calculée.")))
      req(exists("ts_plot_spatial_proximity", mode = "function"))
      ts_plot_spatial_proximity(res, top_n = 20L)
    })

    output$spatial_proximity_table <- DT::renderDT({
      res <- spatial_prox_res()
      validate(need(!isTRUE(res$.empty), if (isTRUE(res$.empty)) res$msg else ""))
      validate(need(!inherits(res, "error") && is.data.frame(res) && nrow(res) > 0L,
                    .tr("Aucune paire de proximité calculée.")))
      ts_datatable(res, page_length = 10L, filename_base = "spatial_proximity")
    })

    # ── LIT-10 : LISA Moran Quadrant + Empirical Semivariogram ──────────────
    .litw3_coords_meta <- reactive({
      so <- global_data$spatial_obj
      req(so, so$coords)
      cdf <- as.data.frame(so$coords)
      meta_df <- so$meta_data %||% so$metadata %||% so$obs
      if (!is.null(meta_df) && is.data.frame(meta_df) && nrow(meta_df) == nrow(cdf)) {
        extra <- setdiff(colnames(meta_df), colnames(cdf))
        if (length(extra) > 0L) cdf <- cbind(cdf, meta_df[, extra, drop = FALSE])
      }
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), colnames(cdf))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), colnames(cdf))[1L]
      req(!is.na(x_c), !is.na(y_c))
      list(df = cdf, x_col = x_c, y_col = y_c, so = so)
    })

    output$lit10_feature_ui <- renderUI({
      cm <- .litw3_coords_meta()
      num_cols <- names(cm$df)[vapply(cm$df, is.numeric, logical(1))]
      num_cols <- setdiff(num_cols, c(cm$x_col, cm$y_col))
      genes <- character(0)
      obj <- cm$so$sketch %||% cm$so$full
      if (!is.null(obj)) {
        genes <- tryCatch(utils::head(rownames(obj), 50L), error = function(e) character(0))
      }
      choices <- unique(c(num_cols, genes))
      req(length(choices) > 0L)
      selectInput(ns("lit10_feature"), .tr("Variable / Gène"), choices = choices,
                  selected = choices[1L], width = "220px")
    })

    .lit10_vec <- reactive({
      cm <- .litw3_coords_meta()
      feat <- input$lit10_feature
      req(!is.null(feat), nzchar(feat))
      vals <- if (feat %in% colnames(cm$df) && is.numeric(cm$df[[feat]])) {
        as.numeric(cm$df[[feat]])
      } else if (exists(".litw3_extract_spatial_expr", mode = "function")) {
        .litw3_extract_spatial_expr(cm$so, feat)
      } else NULL
      req(!is.null(vals), length(vals) == nrow(cm$df))
      list(x = cm$df[[cm$x_col]], y = cm$df[[cm$y_col]], z = vals, name = feat)
    })

    output$lit10_lisa_plot <- renderPlot({
      global_data$language
      req(exists("ts_compute_lisa_moran", mode = "function"))
      v <- .lit10_vec()
      res <- ts_compute_lisa_moran(v$x, v$y, v$z, k = as.integer(input$lit10_k %||% 8L), n_perm = 0L)
      validate(need(!is.null(res), .tr("Données insuffisantes pour LISA Moran.")))
      ts_plot_lisa_moran_cockpit(res, feature_name = v$name)
    })

    output$lit10_variogram_plot <- renderPlot({
      global_data$language
      req(exists("ts_compute_variogram", mode = "function"))
      v <- .lit10_vec()
      res <- ts_compute_variogram(v$x, v$y, v$z, n_bins = as.integer(input$lit10_bins %||% 12L),
                                  anisotropic = TRUE)
      validate(need(!is.null(res), .tr("Données insuffisantes pour le variogramme.")))
      ts_plot_variogram_suite(res, feature_name = v$name)
    })

    # ── LIT-12 : Multi-Scale Cross-L(r) + Interface Gene Gradients ──────────
    .lit12_labels <- reactive({
      cm <- .litw3_coords_meta()
      ids <- if ("id" %in% colnames(cm$df)) as.character(cm$df$id) else rownames(cm$df)
      # 1. Resolve logical grouping keys via .resolve_group_labels() (deconv / cluster / niche)
      grp_key <- input$group_by_enrich %||% input$group_by
      vec <- NULL
      lbl <- NULL
      if (!is.null(grp_key) && nzchar(grp_key)) {
        resolved <- tryCatch(.resolve_group_labels(grp_key), error = function(e) NULL)
        if (!is.null(resolved) && length(resolved) > 0L) {
          r_nm <- names(resolved)
          if (!is.null(r_nm) && !is.null(ids) && all(ids %in% r_nm)) {
            vec <- as.character(resolved[ids])
            lbl <- grp_key
          } else if (length(resolved) == nrow(cm$df)) {
            vec <- as.character(resolved)
            lbl <- grp_key
          }
        }
      }
      # 2. Fallback: pick first sensible categorical column (2..50 unique values, never barcode/id)
      if (is.null(vec)) {
        drop_names <- c("id", "barcode", "spot_id", "cell_id", "sample_id", cm$x_col, cm$y_col)
        cand <- setdiff(colnames(cm$df), drop_names)
        for (cn in cand) {
          z <- cm$df[[cn]]
          if (is.character(z) || is.factor(z)) {
            u <- unique(as.character(z[!is.na(z) & nzchar(as.character(z))]))
            if (length(u) >= 2L && length(u) <= 50L) {
              vec <- as.character(z)
              lbl <- cn
              break
            }
          }
        }
      }
      req(!is.null(vec), !is.null(lbl))
      lvls <- unique(vec[!is.na(vec) & nzchar(vec)])
      req(length(lvls) >= 2L)
      list(vec = vec, levels = sort(lvls), col = lbl,
           x = cm$df[[cm$x_col]], y = cm$df[[cm$y_col]], so = cm$so)
    })

    output$lit12_type_a_ui <- renderUI({
      li <- .lit12_labels()
      selectInput(ns("lit12_type_a"), .tr("Type A (référence)"), choices = li$levels,
                  selected = li$levels[1L], width = "220px")
    })

    output$lit12_type_b_ui <- renderUI({
      li <- .lit12_labels()
      sel_b <- if (length(li$levels) >= 2L) li$levels[2L] else li$levels[1L]
      selectInput(ns("lit12_type_b"), .tr("Type B (cible)"), choices = li$levels,
                  selected = sel_b, width = "220px")
    })

    output$lit12_cross_l_plot <- renderPlot({
      global_data$language
      req(exists("ts_compute_cross_l", mode = "function"))
      li <- .lit12_labels()
      ta <- input$lit12_type_a %||% li$levels[1L]
      tb <- input$lit12_type_b %||% li$levels[min(2L, length(li$levels))]
      res <- ts_compute_cross_l(li$x, li$y, li$vec, type_a = ta, type_b = tb,
                                n_radii = 15L, n_perm = 19L)
      validate(need(!is.null(res), .tr("Données insuffisantes pour Cross-L(r).")))
      ts_plot_cross_l(res)
    })

    output$lit12_gradient_plot <- renderPlot({
      global_data$language
      req(exists("ts_compute_interface_gradients", mode = "function"))
      li <- .lit12_labels()
      # Reuse SP-03 signed distances if available, else compute distance to Type A centroid
      sdist <- tryCatch(shared_rv$roi_signed_dist, error = function(e) NULL)
      if (is.null(sdist) || length(sdist) != length(li$x)) {
        ta <- input$lit12_type_a %||% li$levels[1L]
        ia <- which(li$vec == ta)
        req(length(ia) >= 1L)
        cx <- stats::median(li$x[ia], na.rm = TRUE)
        cy <- stats::median(li$y[ia], na.rm = TRUE)
        r_raw <- sqrt((li$x - cx)^2 + (li$y - cy)^2)
        sdist <- r_raw - stats::median(r_raw, na.rm = TRUE)
      }
      obj <- li$so$sketch %||% li$so$full
      expr_mat <- tryCatch({
        if (is.matrix(obj) || inherits(obj, "Matrix")) obj
        else if (inherits(obj, "Seurat")) {
          tryCatch(SeuratObject::LayerData(obj, layer = "data"),
                   error = function(e) SeuratObject::GetAssayData(obj, slot = "data"))
        } else NULL
      }, error = function(e) NULL)
      validate(need(!is.null(expr_mat) && ncol(expr_mat) == length(sdist),
                    .tr("Matrice d'expression spatiale non disponible pour le profil de gradient.")))
      grad <- ts_compute_interface_gradients(expr_mat, sdist, max_genes = 150L)
      validate(need(!is.null(grad) && nrow(grad) > 0L, .tr("Aucun gradient génique significatif détecté.")))
      ts_plot_interface_gradients(grad, expr_mat, sdist, top_n = 15L)
    })
  })
}

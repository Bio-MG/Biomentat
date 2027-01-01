# ==============================================================================
# modules/session/mod_cross_omics_hub.R
# Track 2b Slice 1 — Extracted from app.R server():
#   - v1.4 P2.3 : Guided Analysis Tree modal
#   - v1.4 P3.1 & P3.2 : Cross-Omics Concordance View + 1-Click Publication Bundle
#   - v1.5 H-03 : Cross-Omics Interactive UpSet
#   - v1.5 H-01 : Cross-Omics Alluvial Flow (Bulk -> SC -> Spatial)
# ==============================================================================

#' Resolve SC and Spatial gene sets for the Cross-Omics Chord from the same
#' canonical sources used by the UpSet view (ts_cross_omics_gene_sets).
#'
#' The Chord previously read `global_data$sc_markers` / `spatial_markers`,
#' which no module ever assigns — so it fell back to the first 200 rownames
#' and showed an empty diagram on the bundled demos. Reusing the canonical
#' extractor keeps one source of truth across all concordance views.
#'
#' @param global_data App-wide reactiveValues (or a plain list in tests).
#' @return Named list with `sc` and `spatial` uppercase gene vectors.
ts_cross_omics_chord_gene_sets <- function(global_data) {
  empty <- list(sc = character(0), spatial = character(0))
  gs <- tryCatch(
    ts_cross_omics_gene_sets(
      bulk_de = NULL,
      sc_markers = if (is.list(global_data$sc_shared)) global_data$sc_shared$markers_data else NULL,
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      spatial_cache = global_data$spatial_results_cache
    ),
    error = function(e) NULL
  )
  if (!is.list(gs) || !is.list(gs$sets)) return(empty)
  list(
    sc = gs$sets[["SC Markers"]] %||% gs$sets[["SC Variable"]] %||% character(0),
    spatial = gs$sets[["Spatial Niche"]] %||% gs$sets[["Spatial Variable"]] %||% character(0)
  )
}

#' Dedicated Wave 2 Cross-Omics Hub workspace UI (tab_cross_omics)
#' @param i18n shiny.i18n Translator.
mod_cross_omics_hub_ui <- function(i18n) {
  .hub_tr_plain <- function(x) gsub("<[^>]+>", "", paste(as.character(x), collapse = ""))
  div(
    class = "container-fluid py-3",
    div(
      class = "d-flex flex-wrap justify-content-between align-items-start gap-2 mb-3 pb-2 border-bottom",
      div(
        h4(class = "fw-bold mb-1", icon("diagram-project"), " ", i18n$t("Hub Cross-Omics")),
        p(
          class = "text-muted small mb-0",
          i18n$t("Centralisez la concordance SC ↔ Spatial ↔ Bulk, le Panier d'étude, l'intégration Multi-Block, la Méta-Analyse et le repositionnement de médicaments.")
        )
      ),
      uiOutput("cross_hub_status_bar")
    ),
    div(
      class = "row g-3 mt-1",
      # Card 1: Concordance Cross-Omics
      div(
        class = "col-12 col-lg-6",
        div(
          class = "card h-100 border shadow-sm",
          div(
            class = "card-body d-flex flex-column justify-content-between gap-3",
            div(
              h5(class = "card-title fw-bold mb-2", icon("microscope"), " ",
                 i18n$t("Concordance Cross-Omics (SC ↔ Spatial ↔ Bulk)")),
              uiOutput("cross_hub_concordance_summary")
            ),
            div(
              class = "d-flex flex-wrap gap-2",
              actionButton(
                "cross_hub_open_concordance",
                i18n$t("Ouvrir la vue Concordance & Bundle"),
                icon = icon("microscope"),
                class = "btn-primary btn-sm"
              )
            )
          )
        )
      ),
      # Card 2: Study Cart & Signature Bridge
      div(
        class = "col-12 col-lg-6",
        div(
          class = "card h-100 border shadow-sm",
          div(
            class = "card-body d-flex flex-column justify-content-between gap-3",
            div(
              h5(class = "card-title fw-bold mb-2", icon("shopping-cart"), " ",
                 i18n$t("Panier d'étude (Study Cart) & Pont de Signatures")),
              uiOutput("cross_hub_cart_preview")
            ),
            div(
              class = "d-flex flex-wrap gap-2",
              actionButton(
                "cross_hub_open_cart",
                i18n$t("Ouvrir le Panier d'étude"),
                icon = icon("shopping-cart"),
                class = "btn-info btn-sm text-white"
              ),
              actionButton(
                "cross_hub_cart_to_drug",
                i18n$t("Tester dans Drug & Perturb"),
                icon = icon("pills"),
                class = "btn-outline-secondary btn-sm"
              )
            )
          )
        )
      ),
      # Card 3: Multi-Block & Horizontal Meta-Analysis
      div(
        class = "col-12 col-lg-6",
        div(
          class = "card h-100 border shadow-sm",
          div(
            class = "card-body d-flex flex-column justify-content-between gap-3",
            div(
              h5(class = "card-title fw-bold mb-2", icon("cubes"), " ",
                 i18n$t("Multi-Block (DIABLO / NEMO) & Méta-Analyse Horizontale")),
              uiOutput("cross_hub_multi_summary")
            ),
            div(
              class = "d-flex flex-wrap gap-2",
              actionButton(
                "cross_hub_goto_multiblock",
                i18n$t("Ouvrir Multi-Block"),
                icon = icon("cubes"),
                class = "btn-outline-primary btn-sm"
              ),
              actionButton(
                "cross_hub_goto_meta",
                i18n$t("Ouvrir Méta-Analyse"),
                icon = icon("layer-group"),
                class = "btn-outline-primary btn-sm"
              )
            )
          )
        )
      ),
      # Card 4: Drug & Perturb + Guided Analysis Tree
      div(
        class = "col-12 col-lg-6",
        div(
          class = "card h-100 border shadow-sm",
          div(
            class = "card-body d-flex flex-column justify-content-between gap-3",
            div(
              h5(class = "card-title fw-bold mb-2", icon("pills"), " ",
                 i18n$t("Drug & Perturb · Arbre de Décision Guidé")),
              p(
                class = "small text-muted mb-0",
                i18n$t("Explorez les médicaments candidats (repositionnement in silico) ou lancez l'arbre de décision guidé selon vos données actives.")
              )
            ),
            div(
              class = "d-flex flex-wrap gap-2",
              actionButton(
                "cross_hub_goto_drug",
                i18n$t("Ouvrir Drug & Perturb"),
                icon = icon("pills"),
                class = "btn-outline-success btn-sm"
              ),
              actionButton(
                "cross_hub_open_guided_tree",
                i18n$t("Guide d'analyse & Arbre"),
                icon = icon("compass"),
                class = "btn-outline-secondary btn-sm"
              )
            )
          )
        )
      ),
      # Card 5: PaintOmics & FlowAgent Wave 1 (AM-AI-08, AM-AI-09, AM-AI-13)
      div(
        class = "col-12",
        div(
          class = "card border shadow-sm",
          div(
            class = "card-header d-flex flex-wrap justify-content-between align-items-center gap-2",
            span(class = "fw-bold", icon("table-cells"), " ",
                 i18n$t("Pathway Node Grid & Workflow Diff (AM-AI-08/09/13)")),
            checkboxInput(
              "cross_hub_ai_qclip",
              i18n$t("Bornes couleur 10e–90e percentile (AM-AI-09)"),
              value = TRUE
            )
          ),
          div(
            class = "card-body",
            div(
              class = "row g-3",
              div(
                class = "col-12 col-xl-7",
                plotOutput("cross_hub_pathway_grid_plot", height = "340px")
              ),
              div(
                class = "col-12 col-xl-5",
                h6(class = "fw-bold small mb-2", i18n$t("Diff de plan de workflow (AM-AI-13)")),
                verbatimTextOutput("cross_hub_workflow_diff_txt")
              )
            )
          )
        )
      ),
      # Card 6: KANA Snapshot Comparison Gallery Panel (A-SC-09)
      div(
        class = "col-12",
        div(
          class = "card border shadow-sm",
          div(
            class = "card-header d-flex flex-wrap justify-content-between align-items-center gap-2",
            span(class = "fw-bold", icon("images"), " ",
                 i18n$t("Galerie & Comparaison de Snapshots (KANA)")),
            div(
              class = "d-flex flex-wrap gap-1",
              downloadButton("cross_hub_gallery_json_dl", i18n$t("Exporter Galerie (.json)"),
                             class = "btn-sm btn-outline-secondary"),
              actionButton("cross_hub_gallery_clear", i18n$t("Vider la galerie"),
                           class = "btn-sm btn-outline-danger", icon = icon("trash"))
            )
          ),
          div(
            class = "card-body",
            div(
              class = "row g-2 align-items-end mb-3 pb-2 border-bottom",
              div(
                class = "col-12 col-md-4",
                textInput("cross_hub_snap_label", i18n$t("Nom du snapshot"),
                          placeholder = "ex. Baseline QC / Post-Harmony")
              ),
              div(
                class = "col-12 col-md-5",
                textInput("cross_hub_snap_notes", i18n$t("Notes (optionnel)"),
                          placeholder = "ex. res=0.5, min_genes=200")
              ),
              div(
                class = "col-12 col-md-3",
                actionButton("cross_hub_snap_capture", i18n$t("Capturer un snapshot"),
                             class = "btn-primary btn-sm w-100", icon = icon("camera"))
              )
            ),
            uiOutput("cross_hub_snap_gallery_ui"),
            tags$hr(class = "my-3"),
            div(
              class = "row g-2 align-items-end mb-2",
              div(
                class = "col-12 col-md-4",
                selectInput("cross_hub_snap_cmp_a", i18n$t("Snapshot A (Référence)"), choices = character(0))
              ),
              div(
                class = "col-12 col-md-4",
                selectInput("cross_hub_snap_cmp_b", i18n$t("Snapshot B (Comparé)"), choices = character(0))
              ),
              div(
                class = "col-12 col-md-4 d-flex justify-content-end",
                actionButton("cross_hub_snap_remove_a", i18n$t("Supprimer le snapshot sélectionné (A)"),
                             class = "btn-outline-danger btn-sm")
              )
            ),
            uiOutput("cross_hub_snap_cmp_cards_ui"),
            div(
              class = "row g-3 mt-1",
              div(class = "col-12 col-lg-7", uiOutput("cross_hub_snap_cmp_metrics_ui")),
              div(
                class = "col-12 col-lg-5",
                h6(class = "fw-bold small mb-1", i18n$t("Diff paramètres & métriques")),
                verbatimTextOutput("cross_hub_snap_cmp_params_txt")
              )
            )
          )
        )
      ),
      # Card 7: Experiment Canvas & Storyboard (A-AI-08, Pluto Bio)
      div(
        class = "col-12",
        div(
          class = "card border shadow-sm",
          div(
            class = "card-header d-flex flex-wrap justify-content-between align-items-center gap-2",
            span(class = "fw-bold", icon("layer-group"), " ",
                 i18n$t("Experiment Canvas & Storyboard (Pluto Bio)")),
            div(
              class = "d-flex flex-wrap gap-1",
              downloadButton("cross_hub_sb_png_dl", i18n$t("Export PNG"),
                             class = "btn-sm btn-outline-primary"),
              downloadButton("cross_hub_sb_svg_dl", i18n$t("Export SVG"),
                             class = "btn-sm btn-outline-success"),
              downloadButton("cross_hub_sb_html_dl", i18n$t("Storyboard HTML"),
                             class = "btn-sm btn-outline-info"),
              downloadButton("cross_hub_sb_json_dl", i18n$t("Exporter JSON"),
                             class = "btn-sm btn-outline-secondary")
            )
          ),
          div(
            class = "card-body",
            div(
              class = "row g-2 align-items-end mb-3 pb-2 border-bottom",
              div(
                class = "col-12 col-md-4",
                textInput("cross_hub_sb_title", i18n$t("Titre du Storyboard"),
                          value = "Biomentat Experiment Storyboard")
              ),
              div(
                class = "col-6 col-md-2",
                selectInput(
                  "cross_hub_sb_layout", i18n$t("Mise en page"),
                  choices = stats::setNames(
                    c("2x2", "1x2", "2x1", "2x3", "3x2", "1x1"),
                    c("2 x 2", "1 x 2", "2 x 1", "2 x 3", "3 x 2", "1 x 1")
                  ),
                  selected = "2x2"
                )
              ),
              div(
                class = "col-6 col-md-2",
                selectInput(
                  "cross_hub_sb_preset", i18n$t("Format journal"),
                  choices = stats::setNames(
                    c("nature_double", "nature_single",
                      "cell_double", "cell_single",
                      "science_double", "science_single"),
                    c("Nature Double (183 mm)", "Nature Single (89 mm)",
                      "Cell Double (174 mm)", "Cell Single (85 mm)",
                      "Science Double (120 mm)", "Science Single (55 mm)")
                  ),
                  selected = "nature_double"
                )
              ),
              div(
                class = "col-6 col-md-2",
                selectInput(
                  "cross_hub_sb_palette", i18n$t("Palette Studio"),
                  choices = stats::setNames(
                    c("npg", "aaas", "nejm", "lancet", "jco", "d3"),
                    c("NPG (Nature)", "AAAS", "NEJM", "Lancet", "JCO", "D3")
                  ),
                  selected = "npg"
                )
              ),
              div(
                class = "col-6 col-md-2",
                fileInput("cross_hub_sb_json_upload", i18n$t("Importer JSON"),
                          accept = c(".json", "application/json"),
                          buttonLabel = "JSON", placeholder = "storyboard.json")
              )
            ),
            div(
              class = "row g-2 align-items-end mb-3 pb-2 border-bottom",
              div(
                class = "col-12 col-md-3",
                selectInput(
                  "cross_hub_sb_panel_type", i18n$t("Type de panneau"),
                  choices = stats::setNames(
                    c("volcano_de", "ma_de", "sc_umap", "sc_qc_funnel",
                      "spatial_map", "pathway_grid", "snapshot_metric", "narrative_note"),
                    c(.hub_tr_plain(i18n$t("Volcano DE (Bulk)")),
                      .hub_tr_plain(i18n$t("MA Plot DE (Bulk)")),
                      .hub_tr_plain(i18n$t("UMAP (Single-Cell)")),
                      .hub_tr_plain(i18n$t("QC Funnel (Single-Cell)")),
                      .hub_tr_plain(i18n$t("Carte Spatiale")),
                      .hub_tr_plain(i18n$t("Grille Pathways")),
                      .hub_tr_plain(i18n$t("Métriques Session")),
                      .hub_tr_plain(i18n$t("Note Narrative")))
                  ),
                  selected = "volcano_de"
                )
              ),
              div(
                class = "col-12 col-md-3",
                textInput("cross_hub_sb_panel_title", i18n$t("Titre du panneau"),
                          placeholder = "ex. Fig 1A - Bulk DE Volcano")
              ),
              div(
                class = "col-12 col-md-4",
                textAreaInput("cross_hub_sb_panel_caption", i18n$t("Légende / Note scientifique"),
                              rows = 1, placeholder = "ex. Top interferon genes enriched in condition B...")
              ),
              div(
                class = "col-12 col-md-2",
                actionButton("cross_hub_sb_add", i18n$t("Ajouter au Storyboard"),
                             class = "btn-primary btn-sm w-100", icon = icon("plus"))
              )
            ),
            div(
              class = "row g-3",
              div(
                class = "col-12 col-xl-5",
                h6(class = "fw-bold small mb-2", i18n$t("Panneaux du Storyboard")),
                uiOutput("cross_hub_sb_panels_ui")
              ),
              div(
                class = "col-12 col-xl-7",
                h6(class = "fw-bold small mb-2", i18n$t("Aperçu Canvas multi-panneaux")),
                plotOutput("cross_hub_sb_preview_plot", height = "480px")
              )
            )
          )
        )
      )
    )
  )
}

register_cross_omics_hub_server <- function(input, output, session, global_data,
                                            .tr, pip_manual_colors_rv,
                                            resolve_bulk_de_df) {
  # ── v1.4 P2.3 : Guided Analysis Tree (modal fill-safe) ───────────────────
  .open_guided_tree_modal <- function() {
    has_sc <- !is.null(global_data$sc_obj)
    has_sp <- !is.null(global_data$spatial_obj)
    has_bk <- !is.null(global_data$bulk_obj)
    has_rf <- !is.null(global_data$spatial_reference)
    atlas <- ts_guided_analysis_atlas(
      has_sc = has_sc, has_spatial = has_sp, has_bulk = has_bk, has_ref = has_rf
    )
    status_pill <- function(lbl, ok) {
      tags$span(
        class = paste("badge rounded-pill", if (ok) "text-bg-success" else "text-bg-secondary"),
        paste0(lbl, ": ", if (ok) .tr("Actif") else .tr("Non chargé"))
      )
    }
    cards <- lapply(atlas, function(item) {
      dest_tab <- if (isTRUE(item$ready)) item$target_tab else item$import_tab
      btn_lbl <- if (isTRUE(item$ready)) .tr("Ouvrir →") else .tr("Importer →")
      btn_cls <- if (isTRUE(item$ready)) "btn btn-sm btn-primary" else "btn btn-sm btn-outline-secondary"
      badge_el <- if (isTRUE(item$ready)) {
        tags$span(class = "badge text-bg-success", .tr("Prêt"))
      } else {
        tags$span(class = "badge text-bg-light border text-muted", .tr(item$req_label_key))
      }
      div(
        class = "card border shadow-sm",
        div(
          class = "card-body p-3 d-flex flex-column justify-content-between gap-2",
          div(
            div(class = "d-flex justify-content-between align-items-start gap-2 mb-1",
                tags$span(class = "badge text-bg-info-subtle text-dark", item$domain),
                badge_el),
            h6(class = "fw-bold mb-1", .tr(item$title_key)),
            p(class = "small text-muted mb-0", .tr(item$desc_key))
          ),
          div(
            class = "d-flex justify-content-end",
            tags$button(
              type = "button",
              class = btn_cls,
              onclick = sprintf("if(window.Shiny){Shiny.setInputValue('guided_jump_tab', %s, {priority:'event'});}",
                                jsonlite::toJSON(dest_tab, auto_unbox = TRUE)),
              btn_lbl
            )
          )
        )
      )
    })
    showModal(modalDialog(
      title = .tr("🧭 Guide d'analyse & Arbre de décision"),
      size = "xl",
      easyClose = TRUE,
      footer = modalButton(.tr("Fermer")),
      div(
        class = "p-2",
        div(
          class = "d-flex flex-wrap gap-2 mb-3 pb-2 border-bottom",
          status_pill("Single-Cell", has_sc),
          status_pill("Spatial", has_sp),
          status_pill("Bulk RNA", has_bk),
          status_pill(.tr("Réf SC partagée"), has_rf)
        ),
        div(
          class = "d-grid gap-3",
          style = "grid-template-columns: repeat(auto-fit, minmax(260px, 1fr));",
          cards
        )
      )
    ))
  }

  observeEvent(input$open_guided_tree_btn, {
    .open_guided_tree_modal()
  })

  # ── Wave 2 IA Reform : Cross-Omics Hub outputs & navigation ──────────────
  output$cross_hub_status_bar <- renderUI({
    has_sc <- !is.null(global_data$sc_obj)
    has_bk <- !is.null(global_data$bulk_obj)
    has_sp <- !is.null(global_data$spatial_obj)
    n_bk_ds <- length(global_data$bulk_datasets %||% list())
    n_cart <- length((global_data$gene_scratchpad %||% list())$genes %||% character(0))
    pill <- function(lbl, ok, extra = NULL) {
      txt <- if (is.null(extra)) {
        paste0(lbl, ": ", if (ok) .tr("Actif") else .tr("Non chargé"))
      } else {
        paste0(lbl, ": ", extra)
      }
      tags$span(
        class = paste("badge rounded-pill", if (ok) "text-bg-success" else "text-bg-secondary"),
        txt
      )
    }
    div(
      class = "d-flex flex-wrap gap-2 align-items-center",
      pill("Single-Cell", has_sc),
      pill("Bulk RNA", has_bk || n_bk_ds > 0L,
           if (n_bk_ds > 0L) sprintf("%s (%d)", if (has_bk) .tr("Actif") else .tr("Chargé"), n_bk_ds) else NULL),
      pill("Spatial", has_sp),
      pill("Study Cart", n_cart > 0L, as.character(n_cart))
    )
  })

  output$cross_hub_concordance_summary <- renderUI({
    has_sc <- !is.null(global_data$sc_obj)
    has_bk <- !is.null(global_data$bulk_obj)
    has_sp <- !is.null(global_data$spatial_obj)
    n_mod <- sum(c(has_sc, has_bk, has_sp))
    div(
      class = "small text-muted",
      tags$p(
        class = "mb-1",
        tags$strong(sprintf("%d/3 ", n_mod)),
        .tr("modalité(s) active(s)")
      ),
      tags$p(
        class = "mb-0",
        .tr("Comparez l'expression et les marqueurs entre Single-Cell, Spatial et Bulk (UpSet, Alluvial, Chord) et exportez le bundle publication.")
      )
    )
  })

  output$cross_hub_cart_preview <- renderUI({
    genes <- tryCatch((global_data$gene_scratchpad %||% list())$genes %||% character(0),
                      error = function(e) character(0))
    n <- length(genes)
    if (n == 0L) {
      return(p(
        class = "small text-muted mb-0",
        .tr("Votre panier d'étude est vide. Ajoutez des gènes depuis Single-Cell, Bulk ou Spatial pour comparer leurs signatures ici.")
      ))
    }
    shown <- utils::head(genes, 12L)
    badges <- lapply(shown, function(g) {
      tags$span(class = "badge text-bg-light border text-dark font-monospace", g)
    })
    if (n > 12L) {
      badges <- c(badges, list(tags$span(class = "badge text-bg-secondary", sprintf("+%d", n - 12L))))
    }
    div(
      p(class = "small text-muted mb-2", tags$strong(as.character(n)), " ", .tr("gène(s) dans le panier")),
      div(class = "d-flex flex-wrap gap-1", badges)
    )
  })

  output$cross_hub_multi_summary <- renderUI({
    n_bk_ds <- length(global_data$bulk_datasets %||% list())
    div(
      class = "small text-muted",
      tags$p(
        class = "mb-1",
        tags$strong(as.character(n_bk_ds)), " ", .tr("jeu(x) bulk chargé(s)")
      ),
      if (n_bk_ds < 2L) {
        p(
          class = "mb-0",
          .tr("Ajoutez au moins 2 jeux Bulk (Bulk > Multi-jeux) pour activer l'intégration DIABLO/NEMO et la méta-analyse horizontale.")
        )
      } else {
        p(class = "mb-0", .tr("Prêt"))
      }
    )
  })

  observeEvent(input$cross_hub_open_concordance, {
    .open_concordance_modal()
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_open_cart, {
    session$sendCustomMessage("ts_open_study_cart", list())
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_cart_to_drug, {
    bslib::nav_select("main_nav", selected = "tab_drug_repurposing", session = session)
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_goto_drug, {
    bslib::nav_select("main_nav", selected = "tab_drug_repurposing", session = session)
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_goto_multiblock, {
    bslib::nav_select("main_nav", selected = "tab_bulk", session = session)
    bslib::nav_select("bulk-main_tabs", selected = "tab_bulk_multi", session = session)
    try(bslib::accordion_panel_open(id = "bulk-acc_bulk", values = "panel_multi_compare", session = session), silent = TRUE)
    bslib::nav_select("bulk-multi-multi_tabs", selected = "tab_multiblock", session = session)
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_goto_meta, {
    bslib::nav_select("main_nav", selected = "tab_bulk", session = session)
    bslib::nav_select("bulk-main_tabs", selected = "tab_bulk_multi", session = session)
    try(bslib::accordion_panel_open(id = "bulk-acc_bulk", values = "panel_multi_compare", session = session), silent = TRUE)
    bslib::nav_select("bulk-multi-multi_tabs", selected = "tab_meta", session = session)
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_open_guided_tree, {
    .open_guided_tree_modal()
  }, ignoreInit = TRUE)

  observeEvent(input$guided_jump_tab, {
    tab <- as.character(input$guided_jump_tab %||% "")
    req(nzchar(tab))
    removeModal()
    if (identical(tab, "modal_concordance")) {
      .open_concordance_modal()
    } else {
      bslib::nav_select("main_nav", tab, session = session)
    }
  }, ignoreInit = TRUE)

  # ── v1.4 P3.1 & P3.2 : Cross-Omics Concordance View + 1-Click Publication Bundle ──
  .conc_palette_info <- reactive({
    pal <- global_data$global_palette %||% input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) {
      pip_manual_colors_rv()
    } else if (exists("sc_discrete_colors", mode = "function")) {
      sc_discrete_colors(seq_len(8L), palette = pal)
    } else {
      c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999")
    }
    list(name = as.character(pal)[1L], colors = as.character(cols))
  })

  .conc_candidate_genes <- function() {
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    cand <- pad$genes %||% character(0)
    if (!is.null(global_data$sc_obj)) {
      sc_g <- tryCatch(utils::head(rownames(global_data$sc_obj), 20L), error = function(e) character(0))
      cand <- c(cand, sc_g)
    }
    if (is.list(global_data$spatial_obj)) {
      sp_o <- global_data$spatial_obj$sketch %||% global_data$spatial_obj$full
      sp_g <- tryCatch(utils::head(rownames(sp_o), 20L), error = function(e) character(0))
      cand <- c(cand, sp_g)
    }
    ts_scratchpad_normalize_genes(cand)
  }

  .open_concordance_modal <- function() {
    cand <- .conc_candidate_genes()
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    default_gene <- if (length(cand) > 0L) cand[1L] else ""
    pal_info <- isolate(.conc_palette_info())
    showModal(modalDialog(
      title = div(
        class = "d-flex flex-wrap justify-content-between align-items-center gap-2 w-100 pe-1",
        span(class = "fw-semibold", .tr("🔬 Vue Concordance Cross-Omics (SC ↔ Spatial ↔ Bulk)")),
        div(
          class = "d-flex flex-nowrap align-items-center gap-2 ms-auto",
          tags$span(class = "badge text-bg-light border text-nowrap",
                    sprintf("%s: %s", .tr("Palette active"), pal_info$name)),
          downloadButton("conc_pub_bundle_dl", .tr("📦 Bundle Publication 1-clic (.zip)"),
                         icon = NULL, class = "btn-success btn-sm text-nowrap"),
          tags$button(type = "button", class = "btn-close ms-1 flex-shrink-0",
                      `data-bs-dismiss` = "modal", `aria-label` = "Close")
        )
      ),
      size = "xl",
      easyClose = TRUE,
      footer = modalButton(.tr("Fermer")),
      div(
        class = "p-1",
        tags$style(shiny::HTML(
          ".modal-dialog.modal-xl { max-width: min(1140px, 95vw) !important; margin: 1rem auto !important; } ",
          ".modal-dialog.modal-xl .modal-content { max-height: 92vh; } ",
          ".modal-dialog.modal-xl .modal-body { max-height: 76vh; overflow-y: auto; } ",
          "#conc_plot_sc img, #conc_plot_spatial img, #conc_plot_bulk img, #conc_alluvial_plot img, #conc_marsilea_plot img, #conc_me_plot img, #conc_chord_plot img { max-width: 100% !important; height: auto !important; display: block; }"
        )),
        bslib::navset_card_pill(
          id = "conc_modal_tabs",
          bslib::nav_panel(
            title = .tr("⚖️ Concordance SC ↔ Spatial ↔ Bulk"),
            div(
              class = "p-2",
              div(
                class = "row g-2 align-items-end mb-3 pb-2 border-bottom",
                div(
                  class = "col-md-3",
                  radioButtons(
                    "conc_mode", .tr("Mode de comparaison"),
                    choices = stats::setNames(c("gene", "signature"),
                                              c(.tr("Gène unique"), .tr("Signature du Panier"))),
                    selected = if (length(pad$genes %||% character(0)) >= 2L) "gene" else "gene",
                    inline = TRUE
                  )
                ),
                div(
                  class = "col-md-5",
                  selectizeInput(
                    "conc_feature_select", .tr("Gène cible (ou signature)"),
                    choices = cand, selected = default_gene,
                    options = list(create = TRUE, placeholder = .tr("Saisir un symbole de gène..."))
                  )
                ),
                div(
                  class = "col-md-4",
                  uiOutput("conc_metrics_strip")
                )
              ),
              bslib::layout_columns(
                col_widths = c(4, 4, 4),
                div(class = "card border shadow-sm p-2", plotOutput("conc_plot_sc", height = "340px")),
                div(class = "card border shadow-sm p-2", plotOutput("conc_plot_spatial", height = "340px")),
                div(class = "card border shadow-sm p-2", plotOutput("conc_plot_bulk", height = "340px"))
              )
            )
          ),
          bslib::nav_panel(
            title = .tr("🧩 UpSet Cross-Omics (Intersections)"),
            div(
              class = "p-2",
              div(
                class = "row g-2 align-items-end mb-2 pb-2 border-bottom",
                div(
                  class = "col-md-6",
                  selectInput("conc_upset_combo_select", .tr("Intersection sélectionnée"),
                              choices = character(0), width = "100%")
                ),
                div(
                  class = "col-md-6 d-flex flex-wrap gap-2 justify-content-end",
                  actionButton("conc_upset_pin_btn", .tr("📌 Épingler dans le Panier"),
                               class = "btn-sm btn-primary"),
                  downloadButton("conc_upset_csv_dl", .tr("Export CSV"),
                                 class = "btn-sm btn-outline-secondary")
                )
              ),
              plotly::plotlyOutput("conc_upset_plot", height = "420px"),
              div(class = "mt-2 pt-2 border-top", uiOutput("conc_upset_genes_ui"))
            )
          ),
          bslib::nav_panel(
            title = .tr("🌊 Alluvial Bulk → SC → Spatial"),
            div(
              class = "p-2",
              div(
                class = "d-flex flex-wrap justify-content-between align-items-center gap-2 mb-2 pb-2 border-bottom",
                radioButtons(
                  "conc_alluvial_scope", .tr("Portée des gènes"),
                  choices = stats::setNames(
                    c("auto", "cart"),
                    c(.tr("Top gènes cross-omics"), .tr("Gènes du Panier"))
                  ),
                  selected = "auto",
                  inline = TRUE
                ),
                radioButtons(
                  "conc_alluvial_mode", .tr("Type de flux"),
                  choices = stats::setNames(
                    c("genes", "pathways"),
                    c(.tr("Gènes"), .tr("Pathways (ggalluvial)"))
                  ),
                  selected = "genes",
                  inline = TRUE
                ),
                div(
                  class = "d-flex gap-1",
                  downloadButton("conc_alluvial_png_dl", .tr("Export PNG"),
                                 class = "btn-sm btn-outline-primary"),
                  downloadButton("conc_alluvial_csv_dl", .tr("Export CSV"),
                                 class = "btn-sm btn-outline-secondary")
                )
              ),
              plotOutput("conc_alluvial_plot", height = "430px")
            )
          ),
          bslib::nav_panel(
            title = .tr("⭕ Chord / Circos Cross-Omics"),
            value = "chord",
            div(
              class = "p-2",
              div(
                class = "d-flex flex-wrap justify-content-end align-items-center gap-2 mb-2 pb-2 border-bottom",
                downloadButton("conc_chord_png_dl", .tr("Export PNG"),
                               class = "btn-sm btn-outline-primary"),
                downloadButton("conc_chord_csv_dl", .tr("Export CSV"),
                               class = "btn-sm btn-outline-secondary")
              ),
              plotOutput("conc_chord_plot", height = "440px")
            )
          ),
          bslib::nav_panel(
            title = .tr("🧱 Heatmap Composable (Marsilea)"),
            value = "marsilea",
            div(
              class = "p-2",
              div(
                class = "row g-2 align-items-end mb-2 pb-2 border-bottom",
                div(
                  class = "col-md-3",
                  radioButtons(
                    "conc_marsilea_scope", .tr("Portée des gènes"),
                    choices = stats::setNames(
                      c("auto", "cart"),
                      c(.tr("Top gènes cross-omics"), .tr("Gènes du Panier"))
                    ),
                    selected = "auto",
                    inline = TRUE
                  )
                ),
                div(
                  class = "col-md-3",
                  sliderInput("conc_marsilea_max_genes", .tr("Nombre max de gènes"),
                              min = 8, max = 45, value = 20, step = 1, ticks = FALSE)
                ),
                div(
                  class = "col-md-4",
                  checkboxGroupInput(
                    "conc_marsilea_tracks", .tr("Pistes composables (Marsilea)"),
                    choices = stats::setNames(
                      c("bulk_lfc", "bulk_padj", "sc_pct", "spatial_mean"),
                      c("Bulk log2FC", "-log10(padj)", "SC %Expr", "Spatial Mean")
                    ),
                    selected = c("bulk_lfc", "sc_pct", "spatial_mean"),
                    inline = TRUE
                  )
                ),
                div(
                  class = "col-md-2 d-flex flex-column gap-1 align-items-end",
                  checkboxInput("conc_marsilea_cluster_rows", .tr("Clustering lignes"), value = TRUE),
                  div(
                    class = "d-flex gap-1",
                    downloadButton("conc_marsilea_png_dl", .tr("Export PNG"),
                                   class = "btn-sm btn-outline-primary"),
                    downloadButton("conc_marsilea_csv_dl", .tr("Export CSV"),
                                   class = "btn-sm btn-outline-secondary")
                  )
                )
              ),
              uiOutput("conc_marsilea_status_ui"),
              plotOutput("conc_marsilea_plot", height = "480px")
            )
          ),
          bslib::nav_panel(
            title = .tr("🎨 Figure Studio & Brushing"),
            value = "figure_studio",
            div(
              class = "p-2",
              div(
                class = "d-flex flex-wrap align-items-end gap-2 mb-2 pb-2 border-bottom",
                selectInput(
                  "conc_studio_preset", .tr("Format journal"),
                  choices = stats::setNames(
                    c("nature_double", "nature_single",
                      "cell_double", "cell_single",
                      "science_double", "science_single"),
                    c("Nature Double (183 mm)", "Nature Single (89 mm)",
                      "Cell Double (174 mm)", "Cell Single (85 mm)",
                      "Science Double (120 mm)", "Science Single (55 mm)")
                  ),
                  selected = "nature_double",
                  width = "220px"
                ),
                downloadButton("conc_brushing_html_dl", .tr("Export Brushing (.html)"),
                               class = "btn-sm btn-outline-primary"),
                downloadButton("conc_figure_studio_svg_dl", .tr("Planche Studio (.svg)"),
                               class = "btn-sm btn-success"),
                selectInput(
                  "conc_studio_link_source", .tr("Source de sélection (iSEE)"),
                  choices = if (exists("ts_isee_link_choices", mode = "function")) ts_isee_link_choices() else c("None (unlinked)" = "none"),
                  selected = "none",
                  width = "200px"
                )
              ),
              ggiraph::girafeOutput("conc_brushing_plot", height = "380px")
            )
          ),
          bslib::nav_panel(
            title = .tr("🧾 Code R & Provenance (Live)"),
            value = "repro_code",
            div(
              class = "p-2",
              uiOutput("conc_provenance_badges"),
              div(
                class = "d-flex flex-wrap gap-2 mb-2 pb-2 border-bottom",
                tags$button(
                  type = "button",
                  class = "btn btn-sm btn-outline-primary",
                  onclick = "var el=document.getElementById('conc_repro_code_pre'); if(el && navigator.clipboard){navigator.clipboard.writeText(el.innerText);}",
                  .tr("📋 Copier le script R")
                ),
                downloadButton("conc_repro_script_dl", .tr("📥 Télécharger script (.R)"),
                               class = "btn-sm btn-primary"),
                downloadButton("conc_r_history_dl", .tr("📜 Historique R (.R)"),
                               class = "btn-sm btn-outline-success"),
                downloadButton("conc_provenance_json_dl", .tr("📄 Provenance (.json)"),
                               class = "btn-sm btn-outline-secondary"),
                downloadButton("conc_supp_s1_xlsx_dl", .tr("📊 Table S1 (.xlsx)"),
                               class = "btn-sm btn-success"),
                downloadButton("conc_reviewer_dossier_dl", .tr("📓 Dossier Reviewer (.html)"),
                               class = "btn-sm btn-info"),
                downloadButton("conc_repro_capsule_dl", .tr("🧊 ReproCapsule (.zip)"),
                               class = "btn-sm btn-warning")
              ),
              uiOutput("conc_repro_code_ui"),
              tags$details(
                class = "mt-2 border rounded p-2 bg-light",
                tags$summary(
                  style = "cursor:pointer;font-weight:600;font-size:0.85em;",
                  .tr("📜 Historique des commandes R (MetaboAnalyst-style)")
                ),
                div(class = "mt-2", uiOutput("conc_r_history_ui"))
              )
            )
          ),
          bslib::nav_panel(
            title = .tr("🧬 Meta-Enrichment (enrichit)"),
            value = "meta_enrich",
            div(
              class = "p-2",
              div(
                class = "row g-2 align-items-end mb-2 pb-2 border-bottom",
                div(
                  class = "col-md-2",
                  selectInput(
                    "conc_me_input", .tr("Type de signal"),
                    choices = stats::setNames(c("signed_score", "pvalue"),
                                              c(.tr("Score signé"), "P-value")),
                    selected = "signed_score"
                  )
                ),
                div(
                  class = "col-md-2",
                  selectInput(
                    "conc_me_method", .tr("Méthode"),
                    choices = stats::setNames(
                      c("mean", "max_abs", "fisher", "stouffer"),
                      c(.tr("Moyenne"), .tr("Max |score|"), "Fisher", "Stouffer")
                    ),
                    selected = "mean"
                  )
                ),
                div(
                  class = "col-md-2",
                  selectInput(
                    "conc_me_conflict", .tr("Conflits"),
                    choices = stats::setNames(
                      c("keep_all", "penalty", "strict"),
                      c(.tr("Tout garder"), .tr("Pénaliser"), .tr("Strict"))
                    ),
                    selected = "keep_all"
                  )
                ),
                div(
                  class = "col-md-2",
                  sliderInput("conc_me_top_n", .tr("Top gènes"),
                              min = 10L, max = 40L, value = 20L, step = 5L)
                ),
                div(
                  class = "col-md-4 d-flex flex-wrap gap-2 justify-content-end align-items-center",
                  checkboxInput("conc_me_interactive_svg", .tr("SVG interactif (ggiraph + brand.yml)"), value = FALSE),
                  actionButton("conc_me_pin_top", .tr("📌 Épingler Top 10 au Study Cart"),
                               class = "btn-sm btn-outline-primary"),
                  downloadButton("conc_me_png_dl", .tr("Export PNG"), class = "btn-sm btn-outline-primary"),
                  downloadButton("conc_me_dl_parquet", "Parquet", class = "btn-sm btn-outline-secondary"),
                  downloadButton("conc_me_dl_csv", .tr("CSV"), class = "btn-sm btn-outline-secondary")
                )
              ),
              uiOutput("conc_me_summary_ui"),
              uiOutput("conc_me_plot_ui"),
              div(class = "mt-2", DT::DTOutput("conc_me_table"))
            )
          )
        )
      )
    ))
  }

  observeEvent(input$open_concordance_btn, {
    .open_concordance_modal()
  }, ignoreInit = TRUE)

  conc_active_query <- reactive({
    mode <- input$conc_mode %||% "gene"
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    if (identical(mode, "signature")) {
      g <- pad$genes %||% character(0)
      if (length(g) == 0L) g <- ts_scratchpad_normalize_genes(input$conc_feature_select %||% character(0))
      lbl <- if (length(pad$signatures %||% character(0)) > 0L) {
        pad$signatures[1L]
      } else {
        sprintf("Study Cart (%d genes)", length(g))
      }
      list(label = lbl, genes = g)
    } else {
      sel <- trimws(as.character(input$conc_feature_select %||% ""))
      if (!nzchar(sel)) {
        cand <- .conc_candidate_genes()
        sel <- if (length(cand) > 0L) cand[1L] else ""
      }
      list(label = if (nzchar(sel)) sel else "Feature", genes = if (nzchar(sel)) sel else character(0))
    }
  })

  conc_data_bundle <- reactive({
    q <- conc_active_query()
    bulk_de <- resolve_bulk_de_df()
    bulk_surv <- if (is.list(global_data$bulk_obj)) global_data$bulk_obj$survival else NULL
    list(
      label = q$label,
      genes = q$genes,
      sc = ts_concordance_sc_data(global_data$sc_obj, q$genes),
      spatial = ts_concordance_spatial_data(global_data$spatial_obj, q$genes),
      bulk = ts_concordance_bulk_data(bulk_de, bulk_surv, q$genes)
    )
  })

  output$conc_metrics_strip <- renderUI({
    global_data$language
    d <- conc_data_bundle()
    sc_txt <- if (nrow(d$sc) > 0L) sprintf("SC max %.2f", max(d$sc$mean_expr, na.rm = TRUE)) else "SC —"
    sp_txt <- if (nrow(d$spatial) > 0L) {
      sprintf("Spatial %.2f (%.0f%%+)", attr(d$spatial, "mean_expr") %||% 0, attr(d$spatial, "pct_pos") %||% 0)
    } else "Spatial —"
    bk_lfc <- if (nrow(d$bulk) > 0L && any(!is.na(d$bulk$log2fc))) {
      sprintf("Bulk log2FC %.2f", stats::na.omit(d$bulk$log2fc)[1L])
    } else if (nrow(d$bulk) > 0L && any(!is.na(d$bulk$cox_hr))) {
      sprintf("Bulk HR %.2f", stats::na.omit(d$bulk$cox_hr)[1L])
    } else "Bulk —"
    div(
      class = "d-flex flex-wrap gap-1 justify-content-end",
      tags$span(class = "badge text-bg-primary-subtle text-dark border", sc_txt),
      tags$span(class = "badge text-bg-success-subtle text-dark border", sp_txt),
      tags$span(class = "badge text-bg-warning-subtle text-dark border", bk_lfc)
    )
  })

  output$conc_plot_sc <- renderPlot({
    d <- conc_data_bundle()
    pal <- .conc_palette_info()
    ts_concordance_plot_sc(d$sc, d$label, pal$colors)
  })

  output$conc_plot_spatial <- renderPlot({
    d <- conc_data_bundle()
    pal <- .conc_palette_info()
    ts_concordance_plot_spatial(d$spatial, d$label, pal$colors)
  })

  output$conc_plot_bulk <- renderPlot({
    d <- conc_data_bundle()
    pal <- .conc_palette_info()
    ts_concordance_plot_bulk(d$bulk, d$label, pal$colors)
  })

  output$conc_pub_bundle_dl <- downloadHandler(
    filename = function() {
      lbl <- gsub("[^A-Za-z0-9_-]+", "_", isolate(conc_active_query()$label %||% "study"))
      sprintf("biomentat_publication_bundle_%s_%s.zip", lbl, format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      d <- isolate(conc_data_bundle())
      pal <- isolate(.conc_palette_info())
      tmp_dir <- tempfile("biomentat_pub_bundle_")
      on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
      ts_build_publication_bundle(
        bundle_dir = tmp_dir,
        feature_label = d$label,
        genes = d$genes,
        sc_df = d$sc,
        sp_df = d$spatial,
        bulk_df = d$bulk,
        palette_name = pal$name,
        palette_colors = pal$colors,
        provenance = list(
          has_sc = !is.null(global_data$sc_obj),
          has_spatial = !is.null(global_data$spatial_obj),
          has_bulk = !is.null(global_data$bulk_obj)
        )
      )
      files_to_zip <- list.files(tmp_dir, full.names = TRUE)
      if (requireNamespace("zip", quietly = TRUE)) {
        zip::zipr(zipfile = file, files = files_to_zip)
      } else {
        utils::zip(zipfile = file, files = files_to_zip, flags = "-j")
      }
    }
  )

  # ── v1.5 H-03 : Cross-Omics Interactive UpSet ──────────────────────────────
  conc_upset_selected_rv <- reactiveVal(NULL)

  conc_upset_res <- reactive({
    bulk_de <- resolve_bulk_de_df()
    sc_mk <- if (!is.null(global_data$sc_shared)) global_data$sc_shared$markers_data else NULL
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    gs <- ts_cross_omics_gene_sets(
      bulk_de = bulk_de,
      sc_markers = sc_mk,
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      spatial_cache = global_data$spatial_results_cache,
      cart_genes = pad$genes %||% character(0)
    )
    ts_upset_compute_intersections(gs, max_combos = 20L, min_size = 1L)
  })

  observe({
    res <- conc_upset_res()
    cdf <- res$combos_df
    if (is.data.frame(cdf) && nrow(cdf) > 0L) {
      ch <- stats::setNames(
        cdf$combo_id,
        sprintf("%s (%d)", cdf$combo_id, cdf$size)
      )
      cur <- isolate(conc_upset_selected_rv())
      sel <- if (!is.null(cur) && cur %in% cdf$combo_id) cur else cdf$combo_id[1L]
      conc_upset_selected_rv(sel)
      updateSelectInput(session, "conc_upset_combo_select", choices = ch, selected = sel)
    } else {
      conc_upset_selected_rv(NULL)
      updateSelectInput(session, "conc_upset_combo_select", choices = character(0), selected = "")
    }
  })

  observeEvent(input$conc_upset_combo_select, {
    sel <- as.character(input$conc_upset_combo_select %||% "")
    if (nzchar(sel)) conc_upset_selected_rv(sel)
  }, ignoreInit = TRUE)

  observe({
    res <- conc_upset_res()
    req(is.list(res), is.data.frame(res$combos_df), nrow(res$combos_df) > 0L)
    ed <- tryCatch(suppressWarnings(plotly::event_data("plotly_click", source = "conc_upset")),
                   error = function(e) NULL)
    if (is.data.frame(ed) && nrow(ed) > 0L && "customdata" %in% colnames(ed)) {
      cid <- as.character(ed$customdata[1L])
      if (!is.na(cid) && nzchar(cid)) {
        conc_upset_selected_rv(cid)
        updateSelectInput(session, "conc_upset_combo_select", selected = cid)
      }
    }
  })

  output$conc_upset_plot <- plotly::renderPlotly({
    res <- conc_upset_res()
    pal <- .conc_palette_info()
    ts_upset_plot_plotly(
      res,
      palette_colors = pal$colors,
      selected_combo = conc_upset_selected_rv(),
      title = "Cross-Omics UpSet"
    )
  })

  output$conc_upset_genes_ui <- renderUI({
    global_data$language
    res <- conc_upset_res()
    if (!is.list(res) || nrow(res$combos_df) == 0L) {
      return(p(class = "small text-muted mb-0",
               .tr("Au moins 2 ensembles omiques non vides sont requis pour calculer les intersections UpSet.")))
    }
    sel <- conc_upset_selected_rv() %||% res$combos_df$combo_id[1L]
    genes <- res$genes_by_combo[[sel]] %||% character(0)
    row_info <- res$combos_df[res$combos_df$combo_id == sel, , drop = FALSE]
    pct_txt <- if (nrow(row_info) > 0L) sprintf("%.1f%%", row_info$pct_union[1L]) else ""
    shown <- utils::head(genes, 200L)
    div(
      div(
        class = "d-flex flex-wrap align-items-center gap-2 mb-2",
        tags$span(class = "badge text-bg-primary", sel),
        tags$span(class = "badge text-bg-light border",
                  sprintf("%d (%s)", length(genes), pct_txt)),
        tags$span(class = "small text-muted",
                  .tr("Cliquez sur une barre UpSet ou choisissez une intersection pour inspecter les gènes communs."))
      ),
      div(
        class = "d-flex flex-wrap gap-1",
        style = "max-height: 110px; overflow-y: auto;",
        lapply(shown, function(g) {
          tags$span(class = "badge text-bg-secondary-subtle text-dark border", g)
        })
      )
    )
  })

  observeEvent(input$conc_upset_pin_btn, {
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Cross-Omics Pin"))) return()
    res <- conc_upset_res()
    sel <- conc_upset_selected_rv()
    req(is.list(res), !is.null(sel), nzchar(sel))
    genes <- res$genes_by_combo[[sel]] %||% character(0)
    req(length(genes) > 0L)
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    global_data$gene_scratchpad <- ts_scratchpad_add_genes(pad, genes)
    showNotification(
      sprintf("%s: %s (%d)", .tr("📌 Épingler dans le Panier"), sel, length(genes)),
      type = "message", duration = 3
    )
  })

  output$conc_upset_csv_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_upset_intersections_%s.csv", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_upset_res())
      if (!is.list(res) || nrow(res$combos_df) == 0L) {
        utils::write.csv(data.frame(gene = character(0), combo_id = character(0), degree = integer(0)),
                         file, row.names = FALSE)
        return()
      }
      rows <- lapply(seq_len(nrow(res$combos_df)), function(i) {
        cid <- res$combos_df$combo_id[i]
        deg <- res$combos_df$degree[i]
        g <- res$genes_by_combo[[cid]] %||% character(0)
        if (length(g) == 0L) return(NULL)
        data.frame(gene = g, combo_id = cid, degree = deg, stringsAsFactors = FALSE)
      })
      df_out <- do.call(rbind, Filter(Negate(is.null), rows))
      utils::write.csv(df_out, file, row.names = FALSE)
    }
  )

  # ── v1.5 H-01 : Cross-Omics Alluvial Flow (Bulk -> SC -> Spatial) ────────────
  conc_alluvial_data <- reactive({
    scope <- input$conc_alluvial_scope %||% "auto"
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    target_genes <- if (identical(scope, "cart")) pad$genes %||% character(0) else NULL
    bulk_de <- resolve_bulk_de_df()
    ts_cross_omics_alluvial_data(
      bulk_de = bulk_de,
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      genes = target_genes,
      max_genes = 250L,
      max_strata = 6L
    )
  })

  output$conc_alluvial_plot <- renderPlot({
    mode_sel <- input$conc_alluvial_mode %||% "genes"
    pal <- .conc_palette_info()
    if (identical(mode_sel, "pathways")) {
      gs <- tryCatch(
        ts_cross_omics_gene_sets(
          bulk_de = resolve_bulk_de_df(),
          sc_markers = if (is.list(global_data$sc_shared)) global_data$sc_shared$markers_data else NULL,
          sc_obj = global_data$sc_obj,
          spatial_obj = global_data$spatial_obj,
          spatial_cache = global_data$spatial_results_cache
        ),
        error = function(e) NULL
      )
      validate(need(is.list(gs) && is.list(gs$sets) && length(gs$sets) >= 2L,
                    .tr("Chargez au moins 2 modalités pour le flux Pathway/Modality.")))
      set_names <- names(gs$sets)
      rows <- lapply(set_names, function(sn) {
        g <- gs$sets[[sn]]
        if (length(g) == 0L) return(NULL)
        data.frame(
          source = sn,
          pathway = sprintf("n=%d features", length(g)),
          weight = as.numeric(length(g)),
          stringsAsFactors = FALSE
        )
      })
      flow_df <- do.call(rbind, Filter(Negate(is.null), rows))
      validate(need(is.data.frame(flow_df) && nrow(flow_df) > 0L,
                    .tr("Aucun flux disponible.")))
      return(ts_cross_omics_pathway_alluvial(
        flow_df, axis1 = "source", axis2 = "pathway", weight_col = "weight",
        title = "Cross-Omics Modality Flow", palette = pal$colors
      ))
    }
    res <- conc_alluvial_data()
    ts_cross_omics_alluvial_plot(
      res,
      palette_colors = pal$colors,
      title = "Cross-Omics Alluvial Flow"
    )
  }, res = 110)

  output$conc_alluvial_csv_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_alluvial_flows_%s.csv", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_alluvial_data())
      tbl <- if (is.list(res) && is.data.frame(res$gene_table)) res$gene_table else data.frame(gene = character(0))
      utils::write.csv(tbl, file, row.names = FALSE)
    }
  )

  output$conc_alluvial_png_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_alluvial_flows_%s.png", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_alluvial_data())
      pal <- isolate(.conc_palette_info())
      grDevices::png(file, width = 10, height = 6.5, units = "in", res = 300)
      on.exit(grDevices::dev.off(), add = TRUE)
      p <- ts_cross_omics_alluvial_plot(
        res,
        palette_colors = pal$colors,
        title = "Cross-Omics Alluvial Flow"
      )
      if (!is.null(p)) print(p)
    }
  )

  # ── v1.6 F-05 : Composable Marsilea Multi-Omics Heatmap ───────────────────
  conc_marsilea_bundle <- reactive({
    scope <- input$conc_marsilea_scope %||% "auto"
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    target_genes <- if (identical(scope, "cart")) pad$genes %||% character(0) else NULL
    max_g <- suppressWarnings(as.integer(input$conc_marsilea_max_genes %||% 20L))
    if (!is.finite(max_g)) max_g <- 20L
    bulk_de <- resolve_bulk_de_df()
    bulk_vst <- global_data$bulk_vst %||% NULL
    build_cross_omics_marsilea_matrix(
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      bulk_de_df = bulk_de,
      bulk_vst = bulk_vst,
      genes = target_genes,
      max_genes = max_g
    )
  })

  output$conc_marsilea_status_ui <- renderUI({
    global_data$language
    b <- conc_marsilea_bundle()
    if (is.null(b)) {
      return(div(class = "alert alert-light border small mb-2",
                 .tr("Chargez au moins une modalité (Bulk DE, Single-Cell ou Spatial) pour générer la heatmap composable Marsilea.")))
    }
    fin_vals <- if (is.matrix(b$mat)) b$mat[is.finite(b$mat)] else numeric(0)
    all_zero <- length(fin_vals) > 0L && all(abs(fin_vals) < 1e-8)
    tagList(
      div(
        class = "d-flex flex-wrap gap-2 mb-2",
        tags$span(class = "badge text-bg-primary",
                  sprintf(.tr("%d gènes × %d colonnes"), b$n_genes, b$n_cols)),
        tags$span(class = "badge text-bg-light border",
                  paste(b$modalities_used, collapse = " · "))
      ),
      if (isTRUE(all_zero)) {
        div(class = "alert alert-warning py-1 px-2 small mb-2",
            .tr("Corps de matrice nul (z-score = 0) : un seul cluster/groupe détecté par modalité — lancez le clustering (>= 2 groupes) pour révéler les contrastes."))
      }
    )
  })

  output$conc_marsilea_plot <- renderPlot({
    b <- conc_marsilea_bundle()
    if (is.null(b)) {
      plot.new()
      text(0.5, 0.5, .tr("Aucune donnée multi-omique disponible pour la heatmap Marsilea."), cex = 1.05)
      return(invisible(NULL))
    }
    pal <- .conc_palette_info()
    ht <- plot_cross_omics_marsilea_heatmap(
      bundle = b,
      tracks = input$conc_marsilea_tracks %||% c("bulk_lfc", "sc_pct", "spatial_mean"),
      cluster_rows = isTRUE(input$conc_marsilea_cluster_rows),
      split_by_modality = TRUE,
      palette = pal$name,
      title = sprintf("Marsilea Cross-Omics (%d × %d)", b$n_genes, b$n_cols)
    )
    req(!is.null(ht))
    ComplexHeatmap::draw(ht, merge_legend = TRUE)
  }, res = 110)

  output$conc_marsilea_csv_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_marsilea_matrix_%s.csv", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      b <- isolate(conc_marsilea_bundle())
      if (is.null(b)) {
        utils::write.csv(data.frame(gene = character(0)), file, row.names = FALSE)
        return()
      }
      df_out <- cbind(b$row_tracks, as.data.frame(b$mat))
      utils::write.csv(df_out, file, row.names = FALSE)
    }
  )

  output$conc_marsilea_png_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_marsilea_heatmap_%s.png", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      b <- isolate(conc_marsilea_bundle())
      req(!is.null(b))
      pal <- isolate(.conc_palette_info())
      ht <- plot_cross_omics_marsilea_heatmap(
        bundle = b,
        tracks = isolate(input$conc_marsilea_tracks) %||% c("bulk_lfc", "sc_pct", "spatial_mean"),
        cluster_rows = isTRUE(isolate(input$conc_marsilea_cluster_rows)),
        split_by_modality = TRUE,
        palette = pal$name,
        title = sprintf("Marsilea Cross-Omics (%d × %d)", b$n_genes, b$n_cols)
      )
      req(!is.null(ht))
      grDevices::png(file, width = 11, height = 7.5, units = "in", res = 300)
      on.exit(grDevices::dev.off(), add = TRUE)
      ComplexHeatmap::draw(ht, merge_legend = TRUE)
    }
  )

  # ── v1.6 F-10 : Live Reproducible R Code & Provenance Drawer ──────────────
  output$conc_provenance_badges <- renderUI({
    global_data$language
    prov <- ts_collect_session_provenance(global_data)
    m_pill <- function(lbl, m) {
      ok <- isTRUE(m$loaded)
      tags$span(
        class = paste("badge rounded-pill", if (ok) "text-bg-success" else "text-bg-secondary"),
        if (ok) sprintf("%s: %s × %s", lbl, m$n_features, m$n_obs) else sprintf("%s: Off", lbl)
      )
    }
    div(
      class = "d-flex flex-wrap gap-2 mb-2",
      m_pill("Single-Cell", prov$modalities$single_cell),
      m_pill("Spatial", prov$modalities$spatial),
      m_pill("Bulk RNA", prov$modalities$bulk_rna),
      tags$span(class = "badge text-bg-light border",
                sprintf("%s: %s", .tr("Palette active"), prov$active_palette)),
      tags$span(class = "badge text-bg-info-subtle text-dark border",
                sprintf("Cart: %d genes", length(prov$study_cart$genes)))
    )
  })

  output$conc_brushing_plot <- ggiraph::renderGirafe({
    de_df <- tryCatch(resolve_bulk_de_df(), error = function(e) NULL)
    validate(need(is.data.frame(de_df) && nrow(de_df) > 0L,
                  "Bulk DE table required for linked brushing."))
    ts_linked_brushing_plot(de_df)
  })

  output$conc_brushing_html_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_linked_brushing_%s.html", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      de_df <- isolate(tryCatch(resolve_bulk_de_df(), error = function(e) NULL))
      req(is.data.frame(de_df) && nrow(de_df) > 0L)
      w <- ts_linked_brushing_plot(de_df)
      ts_export_linked_brushing_html(w, file)
    }
  )

  output$conc_figure_studio_svg_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_figure_studio_%s.svg", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      de_df <- isolate(tryCatch(resolve_bulk_de_df(), error = function(e) NULL))
      req(is.data.frame(de_df) && nrow(de_df) > 0L)
      lfc_c <- intersect(c("log2FoldChange", "log2FC", "logFC"), names(de_df))[1L]
      p_c   <- intersect(c("padj", "p_val_adj", "pvalue"), names(de_df))[1L]
      req(!is.na(lfc_c), !is.na(p_c))
      df <- data.frame(
        lfc = suppressWarnings(as.numeric(de_df[[lfc_c]])),
        nlp = -log10(pmax(suppressWarnings(as.numeric(de_df[[p_c]])), 1e-300))
      )
      df <- df[is.finite(df$lfc) & is.finite(df$nlp), , drop = FALSE]
      p1 <- ggplot2::ggplot(df, ggplot2::aes(x = lfc, y = nlp)) +
        ggplot2::geom_point(alpha = 0.65, size = 1.5, colour = "#3C5488") +
        ggplot2::labs(x = lfc_c, y = sprintf("-log10(%s)", p_c), title = "Volcano") +
        ggplot2::theme_minimal(base_size = 9)
      p2 <- ggplot2::ggplot(df, ggplot2::aes(x = lfc)) +
        ggplot2::geom_histogram(bins = 30, fill = "#00A087", colour = "white") +
        ggplot2::labs(x = lfc_c, y = "Count", title = "Effect Distribution") +
        ggplot2::theme_minimal(base_size = 9)
      comp <- ts_figure_studio_compose(list(p1, p2), ncol = 2L, tag_levels = "A",
                                       rasterize_points = nrow(df) > 5000L)
      ts_figure_studio_export(comp, file, preset = isolate(input$conc_studio_preset) %||% "nature_double")
    }
  )

  output$conc_repro_code_ui <- renderUI({
    script_txt <- ts_generate_live_r_script(global_data)
    tags$pre(
      id = "conc_repro_code_pre",
      class = "p-3 rounded border small",
      style = "max-height: 400px; overflow: auto; font-family: monospace; white-space: pre; background-color: #1e293b; color: #e2e8f0; border-color: #334155 !important;",
      tags$code(script_txt)
    )
  })

  output$conc_repro_script_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_reproducible_session_%s.R", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      txt <- isolate(ts_generate_live_r_script(global_data))
      writeLines(txt, file, useBytes = TRUE)
    }
  )

  # A-PM-18 (MetaboAnalyst 6.0): Reproducible R command history script preview & export
  output$conc_r_history_ui <- renderUI({
    req(exists("ts_r_history_from_session", mode = "function"),
        exists("ts_r_history_render_script", mode = "function"))
    hist_obj <- ts_r_history_from_session(global_data)
    hist_txt <- ts_r_history_render_script(hist_obj)
    tags$pre(
      id = "conc_r_history_pre",
      class = "p-3 rounded border small mb-0",
      style = "max-height: 360px; overflow: auto; font-family: monospace; white-space: pre; background-color: #0f172a; color: #e2e8f0; border-color: #334155 !important;",
      tags$code(hist_txt)
    )
  })

  output$conc_r_history_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_Rhistory_%s.R", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      hist_obj <- isolate(ts_r_history_from_session(global_data))
      ts_r_history_export(hist_obj, path = file)
    }
  )

  output$conc_provenance_json_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_provenance_%s.json", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      prov <- isolate(ts_collect_session_provenance(global_data))
      writeLines(jsonlite::toJSON(prov, auto_unbox = TRUE, pretty = TRUE), file, useBytes = TRUE)
    }
  )

  .lotf_collect_tables <- function() {
    bulk_de <- tryCatch(resolve_bulk_de_df(), error = function(e) NULL)
    ts_supp_s1_collect_tables(global_data = global_data, bulk_de = bulk_de)
  }

  output$conc_supp_s1_xlsx_dl <- downloadHandler(
    filename = function() {
      sprintf("Table_S1_Biomentat_%s.xlsx", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      prov <- isolate(ts_collect_session_provenance(global_data))
      tbls <- isolate(.lotf_collect_tables())
      ts_export_supp_table_s1(file = file, tables = tbls, provenance = prov)
    }
  )

  output$conc_reviewer_dossier_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_reviewer_dossier_%s.html", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      tbls <- isolate(.lotf_collect_tables())
      payload <- isolate(ts_reviewer_dossier_payload(
        global_data = global_data,
        bulk_de = tbls$Bulk_DE,
        pathways = tbls$Pathways,
        sc_markers = tbls$SC_Markers,
        language = global_data$language %||% "en"
      ))
      ts_render_reviewer_dossier(output_file = file, payload = payload)
    }
  )

  output$conc_repro_capsule_dl <- downloadHandler(
    filename = function() {
      sprintf("ReproCapsule_Biomentat_%s.zip", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      prov <- isolate(ts_collect_session_provenance(global_data))
      tbls <- isolate(.lotf_collect_tables())
      r_hist <- if (exists("ts_r_history_from_session", mode = "function")) {
        isolate(ts_r_history_from_session(global_data))
      } else NULL
      ts_export_repro_capsule(
        zip_path = file,
        tables = tbls,
        global_data = global_data,
        provenance = prov,
        r_history = r_hist
      )
    }
  )

  # ── v1.6 F-08 : Multi-Omics Meta-Enrichment (enrichit) ────────────────────
  conc_me_res <- reactive({
    input_mode <- input$conc_me_input %||% "signed_score"
    method <- input$conc_me_method %||% "mean"
    conflict <- input$conc_me_conflict %||% "keep_all"
    bulk_de <- resolve_bulk_de_df()
    sc_mk <- if (is.list(global_data$sc_results)) global_data$sc_results$markers else NULL
    sigs <- ts_multiomics_extract_signals(
      bulk_de = bulk_de,
      sc_markers = sc_mk,
      spatial_obj = global_data$spatial_obj,
      input_mode = input_mode
    )
    ts_multiomics_aggregate_omics(
      sigs,
      method = method,
      input_mode = input_mode,
      conflict_policy = conflict
    )
  })

  output$conc_me_summary_ui <- renderUI({
    res <- conc_me_res()
    df <- res$table
    n_conc <- if (nrow(df) > 0L) sum(df$concordant, na.rm = TRUE) else 0L
    div(
      class = "d-flex flex-wrap gap-2 mb-2",
      tags$span(class = "badge text-bg-primary",
                sprintf("%s: %s", .tr("Modalités"), paste(res$modalities, collapse = " + "))),
      tags$span(class = "badge text-bg-light border",
                sprintf("%s: %s", .tr("Méthode"), res$method)),
      tags$span(class = "badge text-bg-success",
                sprintf("%d %s / %d", n_conc, .tr("concordants"), nrow(df)))
    )
  })

  output$conc_me_plot_ui <- renderUI({
    if (isTRUE(input$conc_me_interactive_svg) &&
        exists("ts_ggiraph_available", mode = "function") &&
        ts_ggiraph_available()) {
      ggiraph::girafeOutput("conc_me_plot_girafe", height = "400px")
    } else {
      plotOutput("conc_me_plot", height = "380px")
    }
  })

  if (requireNamespace("ggiraph", quietly = TRUE)) {
    output$conc_me_plot_girafe <- ggiraph::renderGirafe({
      res <- conc_me_res()
      pal <- isolate(.conc_palette_info()$colors)
      ts_girafe_consensus_plot(
        res,
        top_n = input$conc_me_top_n %||% 20L,
        palette = pal[seq_len(min(2L, length(pal)))]
      )
    })
  }

  output$conc_me_plot <- renderPlot({
    res <- conc_me_res()
    pal <- isolate(.conc_palette_info()$colors)
    ts_multiomics_plot_consensus(
      res,
      top_n = input$conc_me_top_n %||% 20L,
      palette = pal[seq_len(min(2L, length(pal)))]
    )
  }, res = 110)

  output$conc_me_table <- DT::renderDT({
    res <- conc_me_res()
    df <- utils::head(res$table, 100L)
    ts_datatable(df, page_length = 8L, rownames = FALSE, scroll_x = TRUE, dom = "ftp", buttons = FALSE)
  })

  observeEvent(input$conc_me_pin_top, {
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Cross-Omics Pin"))) return()
    res <- isolate(conc_me_res())
    top_genes <- utils::head(res$table$gene, 10L)
    req(length(top_genes) > 0L)
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    global_data$gene_scratchpad <- ts_scratchpad_add(pad, top_genes)
    showNotification(
      sprintf(.tr("📌 %d gènes épinglés au Study Cart."), length(top_genes)),
      type = "message"
    )
  }, ignoreInit = TRUE)

  output$conc_me_dl_csv <- downloadHandler(
    filename = function() {
      sprintf("biomentat_meta_enrichment_%s.csv", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_me_res())
      utils::write.csv(res$table, file, row.names = FALSE)
    }
  )

  output$conc_me_dl_parquet <- downloadHandler(
    filename = function() {
      sprintf("biomentat_meta_enrichment_%s.parquet", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_me_res())
      ts_write_parquet_safe(res$table, file)
    }
  )

  output$conc_me_png_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_meta_enrichment_%s.png", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_me_res())
      pal <- isolate(.conc_palette_info()$colors)
      grDevices::png(file, width = 9, height = 6, units = "in", res = 300)
      on.exit(grDevices::dev.off(), add = TRUE)
      p <- ts_multiomics_plot_consensus(
        res,
        top_n = isolate(input$conc_me_top_n) %||% 20L,
        palette = pal[seq_len(min(2L, length(pal)))]
      )
      if (!is.null(p)) print(p)
    }
  )

  conc_chord_res <- reactive({
    bulk_df <- tryCatch(resolve_bulk_de_df(), error = function(e) NULL)
    gene_sets <- ts_cross_omics_chord_gene_sets(global_data)
    ts_cross_omics_chord_matrix(
      bulk_de = bulk_df,
      sc_markers = gene_sets$sc,
      spatial_markers = gene_sets$spatial
    )
  })

  output$conc_chord_plot <- renderPlot({
    res <- conc_chord_res()
    pal <- isolate(.conc_palette_info()$colors)
    ts_plot_cross_omics_chord(res$matrix, palette = pal)
  }, res = 110)

  output$conc_chord_png_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_cross_omics_chord_%s.png", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_chord_res())
      pal <- isolate(.conc_palette_info()$colors)
      grDevices::png(file, width = 8, height = 8, units = "in", res = 300)
      on.exit(grDevices::dev.off(), add = TRUE)
      ts_plot_cross_omics_chord(res$matrix, palette = pal)
    }
  )

  output$conc_chord_csv_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_cross_omics_chord_%s.csv", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_chord_res())
      utils::write.csv(res$links, file, row.names = FALSE)
    }
  )

  output$cross_hub_pathway_grid_plot <- renderPlot({
    req(exists("ts_plot_pathway_node_grid", mode = "function"))
    bulk_df <- tryCatch(resolve_bulk_de_df(), error = function(e) NULL)
    mat <- NULL
    layers <- NULL
    if (is.data.frame(bulk_df) && nrow(bulk_df) >= 3L && "log2FoldChange" %in% names(bulk_df)) {
      top_df <- head(bulk_df[is.finite(bulk_df$log2FoldChange), , drop = FALSE], 12L)
      if (nrow(top_df) >= 3L) {
        g_names <- if ("gene" %in% names(top_df)) {
          as.character(top_df$gene)
        } else if (!is.null(rownames(top_df))) {
          rownames(top_df)
        } else {
          sprintf("Gene_%d", seq_len(nrow(top_df)))
        }
        lfc <- as.numeric(top_df$log2FoldChange)
        stat_v <- if ("stat" %in% names(top_df) && all(is.finite(head(top_df$stat, nrow(top_df))))) {
          as.numeric(top_df$stat) / max(abs(top_df$stat), 1)
        } else {
          lfc * 0.85
        }
        mat <- cbind(Bulk_LFC = lfc, Bulk_Stat = stat_v)
        rownames(mat) <- make.unique(g_names)
        layers <- c("Bulk", "Bulk")
      }
    }
    if (is.null(mat)) {
      mat <- matrix(
        c(-1.8, -1.2, 0.4, 0.9,
           0.6,  1.1, 1.7, 2.1,
          -0.9, -0.4, 0.2, 0.7,
           1.5,  0.8, -0.3, -1.1,
           0.2,  0.5, 0.9, 1.3),
        nrow = 5L, byrow = TRUE,
        dimnames = list(
          c("TP53", "STAT3", "IFNG", "MYC", "CD274"),
          c("Bulk_A", "Bulk_B", "SC_A", "Spatial_A")
        )
      )
      layers <- c("Bulk", "Bulk", "SC", "Spatial")
    }
    ts_plot_pathway_node_grid(
      mat,
      omics_layer = layers,
      use_quantile_bounds = isTRUE(input$cross_hub_ai_qclip)
    )
  }, res = 100)

  output$cross_hub_workflow_diff_txt <- renderText({
    req(exists("ts_workflow_plan_diff", mode = "function"),
        exists("ts_format_workflow_plan_diff", mode = "function"))
    baseline_plan <- list(
      sc_loaded = FALSE,
      bulk_loaded = FALSE,
      spatial_loaded = FALSE,
      quantile_clip_pct = "10-90",
      mode = "expert_workbench"
    )
    current_plan <- list(
      sc_loaded = !is.null(global_data$sc_obj),
      bulk_loaded = !is.null(global_data$bulk_obj),
      spatial_loaded = !is.null(global_data$spatial_obj),
      quantile_clip_pct = if (isTRUE(input$cross_hub_ai_qclip)) "10-90" else "unclipped",
      mode = "expert_workbench"
    )
    diff_res <- ts_workflow_plan_diff(baseline_plan, current_plan)
    ts_format_workflow_plan_diff(diff_res)
  })

  # ── A-SC-09 (KANA): Snapshot Comparison Gallery Panel ────────────────────
  .get_snapshot_gallery <- function() {
    gal <- global_data$snapshot_gallery
    if (is.null(gal) || !is.list(gal$items)) {
      if (exists("ts_snapshot_gallery_new", mode = "function")) {
        return(ts_snapshot_gallery_new())
      }
      return(list(schema = "biomentat-snapshot-gallery/v1", items = list()))
    }
    gal
  }

  .sync_snapshot_selectors <- function(gal) {
    df <- if (exists("ts_snapshot_gallery_summary", mode = "function")) {
      ts_snapshot_gallery_summary(gal)
    } else data.frame()
    if (nrow(df) == 0L) {
      updateSelectInput(session, "cross_hub_snap_cmp_a", choices = character(0), selected = character(0))
      updateSelectInput(session, "cross_hub_snap_cmp_b", choices = character(0), selected = character(0))
      return(invisible(NULL))
    }
    ch <- stats::setNames(df$snapshot_id, sprintf("[%s] %s (%s)", df$snapshot_id, df$label, df$domain))
    cur_a <- isolate(input$cross_hub_snap_cmp_a)
    cur_b <- isolate(input$cross_hub_snap_cmp_b)
    sel_a <- if (!is.null(cur_a) && cur_a %in% df$snapshot_id) cur_a else df$snapshot_id[max(1L, nrow(df) - 1L)]
    sel_b <- if (!is.null(cur_b) && cur_b %in% df$snapshot_id && !identical(cur_b, sel_a)) {
      cur_b
    } else {
      df$snapshot_id[nrow(df)]
    }
    updateSelectInput(session, "cross_hub_snap_cmp_a", choices = ch, selected = sel_a)
    updateSelectInput(session, "cross_hub_snap_cmp_b", choices = ch, selected = sel_b)
    invisible(NULL)
  }

  .build_snapshot_thumb_plot <- function(metrics, title_txt) {
    vals <- c(
      SC = as.numeric(metrics$sc_cells %||% 0),
      Bulk = as.numeric(metrics$bulk_genes %||% 0),
      Spatial = as.numeric(metrics$spatial_spots %||% 0),
      Cart = as.numeric(metrics$cart_genes %||% 0)
    )
    df <- data.frame(
      domain = factor(names(vals), levels = names(vals)),
      count  = log10(vals + 1),
      raw    = vals,
      stringsAsFactors = FALSE
    )
    ggplot2::ggplot(df, ggplot2::aes(x = .data$domain, y = .data$count, fill = .data$domain)) +
      ggplot2::geom_col(width = 0.62, alpha = 0.88) +
      ggplot2::geom_text(ggplot2::aes(label = .data$raw), vjust = -0.35, size = 2.8) +
      ggplot2::scale_fill_manual(values = c(SC = "#0D6EFD", Bulk = "#198754", Spatial = "#6F42C1", Cart = "#0DCAF0")) +
      ggplot2::labs(title = title_txt, x = NULL, y = "log10(n+1)") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_text(face = "bold", size = 9))
  }

  observeEvent(input$cross_hub_snap_capture, {
    req(exists("ts_snapshot_capture_session_state", mode = "function"),
        exists("ts_snapshot_gallery_add", mode = "function"))
    bulk_de <- tryCatch(resolve_bulk_de_df(), error = function(e) NULL)
    st <- list(
      sc_obj          = isolate(global_data$sc_obj),
      bulk_obj        = isolate(global_data$bulk_obj),
      spatial_obj     = isolate(global_data$spatial_obj),
      gene_scratchpad = isolate(global_data$gene_scratchpad),
      language        = isolate(global_data$language %||% "en"),
      global_palette  = isolate(global_data$global_palette %||% "default")
    )
    cap <- ts_snapshot_capture_session_state(
      state_list = st,
      label      = input$cross_hub_snap_label,
      notes      = input$cross_hub_snap_notes,
      bulk_de    = bulk_de
    )
    thumb <- if (exists("ts_snapshot_render_thumb_b64", mode = "function")) {
      tryCatch(ts_snapshot_render_thumb_b64(.build_snapshot_thumb_plot(cap$metrics, cap$label)),
               error = function(e) NULL)
    } else NULL
    gal <- ts_snapshot_gallery_add(
      gallery   = .get_snapshot_gallery(),
      label     = cap$label,
      domain    = cap$domain,
      metrics   = cap$metrics,
      params    = cap$params,
      notes     = cap$notes,
      thumb_b64 = thumb
    )
    global_data$snapshot_gallery <- gal
    .sync_snapshot_selectors(gal)
    updateTextInput(session, "cross_hub_snap_label", value = "")
    updateTextInput(session, "cross_hub_snap_notes", value = "")
    showNotification(sprintf("\U0001f4f8 Snapshot: %s (%d)", cap$label, length(gal$items)),
                     type = "message", duration = 3)
  })

  observeEvent(input$cross_hub_snap_remove_a, {
    req(exists("ts_snapshot_gallery_remove", mode = "function"), input$cross_hub_snap_cmp_a)
    gal <- ts_snapshot_gallery_remove(.get_snapshot_gallery(), input$cross_hub_snap_cmp_a)
    global_data$snapshot_gallery <- gal
    .sync_snapshot_selectors(gal)
  })

  observeEvent(input$cross_hub_gallery_clear, {
    req(exists("ts_snapshot_gallery_new", mode = "function"))
    gal <- ts_snapshot_gallery_new()
    global_data$snapshot_gallery <- gal
    .sync_snapshot_selectors(gal)
  })

  output$cross_hub_snap_gallery_ui <- renderUI({
    global_data$language
    gal <- .get_snapshot_gallery()
    if (length(gal$items) == 0L) {
      return(div(class = "alert alert-light border small text-muted mb-0",
                 .tr("Aucun snapshot capturé — cliquez sur « Capturer un snapshot » pour figer l'état courant.")))
    }
    cards <- lapply(gal$items, function(it) {
      lbl_raw <- as.character(it$label %||% "")
      dom_raw <- as.character(it$domain %||% "Cross-Omics")
      sid_raw <- as.character(it$snapshot_id %||% "")
      nts_raw <- as.character(it$notes %||% "")
      ts_raw  <- as.character(it$created_utc %||% "")
      safe_thumb <- if (exists(".co_ai_valid_thumb_uri", mode = "function")) {
        .co_ai_valid_thumb_uri(it$thumb_b64)
      } else NULL
      img_el <- if (!is.null(safe_thumb)) {
        tags$img(src = safe_thumb, alt = lbl_raw,
                 class = "img-fluid rounded border mb-2", style = "max-height:130px;width:100%;object-fit:contain;")
      } else NULL
      m <- it$metrics %||% list()
      div(
        class = "col-12 col-sm-6 col-lg-3",
        div(
          class = "card h-100 border shadow-sm",
          div(
            class = "card-body p-2 d-flex flex-column justify-content-between",
            div(
              div(class = "d-flex justify-content-between align-items-center mb-1 gap-1",
                  tags$span(class = "badge text-bg-secondary", sid_raw),
                  tags$span(class = "badge text-bg-info text-dark", dom_raw)),
              img_el,
              tags$div(class = "fw-bold small text-truncate", title = lbl_raw, lbl_raw),
              if (nzchar(nts_raw)) tags$div(class = "text-muted", style = "font-size:0.72rem;", nts_raw),
              tags$div(class = "text-muted mt-1", style = "font-size:0.68rem;", ts_raw)
            ),
            div(
              class = "d-flex flex-wrap gap-1 mt-2 pt-1 border-top",
              style = "font-size:0.7rem;",
              tags$span(class = "badge bg-light text-dark border", sprintf("SC:%d", as.integer(m$sc_cells %||% 0L))),
              tags$span(class = "badge bg-light text-dark border", sprintf("DE:%d", as.integer(m$bulk_de_sig %||% 0L))),
              tags$span(class = "badge bg-light text-dark border", sprintf("Cart:%d", as.integer(m$cart_genes %||% 0L)))
            )
          )
        )
      )
    })
    div(class = "row g-2", cards)
  })

  cross_hub_snap_cmp_res <- reactive({
    req(exists("ts_snapshot_gallery_compare", mode = "function"))
    gal <- .get_snapshot_gallery()
    id_a <- input$cross_hub_snap_cmp_a
    id_b <- input$cross_hub_snap_cmp_b
    if (length(gal$items) < 2L || is.null(id_a) || is.null(id_b) || !nzchar(id_a) || !nzchar(id_b) || identical(id_a, id_b)) {
      return(NULL)
    }
    tryCatch(ts_snapshot_gallery_compare(gal, id_a, id_b), error = function(e) NULL)
  })

  output$cross_hub_snap_cmp_cards_ui <- renderUI({
    global_data$language
    cmp <- cross_hub_snap_cmp_res()
    if (is.null(cmp)) {
      return(div(class = "small text-muted",
                 .tr("Sélectionnez deux snapshots distincts pour afficher le comparatif côte à côte.")))
    }
    mk_side <- function(snap, tag_lbl, cls) {
      lbl <- as.character(snap$label %||% "")
      safe_thumb <- if (exists(".co_ai_valid_thumb_uri", mode = "function")) {
        .co_ai_valid_thumb_uri(snap$thumb_b64)
      } else NULL
      img_el <- if (!is.null(safe_thumb)) {
        tags$img(src = safe_thumb, alt = lbl, class = "img-fluid rounded border mt-1",
                 style = "max-height:150px;object-fit:contain;")
      } else NULL
      div(
        class = "col-12 col-md-6",
        div(
          class = paste("card border p-2", cls),
          div(class = "d-flex justify-content-between align-items-center",
              tags$strong(class = "small", sprintf("%s: [%s] %s", tag_lbl, snap$snapshot_id, snap$label)),
              tags$span(class = "badge bg-light text-dark border", snap$domain)),
          img_el
        )
      )
    }
    div(class = "row g-2 mb-2",
        mk_side(cmp$snapshot_a, "A", "border-primary"),
        mk_side(cmp$snapshot_b, "B", "border-success"))
  })

  output$cross_hub_snap_cmp_metrics_ui <- renderUI({
    cmp <- cross_hub_snap_cmp_res()
    if (is.null(cmp) || !is.data.frame(cmp$metrics_diff) || nrow(cmp$metrics_diff) == 0L) return(NULL)
    df <- cmp$metrics_diff
    rows <- lapply(seq_len(nrow(df)), function(i) {
      r <- df[i, ]
      d_txt <- if (is.finite(r$delta)) sprintf("%+g", r$delta) else "\u2014"
      p_txt <- if (is.finite(r$pct_change)) sprintf("%+.1f%%", r$pct_change) else "\u2014"
      tags$tr(
        tags$td(tags$code(r$metric)),
        tags$td(r$value_a),
        tags$td(r$value_b),
        tags$td(d_txt),
        tags$td(p_txt),
        tags$td(tags$span(class = "badge bg-light text-dark border", r$status))
      )
    })
    tags$table(
      class = "table table-sm table-bordered small mb-0",
      tags$thead(tags$tr(
        tags$th("Metric"), tags$th("A"), tags$th("B"),
        tags$th("Delta"), tags$th("%"), tags$th("Status")
      )),
      tags$tbody(rows)
    )
  })

  output$cross_hub_snap_cmp_params_txt <- renderText({
    cmp <- cross_hub_snap_cmp_res()
    if (is.null(cmp)) return("")
    cmp$summary_text
  })

  output$cross_hub_gallery_json_dl <- downloadHandler(
    filename = function() sprintf("biomentat_snapshot_gallery_%s.json", format(Sys.Date(), "%Y-%m-%d")),
    content = function(file) {
      req(exists("ts_snapshot_gallery_save_json", mode = "function"))
      ts_snapshot_gallery_save_json(.get_snapshot_gallery(), file = file, allowed_roots = tempdir())
    }
  )

  # ── A-AI-08 (Pluto Bio) : Experiment Canvas & Storyboard ─────────────────
  .get_storyboard <- function() {
    sb <- global_data$storyboard
    if (is.list(sb) && identical(sb$schema, "biomentat-storyboard/v1") && is.list(sb$panels)) {
      return(sb)
    }
    if (exists("ts_storyboard_new", mode = "function")) {
      return(ts_storyboard_new())
    }
    list(
      schema = "biomentat-storyboard/v1",
      title = "Biomentat Experiment Storyboard",
      layout = "2x2",
      journal_preset = "nature_double",
      palette = "npg",
      panels = list()
    )
  }

  .sb_source_domain <- function(ptype) {
    switch(
      as.character(ptype)[1L],
      volcano_de      = "Bulk RNA-seq",
      ma_de           = "Bulk RNA-seq",
      sc_umap         = "Single-Cell",
      sc_qc_funnel    = "Single-Cell",
      spatial_map     = "Spatial",
      pathway_grid    = "Pathways",
      snapshot_metric = "Cross-Omics",
      narrative_note  = "Cross-Omics",
      "Cross-Omics"
    )
  }

  .build_sb_data_bundle <- function() {
    bulk_de <- tryCatch(resolve_bulk_de_df(), error = function(e) NULL)
    pw_df <- global_data$bulk_pathway_results %||%
      (if (is.list(global_data$bulk_obj)) global_data$bulk_obj$pathways else NULL)
    sc_n <- if (!is.null(global_data$sc_obj)) {
      tryCatch(ncol(global_data$sc_obj), error = function(e) 0L)
    } else 0L
    bk_n <- if (is.data.frame(bulk_de)) nrow(bulk_de) else 0L
    sp_n <- if (is.list(global_data$spatial_obj) && !is.null(global_data$spatial_obj$sketch)) {
      tryCatch(ncol(global_data$spatial_obj$sketch), error = function(e) 0L)
    } else 0L
    cart_n <- length((global_data$gene_scratchpad %||% list())$genes %||% character(0))
    sm <- list()
    if (sc_n > 0L) sm$SC_Cells <- sc_n
    if (bk_n > 0L) sm$Bulk_DE_Rows <- bk_n
    if (sp_n > 0L) sm$Spatial_Spots <- sp_n
    if (cart_n > 0L) sm$Study_Cart_Genes <- cart_n

    list(
      bulk_de          = bulk_de,
      sc_obj           = global_data$sc_obj,
      spatial_obj      = global_data$spatial_obj,
      pathways         = pw_df,
      snapshot_metrics = sm
    )
  }

  observeEvent(global_data$language, {
    updateSelectInput(
      session, "cross_hub_sb_panel_type",
      choices = stats::setNames(
        c("volcano_de", "ma_de", "sc_umap", "sc_qc_funnel",
          "spatial_map", "pathway_grid", "snapshot_metric", "narrative_note"),
        c(.tr("Volcano DE (Bulk)"), .tr("MA Plot DE (Bulk)"),
          .tr("UMAP (Single-Cell)"), .tr("QC Funnel (Single-Cell)"),
          .tr("Carte Spatiale"), .tr("Grille Pathways"),
          .tr("Métriques Session"), .tr("Note Narrative"))
      ),
      selected = isolate(input$cross_hub_sb_panel_type) %||% "volcano_de"
    )
  }, ignoreInit = TRUE)

  observeEvent(list(
    input$cross_hub_sb_title,
    input$cross_hub_sb_layout,
    input$cross_hub_sb_preset,
    input$cross_hub_sb_palette
  ), {
    sb <- isolate(.get_storyboard())
    ttl <- trimws(as.character(input$cross_hub_sb_title %||% ""))
    if (nzchar(ttl)) sb$title <- ttl
    lay <- as.character(input$cross_hub_sb_layout %||% "")[1L]
    if (lay %in% c("1x1", "1x2", "2x1", "2x2", "2x3", "3x2", "1x3", "3x1", "auto")) {
      sb$layout <- lay
    }
    pr <- as.character(input$cross_hub_sb_preset %||% "")[1L]
    if (exists("ts_figure_studio_presets", mode = "function") &&
        pr %in% names(ts_figure_studio_presets())) {
      sb$journal_preset <- pr
    }
    pal <- tolower(as.character(input$cross_hub_sb_palette %||% "")[1L])
    if (pal %in% c("npg", "aaas", "nejm", "lancet", "jco", "d3")) {
      sb$palette <- pal
    }
    global_data$storyboard <- sb
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_sb_add, {
    req(exists("ts_storyboard_add_panel", mode = "function"))
    sb <- isolate(.get_storyboard())
    ptype <- as.character(input$cross_hub_sb_panel_type %||% "volcano_de")[1L]
    ttl   <- as.character(input$cross_hub_sb_panel_title %||% "")[1L]
    cap   <- as.character(input$cross_hub_sb_panel_caption %||% "")[1L]
    sb_new <- tryCatch(
      ts_storyboard_add_panel(
        sb            = sb,
        panel_type    = ptype,
        title         = if (nzchar(trimws(ttl))) ttl else NULL,
        caption       = cap,
        source_domain = .sb_source_domain(ptype)
      ),
      error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 4)
        NULL
      }
    )
    req(!is.null(sb_new))
    global_data$storyboard <- sb_new
    updateTextInput(session, "cross_hub_sb_panel_title", value = "")
    updateTextAreaInput(session, "cross_hub_sb_panel_caption", value = "")
    showNotification(
      sprintf("%s (%d)", .tr("Panneau ajouté au Storyboard"), length(sb_new$panels)),
      type = "message", duration = 3
    )
  }, ignoreInit = TRUE)

  observeEvent(input$cross_hub_sb_panel_op, {
    op_info <- input$cross_hub_sb_panel_op
    req(is.list(op_info), !is.null(op_info$id), !is.null(op_info$op))
    pid <- as.character(op_info$id)[1L]
    op  <- as.character(op_info$op)[1L]
    sb  <- isolate(.get_storyboard())
    sb_next <- tryCatch({
      if (identical(op, "remove") && exists("ts_storyboard_remove_panel", mode = "function")) {
        ts_storyboard_remove_panel(sb, pid)
      } else if (op %in% c("up", "down") && exists("ts_storyboard_reorder_panels", mode = "function")) {
        ts_storyboard_reorder_panels(sb, pid, direction = op)
      } else {
        sb
      }
    }, error = function(e) {
      showNotification(conditionMessage(e), type = "error", duration = 3)
      sb
    })
    global_data$storyboard <- sb_next
  }, ignoreInit = TRUE)

  output$cross_hub_sb_panels_ui <- renderUI({
    global_data$language
    sb <- .get_storyboard()
    if (length(sb$panels) == 0L) {
      return(div(
        class = "alert alert-light border small text-muted mb-0",
        .tr("Aucun panneau dans le Storyboard — ajoutez un panneau ci-dessus pour composer votre figure.")
      ))
    }
    op_input_json <- as.character(jsonlite::toJSON(session$ns("cross_hub_sb_panel_op"), auto_unbox = TRUE))
    n_tot <- length(sb$panels)
    cards <- lapply(seq_len(n_tot), function(i) {
      p <- sb$panels[[i]]
      pid_raw  <- as.character(p$panel_id %||% "")[1L]
      pid_attr <- htmltools::htmlEscape(pid_raw, attribute = TRUE)
      pid_txt  <- htmltools::htmlEscape(pid_raw)
      dom_txt  <- htmltools::htmlEscape(as.character(p$source_domain %||% "Cross-Omics")[1L])
      typ_txt  <- htmltools::htmlEscape(as.character(p$panel_type %||% "")[1L])
      ttl_txt  <- htmltools::htmlEscape(as.character(p$title %||% "")[1L])
      cap_txt  <- htmltools::htmlEscape(as.character(p$caption %||% "")[1L])

      mk_op_btn <- function(op_val, label_txt, cls_txt, disabled = FALSE) {
        js_fn <- sprintf(
          "if(window.Shiny){Shiny.setInputValue(%s,{id:this.getAttribute('data-panel-id'),op:'%s',nonce:Date.now()},{priority:'event'});}",
          op_input_json, op_val
        )
        dis_attr <- if (isTRUE(disabled)) " disabled" else ""
        htmltools::HTML(sprintf(
          '<button type="button" class="btn btn-sm %s" data-panel-id="%s" onclick="%s"%s>%s</button>',
          cls_txt,
          pid_attr,
          htmltools::htmlEscape(js_fn, attribute = TRUE),
          dis_attr,
          htmltools::htmlEscape(label_txt)
        ))
      }

      div(
        class = "card border mb-2 shadow-sm",
        `data-panel-id` = pid_raw,
        div(
          class = "card-body p-2",
          div(
            class = "d-flex justify-content-between align-items-start gap-2",
            div(
              class = "flex-grow-1",
              div(
                class = "d-flex flex-wrap gap-1 mb-1",
                tags$span(class = "badge text-bg-secondary", htmltools::HTML(pid_txt)),
                tags$span(class = "badge text-bg-info text-dark", htmltools::HTML(dom_txt)),
                tags$span(class = "badge text-bg-light border text-dark", htmltools::HTML(typ_txt))
              ),
              tags$div(class = "fw-bold small", htmltools::HTML(ttl_txt)),
              if (nzchar(cap_txt)) {
                tags$div(class = "text-muted small mt-1", htmltools::HTML(cap_txt))
              }
            ),
            div(
              class = "d-flex flex-nowrap gap-1 flex-shrink-0",
              mk_op_btn("up", .tr("Monter"), "btn-outline-secondary", disabled = (i == 1L)),
              mk_op_btn("down", .tr("Descendre"), "btn-outline-secondary", disabled = (i == n_tot)),
              mk_op_btn("remove", .tr("Supprimer"), "btn-outline-danger", disabled = FALSE)
            )
          )
        )
      )
    })
    div(class = "d-flex flex-column", style = "max-height: 460px; overflow-y: auto;", cards)
  })

  output$cross_hub_sb_preview_plot <- renderPlot({
    sb <- .get_storyboard()
    if (length(sb$panels) == 0L) {
      if (exists(".ts_storyboard_placeholder_plot", mode = "function")) {
        return(.ts_storyboard_placeholder_plot(
          sb$title,
          .tr("Aucun panneau dans le Storyboard — ajoutez un panneau ci-dessus pour composer votre figure.")
        ))
      }
      plot.new()
      text(0.5, 0.5, .tr("Aucun panneau dans le Storyboard — ajoutez un panneau ci-dessus pour composer votre figure."))
      return(invisible(NULL))
    }
    req(exists("ts_storyboard_compose_figure", mode = "function"))
    ts_storyboard_compose_figure(sb, data_bundle = .build_sb_data_bundle())
  }, res = 110)

  output$cross_hub_sb_png_dl <- downloadHandler(
    filename = function() sprintf("biomentat_storyboard_%s.png", format(Sys.Date(), "%Y-%m-%d")),
    content = function(file) {
      req(exists("ts_storyboard_compose_figure", mode = "function"),
          exists("ts_figure_studio_export", mode = "function"))
      sb <- isolate(.get_storyboard())
      req(length(sb$panels) > 0L)
      comp <- ts_storyboard_compose_figure(sb, data_bundle = isolate(.build_sb_data_bundle()))
      ts_figure_studio_export(comp, file = file, preset = sb$journal_preset)
    }
  )

  output$cross_hub_sb_svg_dl <- downloadHandler(
    filename = function() sprintf("biomentat_storyboard_%s.svg", format(Sys.Date(), "%Y-%m-%d")),
    content = function(file) {
      req(exists("ts_storyboard_compose_figure", mode = "function"),
          exists("ts_figure_studio_export", mode = "function"))
      sb <- isolate(.get_storyboard())
      req(length(sb$panels) > 0L)
      comp <- ts_storyboard_compose_figure(sb, data_bundle = isolate(.build_sb_data_bundle()))
      ts_figure_studio_export(comp, file = file, preset = sb$journal_preset)
    }
  )

  output$cross_hub_sb_html_dl <- downloadHandler(
    filename = function() sprintf("biomentat_storyboard_%s.html", format(Sys.Date(), "%Y-%m-%d")),
    content = function(file) {
      req(exists("ts_storyboard_export_html", mode = "function"))
      sb <- isolate(.get_storyboard())
      ts_storyboard_export_html(
        sb = sb,
        file = file,
        data_bundle = isolate(.build_sb_data_bundle()),
        allowed_roots = dirname(file)
      )
    }
  )

  output$cross_hub_sb_json_dl <- downloadHandler(
    filename = function() sprintf("biomentat_storyboard_%s.json", format(Sys.Date(), "%Y-%m-%d")),
    content = function(file) {
      req(exists("ts_storyboard_save_json", mode = "function"))
      sb <- isolate(.get_storyboard())
      ts_storyboard_save_json(sb, file = file, allowed_roots = dirname(file))
    }
  )

  observeEvent(input$cross_hub_sb_json_upload, {
    f <- input$cross_hub_sb_json_upload
    req(!is.null(f), nzchar(f$datapath), exists("ts_storyboard_load_json", mode = "function"))
    sb_loaded <- tryCatch(
      ts_storyboard_load_json(f$datapath, allowed_roots = dirname(f$datapath)),
      error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 4)
        NULL
      }
    )
    req(!is.null(sb_loaded))
    global_data$storyboard <- sb_loaded
    updateTextInput(session, "cross_hub_sb_title", value = sb_loaded$title)
    updateSelectInput(session, "cross_hub_sb_layout", selected = sb_loaded$layout)
    updateSelectInput(session, "cross_hub_sb_preset", selected = sb_loaded$journal_preset)
    updateSelectInput(session, "cross_hub_sb_palette", selected = sb_loaded$palette)
    showNotification(
      sprintf("%s (%d)", .tr("Storyboard importé"), length(sb_loaded$panels)),
      type = "message", duration = 3
    )
  }, ignoreInit = TRUE)

  invisible(list(
    open_concordance_modal = .open_concordance_modal
  ))
}

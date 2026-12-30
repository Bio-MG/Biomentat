# =============================================================================
# modules/spatial/deconv/mod_spatial_deconv_ui.R — UI builders
# =============================================================================
# Pure UI functions, no server logic. Extracted from the former monolithic
# mod_spatial_deconv.R (Phase 2 refactor).
#
# i18n: static labels use i18n$t() (HTML contexts, client-side JS shim);
# choice DISPLAY names use .tr_plain() inside setNames() (plain scalars at
# build time — live-switched server-side by the orchestrator's observer);
# choice VALUES ("rctd"/"labeltransfer"/...) stay untranslated ASCII tokens.
# =============================================================================

#' Controls panel mounted inside parent accordion step
mod_spatial_deconv_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
      radioButtons(ns("mode"), i18n$t("Méthode"),
                   choices = stats::setNames(
                     c("rctd", "labeltransfer", "stdeconvolve"),
                     c(.tr_plain("Avec référence scRNA-seq (RCTD)"),
                       .tr_plain("Transfert d'ancres (Label Transfer, Seurat)"),
                       .tr_plain("Sans référence (LDA, type STdeconvolve)"))),
                   selected = "rctd"),

      conditionalPanel(
        condition = sprintf("input['%s'] == 'rctd' || input['%s'] == 'labeltransfer'", ns("mode"), ns("mode")),
        uiOutput(ns("ref_source_picker_ui")),
        conditionalPanel(
          condition = sprintf("!(input['%s'] && input['%s'] == 'shared')", ns("ref_source"), ns("ref_source")),
          fileInput(ns("ref_file"), i18n$t("Référence scRNA-seq (.rds Seurat, .h5ad, .h5, .loom)"),
                    accept = c(".rds", ".h5ad", ".h5", ".loom", ".rda", ".RData"),
                    buttonLabel = i18n$t("Parcourir...")),
          uiOutput(ns("ref_status_badge_ui")),
          uiOutput(ns("ref_celltype_col_ui")),
          uiOutput(ns("ref_celltype_summary_ui"))
        ),
        conditionalPanel(
          condition = sprintf("input['%s'] == 'shared'", ns("ref_source")),
          uiOutput(ns("shared_ref_status_ui"))
        )
      ),

      conditionalPanel(
        condition = sprintf("input['%s'] == 'rctd'", ns("mode")),
        div(class = "alert alert-light", style = "font-size:0.8rem;",
            bsicons::bs_icon("info-circle"),
            " ",
            i18n$t(paste0(
             "RCTD modélise l'expression par une loi de Poisson résolue par programmation quadratique — pic ",
             "RAM attendu sous ~2 Go. Exécuté en mono-cœur (max_cores=1). Nécessite au moins 25 cellules par ",
             "type dans la référence."))),
        numericInput(ns("rctd_n_hvg"), i18n$t("Max gènes (HVG) avant RCTD (RAM/vitesse)"),
                     DECONV_DEFAULT_N_HVG, min = 200, max = 8000, step = 100),
        div(class = "text-muted", style = "font-size:0.8rem;",
            i18n$t(paste0(
             "Réduit le panel aux gènes les plus variables avant de construire la référence/le puck spatial — ",
             "borne la RAM sur un gros Visium HD/Slide-seq sans perdre les types cellulaires (Backlog #6).")))
      ),
      conditionalPanel(
        condition = sprintf("input['%s'] == 'labeltransfer'", ns("mode")),
        radioButtons(ns("lt_norm_method"), i18n$t("Normalisation"),
                     choices = stats::setNames(
                       c("lognorm", "sct"),
                       c(.tr_plain("LogNormalize (rapide, recommande CPU)"),
                         .tr_plain("SCTransform (vignette Seurat, plus lent)"))),
                     selected = "lognorm"),
        conditionalPanel(
          condition = sprintf("input['%s'] == 'sct'", ns("lt_norm_method")),
          numericInput(ns("lt_ncells"), i18n$t("Cellules pour l'apprentissage SCTransform (ncells)"),
                       3000, min = 500, max = 10000, step = 500),
          div(class = "alert alert-warning", style = "font-size:0.8rem;",
              bsicons::bs_icon("exclamation-triangle"),
              " ",
              i18n$t(paste0(
               "Installez 'glmGamPoi' (BiocManager::install('glmGamPoi')) pour accélérer, sinon réduisez plutôt ",
               "le nombre de cellules par type (section référence).")))
        ),
        numericInput(ns("lt_npcs"), i18n$t("Composantes PCA (requete spatiale)"), 30, min = 5, max = 50, step = 5)
      ),
      conditionalPanel(
        condition = sprintf("input['%s'] == 'stdeconvolve'", ns("mode")),
        numericInput(ns("n_topics"), i18n$t("Nombre de types cellulaires (K)"), 6, min = 2, max = 30, step = 1),
        numericInput(ns("n_top_od"), i18n$t("Gènes surdisperses maximum (vitesse)"), 1000, min = 200, max = 3000, step = 100)
      ),

      hr(),
      h6(i18n$t("Aperçu de la référence (UMAP/PCA)"), style = "font-weight:bold;"),
      div(class = "alert alert-light", style = "font-size:0.8rem;",
          i18n$t(paste0(
           "Vérifiez visuellement que les types cellulaires sont bien séparés avant de lancer RCTD/Label ",
           "Transfer ci-dessous."))),
      selectInput(ns("ref_viz_reduction"), i18n$t("Reduction"), choices = c("UMAP" = "umap", "PCA" = "pca"), selected = "umap"),
      checkboxInput(ns("ref_viz_interactive"), i18n$t("Vue interactive (Plotly)"), value = TRUE),
      bslib::input_task_button(ns("btn_ref_viz"), i18n$t("Calculer / afficher"),
                               icon = icon("chart-line"), disabled = NA),
      verbatimTextOutput(ns("ref_viz_progress_text"), placeholder = TRUE),

      bslib::input_task_button(ns("btn_deconv"), i18n$t("2) Lancer la deconvolution"),
                                icon = icon("puzzle-piece"), disabled = NA),
      shinyjs::hidden(
        actionButton(ns("btn_cancel_deconv"), i18n$t("\u26d4 Annuler la d\u00e9convolution"),
                     class = "btn-outline-danger btn-sm w-100 mt-1")
      ),
      verbatimTextOutput(ns("deconv_progress_text"), placeholder = TRUE)
  )
}

#' Main results layout: navset (3 output panels)
mod_spatial_deconv_ui <- function(id) {
  ns <- NS(id)
    navset_card_underline(
      nav_panel(i18n$t("Proportions par spot/cellule"),
                card_body(
                  class = "p-2",
                  fillable = FALSE,
                  plotOutput(ns("deconv_bar_plot"), height = "550px"),
                  DT::DTOutput(ns("deconv_table"))
                )),

      nav_panel(i18n$t("Référence (UMAP/PCA)"),
                card_body(
                  class = "p-2",
                  fillable = FALSE,
                  div(class = "text-muted small mb-1",
                      bsicons::bs_icon("info-circle"),
                      " ",
                      i18n$t("Controles deplaces dans le panneau lateral ('Apercu de la reference').")),
                  conditionalPanel(condition = sprintf("input['%s']", ns("ref_viz_interactive")),
                                   plotly::plotlyOutput(ns("ref_viz_plotly"), height = "560px")),
                  conditionalPanel(condition = sprintf("!input['%s']", ns("ref_viz_interactive")),
                                   plotOutput(ns("ref_viz_plot"), height = "560px"))
                )),

      nav_panel(i18n$t("Colocalisation (types cellulaires)"),
                card_body(
                  class = "p-2",
                  fillable = FALSE,
                  div(class = "text-muted small mb-1",
                      i18n$t(paste0(
                       "Corrélation entre proportions de types cellulaires par spot/cellule -- deux types fortement ",
                       "corrélés positivement tendent à co-localiser ; négativement, a s'exclure."))),
                  plotOutput(ns("deconv_coloc_plot"), height = "640px")
                )),

      nav_panel(i18n$t("Qualité & Incertitude"),
                card_body(
                  class = "p-2",
                  fillable = FALSE,
                  div(class = "alert alert-light small mb-2",
                      i18n$t("Entropie de Shannon normalisée, marge top-2 et nombre effectif de types cellulaires par spot (détection des zones ambiguës ou mal couvertes par la référence).")),
                  card(full_screen = TRUE, fill = FALSE,
                       card_body(fillable = FALSE, plotOutput(ns("deconv_qc_plot"), height = "460px"))),
                  DT::DTOutput(ns("deconv_qc_table"))
                ))
    )
}
# =============================================================================
# mod_sc_viz.R  —  Child 3: Visualisation (11 types) + Export + Palette SC
# =============================================================================
# Changes vs prev version:
#   [1] sc_discrete_scale() / sc_continuous_scale() — mirror Bulk palette helpers
#   [2] build_sc_viz_plot() — UNIFIED builder: single truth for live + report export
#       (removes duplication that existed between renderPlotly inline code and the
#       previous session's separate helpers_sc.R version)
#   [3] Palette UI: selectInput "Défaut / Okabe-Ito / Viridis / Set2 / Manuel"
#       + dynamic manual colour pickers per group_by level (mirrors Bulk pattern)
#   [4] i18n$t("📌 Ajouter au Rapport") → shared_rv$report_viz_list (consumed by mod_sc.R)
#   [5] Volcano pickers: fixed stale isolate bug (new reactive on list(sc_obj, group_by))
#
# Step-3.7 changes:
#   [6] sc_discrete_colors() — NEW: returns a concrete hex color VECTOR (not a
#       ggplot scale layer) for a given palette/levels. Needed because DoHeatmap()
#       takes group.colors= directly rather than accepting `+ scale_color_manual(...)`
#       like every other Seurat plot function used here — this is why the manual/
#       Okabe-Ito/Set2/Viridis palette was silently ignored on the Heatmap's group
#       color bar while the expression gradient (fill) was fine.
#   [7] .current_cfg() now also captures sc_palette/sc_manual_colors, and the SC
#       report (sc_report_template.Rmd) reads them back instead of hardcoding
#       "default" — so i18n$t("📌 Ajouter au Rapport") plots match the live palette both
#       on screen AND in the exported HTML/PDF.
# =============================================================================

# `%||%` — re-import du socle R/core/io_helpers.R (unification D2-M3) : cette
# définition doit rester IDENTIQUE au socle — sémantique canonical (NULL ou
# longueur 0 -> repli ; NA et "" passent au travers). Garde :
# test-pipe-or-null-unification.R.
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# ── Colour palette helpers ────────────────────────────────────────────────────
# REMOVED (palette generalisation) : sc_discrete_scale / sc_continuous_scale /
# sc_diverging_scale / sc_discrete_colors / .sc_okabe vivaient en DOUBLE ici et
# dans R/palettes.R. R/palettes.R est source APRES ce fichier par app.R, donc
# sa copie ecrasait silencieusement celle-ci a chaque lancement -- une seule
# source de verite desormais (voir R/palettes.R), avec en plus
# diverging_ramp_colors()/expression_continuous_scale()/bulk_role_colors()
# partages SC/Bulk/Spatial.



# ── UI: sidebar controls ──────────────────────────────────────────────────────

mod_sc_viz_ui <- function(id) {
  ns <- NS(id)
  tagList(
    shiny::singleton(tags$head(tags$script(src = "js/biomentat_webgl2_scatter.js"))),

    # Step 5 (UI reorg, Phase 1): grouped <optgroup> choices instead of a flat
    # list -- purely presentational (native <select> optgroup rendering),
    # input$viz_type keeps its EXACT contract (same values, same server-side
    # switches downstream) -- zero reactivity change.
    div(
      class = "p-2 mb-2 rounded",
      style = "background:#f8fafc; border:1px solid #e2e8f0; border-left:3px solid #0d6efd;",
      selectInput(
        ns("viz_type"),
        tagList(bsicons::bs_icon("sliders"), " ", i18n$t("Style de Visualisation")),
        choices = stats::setNames(
        list(
          stats::setNames(c("dim", "multi_umap", "plot1cell", "split_view"),
                   c(.tr_plain("Réduction Dimensionnelle (UMAP/PCA/t-SNE)"),
                     .tr_plain("Grille Multi-UMAP côte à côte"),
                     .tr_plain("UMAP Circulaire Concentrique (plot1cell)"),
                     .tr_plain("Vue scindée (Split View + fantômes)"))),
          setNames(c("feature", "dot", "hist_brush"),
                   c(.tr_plain("Feature Plot (Expression sur Réduction)"),
                     .tr_plain("DotPlot"),
                     .tr_plain("Histogramme & Brossage Embedding"))),
          setNames(c("violin", "stacked_violin", "ridge", "raincloud", "scatter", "correlation_matrix", "multi_sample", "volcano"),
                   c(.tr_plain("Distribution (Violin)"), .tr_plain("Stacked Violin Plot"), .tr_plain("Densité (Ridge Plot)"),
                     .tr_plain("Raincloud + Wilcoxon (ggridges)"),
                     .tr_plain("Corrélation Gènes (Scatter Amélioré)"), .tr_plain("Matrice Corrélation"),
                     .tr_plain("Comparaison Multi-Échantillons"), .tr_plain("Volcano Plot"))),
          setNames(c("heatmap", "heatmap_hier", "heatmap_annotated"),
                   c(.tr_plain("Heatmap (DoHeatmap)"), .tr_plain("Heatmap Hiérarchique (ComplexHeatmap)"),
                     .tr_plain("Heatmap Annotée Multi-Pistes (Seurat 6)"))),
          setNames(c("density_2d", "nebulosa_kde"),
                   c(.tr_plain("Densité d'Expression 2D"),
                     .tr_plain("Densité KDE & Co-expression (Nebulosa)"))),
          setNames(c("reduction_3d"), .tr_plain("Réduction 3D (interactif)"))
        ),
        c(.tr_plain("Réductions"), .tr_plain("Expression"), .tr_plain("Profils"), .tr_plain("Heatmap"), .tr_plain("Densité 2D"), .tr_plain("Visualisation 3D"))
      )
    )
    ),

    # Conditional: DimPlot reduction picker
    conditionalPanel(
      condition = "input.viz_type == 'dim'", ns = ns,
      selectInput(ns("viz_reduction"), i18n$t("Reduction à Visualiser"),
                  choices  = c("UMAP"="umap","PCA"="pca","t-SNE"="tsne","Diffusion Map"="dm"),
                  selected = "umap")
    ),

    # A-SC-07 (cellxgene VIP): Multi-UMAP side-by-side grid controls
    conditionalPanel(
      condition = "input.viz_type == 'multi_umap'", ns = ns,
      div(
        style = "background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
        h6(i18n$t("Grille Multi-UMAP côte à côte"), style = "font-weight:bold;color:#0d6efd;"),
        selectInput(
          ns("multi_umap_reduction"),
          i18n$t("Réduction (Grille)"),
          choices = c("UMAP" = "umap", "PCA" = "pca", "t-SNE" = "tsne"),
          selected = "umap"
        ),
        selectizeInput(
          ns("multi_umap_meta"),
          i18n$t("Métadonnées à juxtaposer"),
          choices = NULL,
          multiple = TRUE,
          options = list(maxItems = 6)
        ),
        numericInput(ns("multi_umap_ncol"), i18n$t("Colonnes (grille)"), value = 2, min = 1, max = 4, step = 1),
        checkboxInput(ns("multi_umap_clip"), i18n$t("Borner les couleurs (q1-q99)"), value = TRUE),
        downloadButton(ns("dl_multi_umap_png"), "Grid PNG", class = "btn-sm btn-outline-primary w-100")
      )
    ),

    # A-AI-01 (OmicVerse): plot1cell circular UMAP with concentric metadata rings
    conditionalPanel(
      condition = "input.viz_type == 'plot1cell'", ns = ns,
      div(
        style = "background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
        h6(i18n$t("UMAP Circulaire Concentrique (plot1cell)"), style = "font-weight:bold;color:#0d6efd;"),
        selectInput(
          ns("plot1cell_reduction"),
          i18n$t("Réduction (plot1cell)"),
          choices = c("UMAP" = "umap", "PCA" = "pca", "t-SNE" = "tsne"),
          selected = "umap"
        ),
        selectizeInput(
          ns("plot1cell_ring_cols"),
          i18n$t("Anneaux métadonnées (0–3)"),
          choices = NULL,
          multiple = TRUE,
          options = list(maxItems = 3)
        ),
        checkboxInput(ns("plot1cell_show_labels"), i18n$t("Afficher labels clusters"), value = TRUE),
        sliderInput(ns("plot1cell_ring_gap"), i18n$t("Espacement des anneaux"),
                    min = 0.01, max = 0.08, value = 0.03, step = 0.005)
      )
    ),

    # SC-12: Side-by-side Split View with gray background ghost context points
    conditionalPanel(
      condition = "input.viz_type == 'split_view'", ns = ns,
      div(
        style = "background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
        h6(i18n$t("Vue scindée (Split View + fantômes)"), style = "font-weight:bold;color:#0d6efd;"),
        selectInput(
          ns("split_view_reduction"),
          i18n$t("Réduction (Split View)"),
          choices = c("UMAP" = "umap", "PCA" = "pca", "t-SNE" = "tsne"),
          selected = "umap"
        ),
        selectInput(
          ns("split_view_category"),
          i18n$t("Colonne de scission"),
          choices = NULL
        ),
        selectInput(
          ns("split_view_color"),
          i18n$t("Colorer les points par"),
          choices = stats::setNames("", .tr_plain("Couleur par facette"))
        ),
        numericInput(ns("split_view_max_facets"), i18n$t("Max facettes"), value = 8, min = 2, max = 16, step = 1),
        downloadButton(ns("dl_split_view_png"), "Split View PNG", class = "btn-sm btn-outline-primary w-100")
      )
    ),

    # Conditional: Scatter gene X / Y
    conditionalPanel(
      condition = "input.viz_type == 'scatter'", ns = ns,
      div(style="border-bottom:1px solid #ddd;padding-bottom:10px;margin-bottom:10px;",
          h6(i18n$t("Gene / Feature X"), style="font-weight:bold;color:#2C3E50;"),
          selectizeInput(ns("scatter_gene1"), NULL, choices = NULL, multiple = FALSE,
                         options = list(placeholder = "Ex: CD4"))),
      div(style="border-bottom:1px solid #ddd;padding-bottom:10px;margin-bottom:10px;",
          h6(i18n$t("Gene / Feature Y"), style="font-weight:bold;color:#2C3E50;"),
          selectizeInput(ns("scatter_gene2"), NULL, choices = NULL, multiple = FALSE,
                         options = list(placeholder = "Ex: CD8A"))),
      div(style="background:#f8f9fa;padding:10px;border-radius:5px;",
          radioButtons(ns("scatter_cor_method"), .tr("Méthode"),
                       choices = c("Pearson"="pearson","Spearman"="spearman"),
                       selected = "pearson", inline = TRUE),
          checkboxInput(ns("scatter_smooth"), i18n$t("Ligne de tendance"), value = TRUE))
    ),

    # Conditional: Multi-sample
    conditionalPanel(
      condition = "input.viz_type == 'multi_sample'", ns = ns,
      selectizeInput(ns("multi_gene"), i18n$t("Gene a Comparer"), choices = NULL, multiple = FALSE),
      radioButtons(ns("multi_plot_type"), i18n$t("Type"),
                   choices = c("Violin"="violin","Box"="box","Jitter"="jitter"),
                   inline = TRUE)
    ),

    # Group-by + A-SC-02 one-click color-by droplet icons
    div(style="display:flex;align-items:center;justify-content:space-between;",
        tags$label(i18n$t("Grouper/Colorer par:"), class="control-label"),
        tooltip(bsicons::bs_icon("info-circle"), i18n$t("Variable de métadonnées pour groupement"))),
    selectInput(ns("group_by"), NULL, choices = NULL),
    tags$details(
      class = "mb-2",
      tags$summary(class = "small text-muted fw-semibold", style = "cursor:pointer;",
                   bsicons::bs_icon("droplet-half"), " ", i18n$t("Colorer par (clic rapide)")),
      div(
        id = ns("meta_droplet_list_wrap"),
        style = "max-height:145px;overflow-y:auto;margin-top:4px;",
        uiOutput(ns("meta_droplet_list_ui"))
      ),
      tags$script(HTML(sprintf(
        "(function(){var w=document.getElementById('%s');if(!w||w.__tsDropletBound)return;w.__tsDropletBound=true;w.addEventListener('click',function(e){var b=e.target.closest('[data-droplet-col]');if(!b||!window.Shiny)return;Shiny.setInputValue('%s',{col:b.getAttribute('data-droplet-col'),kind:b.getAttribute('data-droplet-kind'),nonce:Date.now()},{priority:'event'});});})();",
        ns("meta_droplet_list_wrap"),
        ns("droplet_color_pick")
      )))
    ),

    # Gene basket (hidden for scatter / multi_sample / volcano / density_2d / reduction_3d / plot1cell / split_view)
    conditionalPanel(
      condition = "input.viz_type != 'scatter' && input.viz_type != 'multi_sample' && input.viz_type != 'volcano' && input.viz_type != 'density_2d' && input.viz_type != 'reduction_3d' && input.viz_type != 'plot1cell' && input.viz_type != 'split_view'",
      ns = ns,
      div(
        class = "border-bottom pb-2 mb-2",
        selectizeInput(ns("feat_sel"), i18n$t("Gènes à Visualiser"),
                       choices = NULL, multiple = TRUE,
                       options = list(maxOptions=5000, placeholder="Ex: CD4, PTPRC", maxItems=10)),
        div(class="small text-muted mb-2", textOutput(ns("gene_selection_status"))),
        div(
          class = "d-flex gap-1",
          actionButton(ns("clear_viz_genes"), i18n$t("Vider"), class="btn-outline-danger btn-sm flex-fill"),
          actionButton(ns("load_from_scratchpad"), i18n$t("📥 Panier"), class="btn-outline-info btn-sm flex-fill",
                       title = "Charger les gènes du Panier transversal (BH-28)"),
          actionButton(ns("send_to_scratchpad"), i18n$t("➕ Panier"), class="btn-outline-primary btn-sm flex-fill",
                       title = "Ajouter la sélection au Panier transversal (BH-28)")
        ),
        # A-SC-03 (CZ CELLxGENE): Tidy CSV custom gene-set preloader
        tags$details(
          class = "mt-2 pt-1 border-top",
          tags$summary(class = "small text-muted fw-semibold", style = "cursor:pointer;",
                       bsicons::bs_icon("file-earmark-spreadsheet"), " ", i18n$t("Charger sets de gènes (.csv)")),
          div(
            class = "mt-1",
            fileInput(ns("geneset_csv_file"), i18n$t("CSV sets de gènes (gene_set, gene)"),
                      accept = c(".csv", ".tsv", ".txt")),
            selectInput(ns("geneset_csv_pick"), i18n$t("Set chargé"), choices = character(0)),
            div(class = "small text-muted mb-1", textOutput(ns("geneset_csv_status"))),
            div(
              class = "d-flex gap-1",
              actionButton(ns("geneset_csv_apply"), i18n$t("Charger dans Viz"),
                           class = "btn-sm btn-outline-success flex-fill"),
              actionButton(ns("geneset_csv_to_cart"), i18n$t("➕ Panier"),
                           class = "btn-sm btn-outline-info flex-fill")
            )
          )
        )
      )
    ),

    # Violin: boxplot overlay
    conditionalPanel(
      condition = "input.viz_type == 'violin'", ns = ns,
      checkboxInput(ns("violin_boxplot"), i18n$t("Superposer Boxplot"), value = FALSE)
    ),

    # Raincloud: Wilcoxon brackets overlay (v1.5 H-02)
    conditionalPanel(
      condition = "input.viz_type == 'raincloud'", ns = ns,
      checkboxInput(ns("raincloud_stats"), i18n$t("Afficher brackets Wilcoxon (BH)"), value = TRUE)
    ),

    # FeaturePlot: BK-04 1st/99th percentile color clipping
    conditionalPanel(
      condition = "input.viz_type == 'feature'", ns = ns,
      checkboxInput(ns("clip_quantiles"), i18n$t("Borner les couleurs (q1-q99)"), value = FALSE)
    ),

    # A-SC-01 (CZ CELLxGENE): Histogram threshold brushing linked to embedding
    conditionalPanel(
      condition = "input.viz_type == 'hist_brush'", ns = ns,
      div(
        style = "background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
        h6(i18n$t("Histogramme & Brossage Embedding"), style = "font-weight:bold;color:#0d6efd;"),
        radioButtons(
          ns("hist_brush_source"),
          i18n$t("Source de valeurs"),
          choices = setNames(c("meta", "gene"),
                             c(.tr_plain("Métadonnée numérique"), .tr_plain("Expression gène"))),
          selected = "meta",
          inline = TRUE
        ),
        conditionalPanel(
          condition = "input.hist_brush_source == 'meta'", ns = ns,
          selectInput(ns("hist_brush_meta"), i18n$t("Métadonnée numérique"), choices = NULL)
        ),
        selectInput(
          ns("hist_brush_reduction"),
          i18n$t("Réduction liée"),
          choices = c("UMAP" = "umap", "PCA" = "pca", "t-SNE" = "tsne"),
          selected = "umap"
        ),
        fluidRow(
          column(6, numericInput(ns("hist_brush_min"), "Min", value = NA)),
          column(6, numericInput(ns("hist_brush_max"), "Max", value = NA))
        ),
        div(
          class = "d-flex gap-1",
          actionButton(ns("hist_brush_reset"), i18n$t("Réinitialiser"),
                       class = "btn-sm btn-outline-secondary flex-fill"),
          downloadButton(ns("dl_hist_brush_csv"), "CSV",
                         class = "btn-sm btn-outline-primary flex-fill")
        )
      )
    ),

    # Volcano settings
    conditionalPanel(
      condition = "input.viz_type == 'volcano'", ns = ns,
      div(style="background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
          h6(i18n$t("Groupes de Comparaison"), style="font-weight:bold;"),
          selectInput(ns("volcano_group1"), i18n$t("Group 1 (Test)"),      choices = NULL),
          selectInput(ns("volcano_group2"), i18n$t("Group 2 (Référence)"), choices = c("All other cells"="rest")),
          helpText("Compare Group 1 vs Group 2 (ou 'rest' pour vs tous les autres)"),
          # Audit 2026-09-27 (feature 6×10X) : garde scientifique — le volcano
          # traite chaque CELLULE comme une observation. Avec des réplicats
          # biologiques, la voie valide est le pseudobulk (agrégation par
          # échantillon, test au niveau réplicat).
          div(class="alert alert-warning", style="font-size:0.76em;padding:5px;margin-bottom:5px;",
              bsicons::bs_icon("exclamation-triangle"), " ",
              i18n$t("Comparaison au niveau cellule : avec des réplicats biologiques (ex: 3 vs 3), préférez le Pseudobulk (Abondance cellulaire → Pseudobulk) pour éviter la pseudo-réplication."))),
      fluidRow(
        column(6, numericInput(ns("volcano_logfc"), i18n$t("Log2FC Threshold"), value=0.25, step=0.05)),
        column(6, numericInput(ns("volcano_pval"),  i18n$t("P-adj Threshold"),  value=0.05, step=0.001))
      ),
      checkboxInput(ns("volcano_show_labels"), i18n$t("Afficher labels gènes sig."), value=TRUE),
      actionButton(ns("volcano_add_sig"), i18n$t("-> Add Sig. Genes to Viz"),
                   class="btn-sm btn-success w-100")
    ),

    conditionalPanel(
      condition = "input.viz_type == 'heatmap_hier'", ns = ns,
      div(style="background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
          h6(i18n$t("Heatmap Hierarchique"), style="font-weight:bold;"),
          helpText("Gènes du panier ci-dessus (max 50). Clustering hierarchique lignes/colonnes."),
          numericInput(ns("hier_max_cells"), i18n$t("Max cellules avant agregation par groupe"),
                       value = 5000, min = 200, max = 20000, step = 500),
          # PLOT-S4 — memes reglages de clustering que cote Bulk DE.
          fluidRow(
            column(6, selectInput(ns("hier_clust_distance"), i18n$t("Distance de clustering"),
                                  choices = stats::setNames(TS_HEATMAP_DISTANCES, TS_HEATMAP_DISTANCES),
                                  selected = "euclidean")),
            column(6, selectInput(ns("hier_clust_method"), i18n$t("Méthode de clustering"),
                                  choices = stats::setNames(TS_HEATMAP_METHODS, TS_HEATMAP_METHODS),
                                  selected = "complete"))
          ),
          numericInput(ns("hier_k_row"), i18n$t("Découpage en k groupes de lignes (0 = aucun)"),
                       value = 0, min = 0, max = 20, step = 1))
    ),

    conditionalPanel(
      condition = "input.viz_type == 'heatmap_annotated'", ns = ns,
      div(style="background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
          h6(i18n$t("Heatmap Annotée Multi-Pistes"), style="font-weight:bold;"),
          selectizeInput(ns("anno_hm_vars"), i18n$t("Pistes d'annotation (métadonnées)"),
                         choices = NULL, multiple = TRUE, options = list(maxItems = 5)),
          checkboxInput(ns("anno_hm_cluster_rows"), i18n$t("Regrouper les gènes (clustering lignes)"), value = FALSE),
          numericInput(ns("anno_hm_max_cells"), i18n$t("Cellules max (Heatmap Annotée)"),
                       value = 1500, min = 100, max = 5000, step = 100))
    ),

    conditionalPanel(
      condition = "input.viz_type == 'density_2d'", ns = ns,
      div(style="background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
          h6(i18n$t("Densite d'Expression 2D"), style="font-weight:bold;"),
          selectizeInput(ns("density_gene"), i18n$t("Gene"), choices = NULL, multiple = FALSE,
                         options = list(placeholder = "Ex: CD3D")),
          selectInput(ns("density_reduction"), i18n$t("Reduction (2D)"),
                      choices = c("UMAP"="umap","PCA"="pca","t-SNE"="tsne"), selected = "umap"),
          numericInput(ns("density_max_cells"), i18n$t("Max cellules (estimation densite)"),
                       value = 50000, min = 1000, max = 200000, step = 1000),
          div(class="text-muted", style="font-size:0.72em;",
              i18n$t("Visualisation descriptive -- ne constitue pas une inference de lignage.")))
    ),

    conditionalPanel(
      condition = "input.viz_type == 'nebulosa_kde'", ns = ns,
      div(style="background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
          h6(i18n$t("Densité KDE pondérée (Nebulosa)"), style="font-weight:bold;"),
          checkboxInput(ns("nebulosa_joint"), i18n$t("Co-expression conjointe (≥ 2 gènes)"), value = TRUE),
          selectInput(ns("nebulosa_method"), i18n$t("Méthode KDE"),
                      choices = c("Weighted KDE (wkde)" = "wkde", "Kernel Smoothing (ks)" = "ks"),
                      selected = "wkde"),
          sliderInput(ns("nebulosa_adjust"), i18n$t("Lissage de bande passante (adjust)"),
                      min = 0.5, max = 2.0, value = 1.0, step = 0.1))
    ),

    conditionalPanel(
      condition = "input.viz_type == 'reduction_3d'", ns = ns,
      div(style="background:#f8f9fa;padding:10px;border-radius:5px;margin-bottom:10px;",
          h6(i18n$t("Reduction 3D"), style="font-weight:bold;"),
          selectInput(ns("reduction_3d_pick"), i18n$t("Reduction (>= 3 dimensions)"), choices = NULL),
          numericInput(ns("reduction_3d_max_cells"), i18n$t("Max cellules affichées"),
                       value = 50000, min = 1000, max = 200000, step = 1000),
          div(class="text-muted", style="font-size:0.72em;",
              "Utilise 'Grouper/Colorer par' ci-dessous. Si vide, choisissez PCA (UMAP/t-SNE sont 2D par défaut)."))
    ),

    sliderInput(ns("pt_size"), i18n$t("Taille points"), 0.1, 3, 0.5, 0.1),
    tags$details(
      class = "mb-2 border rounded p-2",
      tags$summary(style = "cursor:pointer; font-weight:bold; font-size:0.82rem;",
                   i18n$t("Échelle 1M+ / Sync Multivue / Cross-Omics")),
      div(class = "mt-2",
          checkboxInput(ns("viz_webgl2_mode"), i18n$t("Mode WebGL2 60 FPS"), value = TRUE),
          checkboxInput(ns("viz_raster_mode"), i18n$t("Mode raster CPU (scattermore + ragg)"), value = FALSE),
          checkboxInput(ns("lock_selection"), i18n$t("Sync sélection liée"), value = TRUE),
          checkboxInput(ns("lock_camera"), i18n$t("Verrouiller caméra multivue"), value = FALSE),
          checkboxInput(ns("lock_color_scale"), i18n$t("Échelle couleur partagée"), value = FALSE),
          actionButton(ns("btn_panel_r_code"), i18n$t("Code R du panneau"),
                       class = "btn-sm btn-outline-secondary w-100 mt-1"),
          actionButton(ns("btn_project_cross_omics"), i18n$t("Projeter signature Bulk/Cross-Omics"),
                       class = "btn-sm btn-outline-info w-100 mt-1"),
          div(class = "d-flex gap-1 mt-1",
              downloadButton(ns("dl_webgl_vector_svg"), i18n$t("Export SVG 1M"),
                             class = "btn-sm btn-outline-primary flex-fill"),
              downloadButton(ns("dl_webgl_vector_pdf"), i18n$t("Export PDF 1M"),
                             class = "btn-sm btn-outline-primary flex-fill")))
    ),

    tags$details(
      class = "mb-2 border rounded p-2",
      tags$summary(style = "cursor:pointer; font-weight:bold; font-size:0.82rem;",
                   i18n$t("Sous-clustering & Fusion (SC-13)")),
      div(class = "mt-2",
          selectInput(ns("subcl_parent_col"), i18n$t("Colonne de clusters parent"), choices = NULL),
          selectizeInput(ns("subcl_targets"), i18n$t("Clusters cibles à isoler"), choices = NULL, multiple = TRUE),
          numericInput(ns("subcl_k"), i18n$t("Nombre de sous-clusters (k)"), value = 3, min = 2, max = 12, step = 1),
          textInput(ns("subcl_prefix"), i18n$t("Préfixe de fusion (optionnel)"), value = ""),
          div(class = "d-flex flex-column gap-1",
              actionButton(ns("subcl_run_btn"), i18n$t("Exécuter sous-clustering"), class = "btn-sm btn-outline-primary w-100"),
              actionButton(ns("subcl_merge_btn"), i18n$t("Fusionner dans métadonnées"), class = "btn-sm btn-outline-success w-100")),
          uiOutput(ns("subcl_status_ui")))
    ),

    hr(),

    # ── Palette ─────────────────────────────────────────────────────────────
    div(style="display:flex;align-items:center;gap:6px;",
         tags$label(i18n$t("🎨 Palette couleur"), class="control-label", style="margin-bottom:0;"),
         tooltip(bsicons::bs_icon("info-circle"),
                 i18n$t("Appliqué aux groupes/clusters colorés. Okabe-Ito = sûre pour daltoniens."))),
    selectInput(ns("sc_palette"), NULL,
                choices = if (exists("ts_palette_choices", mode = "function")) {
                  ts_palette_choices(.tr_plain, include_manual = TRUE)
                } else {
                  stats::setNames(
                    c("default", "okabeito", "viridis", "set2", "manual"),
                    c("Défaut (ggplot)", "Okabe-Ito (daltonien)", "Viridis", "Set2 (ColorBrewer)", "Manuel (choisir chaque couleur)")
                  )
                }
    ),
    uiOutput(ns("sc_manual_palette_ui")),
    uiOutput(ns("sc_manual_gradient_ui")),
    uiOutput(ns("sc_manual_volcano_ui"))
  )
}


# ── UI: output panel ──────────────────────────────────────────────────────────

mod_sc_viz_output_ui <- function(id) {
  ns <- NS(id)
  # FIX UX 2026-11-29 (opérateur, « single cell ui is broken ») : fill = FALSE
  # empêchait la card de s’adapter au pane fillable tab_sc (hauteur verrouillée
  # au viewport) — le card-body débordait (contenu mesuré 825 px dans 502 px)
  # et créait une scrollbar imbriquée, même classe de défaut que la card Bulk
  # jugée « UX Flaw ». fill = TRUE + zone de tracé flexible (flex:1,
  # min-height plancher, sorties à hauteur 100 % dans $plot_container) : la
  # card s’ajuste à la hauteur disponible, plus aucun scroll interne dans
  # l’onglet Graphiques.
  card(
    full_screen = TRUE,
    fill = TRUE,
    div(
      class = "card-header bg-light",
      div(
        style = "display:flex;justify-content:space-between;align-items:center;",
        div(
          class = "d-flex align-items-center gap-2",
          h5(i18n$t("Visualisation Interactive"), class="card-title mb-0"),
          uiOutput(ns("sc_capability_badge"))
        ),
        div(
          # "Add to report" basket button
          actionButton(ns("add_to_report"), i18n$t("📌 Ajouter au Rapport"),
                       class="btn-sm btn-outline-dark me-1"),
          # Export popover
          popover(
            trigger = actionButton(ns("plot_settings"), i18n$t("Personnaliser"),
                                   class="btn-sm btn-outline-primary"),
            title = "Export",
            selectInput(ns("plot_theme"), i18n$t("Thème"),
                        choices = stats::setNames(
                          TS_THEME_CHOICES,
                          c(.tr_plain("Minimal"), .tr_plain("Classique"),
                            .tr_plain("BW"), .tr_plain("Vide")))),
            selectInput(ns("export_journal_preset"), i18n$t("Preset journal"),
                        choices = {
                          jp <- sc_journal_preset_choices_ui()
                          stats::setNames(unname(jp), vapply(names(jp), .tr_plain, character(1L)))
                        },
                        selected = "custom"),
            numericInput(ns("plot_width"),  i18n$t("Largeur"), 800, min=200, max=2000),
            numericInput(ns("plot_height"), i18n$t("Hauteur"), 600, min=200, max=1500),
            selectInput(ns("export_format"), i18n$t("Format"),
                        choices = ts_export_format_choices_ui()),
            selectInput(ns("cvd_sim_mode"), i18n$t("Simulation daltonisme"),
                        choices = c("Normal" = "none",
                                    "Deut\u00e9ranopie" = "deuteranopia",
                                    "Protanopie" = "protanopia",
                                    "Tritanopie" = "tritanopia",
                                    "Niveaux de gris" = "achromatopsia"),
                        selected = "none"),
            checkboxInput(ns("export_embed_provenance"),
                          i18n$t("M\u00e9tadonn\u00e9es de provenance (SVG/PNG)"),
                          value = TRUE),
            uiOutput(ns("export_fidelity_note")),
            downloadButton(ns("export_plot"), i18n$t("Exporter"))
          ),
          # P2.1 : Cross-Omics Study Cart drawer (recycled from Navigation & filtres)
          tags$button(type = "button",
                      class = "btn btn-sm btn-outline-primary flex-shrink-0 d-inline-flex align-items-center gap-1",
                      `data-bs-toggle` = "offcanvas",
                      `data-bs-target` = paste0("#", ns("viz_drawer")),
                      `aria-controls` = ns("viz_drawer"),
                      icon("cart-shopping"), " ", i18n$t("Panier d'étude"),
                      tags$span(class = "badge rounded-pill text-bg-primary ts-study-cart-badge ms-1", "0"))
        )
      )
    ),
    # card_body(fillable=TRUE) EXPLICITE (FIX UX 2026-11-29) : le
    # card_body auto-généré par card() n'est PAS fillable — la zone de tracé
    # restait bloquée à son plancher 320 px au lieu de grandir. La chaîne
    # flex complète : card_body(fillable) → slot .sc-viz-plot-slot (flex:1,
    # min-height:0) → uiOutput ponté par la règle CSS
    # .sc-viz-plot-slot > .shiny-html-output (global.R) → sortie tracé à
    # hauteur 100 % (renderUI $plot_container). Le plancher du slot est
    # posé en CSS global.R (clamp vh) : min-height:inline bloquait le
    # shrink du card fill:1 1 auto (min-content) → débordement + scrollbar
    # imbriquée sur les petits viewports (1280×720 mesuré).
    card_body(
      fillable = TRUE,
      HTML(sc_cvd_svg_filters_html()),
      uiOutput(ns("preview_badge")),
      uiOutput(ns("viz_category_badge")),
      div(class = "sc-viz-plot-slot", style = "flex:1 1 auto;display:flex;",
          uiOutput(ns("plot_container")))
    ),
    # Tiroir état (CCC_NAV_DRAWER clôture C6, 2026-11-12) — le panneau Viz est
    # un CONTENEUR UNIQUE (aucune cible de saut) : le tiroir porte la seule
    # moitié applicable du pattern — le RÉSUMÉ d'état vivant (catégorie,
    # palette, réglages d'export sinon cachés dans le popover). PAS de nav,
    # PAS de navset (déviation gelée par test-mod-sc-viz-drawer-ui.R).
    tags$div(
      id = ns("viz_drawer"), class = "offcanvas offcanvas-end", tabindex = "-1",
      `aria-labelledby` = ns("viz_drawer_title"),
      tags$div(class = "offcanvas-header",
               h5(id = ns("viz_drawer_title"), class = "offcanvas-title",
                  icon("dna"), " ", i18n$t("Panier d'étude Cross-Omics")),
               # .tr_plain (strip span) — JAMAIS de $t() brut en contexte
               # attribut (BUG A11Y « Fermer », motif bc9c09a) :
               tags$button(type = "button", class = "btn-close",
                           `data-bs-dismiss` = "offcanvas",
                           `aria-label` = .tr_plain("Fermer"))),
      tags$div(class = "offcanvas-body",
        uiOutput(ns("viz_drawer_cart_ui")),
        tags$details(
          class = "mt-3 border-top pt-2",
          tags$summary(class = "small fw-semibold text-muted", style = "cursor:pointer;",
                       i18n$t("État de la vue")),
          div(class = "small text-muted mt-1", `aria-live` = "polite",
              uiOutput(ns("viz_drawer_summary")))
        )
      )
    )
  )
}


# W1.1 #13 : budget de rendu UMAP interactif (> 25k cellules => sous-échantillon
# stratifié déterministe qui préserve les clusters rares). Retourne NULL quand
# le dataset complet doit être conservé (<= 25000 cellules ou helpers absents).
.sc_viz_umap_budget_idx <- function(n_cells, groups = NULL) {
  if (!exists("sc_umap_render_budget", mode = "function") ||
      !exists("sc_subsample_umap_indices", mode = "function")) return(NULL)
  budget <- sc_umap_render_budget(n_cells)
  if (!isTRUE(budget$should_subsample)) return(NULL)
  sc_subsample_umap_indices(n_cells, max_points = budget$target_points, groups = groups)
}

# W6 (I1) : rendu interactif WebGL direct (plotly::plot_ly type="scattergl")
# pour les embeddings SC (> 2000 points), évitant la conversion coûteuse
# ggplot2 -> ggplotly -> toWebGL tout en préservant palette (catégorielle ou
# continue), infobulles, légende et titre.
.sc_viz_plotly_scattergl <- function(x, y, color_vals,
                                     is_continuous = is.numeric(color_vals),
                                     color_label = "",
                                     palette = "default",
                                     manual_colors = NULL,
                                     manual_gradient = NULL,
                                     pt_size = 0.5,
                                     title = NULL,
                                     xlab = "Dim 1",
                                     ylab = "Dim 2",
                                     cell_ids = NULL) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  n <- length(x)
  if (n == 0L || length(y) != n || length(color_vals) != n) {
    return(plotly::plotly_empty())
  }

  marker_size <- max(2, as.numeric(pt_size %||% 0.5) * 6)
  id_prefix <- if (!is.null(cell_ids) && length(cell_ids) == n) {
    paste0("<b>", as.character(cell_ids), "</b><br>")
  } else {
    ""
  }
  lbl <- if (!is.null(color_label) && nzchar(color_label)) color_label else "Value"

  if (isTRUE(is_continuous)) {
    vals <- as.numeric(color_vals)
    pal_key <- palette %||% "default"
    cscale <- if (identical(pal_key, "manual") && !is.null(manual_gradient)) {
      list(
        list(0, manual_gradient$low  %||% "#2166AC"),
        list(1, manual_gradient$high %||% "#B2182B")
      )
    } else if (pal_key %in% c("okabeito", "viridis")) {
      "Plasma"
    } else {
      "Viridis"
    }

    df <- data.frame(
      x = x,
      y = y,
      val = vals,
      hover = paste0(
        id_prefix,
        lbl, ": ", signif(vals, 4),
        "<br>", xlab, ": ", round(x, 3),
        "<br>", ylab, ": ", round(y, 3)
      ),
      stringsAsFactors = FALSE
    )

    p <- plotly::plot_ly(
      data = df,
      x = ~x,
      y = ~y,
      type = "scattergl",
      mode = "markers",
      marker = list(
        color = ~val,
        colorscale = cscale,
        showscale = TRUE,
        colorbar = list(title = lbl),
        size = marker_size,
        opacity = 0.85,
        line = list(width = 0)
      ),
      text = ~hover,
      hoverinfo = "text"
    )
    return(plotly::layout(
      p,
      title = title,
      xaxis = list(title = xlab, zeroline = FALSE),
      yaxis = list(title = ylab, zeroline = FALSE),
      showlegend = FALSE
    ))
  }

  raw_grp <- as.character(color_vals)
  raw_grp[is.na(raw_grp)] <- "NA"
  lvls <- if (is.factor(color_vals)) {
    base_lvls <- levels(color_vals)
    if (any(raw_grp == "NA") && !"NA" %in% base_lvls) c(base_lvls, "NA") else base_lvls
  } else {
    sort(unique(raw_grp))
  }
  lvls <- lvls[lvls %in% raw_grp]
  if (!length(lvls)) lvls <- unique(raw_grp)

  cols <- if (exists("sc_discrete_colors", mode = "function")) {
    tryCatch(sc_discrete_colors(lvls, palette = palette %||% "default",
                                manual_colors = manual_colors),
             error = function(e) NULL)
  } else {
    NULL
  }
  if (is.null(cols) || !length(cols)) {
    cols <- if (requireNamespace("scales", quietly = TRUE)) {
      scales::hue_pal()(length(lvls))
    } else {
      grDevices::hcl.colors(length(lvls), palette = "Dark 3")
    }
  }
  if (is.null(names(cols))) {
    cols <- stats::setNames(rep(cols, length.out = length(lvls)), lvls)
  }

  df <- data.frame(
    x = x,
    y = y,
    group = factor(raw_grp, levels = lvls),
    hover = paste0(
      id_prefix,
      lbl, ": ", raw_grp,
      "<br>", xlab, ": ", round(x, 3),
      "<br>", ylab, ": ", round(y, 3)
    ),
    stringsAsFactors = FALSE
  )

  p <- plotly::plot_ly(
    data = df,
    x = ~x,
    y = ~y,
    color = ~group,
    colors = cols,
    type = "scattergl",
    mode = "markers",
    marker = list(size = marker_size, opacity = 0.8, line = list(width = 0)),
    text = ~hover,
    hoverinfo = "text"
  )
  plotly::layout(
    p,
    title = title,
    xaxis = list(title = xlab, zeroline = FALSE),
    yaxis = list(title = ylab, zeroline = FALSE),
    showlegend = TRUE,
    legend = list(title = list(text = lbl))
  )
}

# ── Server ────────────────────────────────────────────────────────────────────

mod_sc_viz_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    # ── i18n proxy ──────────────────────────────────────────────────────────
    .tr <- function(key) {
      tr <- isolate(global_data$i18n)
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    observeEvent(global_data$language, {
      updateSelectInput(session, "viz_type",
        label = .tr("Style de Visualisation"),
        choices = stats::setNames(
          list(
            stats::setNames(c("dim", "multi_umap", "plot1cell", "split_view"),
                     c(.tr("Réduction Dimensionnelle (UMAP/PCA/t-SNE)"),
                       .tr("Grille Multi-UMAP côte à côte"),
                       .tr("UMAP Circulaire Concentrique (plot1cell)"),
                       .tr("Vue scindée (Split View + fantômes)"))),
            setNames(c("feature", "dot", "hist_brush"),
                     c(.tr("Feature Plot (Expression sur Réduction)"),
                       .tr("DotPlot"),
                       .tr("Histogramme & Brossage Embedding"))),
            setNames(c("violin", "stacked_violin", "ridge", "raincloud", "scatter", "correlation_matrix", "multi_sample", "volcano"),
                     c(.tr("Distribution (Violin)"), .tr("Stacked Violin Plot"), .tr("Densité (Ridge Plot)"),
                       .tr("Raincloud + Wilcoxon (ggridges)"),
                       .tr("Corrélation Gènes (Scatter Amélioré)"), .tr("Matrice Corrélation"),
                       .tr("Comparaison Multi-Échantillons"), .tr("Volcano Plot"))),
            setNames(c("heatmap", "heatmap_hier", "heatmap_annotated"),
                     c(.tr("Heatmap (DoHeatmap)"), .tr("Heatmap Hiérarchique (ComplexHeatmap)"),
                       .tr("Heatmap Annotée Multi-Pistes (Seurat 6)"))),
            setNames(c("density_2d", "nebulosa_kde"),
                     c(.tr("Densité d'Expression 2D"),
                       .tr("Densité KDE & Co-expression (Nebulosa)"))),
            setNames(c("reduction_3d"), .tr("Réduction 3D (interactif)"))
          ),
          c(.tr("Réductions"), .tr("Expression"), .tr("Profils"), .tr("Heatmap"), .tr("Densité 2D"), .tr("Visualisation 3D"))
        ),
        selected = isolate(input$viz_type) %||% "dim"
      )
      updateSelectInput(session, "sc_palette",
        label = NULL,
        choices = c(
          ts_palette_choices(.tr, include_manual = TRUE),
          # PK-4 (pilier 5) : palettes de packs (hex embarqués, scan PK-1)
          packs_palette_choices(shiny::isolate(global_data$packs %||% list()))
        ),
        selected = isolate(input$sc_palette) %||% "default"
      )
      updateSliderInput(session, "pt_size", label = .tr("Taille points"))
      updateRadioButtons(session, "hist_brush_source",
        label = .tr("Source de valeurs"),
        choices = setNames(c("meta", "gene"), c(.tr("Métadonnée numérique"), .tr("Expression gène"))),
        selected = isolate(input$hist_brush_source) %||% "meta"
      )
      updateSelectInput(session, "hist_brush_meta", label = .tr("Métadonnée numérique"))
      updateSelectInput(session, "hist_brush_reduction", label = .tr("Réduction liée"))
      updateActionButton(session, "hist_brush_reset", label = .tr("Réinitialiser"))
      updateSelectInput(session, "multi_umap_reduction", label = .tr("Réduction (Grille)"))
      updateSelectizeInput(session, "multi_umap_meta", label = .tr("Métadonnées à juxtaposer"))
      updateNumericInput(session, "multi_umap_ncol", label = .tr("Colonnes (grille)"))
      updateSelectInput(session, "plot1cell_reduction", label = .tr("Réduction (plot1cell)"))
      updateSelectizeInput(session, "plot1cell_ring_cols", label = .tr("Anneaux métadonnées (0–3)"))
      updateCheckboxInput(session, "plot1cell_show_labels", label = .tr("Afficher labels clusters"))
      updateSliderInput(session, "plot1cell_ring_gap", label = .tr("Espacement des anneaux"))
      updateSelectInput(session, "split_view_reduction", label = .tr("Réduction (Split View)"))
      updateSelectInput(session, "split_view_category", label = .tr("Colonne de scission"))
      updateSelectInput(session, "split_view_color", label = .tr("Colorer les points par"))
      updateNumericInput(session, "split_view_max_facets", label = .tr("Max facettes"))
      updateSelectInput(session, "subcl_parent_col", label = .tr("Colonne de clusters parent"))
      updateSelectizeInput(session, "subcl_targets", label = .tr("Clusters cibles à isoler"))
      updateNumericInput(session, "subcl_k", label = .tr("Nombre de sous-clusters (k)"))
      updateTextInput(session, "subcl_prefix", label = .tr("Préfixe de fusion (optionnel)"))
      updateActionButton(session, "subcl_run_btn", label = .tr("Exécuter sous-clustering"))
      updateActionButton(session, "subcl_merge_btn", label = .tr("Fusionner dans métadonnées"))
      updateSelectInput(session, "geneset_csv_pick", label = .tr("Set chargé"))
      updateActionButton(session, "geneset_csv_apply", label = .tr("Charger dans Viz"))
    }, ignoreInit = TRUE)

    # PK-4 : init des choix (l'observer i18n ci-dessus est ignoreInit=TRUE) —
    # le scan des packs (app.R, avant les servers de modules) est déjà passé.
    updateSelectInput(session, "sc_palette",
      label = NULL,
      choices = c(
        ts_palette_choices(.tr, include_manual = TRUE),
        packs_palette_choices(shiny::isolate(global_data$packs %||% list()))
      ),
      selected = isolate(input$sc_palette) %||% "default"
    )

    ns <- session$ns

    # ── Reactive: ggplot for export ──────────────────────────────────────────
    current_plot <- reactiveVal(NULL)

    # ── Step-3.8B (section E): live preview vs high-fidelity export ─────────
    # Per-cell plot types (dim/feature/scatter/violin) get expensive on very
    # large objects -- not RAM (Seurat/ggplot don't densify), but disk I/O:
    # FetchData() on a BPCells-backed 1.3M-cell object streams from disk for
    # every single render, and the resulting SVG/plotly point count also
    # chokes the browser (see raster=TRUE fix in build_sc_viz_plot() above).
    # Live preview renders on a capped, cluster-stratified subsample (reusing
    # subsample_seurat_for_analysis(), already used for markers/correlation
    # RAM-safety); export re-renders build_sc_viz_plot() on the FULL object
    # on demand so the exported file is always full-fidelity regardless of
    # what the live preview showed.
    .PREVIEW_MAX_CELLS  <- 25000L   # W1.1 #13 : aligné sur sc_umap_render_budget()
    .PREVIEW_CELL_TYPES <- c("dim", "feature", "scatter", "violin", "raincloud")
    preview_subsampled  <- reactiveVal(FALSE)

    .preview_obj <- function(obj, type, grp_col) {
      if (!type %in% .PREVIEW_CELL_TYPES) {
        preview_subsampled(FALSE)
        return(obj)
      }
      # W1.1 #13 : budget UMAP (> 25k) stratifié par groupe, déterministe.
      idx <- .sc_viz_umap_budget_idx(ncol(obj), obj@meta.data[[grp_col]])
      if (!is.null(idx)) {
        sub <- tryCatch(obj[, colnames(obj)[idx]], error = function(e) NULL)
        if (!is.null(sub)) {
          preview_subsampled(TRUE)
          return(sub)
        }
      }
      if (ncol(obj) <= .PREVIEW_MAX_CELLS) {
        preview_subsampled(FALSE)
        return(obj)
      }
      max_per_grp <- max(500L, round(.PREVIEW_MAX_CELLS / max(1L, length(unique(obj@meta.data[[grp_col]] %||% "all")))))
      sub <- tryCatch(
        subsample_seurat_for_analysis(obj, max_per_group = max_per_grp, group_col = grp_col),
        error = function(e) list(object = obj, was_subsampled = FALSE)
      )
      preview_subsampled(isTRUE(sub$was_subsampled))
      sub$object
    }

    output$preview_badge <- renderUI({
      if (!isTRUE(preview_subsampled())) return(NULL)
      div(class="alert alert-info py-1 px-2 mb-1", style="font-size:0.78em;",
          bsicons::bs_icon("info-circle"),
          sprintf(" Aper\u00e7u sous-\u00e9chantillonn\u00e9 (max %s cellules) pour la fluidit\u00e9 \u2014 l'export utilise le dataset complet.",
                 format(.PREVIEW_MAX_CELLS, big.mark=" ")))
    })

    # Step 5 (UI reorg): maps the flat viz_type value back to its conceptual
    # group for display -- purely informational, no new reactive contract.
    # CCC_NAV_DRAWER C6 (2026-11-12) : la carte est FACTORISÉE en helper LOCAL
    # unique — consommé par le badge ET le résumé du tiroir (zéro divergence
    # possible sur le libellé ; gel test-mod-sc-viz-drawer-ui.R : 1 définition).
    .viz_category_label <- function(type) {
      .viz_category_map <- c(
        dim = .tr("Réductions"), multi_umap = .tr("Réductions"), plot1cell = .tr("Réductions"), split_view = .tr("Réductions"), reduction_3d = .tr("Visualisation 3D"),
        feature = .tr("Expression"), dot = .tr("Expression"), hist_brush = .tr("Expression"),
        violin = .tr("Profils"), stacked_violin = .tr("Profils"), ridge = .tr("Profils"), raincloud = .tr("Profils"),
        scatter = .tr("Profils"), correlation_matrix = .tr("Profils"),
        multi_sample = .tr("Profils"), volcano = .tr("Profils"),
        heatmap = .tr("Heatmap"), heatmap_hier = .tr("Heatmap"), heatmap_annotated = .tr("Heatmap"),
        density_2d = .tr("Densité 2D"), nebulosa_kde = .tr("Nebulosa KDE")
      )
      if (is.character(type) && length(type) == 1L && nzchar(type) && type %in% names(.viz_category_map)) {
        unname(.viz_category_map[[type]])
      } else {
        "Exploration"
      }
    }

    output$viz_category_badge <- renderUI({
      req(input$viz_type)
      global_data$language
      cat_label <- .viz_category_label(input$viz_type)
      div(class = "text-muted", style = "font-size:0.75em;margin-bottom:4px;",
          bsicons::bs_icon("diagram-3"),
          sprintf(" %s", cat_label))
    })

    # ── CCC_NAV_DRAWER clôture C6 (2026-11-12) : résumé d'état du tiroir ──────
    # La vue courante, la palette et les réglages d'export SINOIS CACHÉS dans
    # le popover — consommés de l'état (jamais recalculés, jamais inventés).
    output$viz_drawer_summary <- renderUI({
      global_data$language  # re-rendu au changement de langue (motif du module)
      li <- function(n, lab) tags$li(tags$strong(n), " ", lab)
      tags$ul(class = "list-unstyled mb-0",
              li(.viz_category_label(input$viz_type %||% ""), .tr("Vue courante")),
              li(input$sc_palette %||% "\u2014", .tr("Palette")),
              li(input$plot_theme %||% "\u2014", .tr("Thème")),
              li(paste0(input$plot_width %||% "\u2014", " \u00d7 ",
                        input$plot_height %||% "\u2014"), .tr("Dimensions")),
              li(input$export_format %||% "\u2014", .tr("Format")))
    })

    # ── Helper: config snapshot (used ONLY for report basket — NOT for renders
    #    to avoid retriggerring expensive computations like FindMarkers when
    #    unrelated inputs change) ─────────────────────────────────────────────
    # Step-3.7: now also captures sc_palette/sc_manual_colors so the exported
    # report reproduces the exact palette the user configured live (BUG2 fix).
    .current_cfg <- function() {
      list(
        type               = input$viz_type,
        reduction          = input$viz_reduction,
        feat_sel           = input$feat_sel,
        group_by           = input$group_by,
        scatter_gene1      = input$scatter_gene1,
        scatter_gene2      = input$scatter_gene2,
        scatter_cor_method = input$scatter_cor_method,
        scatter_smooth     = input$scatter_smooth,
        multi_gene         = input$multi_gene,
        multi_plot_type    = input$multi_plot_type,
        violin_boxplot     = input$violin_boxplot,
        raincloud_stats    = input$raincloud_stats,
        clip_quantiles     = input$clip_quantiles,
        volcano_group1     = input$volcano_group1,
        volcano_group2     = input$volcano_group2,
        volcano_logfc      = input$volcano_logfc,
        volcano_pval       = input$volcano_pval,
        volcano_show_labels= input$volcano_show_labels,
        pt_size            = input$pt_size,
        plot_theme         = input$plot_theme,
        sc_palette         = input$sc_palette,
        sc_manual_colors   = if (identical(input$sc_palette, "manual")) sc_manual_colors_vec() else NULL,
        sc_gradient        = if (identical(input$sc_palette, "manual")) sc_gradient_vec() else NULL,
        sc_volcano_colors  = if (identical(input$sc_palette, "manual")) sc_volcano_colors_vec() else NULL,
        hier_max_cells         = input$hier_max_cells,
        hier_clust_distance    = input$hier_clust_distance,
        hier_clust_method      = input$hier_clust_method,
        hier_k_row             = input$hier_k_row,
        anno_hm_vars           = input$anno_hm_vars,
        anno_hm_cluster_rows   = input$anno_hm_cluster_rows,
        anno_hm_max_cells      = input$anno_hm_max_cells,
        density_gene           = input$density_gene,
        density_reduction      = input$density_reduction,
        density_max_cells      = input$density_max_cells,
        nebulosa_joint         = input$nebulosa_joint,
        nebulosa_method        = input$nebulosa_method,
        nebulosa_adjust        = input$nebulosa_adjust,
        reduction_3d_pick      = input$reduction_3d_pick,
        reduction_3d_max_cells = input$reduction_3d_max_cells,
        plot1cell_reduction    = input$plot1cell_reduction,
        plot1cell_ring_cols    = input$plot1cell_ring_cols,
        plot1cell_show_labels  = input$plot1cell_show_labels,
        plot1cell_ring_gap     = input$plot1cell_ring_gap
      )
    }

    # ── Helper: add genes to viz basket ─────────────────────────────────────
    add_genes_to_viz <- function(genes_input) {
      req(global_data$sc_obj)
      clean <- trimws(unlist(strsplit(genes_input, "[, \n\t]+")))
      clean <- clean[nchar(clean) > 0]
      if (!length(clean)) { showNotification("No valid genes provided", type="warning", duration=3); return(invisible(NULL)) }
      valid   <- intersect(clean, rownames(global_data$sc_obj))
      invalid <- setdiff(clean, valid)
      current <- isolate(input$feat_sel) %||% character(0)
      new_sel <- unique(c(current, valid))
      updateSelectizeInput(session, "feat_sel", selected=new_sel,
                           choices=rownames(global_data$sc_obj), server=TRUE)
      state_set(shared_rv, "selected_genes", new_sel)
      if (length(valid) > 0) {
        showNotification(sprintf("Added %d gène(s) (%d invalid skipped)", length(valid), length(invalid)),
                         type="message", duration=5)
        state_set(shared_rv, "active_tab", "tab_viz")
      } else {
        showNotification(paste("No valid genes. Invalid:", paste(invalid, collapse=", ")),
                         type="error", duration=5)
      }
      invisible(valid)
    }

    # ── Palette: group levels for manual picker ──────────────────────────────
    sc_group_levels <- reactive({
      req(global_data$sc_obj, input$group_by)
      meta <- global_data$sc_obj@meta.data
      if (!input$group_by %in% names(meta)) return(character(0))
      sort(unique(na.omit(as.character(meta[[input$group_by]]))))
    })

    output$sc_manual_palette_ui <- renderUI({
      if (!identical(input$sc_palette, "manual")) return(NULL)
      lvls <- tryCatch(sc_group_levels(), error = function(e) character(0))
      if (!length(lvls)) {
        return(div(class="alert alert-warning", style="font-size:0.8em;",
                   .tr("Sélectionnez une variable 'Grouper par' pour personnaliser les couleurs.")))
      }
      ids <- paste0("sc_color_", seq_along(lvls))
      div(
        class = "border rounded p-2 mb-2", style = "background:#f8f9fa;",
        h6(.t_fmt(.tr("Couleurs manuelles — {var}"), var = input$group_by),
           style = "font-size:0.85em;font-weight:bold;margin-bottom:6px;"),
        manual_color_picker_ui(ns, ids, lvls, .default_manual_colors(length(lvls)))
      )
    })

    sc_manual_colors_vec <- reactive({
      if (!identical(input$sc_palette, "manual")) return(NULL)
      lvls <- tryCatch(sc_group_levels(), error = function(e) character(0))
      if (!length(lvls)) return(NULL)
      g_man <- global_data$global_manual_colors
      defaults <- if (!is.null(g_man) && length(g_man) > 0L) {
        rep_len(unname(g_man), length(lvls))
      } else {
        .default_manual_colors(length(lvls))
      }
      vals <- vapply(seq_along(lvls), function(i) {
        v <- input[[paste0("sc_color_", i)]]
        if (is.null(v) || !nzchar(v)) defaults[i] else v
      }, character(1))
      setNames(vals, lvls)
    })

    # ── Step-3.7 (restored) — continuous gradient picker: sequential for
    #    Feature/DotPlot, diverging for Heatmap/Correlation Matrix. Only
    #    shown when palette=="manual" AND the current viz_type actually uses
    #    a continuous color scale. ─────────────────────────────────────────
    output$sc_manual_gradient_ui <- renderUI({
      if (!identical(input$sc_palette, "manual")) return(NULL)
      type <- input$viz_type
      if (!isTRUE(type %in% c("feature", "dot", "heatmap", "correlation_matrix", "heatmap_hier"))) return(NULL)
      g_grad <- global_data$global_manual_gradient %||% state_get(shared_rv, "sc_manual_gradient")
      low_def  <- g_grad$low  %||% "#2166AC"
      mid_def  <- g_grad$mid  %||% "#FFFFFF"
      high_def <- g_grad$high %||% "#B2182B"
      if (type %in% c("feature", "dot")) {
        ids      <- c("sc_grad_low", "sc_grad_high")
        labels   <- c("Bas (expression min)", "Haut (expression max)")
        defaults <- c(low_def, high_def)
      } else {
        ids      <- c("sc_grad_low", "sc_grad_mid", "sc_grad_high")
        labels   <- c("Bas (-1)", "Milieu (0)", "Haut (+1)")
        defaults <- c(low_def, mid_def, high_def)
      }
      div(
        class = "border rounded p-2 mb-2", style = "background:#f8f9fa;",
        h6(.tr("Dégradé manuel (expression)"), style = "font-size:0.85em;font-weight:bold;margin-bottom:6px;"),
        manual_color_picker_ui(ns, ids, labels, defaults)
      )
    })

    sc_gradient_vec <- reactive({
      if (!identical(input$sc_palette, "manual")) return(NULL)
      type <- input$viz_type
      g_grad <- global_data$global_manual_gradient %||% state_get(shared_rv, "sc_manual_gradient")
      low_def  <- g_grad$low  %||% "#2166AC"
      mid_def  <- g_grad$mid  %||% "#FFFFFF"
      high_def <- g_grad$high %||% "#B2182B"
      if (type %in% c("feature", "dot")) {
        list(low  = input$sc_grad_low  %||% low_def,
             high = input$sc_grad_high %||% high_def)
      } else if (type %in% c("heatmap", "correlation_matrix", "heatmap_hier")) {
        list(low  = input$sc_grad_low  %||% low_def,
             mid  = input$sc_grad_mid  %||% mid_def,
             high = input$sc_grad_high %||% high_def)
      } else NULL
    })

    # ── Volcano Up/Down/NS manual colors — same rationale, separate from the
    #    group-level discrete picker (Volcano's "groups" are a fixed 3-level
    #    status field, not the group_by metadata column). ───────────────────
    output$sc_manual_volcano_ui <- renderUI({
      if (!identical(input$sc_palette, "manual") || !identical(input$viz_type, "volcano")) return(NULL)
      ids      <- c("sc_volc_up", "sc_volc_down", "sc_volc_ns")
      labels   <- c("Up (significatif +)", "Down (significatif -)", "NS (non significatif)")
      defaults <- c("#E74C3C", "#2980B9", "#BDC3C7")
      div(
        class = "border rounded p-2 mb-2", style = "background:#f8f9fa;",
        h6(.tr("Couleurs manuelles — Volcano"), style = "font-size:0.85em;font-weight:bold;margin-bottom:6px;"),
        manual_color_picker_ui(ns, ids, labels, defaults)
      )
    })

    sc_volcano_colors_vec <- reactive({
      if (!identical(input$sc_palette, "manual")) return(NULL)
      c(up   = input$sc_volc_up   %||% "#E74C3C",
        down = input$sc_volc_down %||% "#2980B9",
        ns   = input$sc_volc_ns   %||% "#BDC3C7")
    })

    # ── Palette PARTAGEE SC (miroir vers shared_rv, meme patron que Spatial
    # vague 6) : Annotation/Trajectoire/Pathways/rapport lisent shared_rv
    # au lieu de recalculer leur propre palette locale. ─────────────────
    observe({
      state_set(shared_rv, "sc_palette", input$sc_palette %||% "default")
      state_set(shared_rv, "sc_manual_colors", if (identical(input$sc_palette, "manual")) sc_manual_colors_vec() else NULL)
      state_set(shared_rv, "sc_manual_gradient", if (identical(input$sc_palette, "manual")) sc_gradient_vec() else NULL)
      state_set(shared_rv, "sc_manual_volcano_colors", if (identical(input$sc_palette, "manual")) sc_volcano_colors_vec() else NULL)
    })

    # ── Sync gene basket from sibling modules ────────────────────────────────
    observeEvent(state_get(shared_rv, "selected_genes"), {
      req(global_data$sc_obj)
      genes <- state_get(shared_rv, "selected_genes")
      if (length(genes) > 0)
        updateSelectizeInput(session, "feat_sel", selected=genes,
                             choices=rownames(global_data$sc_obj), server=TRUE)
    }, ignoreInit = TRUE)

    # ── Refresh UI choices on new sc_obj ────────────────────────────────────
    .safe_setnames <- function(values, labels) {
      labels <- as.character(labels); values <- as.character(values)
      n <- length(values)
      if (length(labels) != n) labels <- labels[seq_len(n)]
      setNames(values, labels)
    }

    observeEvent(global_data$sc_obj, {
      req(global_data$sc_obj)
      obj  <- global_data$sc_obj
      meta <- obj@meta.data

      # Group-by
      valid_cols <- names(meta)[vapply(meta, function(x) is.factor(x)||is.character(x), logical(1))]
      valid_cols <- unique(c("seurat_clusters","orig.ident", valid_cols))
      valid_cols <- valid_cols[valid_cols %in% names(meta)]
      cur_grp    <- isolate(input$group_by)
      # FIX UX 2026-11-29 (« single cell ui is broken ») : le fallback
      # « seurat_clusters » n'existe pas dans un objet brut (avant pipeline) —
      # updateSelectInput partait avec un selected ABSENT des choices et la
      # mise à jour selectize était AVORTÉE côté client (select jamais
      # peuplé, tracé Graphiques bloqué sur req(input$group_by) vide).
      # Fallback : première colonne valide disponible (orig.ident, etc.).
      sel_grp    <- if (!is.null(cur_grp) && cur_grp %in% valid_cols) cur_grp else
                    if (length(valid_cols)) valid_cols[1] else character(0)
      updateSelectInput(session, "group_by", choices=valid_cols, selected=sel_grp)
      anno_def <- intersect(c("seurat_clusters", "orig.ident"), colnames(obj@meta.data))
      if (!length(anno_def) && length(valid_cols)) anno_def <- valid_cols[1]
      updateSelectizeInput(session, "anno_hm_vars",
                           choices = colnames(obj@meta.data),
                           selected = anno_def)

      # Gene pickers
      var_features <- tryCatch(VariableFeatures(obj), error=function(e) character(0))
      gene_choices <- c(var_features, setdiff(rownames(obj), var_features))
      updateSelectizeInput(session, "feat_sel",      choices=gene_choices, server=TRUE)
      updateSelectizeInput(session, "scatter_gene1", choices=rownames(obj), server=TRUE)
      updateSelectizeInput(session, "scatter_gene2", choices=rownames(obj), server=TRUE)
      updateSelectizeInput(session, "multi_gene",    choices=gene_choices,  server=TRUE)

      # Reduction picker
      avail_red  <- names(obj@reductions)
      pref_red   <- c("umap","umap_harmony","pca","tsne","dm")
      red_choices <- avail_red[avail_red %in% pref_red]
      if (!length(red_choices)) red_choices <- avail_red
      updateSelectInput(session, "viz_reduction",
                        choices  = red_choices,
                        selected = if ("umap" %in% red_choices) "umap" else red_choices[1])
      updateSelectInput(session, "hist_brush_reduction",
                        choices  = red_choices,
                        selected = if ("umap" %in% red_choices) "umap" else red_choices[1])
      updateSelectInput(session, "multi_umap_reduction",
                        choices  = red_choices,
                        selected = if ("umap" %in% red_choices) "umap" else red_choices[1])
      updateSelectInput(session, "plot1cell_reduction",
                        choices  = red_choices,
                        selected = if ("umap" %in% red_choices) "umap" else red_choices[1])
      updateSelectInput(session, "split_view_reduction",
                        choices  = red_choices,
                        selected = if ("umap" %in% red_choices) "umap" else red_choices[1])

      updateSelectInput(session, "split_view_category",
                        choices = valid_cols,
                        selected = if ("orig.ident" %in% valid_cols) "orig.ident" else if (length(valid_cols)) valid_cols[1L] else character(0))
      updateSelectInput(session, "split_view_color",
                        choices = c(stats::setNames("", .tr("Couleur par facette")), stats::setNames(unique(c(valid_cols, num_meta)), unique(c(valid_cols, num_meta)))),
                        selected = "")
      updateSelectInput(session, "subcl_parent_col",
                        choices = valid_cols,
                        selected = sel_grp)

      num_meta <- names(meta)[vapply(meta, is.numeric, logical(1))]
      pref_meta <- intersect(c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent_mito"), num_meta)
      num_meta <- unique(c(pref_meta, num_meta))
      cur_hm <- isolate(input$hist_brush_meta)
      sel_hm <- if (!is.null(cur_hm) && cur_hm %in% num_meta) cur_hm else if (length(num_meta)) num_meta[1L] else character(0)
      updateSelectInput(session, "hist_brush_meta", choices = num_meta, selected = sel_hm)

      mu_choices <- unique(c(valid_cols, num_meta))
      mu_def <- utils::head(intersect(c("seurat_clusters", "nFeature_RNA", "orig.ident"), mu_choices), 2L)
      if (!length(mu_def) && length(mu_choices)) mu_def <- mu_choices[1L]
      updateSelectizeInput(session, "multi_umap_meta", choices = mu_choices, selected = mu_def)

      p1c_def <- utils::head(intersect(setdiff(c("orig.ident", "condition", "nFeature_RNA", "percent.mt"), sel_grp), mu_choices), 2L)
      updateSelectizeInput(session, "plot1cell_ring_cols", choices = mu_choices, selected = p1c_def)

      updateSelectizeInput(session, "density_gene", choices = gene_choices, server = TRUE)

      red_3d <- avail_red[vapply(avail_red, function(r) {
        tryCatch(ncol(Seurat::Embeddings(obj, r)) >= 3L, error = function(e) FALSE)
      }, logical(1))]
      updateSelectInput(session, "reduction_3d_pick", choices = red_3d,
                        selected = if ("pca" %in% red_3d) "pca" else if (length(red_3d)) red_3d[1] else character(0))
    }, ignoreInit = TRUE)

    # ── FIX: Volcano group pickers — separate reactive on BOTH sc_obj AND
    #    group_by. The previous version used isolate(input$group_by) inside
    #    the sc_obj-only observer, which read a stale value (the picker was
    #    never properly populated on first load or after group_by changes). ──
    observeEvent(list(global_data$sc_obj, input$group_by), {
      req(global_data$sc_obj, input$group_by)
      meta    <- global_data$sc_obj@meta.data
      grp_col <- input$group_by
      if (!grp_col %in% names(meta)) return(invisible(NULL))

      idents_levels <- tryCatch({
        lvls <- levels(factor(as.character(meta[[grp_col]])))
        lvls[nchar(lvls) > 0]
      }, error = function(e) character(0))

      if (length(idents_levels) < 2) return(invisible(NULL))

      cur_g1 <- isolate(input$volcano_group1)
      updateSelectInput(session, "volcano_group1", choices = idents_levels,
                        selected = if (!is.null(cur_g1) && cur_g1 %in% idents_levels) cur_g1
                                   else idents_levels[1])

      v2_choices <- c(setNames("rest", .tr("All other cells")),
                      .safe_setnames(idents_levels, paste("Group:", idents_levels)))
      cur_g2 <- isolate(input$volcano_group2)
      updateSelectInput(session, "volcano_group2", choices = v2_choices,
                        selected = if (!is.null(cur_g2) && cur_g2 %in% unname(v2_choices)) cur_g2
                                   else "rest")
    }, ignoreInit = TRUE)

    output$sc_capability_badge <- renderUI({
      obj <- global_data$sc_obj
      if (!exists("ts_capability_badge_info", mode = "function") || is.null(obj)) {
        return(NULL)
      }
      vtype <- input$viz_type %||% "dim"
      op_id <- if (identical(vtype, "heatmap_hier")) {
        "sc_heatmap_hier"
      } else if (vtype %in% c("dim", "feature", "reduction_3d")) {
        "sc_umap_scattergl"
      } else {
        "sc_auto_pipeline"
      }
      is_bp <- inherits(tryCatch(SeuratObject::LayerData(obj), error = function(e) NULL),
                        "IterableMatrix")
      st <- if (is_bp) "bpcells_disk" else "in_memory"
      ram_st <- if (is_bp) "bpcells_disk" else if (identical(op_id, "sc_heatmap_hier")) "dense_double" else "sparse_dgc"
      n_r <- if (identical(op_id, "sc_heatmap_hier")) max(1L, length(input$feat_sel %||% character(0))) else nrow(obj)
      n_c <- if (identical(op_id, "sc_heatmap_hier")) min(ncol(obj), suppressWarnings(as.integer(input$hier_max_cells %||% 5000L))) else ncol(obj)
      info <- ts_capability_badge_info(
        op_id,
        n_rows = n_r,
        n_cols = n_c,
        storage = st,
        ram_storage = ram_st,
        lang = global_data$language %||% "fr"
      )
      tags$span(
        class = paste0("badge text-bg-", info$badge_tone),
        title = info$reason,
        info$badge_label
      )
    })

    # ── Track 3 D4/D2/D1 scatter renderer router ─────────────────────────────
    active_scatter_renderer <- reactive({
      obj <- global_data$sc_obj
      if (is.null(obj) || !isTRUE(input$viz_type %in% c("dim", "feature")) ||
          length(SeuratObject::Reductions(obj)) == 0L) {
        return("plotly")
      }
      if (isTRUE(input$viz_raster_mode)) {
        return("scattermore_ragg")
      }
      if (exists("sc_select_scatter_renderer", mode = "function")) {
        has_gl <- isTRUE(input$viz_webgl2_mode) && !isTRUE(input$webgl2_unavailable)
        return(sc_select_scatter_renderer(ncol(obj), has_webgl2 = has_gl))
      }
      if (exists("sc_use_scattermore_raster", mode = "function") && sc_use_scattermore_raster(ncol(obj))) {
        return("scattermore_ragg")
      }
      "plotly"
    })

    # ── Plot container router ────────────────────────────────────────────────
    # Hauteur 100 % (FIX UX 2026-11-29) : la sortie épouse la zone flexible
    # du card fillable au lieu d’un 600 px rigide qui débordait le pane
    # verrouillé (scroll imbriqué). Le pane Graphiques est toujours en
    # contexte fill (tab_sc fillable), donc 100 % ne s’effondre jamais.
    output$plot_container <- renderUI({
      r_mode <- active_scatter_renderer()
      if (isTRUE(input$viz_type %in% c("heatmap", "stacked_violin", "heatmap_hier", "heatmap_annotated", "density_2d", "nebulosa_kde", "raincloud", "plot1cell")) ||
          identical(r_mode, "scattermore_ragg")) {
        plotOutput(ns("plot_static"), height="100%")
      } else if (identical(r_mode, "webgl2")) {
        tags$div(
          style = "position:relative;width:100%;height:100%;min-height:420px;",
          tags$canvas(
            id = ns("plot_webgl2_canvas"),
            style = "width:100%;height:100%;display:block;cursor:grab;"
          )
        )
      } else if (identical(input$viz_type, "reduction_3d")) {
        plotlyOutput(ns("plot_3d"), height="100%")
      } else if (identical(input$viz_type, "multi_umap")) {
        plotOutput(ns("plot_multi_umap"), height = "100%")
      } else if (identical(input$viz_type, "split_view")) {
        plotOutput(ns("plot_split_view"), height = "100%")
      } else if (identical(input$viz_type, "hist_brush")) {
        div(
          style = "width:100%;display:flex;flex-direction:column;gap:16px;padding-bottom:12px;",
          uiOutput(ns("hist_brush_summary_ui")),
          plotOutput(
            ns("plot_hist_brush"),
            height = "225px",
            brush = shiny::brushOpts(id = ns("hist_brush_sel"), direction = "x", resetOnNew = FALSE)
          ),
          plotOutput(ns("plot_hist_embedding"), height = "380px")
        )
      } else {
        plotlyOutput(ns("plot_interactive"), height="100%")
      }
    })

    # ── A-SC-01 (CZ CELLxGENE): Histogram threshold brushing linked to embedding
    hist_brush_bounds_rv <- reactiveVal(NULL)

    observeEvent(input$hist_brush_sel, {
      b <- input$hist_brush_sel
      if (is.null(b) || !is.finite(b$xmin) || !is.finite(b$xmax)) return()
      lo <- signif(min(b$xmin, b$xmax), 5)
      hi <- signif(max(b$xmin, b$xmax), 5)
      hist_brush_bounds_rv(c(min = lo, max = hi))
      updateNumericInput(session, "hist_brush_min", value = lo)
      updateNumericInput(session, "hist_brush_max", value = hi)
    })

    observeEvent(list(input$hist_brush_min, input$hist_brush_max), {
      lo <- suppressWarnings(as.numeric(input$hist_brush_min))
      hi <- suppressWarnings(as.numeric(input$hist_brush_max))
      has_lo <- length(lo) == 1L && is.finite(lo)
      has_hi <- length(hi) == 1L && is.finite(hi)
      if (!has_lo && !has_hi) {
        hist_brush_bounds_rv(NULL)
      } else if (has_lo && has_hi && lo <= hi) {
        hist_brush_bounds_rv(c(min = lo, max = hi))
      } else if (has_lo && !has_hi) {
        hist_brush_bounds_rv(c(min = lo, max = NA_real_))
      } else if (!has_lo && has_hi) {
        hist_brush_bounds_rv(c(min = NA_real_, max = hi))
      }
    }, ignoreInit = TRUE)

    observeEvent(input$hist_brush_reset, {
      hist_brush_bounds_rv(NULL)
      updateNumericInput(session, "hist_brush_min", value = NA)
      updateNumericInput(session, "hist_brush_max", value = NA)
      try(session$resetBrush(session$ns("hist_brush_sel")), silent = TRUE)
    })

    hist_brush_res <- reactive({
      req(identical(input$viz_type, "hist_brush"), global_data$sc_obj,
          exists("ts_sc_brush_threshold_filter", mode = "function"))
      obj <- global_data$sc_obj
      reds <- SeuratObject::Reductions(obj)
      validate(need(length(reds) > 0L, .tr("UMAP non calculé.")))
      red <- input$hist_brush_reduction %||% "umap"
      if (!red %in% reds) red <- reds[1L]
      emb <- SeuratObject::Embeddings(obj, red)[, 1:2, drop = FALSE]
      coords <- data.frame(x = emb[, 1L], y = emb[, 2L], row.names = rownames(emb), stringsAsFactors = FALSE)

      src <- input$hist_brush_source %||% "meta"
      vals <- NULL
      feat_lbl <- ""
      if (identical(src, "gene") && length(input$feat_sel %||% character(0)) >= 1L) {
        g <- input$feat_sel[1L]
        if (g %in% rownames(obj)) {
          feat_lbl <- g
          vals <- tryCatch({
            if (exists("bpcells_fetch_gene_vector", mode = "function")) {
              as.numeric(bpcells_fetch_gene_vector(obj, g, layer = "data")[rownames(emb)])
            } else {
              as.numeric(Seurat::FetchData(obj, vars = g)[rownames(emb), 1L])
            }
          }, error = function(e) NULL)
        }
      }
      if (is.null(vals)) {
        mcol <- input$hist_brush_meta
        if (is.null(mcol) || !(mcol %in% colnames(obj@meta.data))) {
          num_c <- names(obj@meta.data)[vapply(obj@meta.data, is.numeric, logical(1))]
          mcol <- if (length(num_c)) num_c[1L] else NULL
        }
        req(!is.null(mcol))
        feat_lbl <- mcol
        vals <- as.numeric(obj@meta.data[rownames(emb), mcol])
      }

      grp_col <- input$group_by
      grps <- if (!is.null(grp_col) && grp_col %in% colnames(obj@meta.data)) {
        obj@meta.data[rownames(emb), grp_col]
      } else NULL
      b <- hist_brush_bounds_rv()
      min_v <- if (!is.null(b) && is.finite(b[["min"]])) b[["min"]] else NULL
      max_v <- if (!is.null(b) && is.finite(b[["max"]])) b[["max"]] else NULL

      list(
        res = ts_sc_brush_threshold_filter(
          coords = coords,
          values = vals,
          min_val = min_v,
          max_val = max_v,
          feature_name = feat_lbl,
          groups = grps
        ),
        red_label = toupper(red)
      )
    })

    output$hist_brush_summary_ui <- renderUI({
      global_data$language
      out <- tryCatch(hist_brush_res(), error = function(e) NULL)
      if (is.null(out)) {
        return(div(class = "small text-muted",
                   .tr("Glissez sur l'histogramme pour filtrer les cellules sur l'embedding.")))
      }
      br <- out$res
      top_grp <- if (is.data.frame(br$group_summary) && nrow(br$group_summary) > 0L) {
        g1 <- br$group_summary[1L, ]
        sprintf(" | Top: %s (%.1f%%)", g1$group, g1$pct_in_group)
      } else ""
      div(
        class = "d-flex flex-wrap align-items-center justify-content-between gap-2 small bg-light border rounded px-2 py-1",
        span(class = "text-muted", .tr("Glissez sur l'histogramme pour filtrer les cellules sur l'embedding.")),
        span(
          class = "badge text-bg-primary",
          sprintf("%d / %d %s (%.1f%%)%s",
                  br$n_selected, br$n_total, .tr("cellules sélectionnées"),
                  br$pct_selected, top_grp)
        )
      )
    })

    output$plot_hist_brush <- renderPlot({
      out <- hist_brush_res()
      req(exists("ts_plot_sc_brush_histogram", mode = "function"))
      ts_plot_sc_brush_histogram(out$res)
    })

    output$plot_hist_embedding <- renderPlot({
      out <- hist_brush_res()
      req(exists("ts_plot_sc_brush_embedding", mode = "function"))
      ts_plot_sc_brush_embedding(out$res, reduction_label = out$red_label,
                                 point_size = as.numeric(input$pt_size %||% 1.4))
    })

    output$dl_hist_brush_csv <- downloadHandler(
      filename = function() {
        out <- tryCatch(hist_brush_res(), error = function(e) NULL)
        feat <- if (!is.null(out)) gsub("[^A-Za-z0-9_.-]+", "_", out$res$feature_name) else "brushed"
        paste0("sc_brushed_cells_", feat, "_", Sys.Date(), ".csv")
      },
      content = function(file) {
        out <- tryCatch(hist_brush_res(), error = function(e) NULL)
        if (!is.null(out) && is.data.frame(out$res$data)) {
          sel <- out$res$data[out$res$data$selected, , drop = FALSE]
          utils::write.csv(sel, file, row.names = FALSE)
        } else {
          utils::write.csv(data.frame(), file, row.names = FALSE)
        }
      }
    )

    # ── A-SC-02 (CZ CELLxGENE): One-click color-by droplet icons ─────────────
    output$meta_droplet_list_ui <- renderUI({
      obj <- global_data$sc_obj
      req(inherits(obj, "Seurat"), exists("ts_sc_metadata_droplet_catalog", mode = "function"))
      act_col <- if (identical(input$viz_type, "hist_brush") && identical(input$hist_brush_source %||% "meta", "meta")) {
        input$hist_brush_meta
      } else {
        input$group_by
      }
      cat_df <- ts_sc_metadata_droplet_catalog(obj@meta.data, active_col = act_col)
      if (nrow(cat_df) == 0L) return(NULL)
      div(
        class = "d-flex flex-column gap-1",
        lapply(seq_len(nrow(cat_df)), function(i) {
          r <- cat_df[i, ]
          btn_cls <- if (isTRUE(r$is_active)) {
            "btn btn-xs btn-primary d-flex align-items-center justify-content-between text-start px-2 py-1"
          } else {
            "btn btn-xs btn-outline-secondary d-flex align-items-center justify-content-between text-start px-2 py-1"
          }
          ic_name <- if (isTRUE(r$is_active)) "droplet-fill" else "droplet"
          tags$button(
            type = "button",
            class = btn_cls,
            style = "font-size:0.74rem;",
            `data-droplet-col` = r$column,
            `data-droplet-kind` = r$kind,
            span(
              class = "text-truncate",
              tags$span(style = sprintf("color:%s;", if (isTRUE(r$is_active)) "#FFFFFF" else r$droplet_color),
                        bsicons::bs_icon(ic_name)),
              " ", r$column
            ),
            tags$span(
              class = if (isTRUE(r$is_active)) "badge bg-light text-dark ms-1" else "badge bg-light text-muted border ms-1",
              style = "font-size:0.65rem;",
              r$summary_label
            )
          )
        })
      )
    })

    observeEvent(input$droplet_color_pick, {
      ev <- input$droplet_color_pick
      req(is.list(ev), !is.null(ev$col), nzchar(as.character(ev$col)[1L]), global_data$sc_obj)
      col_nm <- as.character(ev$col)[1L]
      kind   <- as.character(ev$kind %||% "categorical")[1L]
      if (!(col_nm %in% colnames(global_data$sc_obj@meta.data))) return()
      if (identical(kind, "continuous")) {
        updateSelectInput(session, "viz_type", selected = "hist_brush")
        updateRadioButtons(session, "hist_brush_source", selected = "meta")
        updateSelectInput(session, "hist_brush_meta", selected = col_nm)
      } else {
        updateSelectInput(session, "group_by", selected = col_nm)
        if (!(isolate(input$viz_type) %in% c("dim", "multi_umap"))) {
          updateSelectInput(session, "viz_type", selected = "dim")
        }
      }
    })

    # ── A-SC-03 (CZ CELLxGENE): Tidy CSV custom gene-set preloader ───────────
    geneset_csv_rv <- reactiveVal(NULL)
    geneset_csv_status_rv <- reactiveVal("")

    observeEvent(input$geneset_csv_file, {
      f <- input$geneset_csv_file
      req(!is.null(f), nzchar(f$datapath %||% ""), exists("ts_sc_load_genesets_csv", mode = "function"))
      avail <- if (!is.null(global_data$sc_obj)) rownames(global_data$sc_obj) else NULL
      res <- tryCatch(
        ts_sc_load_genesets_csv(f$datapath, available_genes = avail, allowed_roots = dirname(f$datapath)),
        error = function(e) e
      )
      if (inherits(res, "error")) {
        geneset_csv_rv(NULL)
        geneset_csv_status_rv(conditionMessage(res))
        showNotification(conditionMessage(res), type = "error", duration = 8)
        return()
      }
      geneset_csv_rv(res)
      sm <- res$summary
      ch <- stats::setNames(sm$gene_set, sprintf("%s (%d/%d)", sm$gene_set, sm$n_matched, sm$n_total))
      updateSelectInput(session, "geneset_csv_pick", choices = ch, selected = sm$gene_set[1L])
      geneset_csv_status_rv(sprintf("\u2713 %d set(s) | %d/%d genes matched",
                                    res$n_sets, res$n_matched_unique, res$n_unique_genes))
    })

    output$geneset_csv_status <- renderText({ geneset_csv_status_rv() })

    observeEvent(input$geneset_csv_apply, {
      res <- geneset_csv_rv()
      req(is.list(res), input$geneset_csv_pick)
      gs <- res$matched_sets[[input$geneset_csv_pick]]
      if (length(gs) == 0L) {
        showNotification(.tr("Aucun gène correspondant dans cet objet."), type = "warning", duration = 4)
        return()
      }
      pick <- utils::head(gs, 10L)
      updateSelectizeInput(session, "feat_sel", selected = pick)
      showNotification(sprintf("\u2713 %s: %d gene(s) -> Viz", input$geneset_csv_pick, length(pick)),
                       type = "message", duration = 4)
    })

    observeEvent(input$geneset_csv_to_cart, {
      res <- geneset_csv_rv()
      req(is.list(res), input$geneset_csv_pick)
      gs <- res$matched_sets[[input$geneset_csv_pick]]
      if (length(gs) == 0L) {
        showNotification(.tr("Aucun gène correspondant dans cet objet."), type = "warning", duration = 4)
        return()
      }
      if (exists("ts_scratchpad_add", mode = "function")) {
        global_data$gene_scratchpad <- ts_scratchpad_add(
          global_data$gene_scratchpad, gs, source = "sc_geneset_csv", label = input$geneset_csv_pick
        )
        showNotification(sprintf("\U0001f9ec %s: %d gene(s) -> Cart", input$geneset_csv_pick, length(gs)),
                         type = "message", duration = 4)
      }
    })

    # ── A-SC-07 (cellxgene VIP): Multi-UMAP side-by-side grid ────────────────
    multi_umap_res <- reactive({
      req(identical(input$viz_type, "multi_umap"), global_data$sc_obj,
          exists("ts_plot_sc_multi_umap_grid", mode = "function"))
      obj <- global_data$sc_obj
      reds <- SeuratObject::Reductions(obj)
      validate(need(length(reds) > 0L, .tr("UMAP non calculé.")))
      red <- input$multi_umap_reduction %||% "umap"
      if (!red %in% reds) red <- reds[1L]
      emb <- SeuratObject::Embeddings(obj, red)[, 1:2, drop = FALSE]
      coords <- data.frame(x = emb[, 1L], y = emb[, 2L], row.names = rownames(emb), stringsAsFactors = FALSE)

      panels <- list()
      meta_sel <- intersect(input$multi_umap_meta %||% character(0), colnames(obj@meta.data))
      for (mc in utils::head(meta_sel, 6L)) {
        panels[[mc]] <- obj@meta.data[rownames(emb), mc]
      }
      gene_sel <- intersect(input$feat_sel %||% character(0), rownames(obj))
      for (g in utils::head(gene_sel, max(0L, 9L - length(panels)))) {
        vec <- tryCatch({
          if (exists("bpcells_fetch_gene_vector", mode = "function")) {
            as.numeric(bpcells_fetch_gene_vector(obj, g, layer = "data")[rownames(emb)])
          } else {
            as.numeric(Seurat::FetchData(obj, vars = g)[rownames(emb), 1L])
          }
        }, error = function(e) NULL)
        if (!is.null(vec) && length(vec) == nrow(coords)) panels[[g]] <- vec
      }
      validate(need(length(panels) >= 1L,
                    .tr("Sélectionnez au moins une métadonnée ou un gène pour la grille Multi-UMAP.")))
      ts_plot_sc_multi_umap_grid(
        coords          = coords,
        panel_values    = panels,
        reduction_label = toupper(red),
        ncol            = as.integer(input$multi_umap_ncol %||% 2L),
        point_size      = as.numeric(input$pt_size %||% 1.1),
        clip_quantiles  = isTRUE(input$multi_umap_clip)
      )
    })

    output$plot_multi_umap <- renderPlot({
      res <- multi_umap_res()
      res$combined
    })

    output$dl_multi_umap_png <- downloadHandler(
      filename = function() paste0("sc_multi_umap_grid_", Sys.Date(), ".png"),
      content = function(file) {
        res <- multi_umap_res()
        ts_export_plot(file, res$combined, width = 10, height = 7.5, dpi = 300, format = "png")
      }
    )

    # ── SC-12: Side-by-side Split View with gray ghost context points ─────────
    split_view_plot_obj <- reactive({
      req(identical(input$viz_type, "split_view"), global_data$sc_obj,
          exists("ts_plot_sc_split_view", mode = "function"))
      obj <- global_data$sc_obj
      reds <- SeuratObject::Reductions(obj)
      validate(need(length(reds) > 0L, .tr("UMAP non calculé.")))
      red <- input$split_view_reduction %||% "umap"
      if (!red %in% reds) red <- reds[1L]
      emb <- SeuratObject::Embeddings(obj, red)[, 1:2, drop = FALSE]
      meta <- obj@meta.data[rownames(emb), , drop = FALSE]
      cat_col <- input$split_view_category %||% ""
      validate(need(nzchar(cat_col) && cat_col %in% colnames(meta),
                    .tr("Colonne de scission")))
      df <- cbind(
        data.frame(x = emb[, 1L], y = emb[, 2L], stringsAsFactors = FALSE),
        meta
      )
      col_pick <- as.character(input$split_view_color %||% "")[1L]
      color_col <- if (nzchar(col_pick) && col_pick %in% colnames(df)) col_pick else NULL
      ts_plot_sc_split_view(
        coords_df    = df,
        category_col = cat_col,
        color_col    = color_col,
        max_facets   = as.integer(input$split_view_max_facets %||% 8L),
        point_size   = as.numeric(input$pt_size %||% 0.8)
      )
    })

    output$plot_split_view <- renderPlot({
      split_view_plot_obj()
    })

    output$dl_split_view_png <- downloadHandler(
      filename = function() paste0("sc_split_view_", Sys.Date(), ".png"),
      content = function(file) {
        p <- split_view_plot_obj()
        ts_export_plot(file, p, width = 10, height = 7.5, dpi = 300, format = "png")
      }
    )

    # ── SC-13: Subcluster & Recluster Workspace with Merge-Back Labels ────────
    subcl_state_rv <- reactiveVal(NULL)
    subcl_msg_rv <- reactiveVal(NULL)

    observeEvent(list(global_data$sc_obj, input$subcl_parent_col), {
      obj <- global_data$sc_obj
      pcol <- input$subcl_parent_col %||% ""
      if (is.null(obj) || !nzchar(pcol) || !(pcol %in% colnames(obj@meta.data))) {
        updateSelectizeInput(session, "subcl_targets", choices = character(0), selected = character(0))
        return(invisible(NULL))
      }
      lvls <- sort(unique(as.character(stats::na.omit(obj@meta.data[[pcol]]))))
      lvls <- lvls[nzchar(lvls)]
      updateSelectizeInput(session, "subcl_targets", choices = lvls, selected = utils::head(lvls, 1L))
    }, ignoreInit = TRUE)

    observeEvent(input$subcl_run_btn, {
      req(global_data$sc_obj,
          exists("ts_sc_subcluster_prepare", mode = "function"),
          exists("ts_sc_subcluster_run", mode = "function"))
      obj <- global_data$sc_obj
      pcol <- input$subcl_parent_col %||% ""
      targets <- input$subcl_targets %||% character(0)
      if (!length(targets)) {
        subcl_msg_rv(list(ok = FALSE, text = .tr("Sélectionnez au moins un cluster cible.")))
        return(invisible(NULL))
      }
      reds <- SeuratObject::Reductions(obj)
      if (!length(reds)) {
        subcl_msg_rv(list(ok = FALSE, text = .tr("Aucune réduction disponible pour le sous-clustering.")))
        return(invisible(NULL))
      }
      use_red <- if ("pca" %in% reds) "pca" else reds[1L]
      feat_mat <- SeuratObject::Embeddings(obj, use_red)
      parent_vec <- stats::setNames(as.character(obj@meta.data[rownames(feat_mat), pcol]), rownames(feat_mat))
      out <- tryCatch({
        ws <- ts_sc_subcluster_prepare(parent_labels = parent_vec, target_clusters = targets, feature_mat = feat_mat)
        res <- ts_sc_subcluster_run(ws, k = as.integer(input$subcl_k %||% 3L), seed = 42L)
        list(ok = TRUE, ws = ws, res = res, parent_col = pcol, use_red = use_red)
      }, error = function(e) list(ok = FALSE, err = conditionMessage(e)))
      if (isTRUE(out$ok)) {
        subcl_state_rv(out)
        cnt_txt <- paste(paste0("#", out$res$cluster_counts$subcluster, "=", out$res$cluster_counts$n), collapse = ", ")
        subcl_msg_rv(list(ok = TRUE, text = sprintf("%s (%d cells · %s · %s)", .tr("Sous-clustering terminé"), out$ws$n_selected, out$use_red, cnt_txt)))
      } else {
        subcl_msg_rv(list(ok = FALSE, text = out$err))
      }
    })

    observeEvent(input$subcl_merge_btn, {
      req(global_data$sc_obj, exists("ts_sc_subcluster_merge_back", mode = "function"))
      st <- subcl_state_rv()
      if (is.null(st) || !isTRUE(st$ok)) {
        subcl_msg_rv(list(ok = FALSE, text = .tr("Exécutez d'abord le sous-clustering.")))
        return(invisible(NULL))
      }
      obj <- global_data$sc_obj
      cell_order <- colnames(obj)
      parent_vec <- stats::setNames(as.character(obj@meta.data[cell_order, st$parent_col]), cell_order)
      pfx <- trimws(as.character(input$subcl_prefix %||% "")[1L])
      merged <- tryCatch(
        ts_sc_subcluster_merge_back(
          parent_labels = parent_vec,
          cell_ids = st$res$cell_ids,
          sublabels = unname(st$res$sublabels),
          prefix = if (nzchar(pfx)) pfx else NULL
        ),
        error = function(e) e
      )
      if (inherits(merged, "error")) {
        subcl_msg_rv(list(ok = FALSE, text = conditionMessage(merged)))
        return(invisible(NULL))
      }
      new_col <- paste0(st$parent_col, "_subcluster")
      obj@meta.data[[new_col]] <- unname(merged)
      global_data$sc_obj <- obj
      updateSelectInput(session, "group_by", selected = new_col)
      subcl_msg_rv(list(ok = TRUE, text = paste0(.tr("Sous-clusters fusionnés dans"), " `", new_col, "`")))
    })

    output$subcl_status_ui <- renderUI({
      msg <- subcl_msg_rv()
      if (is.null(msg)) return(NULL)
      cls <- if (isTRUE(msg$ok)) "small text-success mt-1" else "small text-danger mt-1"
      tags$div(class = cls, msg$text)
    })

    # ── Shared scatter df builder (WebGL2 & D1 scattermore) ──────────────────
    .build_scatter_df <- function(obj, red, type, feat_sel, group_by) {
      emb <- SeuratObject::Embeddings(obj, red)[, 1:2, drop = FALSE]
      df <- data.frame(x = emb[, 1L], y = emb[, 2L], stringsAsFactors = FALSE)
      col_name <- NULL
      if (identical(type, "feature") && length(feat_sel %||% character(0)) >= 1L) {
        g <- feat_sel[1L]
        if (g %in% rownames(obj) && exists("bpcells_fetch_gene_vector", mode = "function")) {
          g_vec <- tryCatch(bpcells_fetch_gene_vector(obj, g, layer = "data")[rownames(emb)],
                            error = function(e) NULL)
          if (!is.null(g_vec) && length(g_vec) == nrow(df)) {
            df[[g]] <- g_vec
            col_name <- g
          }
        }
      } else if (!is.null(group_by) && group_by %in% colnames(obj@meta.data)) {
        df[[group_by]] <- as.factor(obj@meta.data[rownames(emb), group_by])
        col_name <- group_by
      }
      list(df = df, col_name = col_name)
    }

    # ── Track 3 D2/S1/D3 WebGL2 binary payload push ──────────────────────────
    observe({
      req(global_data$sc_obj)
      if (!identical(active_scatter_renderer(), "webgl2")) return()
      if (!exists("ts_encode_scatter_binary", mode = "function")) return()
      obj <- global_data$sc_obj
      type <- input$viz_type
      red <- input$viz_reduction %||% "umap"
      reds <- SeuratObject::Reductions(obj)
      if (length(reds) == 0L) return()
      if (!red %in% reds) red <- reds[1L]
      built <- .build_scatter_df(obj, red, type, input$feat_sel, input$group_by)
      df <- built$df
      col_name <- built$col_name
      if (nrow(df) > 1000000L && exists("ts_build_scatter_quadtree", mode = "function")) {
        qt <- ts_build_scatter_quadtree(df, x_col = "x", y_col = "y", color_col = col_name, overview_budget = 1000000L)
        lod <- ts_query_scatter_lod(qt, zoom = 1, max_points = 1000000L)
        enc <- ts_encode_scatter_binary(lod$df, x_col = "x", y_col = "y", color_col = "val")
      } else {
        enc <- ts_encode_scatter_binary(df, x_col = "x", y_col = "y", color_col = col_name)
      }
      pal_name <- input$sc_palette %||% state_get(shared_rv, "sc_palette") %||% "default"
      man_cols <- if (identical(pal_name, "manual")) sc_manual_colors_vec() else NULL
      is_disc <- !is.numeric(df[[col_name]])
      pal_hex <- if (is_disc) {
        lvls <- levels(factor(df[[col_name]]))
        unname(sc_discrete_colors(lvls, palette = pal_name, manual_colors = man_cols))
      } else if (identical(pal_name, "manual")) {
        mg <- sc_gradient_vec() %||% list()
        grDevices::colorRampPalette(c(mg$low %||% "#2166AC", mg$high %||% "#B2182B"))(8L)
      } else if (pal_name %in% c("viridis", "plasma", "magma", "inferno", "cividis") &&
                 requireNamespace("viridisLite", quietly = TRUE)) {
        viridisLite::viridis(8L, option = pal_name)
      } else if (exists("sequential_ramp_colors", mode = "function")) {
        rc <- sequential_ramp_colors(pal_name, manual_colors = man_cols)
        grDevices::colorRampPalette(c(rc$low, rc$high))(8L)
      } else {
        c("#440154", "#3B528B", "#21908C", "#5DC863", "#FDE725")
      }
      overlay_payload <- if (exists("sc_build_webgl2_overlay_payload", mode = "function")) {
        vel_src <- tryCatch(state_get(shared_rv, "velocity_umap_vectors"), error = function(e) NULL)
        if (is.null(vel_src) || (!is.matrix(vel_src) && !is.data.frame(vel_src))) {
          vel_res <- tryCatch(state_get(shared_rv, "velocity_result"), error = function(e) NULL)
          if (is.list(vel_res)) vel_src <- vel_res$velocity_vectors
        }
        vel_df <- tryCatch(sc_webgl2_velocity_df(vel_src, obj, red), error = function(e) NULL)
        if (!is.data.frame(vel_df) || nrow(vel_df) == 0L) vel_df <- NULL
        tryCatch(
          sc_build_webgl2_overlay_payload(
            coords_df = df,
            group_col = if (is_disc && !is.null(col_name) && col_name %in% colnames(df)) col_name else NULL,
            velocity_df = vel_df
          ),
          error = function(e) NULL
        )
      } else {
        NULL
      }
      payload_msg <- list(
        targetId = session$ns("plot_webgl2_canvas"),
        payload_b64 = enc$payload_b64,
        paletteColors = as.list(pal_hex),
        isDiscrete = is_disc,
        fallbackInputId = session$ns("webgl2_unavailable"),
        colorLabel = col_name %||% "",
        categoryLabels = if (is_disc && !is.null(col_name) && col_name %in% colnames(df)) as.list(levels(factor(df[[col_name]]))) else list(),
        reductionName = toupper(red),
        nTotalCells = as.integer(ncol(obj)),
        overlay = overlay_payload
      )
      session$onFlushed(function() {
        session$sendCustomMessage("biomentat_webgl2_scatter", payload_msg)
      }, once = TRUE)
    })

    # ── H-24 Fast Vector/Hybrid SVG & PDF export for 1M+ embeddings ─────────
    .export_webgl_vector_file <- function(file, fmt) {
      req(global_data$sc_obj, exists("ts_export_webgl_scatter_vector", mode = "function"))
      obj <- global_data$sc_obj
      red <- input$viz_reduction %||% "umap"
      reds <- SeuratObject::Reductions(obj)
      req(length(reds) > 0L)
      if (!red %in% reds) red <- reds[1L]
      built <- .build_scatter_df(obj, red, input$viz_type, input$feat_sel, input$group_by)
      df <- built$df
      col_name <- built$col_name
      pal_name <- input$sc_palette %||% state_get(shared_rv, "sc_palette") %||% "default"
      man_cols <- if (identical(pal_name, "manual")) sc_manual_colors_vec() else NULL
      is_disc <- if (!is.null(col_name) && col_name %in% colnames(df)) !is.numeric(df[[col_name]]) else FALSE
      pal_hex <- if (is_disc) {
        lvls <- levels(factor(df[[col_name]]))
        unname(sc_discrete_colors(lvls, palette = pal_name, manual_colors = man_cols))
      } else if (identical(pal_name, "manual")) {
        mg <- sc_gradient_vec() %||% list()
        c(mg$low %||% "#2166AC", mg$high %||% "#B2182B")
      } else if (pal_name %in% c("viridis", "plasma", "magma", "inferno", "cividis") &&
                 requireNamespace("viridisLite", quietly = TRUE)) {
        viridisLite::viridis(8L, option = pal_name)
      } else if (exists("sequential_ramp_colors", mode = "function")) {
        rc <- sequential_ramp_colors(pal_name, manual_colors = man_cols)
        c(rc$low, rc$high)
      } else {
        c("#440154", "#3B528B", "#21908C", "#5DC863", "#FDE725")
      }
      ts_export_webgl_scatter_vector(
        coords_df = df,
        output_path = file,
        format = fmt,
        x_col = "x",
        y_col = "y",
        color_col = col_name,
        palette = pal_hex,
        is_discrete = is_disc,
        point_size = input$pt_size %||% 1.2,
        title = paste0("Single-Cell ", toupper(red)),
        x_lab = paste0(toupper(red), "_1"),
        y_lab = paste0(toupper(red), "_2"),
        legend_title = col_name
      )
      if (isTRUE(input$export_embed_provenance %||% TRUE) && identical(fmt, "svg") &&
          exists("sc_inject_svg_provenance", mode = "function")) {
        tryCatch(
          sc_inject_svg_provenance(file, list(
            preset    = input$export_journal_preset %||% "custom",
            plot_type = input$viz_type %||% "dim",
            reduction = red,
            color_by  = col_name %||% "",
            n_cells   = ncol(obj),
            palette   = pal_name
          )),
          error = function(e) NULL
        )
      }
    }

    observeEvent(input$export_journal_preset, {
      preset_key <- input$export_journal_preset %||% "custom"
      if (identical(preset_key, "custom") || !exists("sc_journal_figure_presets", mode = "function")) {
        return()
      }
      presets <- sc_journal_figure_presets()
      p_info <- presets[[preset_key]]
      if (!is.null(p_info) && is.finite(p_info$width_in) && is.finite(p_info$height_in)) {
        updateNumericInput(session, "plot_width",  value = round(p_info$width_in * 100))
        updateNumericInput(session, "plot_height", value = round(p_info$height_in * 100))
      }
    }, ignoreInit = TRUE)

    observeEvent(input$cvd_sim_mode, {
      if (!exists("sc_cvd_filter_css", mode = "function")) return()
      css_val <- sc_cvd_filter_css(input$cvd_sim_mode %||% "none")
      target_id <- ns("plot_container")
      shinyjs::runjs(sprintf(
        "(function(){var el=document.getElementById(%s);if(!el)return;var slot=el.closest('.sc-viz-plot-slot')||el;slot.style.filter=%s;})();",
        jsonlite::toJSON(target_id, auto_unbox = TRUE),
        jsonlite::toJSON(css_val, auto_unbox = TRUE)
      ))
    }, ignoreInit = TRUE)

    output$dl_webgl_vector_svg <- downloadHandler(
      filename = function() {
        paste0("sc_embedding_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".svg")
      },
      content = function(file) {
        .export_webgl_vector_file(file, "svg")
      }
    )

    output$dl_webgl_vector_pdf <- downloadHandler(
      filename = function() {
        paste0("sc_embedding_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
      },
      content = function(file) {
        .export_webgl_vector_file(file, "pdf")
      }
    )

    # ── A-AI-01 (OmicVerse): plot1cell circular UMAP static ggplot builder ──
    .build_plot1cell_ggplot <- function(obj) {
      reds <- SeuratObject::Reductions(obj)
      if (length(reds) == 0L) {
        return(ggplot2::ggplot() +
          ggplot2::annotate("text", x = 1, y = 1, label = .tr("UMAP non calculé.")) +
          ggplot2::theme_void())
      }
      red <- input$plot1cell_reduction %||% "umap"
      if (!(red %in% reds)) red <- reds[1L]
      emb <- Seurat::Embeddings(obj, red)[, 1:2, drop = FALSE]
      coords <- data.frame(x = emb[, 1L], y = emb[, 2L], row.names = rownames(emb), stringsAsFactors = FALSE)
      meta <- obj@meta.data[rownames(emb), , drop = FALSE]

      cluster_col <- input$group_by %||% "seurat_clusters"
      if (!nzchar(cluster_col) || !(cluster_col %in% colnames(meta))) {
        cat_cols <- colnames(meta)[vapply(meta, function(x) is.factor(x) || is.character(x), logical(1))]
        if (length(cat_cols) > 0L) {
          cluster_col <- cat_cols[1L]
        } else {
          meta$.plot1cell_cluster <- "All"
          cluster_col <- ".plot1cell_cluster"
        }
      }

      ring_cols <- intersect(input$plot1cell_ring_cols %||% character(0), setdiff(colnames(meta), cluster_col))
      p1c_data <- ts_sc_plot1cell_data(
        coords      = coords,
        meta_df     = meta,
        cluster_col = cluster_col,
        ring_cols   = ring_cols,
        ring_gap    = as.numeric(input$plot1cell_ring_gap %||% 0.03),
        max_points  = 50000L
      )
      ts_plot_sc_plot1cell(
        p1c_data      = p1c_data,
        palette       = input$sc_palette %||% "default",
        manual_colors = sc_manual_colors_vec(),
        show_labels   = isTRUE(input$plot1cell_show_labels %||% TRUE),
        point_size    = as.numeric(input$pt_size %||% 1.1)
      )
    }

    # ── Static render (heatmap / stacked_violin / plot1cell / D1 scattermore)
    output$plot_static <- renderPlot({
      global_data$plot_params  # refresh on Apply global plot params
      req(global_data$sc_obj)
      obj  <- global_data$sc_obj
      type <- input$viz_type
      if (identical(type, "plot1cell")) {
        p <- tryCatch(
          .build_plot1cell_ggplot(obj),
          error = function(e)
            ggplot() + annotate("text", x = 1, y = 1, label = paste(.tr("Erreur:"), e$message)) + theme_void()
        )
        current_plot(p)
        return(p)
      }
      use_d1_raster <- identical(active_scatter_renderer(), "scattermore_ragg")
      if (use_d1_raster && exists("sc_render_scattermore_plot", mode = "function")) {
        red <- input$viz_reduction %||% "umap"
        if (!red %in% SeuratObject::Reductions(obj)) red <- SeuratObject::Reductions(obj)[1L]
        built <- .build_scatter_df(obj, red, type, input$feat_sel, input$group_by)
        p <- sc_render_scattermore_plot(
          built$df, color_col = built$col_name,
          title = sprintf("%s (%d cells)", red, nrow(built$df)),
          palette = state_get(shared_rv, "sc_palette") %||% "default",
          manual_colors = sc_manual_colors_vec(),
          manual_gradient = sc_gradient_vec()
        )
        current_plot(p)
        return(p)
      }
      if (!type %in% c("heatmap", "stacked_violin", "heatmap_hier", "heatmap_annotated", "density_2d", "nebulosa_kde", "raincloud")) return(NULL)
      if (identical(type, "raincloud")) {
        obj <- .preview_obj(obj, type, input$group_by %||% "seurat_clusters")
      }
      if (identical(type, "heatmap_hier") && exists("ts_capability_badge_info", mode = "function")) {
        n_g <- max(1L, length(input$feat_sel %||% character(0)))
        n_c <- min(ncol(obj), suppressWarnings(as.integer(input$hier_max_cells %||% 5000L)))
        info <- ts_capability_badge_info(
          "sc_heatmap_hier",
          n_rows = n_g,
          n_cols = n_c,
          storage = "in_memory",
          ram_storage = "dense_double"
        )
        shiny::validate(shiny::need(isTRUE(info$allowed), info$reason))
      }

      cfg <- list(type=type, feat_sel=input$feat_sel, group_by=input$group_by,
                  pt_size=input$pt_size, plot_theme=input$plot_theme,
                  raincloud_stats=input$raincloud_stats,
                  hier_max_cells=input$hier_max_cells,
                  hier_clust_distance=input$hier_clust_distance,
                  hier_clust_method=input$hier_clust_method,
                  hier_k_row=input$hier_k_row,
                  anno_hm_vars=input$anno_hm_vars,
                  anno_hm_cluster_rows=input$anno_hm_cluster_rows,
                  anno_hm_max_cells=input$anno_hm_max_cells,
                  density_gene=input$density_gene, density_reduction=input$density_reduction,
                  density_max_cells=input$density_max_cells,
                  nebulosa_joint=input$nebulosa_joint, nebulosa_method=input$nebulosa_method,
                  nebulosa_adjust=input$nebulosa_adjust)

      p <- tryCatch(
        build_sc_viz_plot(obj, cfg, input$sc_palette, sc_manual_colors_vec(), sc_gradient_vec()),
        error = function(e)
          ggplot() + annotate("text",x=1,y=1,label=paste(.tr("Erreur:"), e$message)) + theme_void()
      )
      # ComplexHeatmap n'est pas un ggplot -- jamais dans current_plot() (ggsave sinon)
      if (!type %in% c("heatmap_hier", "heatmap_annotated")) current_plot(p)
      p
    })

    # ── Interactive render (all other types) ─────────────────────────────────
    output$plot_interactive <- renderPlotly({
      req(global_data$sc_obj, input$group_by)
      obj  <- global_data$sc_obj
      type <- input$viz_type

      if (type %in% c("heatmap","stacked_violin","heatmap_hier","heatmap_annotated","density_2d","nebulosa_kde","raincloud")) return(plotly_empty())

      # Deduplicated: reuse .current_cfg() (check_duplication guard, 15-line threshold)
      base_cfg <- .current_cfg()
      cfg <- base_cfg[c("type","reduction","feat_sel","group_by","scatter_gene1","scatter_gene2","scatter_cor_method","scatter_smooth","multi_gene","multi_plot_type","violin_boxplot","clip_quantiles","volcano_group1","volcano_group2","volcano_logfc","volcano_pval","volcano_show_labels","pt_size","plot_theme")]
      cfg$type <- type

      # Step-3.8B: fast preview on large objects (see .preview_obj() above) --
      # export_plot() re-renders on the untouched `obj`/full dataset separately.
      obj <- .preview_obj(obj, type, cfg$group_by %||% "seurat_clusters")

      # W6 (I1): direct WebGL scattergl for large interactive SC embeddings
      # (> 2000 cells) — avoids ggplot2 -> ggplotly -> toWebGL overhead while
      # keeping ggplot2 static export paths (export_plot / report) untouched.
      if (ncol(obj) > 2000L && type %in% c("dim", "feature")) {
        pl_gl <- tryCatch({
          if (identical(type, "dim")) {
            red <- cfg$reduction %||% "umap"
            grp <- cfg$group_by %||% "seurat_clusters"
            if (red %in% names(obj@reductions) && grp %in% colnames(obj@meta.data)) {
              emb <- Seurat::Embeddings(obj, red)
              if (ncol(emb) >= 2L) {
                .sc_viz_plotly_scattergl(
                  x = emb[, 1], y = emb[, 2],
                  color_vals = obj@meta.data[[grp]],
                  is_continuous = is.numeric(obj@meta.data[[grp]]),
                  color_label = grp,
                  palette = input$sc_palette %||% "default",
                  manual_colors = sc_manual_colors_vec(),
                  manual_gradient = sc_gradient_vec(),
                  pt_size = cfg$pt_size,
                  title = paste(toupper(red), "\u2014", grp),
                  xlab = colnames(emb)[1] %||% paste0(toupper(red), "_1"),
                  ylab = colnames(emb)[2] %||% paste0(toupper(red), "_2"),
                  cell_ids = rownames(emb)
                )
              }
            }
          } else {
            valid <- intersect(cfg$feat_sel %||% character(0), rownames(obj))
            if (length(valid) == 1L) {
              avail_red <- names(obj@reductions)
              red <- if (!is.null(cfg$reduction) && cfg$reduction %in% avail_red) {
                cfg$reduction
              } else {
                pref <- intersect(c("umap", "tsne", "pca"), avail_red)
                if (length(pref)) pref[1] else avail_red[1]
              }
              if (!is.null(red) && nzchar(red) && red %in% avail_red) {
                emb <- Seurat::Embeddings(obj, red)
                if (ncol(emb) >= 2L) {
                  expr <- as.numeric(Seurat::FetchData(obj, vars = valid[1])[, 1])
                  if (isTRUE(cfg$clip_quantiles)) {
                    qs <- stats::quantile(expr, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE)
                    expr <- pmin(pmax(expr, qs[1]), qs[2])
                  }
                  .sc_viz_plotly_scattergl(
                    x = emb[, 1], y = emb[, 2],
                    color_vals = expr,
                    is_continuous = TRUE,
                    color_label = valid[1],
                    palette = input$sc_palette %||% "default",
                    manual_gradient = sc_gradient_vec(),
                    pt_size = cfg$pt_size,
                    title = valid[1],
                    xlab = colnames(emb)[1] %||% paste0(toupper(red), "_1"),
                    ylab = colnames(emb)[2] %||% paste0(toupper(red), "_2"),
                    cell_ids = rownames(emb)
                  )
                }
              }
            }
          }
        }, error = function(e) NULL)
        if (!is.null(pl_gl)) return(pl_gl)
      }

      p_gg <- tryCatch(
        build_sc_viz_plot(obj, cfg, input$sc_palette, sc_manual_colors_vec(),
                          sc_gradient_vec(), sc_volcano_colors_vec()),
        error = function(e)
          ggplot() + annotate("text",x=1,y=1,
                              label=paste(.tr("Erreur:"), e$message), color="red") + theme_void()
      )
      current_plot(p_gg)   # always set ggplot for export, regardless of display mode

      # Volcano: native plotly for richer hover (reuses markers from attr to
      # avoid a second FindMarkers call)
      if (type == "volcano") {
        markers <- attr(p_gg, "volcano_markers")
        vtitle  <- attr(p_gg, "volcano_title") %||% "Volcano"
        if (!is.null(markers)) {
          lfc       <- as.numeric(input$volcano_logfc %||% 0.25)
          pval      <- as.numeric(input$volcano_pval  %||% 0.05)
          pt_sz     <- as.numeric(input$pt_size %||% 0.5) * 5
          color_map <- bulk_role_colors(
            input$sc_palette,
            manual_colors = if (identical(input$sc_palette, "manual")) c(
              "Up"   = sc_volcano_colors_vec()[["up"]]   %||% "#E74C3C",
              "Down" = sc_volcano_colors_vec()[["down"]] %||% "#2980B9",
              "NS"   = sc_volcano_colors_vec()[["ns"]]   %||% "#BDC3C7"
            ) else NULL
          )
          x_rng     <- range(markers$avg_log2FC, na.rm=TRUE)
          return(
            plot_ly(data=markers, x=~avg_log2FC, y=~-log10(p_val_adj+1e-300),
                    type="scatter", mode="markers+text",
                    marker=list(color=~color_map[status], size=pt_sz, opacity=0.75,
                                line=list(width=0)),
                    text=~label, textposition="top center",
                    hovertext=~paste0("<b>",gene,"</b><br>Log2FC: ",round(avg_log2FC,3),
                                      "<br>-log10(padj): ",round(-log10(p_val_adj+1e-300),2),
                                      "<br>Status: ",status),
                    hoverinfo="text") |>
              layout(title=vtitle,
                     xaxis=list(title="Log2 Fold Change", zeroline=TRUE),
                     yaxis=list(title="-log10(P.adj)"),
                     shapes=list(
                       list(type="line",x0=lfc,x1=lfc,y0=0,y1=1,yref="paper",
                            line=list(dash="dot",color="#E74C3C",width=1)),
                       list(type="line",x0=-lfc,x1=-lfc,y0=0,y1=1,yref="paper",
                            line=list(dash="dot",color="#2980B9",width=1)),
                       list(type="line",x0=x_rng[1],x1=x_rng[2],
                            y0=-log10(pval),y1=-log10(pval),
                            line=list(dash="dot",color="#7F8C8D",width=1))
                     ), showlegend=FALSE)
          )
        }
        # Fallback to ggplotly if markers attr missing
        return(tryCatch(suppressWarnings(ggplotly(p_gg, tooltip="text")),
                        error=function(e) plotly_empty()))
      }

      tryCatch({
        pl <- suppressWarnings(ggplotly(p_gg, tooltip = "text"))
        if (ncol(obj) > 2000L) pl <- plotly::toWebGL(pl)
        pl
      }, error = function(e) plotly_empty())
    })

    output$plot_3d <- renderPlotly({
      req(global_data$sc_obj, input$reduction_3d_pick)
      tryCatch(
        plot_sc_reduction_3d(global_data$sc_obj, reduction = input$reduction_3d_pick,
                             color_by = input$group_by %||% "seurat_clusters",
                             max_cells = as.integer(input$reduction_3d_max_cells %||% 50000L),
                             palette = input$sc_palette, manual_gradient = sc_gradient_vec(),
                             manual_colors = sc_manual_colors_vec()),
        error = function(e) {
          showNotification(paste("Erreur 3D:", conditionMessage(e)), type = "error", duration = 8)
          plotly_empty()
        }
      )
    })

    output$export_fidelity_note <- renderUI({
      req(global_data$sc_obj)
      type <- input$viz_type %||% "dim"
      if (!type %in% .PREVIEW_CELL_TYPES || ncol(global_data$sc_obj) <= .PREVIEW_MAX_CELLS) return(NULL)
      div(class="alert alert-warning py-1 px-2 mb-2", style="font-size:0.76em;",
          bsicons::bs_icon("hourglass-split"),
          sprintf(" Export haute fid\u00e9lit\u00e9 (%s cellules, dataset complet, jamais sous-\u00e9chantillonn\u00e9) : ",
                 format(ncol(global_data$sc_obj), big.mark=" ")),
          tags$strong("peut prendre plusieurs minutes (voire plus sur donn\u00e9es sur disque/BPCells)."))
    })

    # ── Export ───────────────────────────────────────────────────────────────
    # Step-3.8B: re-renders build_sc_viz_plot() from scratch on the FULL,
    # untouched global_data$sc_obj -- deliberately does NOT reuse current_plot(),
    # which may be the subsampled live-preview render (see .preview_obj() /
    # plot_interactive above). Export is always full-fidelity; if that's slow
    # on a very large object the UI warns beforehand (export_fidelity_note)
    # and shows an in-progress message here -- it is never silently downsampled.
    output$export_plot <- downloadHandler(
      filename = function() paste0("plot_", Sys.Date(), ".", input$export_format %||% "png"),
      content  = function(file) {
        req(global_data$sc_obj)
        cfg  <- .current_cfg()
        type <- cfg$type %||% "dim"

        if (identical(type, "reduction_3d")) {
          showNotification("Export non disponible pour la 3D (interactif uniquement).", type = "warning", duration = 8)
          req(FALSE)
        }

        n_cells <- ncol(global_data$sc_obj)
        is_slow <- type %in% .PREVIEW_CELL_TYPES && n_cells > .PREVIEW_MAX_CELLS

        withProgress(
          message = if (is_slow)
            sprintf("Export haute fid\u00e9lit\u00e9 (%s cellules) \u2014 peut prendre plusieurs minutes...",
                    format(n_cells, big.mark=" "))
          else "Export...",
          value = 0.3, {
            preset_key <- input$export_journal_preset %||% "custom"
            p_info <- if (!identical(preset_key, "custom") &&
                          exists("sc_journal_figure_presets", mode = "function")) {
              sc_journal_figure_presets()[[preset_key]]
            } else NULL
            exp_w_in <- if (!is.null(p_info) && is.finite(p_info$width_in))  p_info$width_in  else (input$plot_width  %||% 800) / 100
            exp_h_in <- if (!is.null(p_info) && is.finite(p_info$height_in)) p_info$height_in else (input$plot_height %||% 600) / 100
            exp_dpi  <- if (!is.null(p_info) && is.finite(p_info$dpi))       as.integer(p_info$dpi) else 300L
            fmt <- input$export_format %||% "png"
            prov_meta <- list(
              preset    = preset_key,
              plot_type = type,
              reduction = cfg$reduction %||% "umap",
              color_by  = cfg$color_by %||% "",
              n_cells   = n_cells,
              palette   = cfg$sc_palette %||% input$sc_palette %||% "default"
            )
            if (type %in% c("heatmap_hier", "heatmap_annotated")) {
              incProgress(0.3, detail = "Rendu de la heatmap...")
              # PLOT-S5 — device ouvert a la main (ComplexHeatmap n'est pas un
              # ggplot). `svg` rejoint `pdf` (vectoriel, dimensions en pouces) ;
              # `png` reste en pixels. Branches png/pdf inchangees.
              if (identical(fmt, "svg")) {
                svglite::svglite(file, width = exp_w_in, height = exp_h_in)
              } else if (identical(fmt, "pdf")) {
                pdf(file, width = exp_w_in, height = exp_h_in)
              } else {
                png(file, width = round(exp_w_in * 100), height = round(exp_h_in * 100), res = 100)
              }
              tryCatch({
                build_sc_viz_plot(global_data$sc_obj, cfg, cfg$sc_palette %||% input$sc_palette,
                                  cfg$sc_manual_colors, cfg$sc_gradient, cfg$sc_volcano_colors)
              }, error = function(e) {
                showNotification(paste("Erreur export heatmap:", conditionMessage(e)), type="error", duration=10)
              }, finally = { grDevices::dev.off() })
            } else {
              p <- tryCatch(
                if (identical(type, "plot1cell")) {
                  .build_plot1cell_ggplot(global_data$sc_obj)
                } else {
                  build_sc_viz_plot(global_data$sc_obj, cfg, cfg$sc_palette %||% input$sc_palette,
                                    cfg$sc_manual_colors, cfg$sc_gradient, cfg$sc_volcano_colors)
                },
                error = function(e) {
                  showNotification(paste("Erreur export:", conditionMessage(e)), type="error", duration=10)
                  stop(e)
                }
              )
              if (!is.null(p_info) && is.finite(p_info$base_size_pt) &&
                  (inherits(p, "gg") || inherits(p, "patchwork"))) {
                p <- p + ggplot2::theme(text = ggplot2::element_text(size = p_info$base_size_pt))
              }
              incProgress(0.6, detail = "Écriture du fichier...")
              ts_export_plot(file, p,
                     width  = exp_w_in,
                     height = exp_h_in,
                     dpi    = exp_dpi,
                     format = fmt)
            }
            if (isTRUE(input$export_embed_provenance %||% TRUE)) {
              if (identical(fmt, "svg") && exists("sc_inject_svg_provenance", mode = "function")) {
                tryCatch(sc_inject_svg_provenance(file, prov_meta), error = function(e) NULL)
              } else if (identical(fmt, "png") && exists("sc_inject_png_provenance", mode = "function")) {
                tryCatch(sc_inject_png_provenance(file, prov_meta), error = function(e) NULL)
              }
            }
          }
        )
      }
    )

    # ── .tr("📌 Ajouter au Rapport") ──────────────────────────────────────────────
    observeEvent(input$add_to_report, {
      req(global_data$sc_obj)
      cfg <- .current_cfg()
      if (cfg$type %in% c("heatmap_hier", "heatmap_annotated", "reduction_3d", "hist_brush", "multi_umap", "plot1cell", "split_view")) {
        showNotification(
          "Ce type de visualisation n'est pas encore integrable au rapport HTML/PDF (live uniquement).",
          type = "warning", duration = 8)
        return()
      }
      title <- paste0(cfg$type, "_", format(Sys.time(), "%H%M%S"))
      current <- state_get(shared_rv, "report_viz_list") %||% list()
      current[[title]] <- cfg
      state_set(shared_rv, "report_viz_list", current)
      showNotification(paste("📌 Ajouté au rapport:", cfg$type),
                       type="message", duration=3)
    })

    # ── Volcano: add significant genes to viz basket ──────────────────────────
    observeEvent(input$volcano_add_sig, {
      req(current_plot())
      markers <- attr(current_plot(), "volcano_markers")
      if (is.null(markers)) {
        showNotification(.tr("Générez d'abord le Volcano Plot."), type="warning"); return()
      }
      lfc  <- as.numeric(input$volcano_logfc %||% 0.25)
      pval <- as.numeric(input$volcano_pval  %||% 0.05)
      sig  <- markers$gene[markers$p_val_adj < pval & abs(markers$avg_log2FC) > lfc]
      if (!length(sig)) {
        showNotification("Aucun gène significatif.", type="warning"); return()
      }
      current <- state_get(shared_rv, "selected_genes") %||% character(0)
      state_set(shared_rv, "selected_genes", unique(c(current, sig)))
      state_set(shared_rv, "active_tab", "tab_viz")
      showNotification(paste(length(sig), .tr("gènes significatifs ajoutés.")), type="message")
    })

    # ── Gene count status ────────────────────────────────────────────────────
    output$gene_selection_status <- renderText({
      n <- length(input$feat_sel %||% character(0))
      if (n == 0) .tr("Aucun gène sélectionné") else paste(n, .tr("gène(s) sélectionné(s)"))
    })

    # ── Clear gene selection ─────────────────────────────────────────────────
    observeEvent(input$clear_viz_genes, {
      req(global_data$sc_obj)
      obj  <- global_data$sc_obj
      var_features <- tryCatch(VariableFeatures(obj), error=function(e) character(0))
      gene_choices <- c(var_features, setdiff(rownames(obj), var_features))
      updateSelectizeInput(session, "feat_sel", choices=gene_choices,
                           selected=character(0), server=TRUE)
    })

    # ── BH-28 : Global Gene Scratchpad hooks ──────────────────────────────────
    observeEvent(input$load_from_scratchpad, {
      req(global_data$sc_obj)
      pad <- global_data$gene_scratchpad
      if (is.null(pad) || length(pad$genes) == 0L) {
        showNotification(.tr("🧬 Le Panier de gènes est vide."), type = "warning", duration = 3)
        return()
      }
      obj <- global_data$sc_obj
      var_features <- tryCatch(VariableFeatures(obj), error = function(e) character(0))
      gene_choices <- c(var_features, setdiff(rownames(obj), var_features))
      matched <- ts_scratchpad_intersect(pad, rownames(obj), case_insensitive = TRUE, limit = 10L)
      if (length(matched) == 0L) {
        showNotification(.tr("Aucun gène du Panier trouvé dans cet objet Single-Cell."), type = "warning", duration = 4)
        return()
      }
      updateSelectizeInput(session, "feat_sel", choices = gene_choices, selected = matched, server = TRUE)
      showNotification(sprintf(.tr("🧬 %d gène(s) chargé(s) depuis le Panier."), length(matched)),
                       type = "message", duration = 3)
    })

    output$viz_drawer_cart_ui <- renderUI({
      global_data$language
      pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
      conc <- ts_cart_concordance_summary(
        pad$genes %||% character(0),
        sc_obj = global_data$sc_obj,
        spatial_obj = global_data$spatial_obj,
        bulk_de = global_data$bulk_de_results %||%
          (if (is.list(global_data$bulk_obj)) global_data$bulk_obj$de_results else NULL),
        max_genes = 6L
      )
      ts_study_cart_render_body(pad, concordance_df = conc, tr_fn = .tr)
    })

    observeEvent(global_data$cart_project_req, {
      req_obj <- global_data$cart_project_req
      req(is.list(req_obj), identical(req_obj$target, "sc_viz"), global_data$sc_obj)
      obj <- global_data$sc_obj
      var_features <- tryCatch(VariableFeatures(obj), error = function(e) character(0))
      gene_choices <- c(var_features, setdiff(rownames(obj), var_features))
      matched <- ts_scratchpad_intersect(req_obj$genes %||% character(0), rownames(obj),
                                         case_insensitive = TRUE, limit = 10L)
      if (length(matched) == 0L) {
        showNotification(.tr("Aucun gène du Panier trouvé dans cet objet Single-Cell."), type = "warning", duration = 4)
        return()
      }
      updateSelectizeInput(session, "feat_sel", choices = gene_choices, selected = matched, server = TRUE)
      target_viz <- if (length(matched) == 1L) "feature" else "dot"
      updateSelectInput(session, "viz_type", selected = target_viz)
      showNotification(sprintf(.tr("🧬 %d gène(s) projeté(s) sur Single-Cell (%s)."), length(matched), target_viz),
                       type = "message", duration = 3)
    }, ignoreInit = TRUE)

    observeEvent(input$send_to_scratchpad, {
      sel <- input$feat_sel %||% character(0)
      if (length(sel) == 0L) {
        showNotification(.tr("Sélectionnez d'abord au moins un gène."), type = "warning", duration = 3)
        return()
      }
      global_data$gene_scratchpad <- ts_scratchpad_add(
        global_data$gene_scratchpad, sel, source = "sc_viz", label = input$viz_type %||% "sc"
      )
      showNotification(sprintf(.tr("🧬 %d gène(s) envoyé(s) vers le Panier."), length(sel)),
                       type = "message", duration = 3)
    })

    # M3 / Feature 18: publish sc_embeddings export route
    ts_drive_publish_export(global_data, "sc_embeddings", function() {
      sc_viz_export_embeddings_csv(shared_rv, global_data)
    })

    # ── BK-80: Panel R Code modal ────────────────────────────────────────────
    observeEvent(input$btn_panel_r_code, {
      ptype <- if (identical(input$viz_type, "feature")) "sc_feature" else if (identical(input$viz_type, "violin")) "sc_violin" else "sc_dim"
      code <- if (exists("ts_generate_panel_r_code", mode = "function")) {
        ts_generate_panel_r_code(ptype, params = list(
          reduction = input$red_dim %||% "umap",
          group_by  = input$group_by %||% "seurat_clusters",
          feature   = (input$feat_sel %||% "CD3D")[1L],
          pt_size   = input$pt_size %||% 0.5
        ))
      } else "# Panel R code unavailable"
      showModal(modalDialog(
        title = .tr("Code R reproductible du panneau"),
        tags$pre(style = "max-height:360px;overflow:auto;background:#f8fafc;padding:12px;", code),
        easyClose = TRUE,
        footer = modalButton(.tr("Fermer"))
      ))
    })

    # ── BK-80 / BK-84: Linked selection bus & multiview camera sync ──────────
    observeEvent(input$lock_camera, {
      if (is.null(global_data$multiview_sync) && exists("ts_multiview_sync_init", mode = "function")) {
        global_data$multiview_sync <- ts_multiview_sync_init()
      }
      if (!is.null(global_data$multiview_sync)) {
        global_data$multiview_sync$lock_camera <- isTRUE(input$lock_camera)
        global_data$multiview_sync$lock_color_scale <- isTRUE(input$lock_color_scale)
      }
    }, ignoreInit = TRUE)

    # ── BK-86: Project Bulk/Cross-Omics signature onto SC object ─────────────
    observeEvent(input$btn_project_cross_omics, {
      req(global_data$sc_obj)
      sig <- global_data$cross_omics_signature %||% NULL
      if (is.null(sig) || length(sig$genes) == 0L) {
        showNotification(.tr("Aucune signature Cross-Omics publiée depuis Bulk Multi."), type = "warning")
        return()
      }
      res <- tryCatch(
        ts_project_signature_to_seurat(global_data$sc_obj, genes = sig$genes, score_name = "CrossOmics_Sig"),
        error = function(e) { showNotification(e$message, type = "error"); NULL }
      )
      if (!is.null(res)) {
        global_data$sc_obj <- res$object
        showNotification(sprintf("CrossOmics_Sig (%d gènes, %s)", res$n_matched, res$method), type = "message")
      }
    })

  }) # /moduleServer
}

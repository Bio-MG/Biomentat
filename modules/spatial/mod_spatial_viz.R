# mod_spatial_viz.R
# Module d'exploration spatiale avec fond histologique multi-résolution
#
# v2 (audit step 3.9c): "Carte spatiale" tab now shows the interactive
# Plotly map and the static PNG-preview plot SIDE BY SIDE (layout_columns,
# same pattern as the "Vue combinee" tab) instead of stacked, and the
# preview defaults to VISIBLE (was hidden behind an unchecked checkbox) —
# fixes "le plot de previsualisation PNG ne s'affiche pas a cote du cluster
# spatial plotly pour comparer". The checkbox is kept so people with very
# large sketches can hide it again to save render time.

# ── BK-66: Spatial Split Curtain Slider (KaroSpace A/B wipe) helpers ──────────

#' List available spatial layers for the A/B Split Curtain.
#' @param spatial_obj Spatial object list (`sketch`, `coords`, ...).
#' @param shared_rv ReactiveValues from `mod_spatial`.
#' @return Named character vector of layer keys (`label -> key`).
spatial_curtain_available_layers <- function(spatial_obj, shared_rv = NULL) {
  keys <- character(0)
  labs <- character(0)

  if (!is.null(shared_rv) && !is.null(shared_rv$cluster_labels)) {
    keys <- c(keys, "cluster")
    labs <- c(labs, "Clusters")
  }
  if (!is.null(shared_rv) && !is.null(shared_rv$niche_labels)) {
    keys <- c(keys, "niche")
    labs <- c(labs, "Niches")
  }
  if (!is.null(shared_rv) && !is.null(shared_rv$qc_metrics) && is.data.frame(shared_rv$qc_metrics)) {
    qc_cols <- setdiff(colnames(shared_rv$qc_metrics), "id")
    qc_cols <- qc_cols[vapply(shared_rv$qc_metrics[qc_cols], is.numeric, logical(1))]
    if (length(qc_cols) > 0L) {
      keys <- c(keys, paste0("qc:", qc_cols))
      labs <- c(labs, paste0("QC: ", qc_cols))
    }
  }
  if (!is.null(shared_rv) && !is.null(shared_rv$deconv_props) && is.data.frame(shared_rv$deconv_props)) {
    cts <- setdiff(colnames(shared_rv$deconv_props), "id")
    if (length(cts) > 0L) {
      keys <- c(keys, paste0("deconv:", cts))
      labs <- c(labs, paste0("Deconv: ", cts))
    }
  }
  if (!is.null(spatial_obj) && !is.null(spatial_obj$sketch)) {
    genes <- utils::head(rownames(spatial_obj$sketch), 200L)
    if (length(genes) > 0L) {
      keys <- c(keys, paste0("gene:", genes))
      labs <- c(labs, paste0("Gene: ", genes))
    }
  }
  if (length(keys) == 0L) {
    return(c("QC: nCount" = "qc:nCount"))
  }
  stats::setNames(keys, labs)
}

#' Resolve values for a single curtain layer key aligned to `spot_ids`.
#' @param layer_key Layer identifier (`cluster`, `niche`, `qc:...`, `deconv:...`, `gene:...`).
#' @param spot_ids Character vector of spot IDs.
#' @param spatial_obj Spatial object list.
#' @param shared_rv ReactiveValues from `mod_spatial`.
#' @return List `(values, is_discrete, label)`.
spatial_curtain_resolve_layer <- function(layer_key, spot_ids, spatial_obj, shared_rv = NULL) {
  key <- as.character(layer_key %||% "")[1L]
  n <- length(spot_ids)
  empty_res <- list(values = rep(NA_real_, n), is_discrete = FALSE, label = key)
  if (n == 0L || !nzchar(key)) return(empty_res)

  if (identical(key, "cluster") && !is.null(shared_rv$cluster_labels)) {
    v <- as.character(shared_rv$cluster_labels[spot_ids])
    return(list(values = v, is_discrete = TRUE, label = "Clusters"))
  }
  if (identical(key, "niche") && !is.null(shared_rv$niche_labels)) {
    v <- as.character(shared_rv$niche_labels[spot_ids])
    return(list(values = v, is_discrete = TRUE, label = "Niches"))
  }
  if (startsWith(key, "qc:") && !is.null(shared_rv$qc_metrics)) {
    col <- sub("^qc:", "", key)
    if (col %in% colnames(shared_rv$qc_metrics)) {
      m <- match(spot_ids, shared_rv$qc_metrics$id)
      v <- suppressWarnings(as.numeric(shared_rv$qc_metrics[[col]][m]))
      return(list(values = v, is_discrete = FALSE, label = paste0("QC: ", col)))
    }
  }
  if (startsWith(key, "deconv:") && !is.null(shared_rv$deconv_props)) {
    col <- sub("^deconv:", "", key)
    if (col %in% colnames(shared_rv$deconv_props)) {
      m <- match(spot_ids, shared_rv$deconv_props$id)
      v <- suppressWarnings(as.numeric(shared_rv$deconv_props[[col]][m]))
      return(list(values = v, is_discrete = FALSE, label = paste0("Deconv: ", col)))
    }
  }
  if (startsWith(key, "gene:") && !is.null(spatial_obj$sketch)) {
    g <- sub("^gene:", "", key)
    sk <- spatial_obj$sketch
    if (g %in% rownames(sk)) {
      lyr <- if ("data" %in% SeuratObject::Layers(sk)) "data" else SeuratObject::Layers(sk)[1L]
      v <- suppressWarnings(as.numeric(SeuratObject::LayerData(sk, layer = lyr)[g, spot_ids]))
      return(list(values = v, is_discrete = FALSE, label = paste0("Gene: ", g)))
    }
  }
  empty_res
}

#' Partition spatial spots across an A/B curtain line (BK-66).
#' @param coords_df Data frame with numeric `x`, `y` columns.
#' @param split_pct Numeric percentage `[0, 100]` along `axis`.
#' @param axis `"x"` (left/right) or `"y"` (bottom/top).
#' @return List `(side, cutoff, axis, range_x, range_y)`.
spatial_curtain_partition <- function(coords_df, split_pct = 50, axis = c("x", "y")) {
  axis <- match.arg(axis)
  pct <- max(0, min(100, suppressWarnings(as.numeric(split_pct)[1L]) %||% 50))
  if (!is.finite(pct)) pct <- 50
  if (is.null(coords_df) || nrow(coords_df) == 0L) {
    return(list(side = character(0), cutoff = 0, axis = axis,
                range_x = c(0, 1), range_y = c(0, 1)))
  }
  rx <- range(coords_df$x, na.rm = TRUE)
  ry <- range(coords_df$y, na.rm = TRUE)
  rng <- if (identical(axis, "x")) rx else ry
  cutoff <- rng[1L] + (pct / 100) * (rng[2L] - rng[1L])
  pos <- coords_df[[axis]]
  side <- ifelse(!is.na(pos) & pos <= cutoff, "A", "B")
  list(side = side, cutoff = cutoff, axis = axis, range_x = rx, range_y = ry)
}

mod_spatial_viz_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
      shiny::singleton(tags$head(
        tags$script(src = "vendor/openseadragon/openseadragon.min.js"),
        tags$script(src = "js/biomentat_osd.js")
      )),
      uiOutput(ns("sketch_norm_status_ui")),
      
      selectInput(
        ns("color_by"), .tr_plain("Colorer par"),
        choices = stats::setNames(
          c("qc", "cluster", "deconv", "niche", "gene"),
          c(.tr_plain("Metrique QC"),
            .tr_plain("Cluster spatial"),
            .tr_plain("Type cellulaire (deconvolution)"),
            .tr_plain("Niche spatiale"),
            .tr_plain("Gene"))
        ),
        selected = "qc"
      ),
      
      conditionalPanel(
        condition = sprintf("input['%s'] == 'qc'", ns("color_by")),
        selectInput(
          ns("qc_metric"), NULL,
          choices = c("nCount", "nFeature", "pct_mt", "pct_ribo", "log_nCount")
        )
      ),
      
      conditionalPanel(
        condition = sprintf("input['%s'] == 'gene'", ns("color_by")),
        selectizeInput(
          ns("gene"), NULL, choices = NULL,
          options = list(
            maxOptions = 3000,
            placeholder = .tr_plain("Rechercher un gène...")
          )
        ),
        # NEW: quick-pick from the Moran's I results (onglet "1. QC &
        # Autocorrelation" > "Gènes spatialement variables") -- the small
        # facet grid there is useful to scan many genes at once, but picking
        # ONE gene to inspect full-size/interactively belongs here. Purely
        # a convenience selectInput that feeds the same `gene` field above;
        # NULL/hidden until Moran's I has been run at least once.
        uiOutput(ns("moran_quickpick_ui")),
        uiOutput(ns("scratchpad_quickpick_ui")),
        div(
          class = "d-grid mt-1 mb-2",
          actionButton(ns("send_gene_to_scratchpad"), i18n$t("➕ Ajouter ce gène au Panier"),
                       class = "btn-outline-info btn-sm")
        )
      ),
      
      conditionalPanel(
        condition = sprintf("input['%s'] == 'gene'", ns("color_by")),
        checkboxInput(
          ns("scale_alpha_by_expr"),
          i18n$t("Opacite proportionnelle a l'expression (SpatialFeaturePlot)"),
          value = TRUE
        ),
        conditionalPanel(
          condition = sprintf("input['%s']", ns("scale_alpha_by_expr")),
          sliderInput(
            ns("alpha_range"), i18n$t("Plage d'opacite (min-max)"),
            0, 1, c(0.15, 1), step = 0.05
          )
        )
      ),
      
      conditionalPanel(
        condition = sprintf("input['%s'] == 'deconv'", ns("color_by")),
        uiOutput(ns("deconv_celltype_ui"))
      ),
      
      conditionalPanel(
        condition = sprintf("input['%s'] == 'cluster'", ns("color_by")),
        checkboxInput(
          ns("show_cluster_labels"),
          i18n$t("Afficher les labels de cluster sur la carte (vignette: DimPlot label=TRUE)"),
          value = FALSE
        )
      ),
      
      sliderInput(ns("pt_radius"), i18n$t("Taille des points"), 1, 20, 6, step = 1),
      sliderInput(ns("pt_opacity"), i18n$t("Opacite des points (hors mode Gene)"), 0.1, 1, 0.85, step = 0.05),

      # A-SP-06: Point Z-order by table column + A-SP-16: Transform-aware scale bar
      selectInput(
        ns("point_z_order_col"),
        i18n$t("Ordre Z des points (colonne)"),
        choices = stats::setNames(
          c("none", "value"),
          c(.tr_plain("Aucun (ordre brut)"), .tr_plain("Valeur affichée"))
        ),
        selected = "none"
      ),
      conditionalPanel(
        condition = sprintf("input['%s'] != 'none'", ns("point_z_order_col")),
        radioButtons(
          ns("point_z_order_dir"),
          i18n$t("Sens ordre Z"),
          choices = stats::setNames(
            c("asc", "desc"),
            c(.tr_plain("Croissant (haut au-dessus)"), .tr_plain("Décroissant (bas au-dessus)"))
          ),
          selected = "asc",
          inline = FALSE
        )
      ),
      checkboxInput(ns("show_scale_bar"), i18n$t("Barre d'échelle dynamique"), value = FALSE),
      conditionalPanel(
        condition = sprintf("input['%s'] == true", ns("show_scale_bar")),
        div(
          class = "border rounded p-2 mb-2 bg-light",
          numericInput(
            ns("scale_bar_um_per_unit"),
            i18n$t("Calibration (µm / unité coord.)"),
            value = 1.0, min = 0.001, max = 1000, step = 0.1
          ),
          selectInput(
            ns("scale_bar_pos"),
            i18n$t("Position barre d'échelle"),
            choices = stats::setNames(
              c("bottomright", "bottomleft", "topright", "topleft"),
              c(.tr_plain("Bas droite"), .tr_plain("Bas gauche"),
                .tr_plain("Haut droite"), .tr_plain("Haut gauche"))
            ),
            selected = "bottomright"
          )
        )
      ),

      hr(),
      tags$details(
        tags$summary(style = "cursor:pointer; font-weight:bold; font-size:0.85rem;", i18n$t("Palette de couleurs")),
        div(class = "mt-2",
            selectInput(ns("color_palette"), i18n$t("Jeu de couleurs"),
                        choices = stats::setNames(
                          c("default", "okabeito", "viridis", "set2", "manual"),
                          c(.tr_plain("Défaut"), .tr_plain("Okabe-Ito (daltonien)"),
                            "Viridis", "Set2", .tr_plain("Manuel"))
                        ),
                        selected = "default"),
            conditionalPanel(
              condition = sprintf("input['%s'] == 'manual'", ns("color_palette")),
              div(class = "text-muted", style = "font-size:0.8rem;", i18n$t("Degrade (metriques continues : QC, gène, Z-score...)")),
              manual_color_picker_ui(ns, c("grad_low", "grad_high"), c(i18n$t("Bas"), i18n$t("Haut")), c("#2166AC", "#B2182B")),
              div(class = "text-muted mt-2", style = "font-size:0.8rem;", i18n$t("Couleurs discretes (categorie affichee actuellement) :")),
              uiOutput(ns("manual_discrete_picker_ui"))
            ),
            checkboxInput(ns("fixed_scale"), i18n$t("Échelle de couleur fixe (point fixe min/max)"), value = FALSE),
            conditionalPanel(
              condition = sprintf("input['%s']", ns("fixed_scale")),
              div(style = "display:flex; gap:8px;",
                  numericInput(ns("fixed_scale_min"), "Min", value = 0, width = "100px"),
                  numericInput(ns("fixed_scale_max"), "Max", value = 100, width = "100px"))
            ),
            checkboxInput(ns("clip_quantiles"), i18n$t("Borner les couleurs (q1-q99)"), value = FALSE),
            checkboxInput(ns("lock_selection"), i18n$t("Sync sélection liée"), value = TRUE),
            checkboxInput(ns("lock_camera"), i18n$t("Verrouiller caméra multivue"), value = FALSE),
            checkboxInput(ns("lock_color_scale"), i18n$t("Échelle couleur partagée"), value = FALSE),
            actionButton(ns("btn_panel_r_code"), i18n$t("Code R du panneau"),
                         class = "btn-sm btn-outline-secondary w-100 mt-1"),
            actionButton(ns("btn_project_cross_omics"), i18n$t("Projeter signature Bulk/Cross-Omics"),
                         class = "btn-sm btn-outline-info w-100 mt-1")
        )
      ),
      hr(),
      
      checkboxInput(ns("show_histology"), i18n$t("Afficher l'image histologique (fond de coupe)"), value = TRUE),
      conditionalPanel(
        condition = sprintf("input['%s'] == true", ns("show_histology")),
        selectInput(
          ns("histology_resolution"), i18n$t("Résolution du fond"),
          choices = NULL,          # sera mis à jour dynamiquement côté serveur
          selected = NULL
        ),
        sliderInput(ns("histology_opacity"), i18n$t("Opacité de l'image"), 0, 1, 0.7, step = 0.05)
      ),
      
      uiOutput(ns("histology_status_ui")),
      checkboxInput(ns("show_ome_ngff_panel"), i18n$t("Pyramide OME-NGFF / OpenSeadragon"), value = FALSE),
      conditionalPanel(
        condition = sprintf("input['%s'] == true", ns("show_ome_ngff_panel")),
        div(
          class = "border rounded p-2 mb-2 bg-light",
          textInput(ns("ome_ngff_dir"), i18n$t("Dossier OME-NGFF (.zarr)"), placeholder = "path/to/image.zarr"),
          numericInput(ns("ome_ngff_tile_size"), i18n$t("Taille de tuile (px)"), value = 256L, min = 64L, max = 2048L, step = 64L),
          actionButton(ns("btn_build_osd_config"), i18n$t("Générer config OpenSeadragon"),
                       icon = icon("layer-group"), class = "btn-outline-primary btn-sm w-100 mb-1"),
          uiOutput(ns("osd_config_ui"))
        )
      ),
      
      div(
        class = "border-top pt-2 mt-2",
        checkboxInput(
          ns("show_static_export_preview"),
          i18n$t("Afficher l'aperçu PNG (a cote de la carte interactive)"),
          value = TRUE
        ),
        div(
          class = "text-muted mb-2",
          style = "font-size: 0.8rem;",
          i18n$t("Même moteur que le bouton Export PNG ci-dessous. Decochez pour donner toute la largeur a la carte interactive Plotly.")
        ),
        downloadButton(ns("dl_png"), i18n$t("Export PNG"), class = "btn-sm btn-outline-secondary w-100 mb-1"),
        downloadButton(ns("dl_csv"), i18n$t("Export CSV (données affichées)"), class = "btn-sm btn-outline-secondary w-100")
      ),

      # Feedback biologiste ("ajouter la fonction d'ajout au rapport") :
      # sauvegarde la vue ACTUELLE (mode de coloration + parametres) pour
      # qu'elle apparaisse dans l'onglet "7. Export & Rapport" > "Rapport
      # HTML/PDF" > section "Visualisations sauvegardees", MEME apres avoir
      # change d'onglet ou d'echantillon (shared_rv$saved_viz_list est
      # cacheable comme le reste, voir mod_spatial.R). Seule la CONFIG est
      # sauvegardee (pas une image) -- reconstruite a la volee au moment du
      # rendu du rapport via build_saved_viz_df() (R/utils_spatial_report.R),
      # donc toujours a jour avec les derniers calculs si vous relancez une
      # etape ensuite.
      div(
        class = "border-top pt-2 mt-2",
        h6(i18n$t("Ajouter au rapport"), style = "font-weight: bold; font-size:0.85rem;"),
        div(class = "text-muted", style = "font-size:0.8rem;",
            i18n$t("Sauvegarde la vue ACTUELLE (coloration + parametres ci-dessus) pour l'onglet \"7. Export & Rapport\", meme apres avoir change d'onglet ou d'echantillon.")),
        textInput(ns("viz_save_label"), NULL, placeholder = .tr_plain("Nom de cette vue (ex: Cluster 3 vs stroma)")),
        actionButton(ns("btn_add_to_report"), tagList("\u2795 ", i18n$t("Ajouter cette vue au rapport")),
                     class = "btn-sm btn-outline-primary w-100"),
        uiOutput(ns("saved_viz_list_ui"))
      ),
      
      hr(),
      bslib::input_task_button(
        ns("btn_compute_umap"),
        i18n$t("Calculer PCA + UMAP (sketch)"),
        icon = icon("chart-line")
      ),
      verbatimTextOutput(ns("umap_progress_text"), placeholder = TRUE)
  )
}

mod_spatial_viz_ui <- function(id) {
  ns <- NS(id)
    navset_card_underline(
      nav_panel(
        i18n$t("Carte spatiale"),
        uiOutput(ns("carte_spatiale_layout_ui")),
        tags$details(
          class = "mt-2 border rounded p-2 bg-light",
          tags$summary(
            style = "cursor:pointer;font-weight:600;font-size:0.85rem;",
            i18n$t("Inspecteur de spot (Patch & Canaux)")
          ),
          div(
            class = "mt-2",
            div(
              class = "d-flex flex-wrap gap-2 align-items-end mb-2",
              selectizeInput(
                ns("spot_inspector_id"),
                i18n$t("Spot à inspecter"),
                choices = NULL,
                options = list(maxOptions = 1500, placeholder = "Spot ID..."),
                width = "260px"
              ),
              downloadButton(
                ns("dl_spot_inspector_csv"),
                i18n$t("Export canaux (CSV)"),
                class = "btn-sm btn-outline-info mb-3"
              )
            ),
            plotOutput(ns("spot_inspector_plot"), height = "340px")
          )
        )
      ),
      
      nav_panel(
        i18n$t("UMAP (non-spatial, sketch)"),
        card(
          full_screen = TRUE,
          fill = FALSE,
          card_body(
            fillable = FALSE,
            plotly::plotlyOutput(
              ns("umap_plot"),
              height = "calc(100vh - 220px)"
            )
          )
        )
      ),
      
      nav_panel(
        i18n$t("Vue combinee (mode expert)"),
        div(
          class = "alert alert-light mb-2",
          style = "font-size:0.82rem;",
          uiOutput(ns("combined_help_ui")),
          uiOutput(ns("highlight_debug_ui"))
        ),
        div(
          class = "d-flex flex-wrap gap-2 align-items-end mb-3",
          style = "row-gap: 0.5rem;",
          div(
            style = "min-width: 320px; flex: 1 1 320px;",
            selectizeInput(
              ns("highlight_clusters"),
              i18n$t("Isoler cluster(s)"),
              choices = NULL,
              multiple = TRUE,
              options = list(
                placeholder = .tr_plain("Tous les clusters"),
                plugins = list("remove_button")
              )
            )
          ),
          div(
            style = "min-width: 165px;",
            selectInput(
              ns("combined_bin_size"),
              i18n$t("Résolution spatiale (bins)"),
              choices = c("Natif (spots)" = "0", "8 µm" = "8", "16 µm" = "16", "32 µm" = "32"),
              selected = "0",
              width = "165px"
            )
          ),
          div(
            style = "min-width: 210px;",
            selectInput(
              ns("combined_lasso_mode"),
              i18n$t("Mode Dual Lasso"),
              choices = stats::setNames(
                c("replace", "intersect", "union"),
                c(.tr_plain("Remplacer"),
                  .tr_plain("Intersection (Spatial ∩ UMAP)"),
                  .tr_plain("Union (Spatial ∪ UMAP)"))
              ),
              selected = "replace",
              width = "210px"
            )
          ),
          div(
            style = "min-width: 220px;",
            actionButton(
              ns("btn_clear_selection"),
              i18n$t("Effacer la sélection lasso"),
              class = "btn btn-outline-secondary"
            )
          ),
          div(
            style = "min-width: 220px;",
            actionButton(
              ns("btn_isolate_roi"),
              i18n$t("\U0001f50d Isoler cette s\u00e9lection (ROI)"),
              class = "btn btn-primary"
            )
          ),
          div(
            style = "min-width: 210px;",
            actionButton(
              ns("btn_pin_roi_cart"),
              i18n$t("📌 Épingler ROI au Panier"),
              class = "btn btn-outline-primary"
            )
          )
        ),
        uiOutput(ns("combined_bin_summary_ui")),
        layout_columns(
          col_widths = c(6, 6),
          fill = FALSE,
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("Carte spatiale liee")),
            card_body(
              fillable = FALSE,
              plotly::plotlyOutput(
                ns("combined_spatial_plot"),
                height = "72vh"
              )
            )
          ),
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("UMAP lie")),
            card_body(
              fillable = FALSE,
              plotly::plotlyOutput(
                ns("combined_umap_plot"),
                height = "72vh"
              )
            )
          )
        )
      ),
      
      nav_panel(
        i18n$t("ROI isolée"),
        
        div(
          class = "mb-3",
          uiOutput(ns("roi_summary_ui"))
        ),
        
        div(
          class = "container-fluid px-0",
          
          div(
            class = "row g-3 align-items-stretch mb-3",
            
            div(
              class = "col-12 col-xl-6 d-flex",
              card(
                full_screen = TRUE,
                class = "w-100",
                style = "height: min(68vh, 720px); min-height: 520px;",
                card_header(div(class = "d-flex justify-content-between align-items-center",
                                span(i18n$t("Vue zoomee (ROI)")),
                                downloadButton(ns("dl_roi_zoom_html"), "Zoom HTML", class = "btn-sm btn-outline-secondary"))),
                card_body(
                  class = "p-0",
                  style = "height: calc(min(68vh, 720px) - 52px); min-height: 468px; overflow: hidden;",
                  plotly::plotlyOutput(
                    ns("roi_zoom_plot"),
                    height = "100%"
                  )
                )
              )
            ),
            
            div(
              class = "col-12 col-xl-6 d-flex",
              card(
                full_screen = TRUE,
                class = "w-100",
                style = "height: min(68vh, 720px); min-height: 520px;",
                card_header(div(class = "d-flex justify-content-between align-items-center",
                                span(i18n$t("Contexte (carte complete)")),
                                downloadButton(ns("dl_roi_context_html"), "Context HTML", class = "btn-sm btn-outline-secondary"))),
                card_body(
                  class = "p-0",
                  style = "height: calc(min(68vh, 720px) - 52px); min-height: 468px; overflow: hidden;",
                  plotly::plotlyOutput(
                    ns("roi_context_plot"),
                    height = "100%"
                  )
                )
              )
            )
          ),
          
          div(
            class = "row g-3",
            div(
              class = "col-12",
              card(
                card_header(i18n$t("Marqueurs différentiels (ROI vs Reste)")),
                card_body(
                  div(
                    class = "alert alert-light small mb-3",
                    bsicons::bs_icon("info-circle"),
                    " ",
                    i18n$t("Sélectionnez une ROI depuis la Vue combinee, puis lancez le test Wilcoxon asynchrone contre le reste des spots.")
                  ),
                  
                  div(
                    class = "d-flex flex-wrap align-items-center gap-2 mb-3",
                    bslib::input_task_button(
                      ns("btn_roi_markers"),
                      i18n$t("Chercher les marqueurs"),
                      icon = icon("magnifying-glass-chart")
                    ),
                    downloadButton(
                      ns("dl_roi_object"),
                      i18n$t("\U0001f4e5 T\u00e9l\u00e9charger le sous-objet (.rds)"),
                      class = "btn-outline-secondary"
                    ),
                    actionButton(
                      ns("btn_clear_roi"),
                      i18n$t("Vider la ROI"),
                      class = "btn-outline-danger"
                    )
                  ),
                  
                  div(
                    class = "bg-light border rounded p-2 mb-3",
                    style = "max-height: 110px; overflow-y: auto; white-space: pre-wrap; font-family: monospace; font-size: 0.8rem;",
                    verbatimTextOutput(
                      ns("roi_markers_progress_text"),
                      placeholder = TRUE
                    )
                  ),
                  
                  DT::DTOutput(ns("roi_markers_table"))
                )
              )
            )
          )
        )
      ),

      nav_panel(
        i18n$t("Rideau A/B (Split)"),
        div(
          class = "d-flex flex-wrap gap-3 align-items-end mb-3",
          selectInput(ns("curtain_layer_a"), i18n$t("Couche A (gauche / haut)"),
                      choices = c("QC: nCount" = "qc:nCount"), width = "210px"),
          selectInput(ns("curtain_layer_b"), i18n$t("Couche B (droite / bas)"),
                      choices = c("QC: nCount" = "qc:nCount"), width = "210px"),
          selectInput(ns("curtain_axis"), i18n$t("Axe du rideau"),
                      choices = stats::setNames(
                        c("x", "y"),
                        c(.tr_plain("Horizontal (Gauche | Droite)"),
                          .tr_plain("Vertical (Bas | Haut)"))
                      ),
                      selected = "x", width = "210px"),
          sliderInput(ns("curtain_split_pct"), i18n$t("Position du rideau (%)"),
                      min = 0, max = 100, value = 50, step = 1, width = "220px"),
          checkboxInput(ns("curtain_show_histology"), i18n$t("Fond histologique H&E"),
                        value = TRUE)
        ),
        card(
          full_screen = TRUE,
          fill = FALSE,
          card_header(i18n$t("Comparaison spatiale par rideau A/B")),
          card_body(
            fillable = FALSE,
            div(
              id = ns("curtain_stage"),
              style = "position:relative; width:100%; height:70vh; min-height:460px; overflow:hidden; user-select:none;",
              div(
                style = "position:absolute; inset:0; z-index:1;",
                plotly::plotlyOutput(ns("curtain_plot_a"), height = "100%")
              ),
              div(
                id = ns("curtain_plot_b_wrap"),
                style = "position:absolute; inset:0; z-index:2; clip-path:inset(0 0 0 50%);",
                plotly::plotlyOutput(ns("curtain_plot_b"), height = "100%")
              ),
              div(
                id = ns("curtain_handle"),
                title = "Drag to wipe A/B",
                style = paste0(
                  "position:absolute; top:0; bottom:0; left:50%; width:4px; margin-left:-2px;",
                  "background:#0f172a; z-index:4; cursor:ew-resize; box-shadow:0 0 0 1px rgba(255,255,255,0.75);"
                ),
                div(
                  style = paste0(
                    "position:absolute; top:50%; left:50%; transform:translate(-50%,-50%);",
                    "width:26px; height:26px; border-radius:50%; background:#0f172a; color:#fff;",
                    "border:2px solid #fff; display:flex; align-items:center; justify-content:center;",
                    "font-size:12px; font-weight:700; box-shadow:0 2px 6px rgba(0,0,0,0.35);"
                  ),
                  "\u2194"
                )
              ),
              tags$span(
                id = ns("curtain_badge_a"),
                style = "position:absolute; top:10px; left:12px; z-index:5; background:rgba(15,23,42,0.8); color:#fff; padding:3px 9px; border-radius:999px; font-size:0.75rem; font-weight:600; pointer-events:none;",
                "A"
              ),
              tags$span(
                id = ns("curtain_badge_b"),
                style = "position:absolute; top:10px; right:12px; z-index:5; background:rgba(15,23,42,0.8); color:#fff; padding:3px 9px; border-radius:999px; font-size:0.75rem; font-weight:600; pointer-events:none;",
                "B"
              )
            ),
            tags$script(HTML(paste0(
              sprintf("
              (function() {
                var stageId = '%s';
                var wrapId = '%s';
                var handleId = '%s';
                var sliderId = '%s';
                var axisId = '%s';
                var plotAId = '%s';
                var plotBId = '%s';",
                ns("curtain_stage"), ns("curtain_plot_b_wrap"), ns("curtain_handle"),
                ns("curtain_split_pct"), ns("curtain_axis"),
                ns("curtain_plot_a"), ns("curtain_plot_b")
              ),
              "
                var pct = 50;
                var dragging = false;
                var syncingZoom = false;

                function bindZoomSync(srcId, dstId) {
                  var src = document.getElementById(srcId);
                  if (!src || typeof src.on !== 'function' || !src._fullLayout) return;
                  if (src._bk66BoundLayout === src._fullLayout) return;
                  src._bk66BoundLayout = src._fullLayout;
                  src.on('plotly_relayout', function(ev) {
                    if (syncingZoom || !ev || !window.Plotly) return;
                    var dst = document.getElementById(dstId);
                    if (!dst || !dst.layout) return;
                    var upd = {};
                    var keys = ['xaxis.range[0]', 'xaxis.range[1]', 'yaxis.range[0]', 'yaxis.range[1]',
                                'xaxis.autorange', 'yaxis.autorange', 'xaxis.range', 'yaxis.range'];
                    var has = false;
                    for (var i = 0; i < keys.length; i++) {
                      var k = keys[i];
                      if (Object.prototype.hasOwnProperty.call(ev, k)) {
                        upd[k] = ev[k];
                        has = true;
                      }
                    }
                    if (!has) return;
                    syncingZoom = true;
                    Promise.resolve(Plotly.relayout(dst, upd)).then(
                      function() { syncingZoom = false; },
                      function() { syncingZoom = false; }
                    );
                  });
                }

                function ensureZoomSync() {
                  bindZoomSync(plotAId, plotBId);
                  bindZoomSync(plotBId, plotAId);
                  var pa = document.getElementById(plotAId);
                  var pb = document.getElementById(plotBId);
                  return Boolean(pa && pa._bk66BoundLayout && pb && pb._bk66BoundLayout);
                }

                function scheduleZoomSync() {
                  ensureZoomSync();
                  var tries = 0;
                  var timer = setInterval(function() {
                    tries++;
                    ensureZoomSync();
                    if (tries >= 30) {
                      clearInterval(timer);
                    }
                  }, 200);
                }

                function getAxis() {
                  var el = document.getElementById(axisId);
                  return (el && el.value === 'y') ? 'y' : 'x';
                }

                function applyWipe(p) {
                  pct = Math.max(0, Math.min(100, Number(p)));
                  var wrap = document.getElementById(wrapId);
                  var handle = document.getElementById(handleId);
                  if (!wrap || !handle) return;
                  var ax = getAxis();
                  if (ax === 'x') {
                    wrap.style.clipPath = 'inset(0 0 0 ' + pct + '%)';
                    handle.style.left = pct + '%';
                    handle.style.top = '0';
                    handle.style.bottom = '0';
                    handle.style.right = 'auto';
                    handle.style.width = '4px';
                    handle.style.height = 'auto';
                    handle.style.marginLeft = '-2px';
                    handle.style.marginTop = '0';
                    handle.style.cursor = 'ew-resize';
                  } else {
                    wrap.style.clipPath = 'inset(' + pct + '% 0 0 0)';
                    handle.style.top = pct + '%';
                    handle.style.left = '0';
                    handle.style.right = '0';
                    handle.style.bottom = 'auto';
                    handle.style.height = '4px';
                    handle.style.width = 'auto';
                    handle.style.marginTop = '-2px';
                    handle.style.marginLeft = '0';
                    handle.style.cursor = 'ns-resize';
                  }
                }

                function syncSlider(p) {
                  if (window.jQuery && jQuery('#' + sliderId).data('ionRangeSlider')) {
                    jQuery('#' + sliderId).data('ionRangeSlider').update({ from: Math.round(p) });
                  }
                  if (window.Shiny) {
                    Shiny.setInputValue(sliderId, Math.round(p));
                  }
                }

                function initCurtain() {
                  var stage = document.getElementById(stageId);
                  var handle = document.getElementById(handleId);
                  if (!stage || !handle || handle.dataset.bk66Bound) return;
                  handle.dataset.bk66Bound = '1';

                  handle.addEventListener('pointerdown', function(e) {
                    dragging = true;
                    e.preventDefault();
                    if (handle.setPointerCapture) handle.setPointerCapture(e.pointerId);
                  });

                  window.addEventListener('pointermove', function(e) {
                    if (!dragging) return;
                    var rect = stage.getBoundingClientRect();
                    if (!rect.width || !rect.height) return;
                    var ax = getAxis();
                    var p = ax === 'x'
                      ? ((e.clientX - rect.left) / rect.width) * 100
                      : ((e.clientY - rect.top) / rect.height) * 100;
                    requestAnimationFrame(function() { applyWipe(p); });
                  });

                  window.addEventListener('pointerup', function() {
                    if (!dragging) return;
                    dragging = false;
                    syncSlider(pct);
                  });

                  if (window.jQuery) {
                    jQuery(document).on('change', '#' + sliderId, function() {
                      if (!dragging) applyWipe(this.value);
                    });
                    jQuery(document).on('change', '#' + axisId, function() {
                      applyWipe(pct);
                    });
                  }
                  applyWipe(pct);
                  scheduleZoomSync();
                }

                if (document.readyState === 'loading') {
                  document.addEventListener('DOMContentLoaded', initCurtain);
                } else {
                  initCurtain();
                }
                var stageEl = document.getElementById(stageId);
                if (stageEl && !stageEl._bk66StageZoomHooked) {
                  stageEl._bk66StageZoomHooked = true;
                  stageEl.addEventListener('pointerenter', ensureZoomSync, { passive: true });
                  stageEl.addEventListener('pointerdown', ensureZoomSync, { passive: true });
                  stageEl.addEventListener('wheel', ensureZoomSync, { passive: true });
                }
                if (window.jQuery) {
                  window.jQuery(document).off('shiny:value.bk66').on('shiny:value.bk66', function(e) {
                    if (e && e.target && (e.target.id === plotAId || e.target.id === plotBId)) {
                      scheduleZoomSync();
                    }
                  });
                }
                document.addEventListener('shiny:value', function(e) {
                  if (e && e.target && (e.target.id === plotAId || e.target.id === plotBId)) {
                    scheduleZoomSync();
                  }
                });
                document.addEventListener('shown.bs.tab', function() {
                  setTimeout(function() {
                    initCurtain();
                    applyWipe(pct);
                    scheduleZoomSync();
                    if (window.Plotly) {
                      var pa = document.getElementById(plotAId);
                      var pb = document.getElementById(plotBId);
                      if (pa && pa.data) Plotly.Plots.resize(pa);
                      if (pb && pb.data) Plotly.Plots.resize(pb);
                    }
                  }, 60);
                });
              })();
            ")))
          )
        )
      ),
      nav_panel(
        i18n$t("Dual-Scale & Niche Hulls"),
        div(
          class = "d-flex flex-wrap gap-2 align-items-end mb-2",
          textInput(ns("dual_signal_a"), "Signal A", value = "nCount_RNA", width = "180px"),
          textInput(ns("dual_signal_b"), "Signal B", value = "nFeature_RNA", width = "180px"),
          textInput(ns("dual_niche_col"), "Niche col", value = "", width = "180px")
        ),
        plotOutput(ns("spatial_dual_scale_plot"), height = "500px")
      ),
      nav_panel(
        i18n$t("Voronoi, Hexbin & Multi-Grid"),
        div(
          class = "d-flex flex-wrap gap-2 align-items-end mb-2",
          selectInput(ns("ext_view_mode"), i18n$t("Vue"),
                      choices = c("Voronoi" = "voronoi", "Hexbin" = "hexbin",
                                  "Multi-Grid" = "multigrid", "Composite Score" = "composite"),
                      width = "180px"),
          textInput(ns("ext_fill_col"), i18n$t("Colonne / variable"), value = "", width = "180px"),
          numericInput(ns("ext_bins"), i18n$t("Bins (Hexbin)"), value = 30L, min = 5L, max = 100L, width = "130px")
        ),
        plotOutput(ns("spatial_ext_view_plot"), height = "500px")
      ),
      nav_panel(
        i18n$t("Densité, ROI & QC FOV"),
        div(
          class = "d-flex flex-wrap gap-2 align-items-end mb-2",
          selectInput(
            ns("stier_sp_mode"),
            i18n$t("Mode d'affichage"),
            choices = c(
              "Auto-Density" = "auto_density",
              "ROI Infiltration" = "concentric_roi",
              "Obs-Set Treemap" = "treemap",
              "FOV Outlier Strip" = "fov_outlier"
            ),
            width = "220px"
          ),
          numericInput(ns("stier_sp_threshold"), i18n$t("Seuil Points ↔ Densité"), value = 5000L, min = 50L, max = 200000L, width = "170px"),
          numericInput(ns("stier_sp_zthresh"), i18n$t("Seuil z-score robuste"), value = 2.5, min = 0.5, max = 8.0, step = 0.5, width = "160px")
        ),
        plotOutput(ns("spatial_stier_core_plot"), height = "500px")
      ),
      nav_panel(
        i18n$t("Frontières & Histogramme"),
        layout_columns(
          col_widths = c(6, 6),
          fill = FALSE,
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("Frontières cellule & noyau")),
            card_body(
              fillable = FALSE,
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                selectInput(
                  ns("sp_ext_boundary_mode"),
                  i18n$t("Mode de rendu"),
                  choices = stats::setNames(
                    c("both", "filled", "outlined"),
                    c(.tr_plain("Rempli + contour"),
                      .tr_plain("Rempli uniquement"),
                      .tr_plain("Contour uniquement"))
                  ),
                  selected = "both",
                  width = "190px"
                ),
                numericInput(
                  ns("sp_ext_cell_radius"),
                  i18n$t("Rayon cellule"),
                  value = 1.0, min = 0.05, max = 500, step = 0.5,
                  width = "130px"
                ),
                numericInput(
                  ns("sp_ext_nucleus_ratio"),
                  i18n$t("Ratio noyau"),
                  value = 0.45, min = 0.1, max = 0.9, step = 0.05,
                  width = "120px"
                )
              ),
              plotOutput(ns("sp_ext_boundaries_plot"), height = "380px")
            )
          ),
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("Histogramme d'intensité")),
            card_body(
              fillable = FALSE,
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                selectInput(
                  ns("sp_ext_hist_scale"),
                  i18n$t("Échelle X"),
                  choices = stats::setNames(
                    c("linear", "log10"),
                    c(.tr_plain("Linéaire"), "log10")
                  ),
                  selected = "linear",
                  width = "130px"
                ),
                numericInput(
                  ns("sp_ext_hist_bins"),
                  i18n$t("Nombre de classes"),
                  value = 40L, min = 5L, max = 200L, step = 5L,
                  width = "140px"
                ),
                numericInput(
                  ns("sp_ext_hist_wlow"),
                  i18n$t("Seuil bas"),
                  value = NULL,
                  width = "110px"
                ),
                numericInput(
                  ns("sp_ext_hist_whigh"),
                  i18n$t("Seuil haut"),
                  value = NULL,
                  width = "110px"
                )
              ),
              plotOutput(ns("sp_ext_intensity_hist_plot"), height = "380px")
            )
          )
        ),
        layout_columns(
          col_widths = c(6, 6),
          fill = FALSE,
          class = "mt-3",
          card(
            fill = FALSE,
            card_header(i18n$t("Ensembles booléens (obsSets)")),
            card_body(
              fillable = FALSE,
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                selectInput(
                  ns("sp_ext_bool_op"),
                  i18n$t("Opérateur booléen"),
                  choices = c("AND" = "AND", "OR" = "OR", "NOT" = "NOT"),
                  selected = "AND",
                  width = "150px"
                ),
                textInput(
                  ns("sp_ext_bool_set_a"),
                  i18n$t("Ensemble A (IDs ou vide)"),
                  value = "",
                  placeholder = .tr_plain("id1, id2, ..."),
                  width = "200px"
                ),
                textInput(
                  ns("sp_ext_bool_set_b"),
                  i18n$t("Ensemble B (IDs ou vide)"),
                  value = "",
                  placeholder = .tr_plain("id2, id3, ..."),
                  width = "200px"
                )
              ),
              verbatimTextOutput(ns("sp_ext_obsset_summary"), placeholder = TRUE)
            )
          ),
          card(
            fill = FALSE,
            card_header(i18n$t("Signet de vue (URL-safe)")),
            card_body(
              fillable = FALSE,
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                actionButton(
                  ns("sp_ext_btn_bookmark_encode"),
                  i18n$t("Encoder la vue actuelle"),
                  class = "btn-sm btn-outline-primary"
                ),
                actionButton(
                  ns("sp_ext_btn_bookmark_decode"),
                  i18n$t("Décoder le signet"),
                  class = "btn-sm btn-outline-secondary"
                )
              ),
              textInput(
                ns("sp_ext_bookmark_input"),
                i18n$t("Chaîne de signet URL-safe"),
                value = "",
                placeholder = .tr_plain("j1. ... ou k1. ..."),
                width = "100%"
              ),
              verbatimTextOutput(ns("sp_ext_bookmark_output"), placeholder = TRUE)
            )
          )
        ),
        layout_columns(
          col_widths = c(6, 6),
          fill = FALSE,
          class = "mt-3",
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("Carte en camemberts de déconvolution (AM-SP-07)")),
            card_body(
              fillable = FALSE,
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                numericInput(
                  ns("sp_ext_pie_max_spots"),
                  i18n$t("Spots max. affichés"),
                  value = 400L, min = 20L, max = 2000L, step = 50L,
                  width = "160px"
                )
              ),
              plotOutput(ns("sp_ext_deconv_pies_plot"), height = "380px")
            )
          ),
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("QC qualité transcrits (QV) & sondes blanches (AM-SP-11)")),
            card_body(
              fillable = FALSE,
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                fileInput(
                  ns("sp_ext_qv_file"),
                  i18n$t("Transcrits CSV/TSV (qv, feature_name)"),
                  accept = c(".csv", ".tsv", ".txt"),
                  width = "260px"
                ),
                numericInput(
                  ns("sp_ext_qv_thresh"),
                  i18n$t("Seuil QV min."),
                  value = 20, min = 0, max = 100, step = 1,
                  width = "120px"
                ),
                textInput(
                  ns("sp_ext_qv_blank_pat"),
                  i18n$t("Motif regex sondes blanches"),
                  value = "(?i)^(NegControl|Blank|BLANK_|Unassigned|DEPRECATED)",
                  width = "280px"
                )
              ),
              plotOutput(ns("sp_ext_qv_qc_plot"), height = "320px"),
              verbatimTextOutput(ns("sp_ext_qv_qc_summary"), placeholder = TRUE)
            )
          )
        )
      ),
      nav_panel(
        i18n$t("Calques, Coordonnées & ROI"),
        layout_columns(
          col_widths = c(6, 6),
          fill = FALSE,
          card(
            fill = FALSE,
            card_header(i18n$t("Coordination & Disposition")),
            card_body(
              fillable = FALSE,
              checkboxGroupInput(
                ns("sp_w1b_link_keys"),
                i18n$t("Clés synchronisées"),
                choices = c("zoom" = "zoom", "gene" = "gene", "selection" = "selection", "layer" = "layer"),
                selected = c("zoom", "gene", "selection", "layer"),
                inline = TRUE
              ),
              verbatimTextOutput(ns("sp_w1b_coordspace_out"), placeholder = TRUE),
              tags$hr(class = "my-2"),
              radioButtons(
                ns("sp_w1b_trimode"),
                i18n$t("Disposition tri-mode"),
                choices = c("mixed" = "mixed", "spatial" = "spatial", "embedding" = "embedding"),
                selected = "mixed",
                inline = TRUE
              ),
              verbatimTextOutput(ns("sp_w1b_trimode_out"), placeholder = TRUE)
            )
          ),
          card(
            fill = FALSE,
            card_header(i18n$t("Coordonnées & Pile de couches")),
            card_body(
              fillable = FALSE,
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                selectInput(
                  ns("sp_w1b_coordsys"),
                  i18n$t("Système affine"),
                  choices = c("raw" = "raw", "um_scaled" = "um_scaled", "rotated_90" = "rotated_90"),
                  selected = "raw",
                  width = "180px"
                ),
                numericInput(
                  ns("sp_w1b_scale"),
                  i18n$t("Facteur d'échelle"),
                  value = 1.0, min = 0.01, max = 1000, step = 0.1,
                  width = "140px"
                )
              ),
              verbatimTextOutput(ns("sp_w1b_coordsys_out"), placeholder = TRUE),
              tags$hr(class = "my-2"),
              div(
                class = "d-flex flex-wrap gap-2 align-items-end mb-2",
                selectInput(
                  ns("sp_w1b_layer_name"),
                  i18n$t("Couche active"),
                  choices = c("images" = "images", "labels" = "labels", "points" = "points", "shapes" = "shapes"),
                  selected = "points",
                  width = "150px"
                ),
                checkboxInput(ns("sp_w1b_layer_vis"), i18n$t("Visible"), value = TRUE),
                sliderInput(ns("sp_w1b_layer_opacity"), i18n$t("Opacité couche"), min = 0, max = 1, value = 1.0, step = 0.05, width = "180px")
              ),
              verbatimTextOutput(ns("sp_w1b_layer_out"), placeholder = TRUE)
            )
          )
        ),
        card(
          full_screen = TRUE,
          fill = FALSE,
          class = "mt-3",
          card_header(
            div(
              class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
              span(i18n$t("Enveloppes convexes ROI par groupe")),
              div(
                class = "d-flex gap-2",
                downloadButton(ns("sp_w1b_dl_geojson"), i18n$t("Exporter GeoJSON"), class = "btn-sm btn-outline-success"),
                downloadButton(ns("sp_w1b_dl_svg"), i18n$t("Exporter SVG"), class = "btn-sm btn-outline-primary")
              )
            )
          ),
          card_body(
            fillable = FALSE,
            div(
              class = "d-flex flex-wrap gap-2 align-items-end mb-2",
              fileInput(
                ns("sp_w1b_upload_geojson"),
                i18n$t("Importer régions GeoJSON"),
                accept = c(".geojson", ".json"),
                width = "270px"
              ),
              actionButton(
                ns("sp_w1b_apply_geojson_roi"),
                i18n$t("Appliquer régions GeoJSON à la sélection"),
                class = "btn-sm btn-outline-warning mb-3"
              )
            ),
            verbatimTextOutput(ns("sp_w1b_geojson_status"), placeholder = TRUE),
            plotOutput(ns("sp_w1b_roi_hull_plot"), height = "420px")
          )
        )
      ),
      nav_panel(
        i18n$t("Feature Space 2D/3D ↔ Tissu"),
        div(
          class = "d-flex flex-wrap gap-2 align-items-end mb-2",
          selectizeInput(ns("sp_fs_x"), i18n$t("Axe X (Feature)"), choices = NULL, width = "200px"),
          selectizeInput(ns("sp_fs_y"), i18n$t("Axe Y (Feature)"), choices = NULL, width = "200px"),
          selectizeInput(ns("sp_fs_z"), i18n$t("Axe Z (optionnel — 3D)"), choices = NULL, width = "210px"),
          conditionalPanel(
            condition = sprintf("input['%s'] && input['%s'] != 'none'", ns("sp_fs_z"), ns("sp_fs_z")),
            actionButton(ns("btn_sp_fs_apply_3d"), i18n$t("Appliquer filtre boîte 3D"),
                         class = "btn-sm btn-outline-primary mb-3")
          )
        ),
        conditionalPanel(
          condition = sprintf("input['%s'] && input['%s'] != 'none'", ns("sp_fs_z"), ns("sp_fs_z")),
          uiOutput(ns("sp_fs_3d_sliders_ui"))
        ),
        layout_columns(
          col_widths = c(6, 6),
          fill = FALSE,
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("Carte spatiale liee")),
            card_body(fillable = FALSE, plotly::plotlyOutput(ns("sp_fs_tissue_plot"), height = "62vh"))
          ),
          card(
            full_screen = TRUE,
            fill = FALSE,
            card_header(i18n$t("Feature Space lié (2D/3D)")),
            card_body(fillable = FALSE, plotly::plotlyOutput(ns("sp_fs_plot"), height = "62vh"))
          )
        )
      )
    )
}

mod_spatial_viz_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Session-scoped scalar translation (plain strings, never HTML spans).
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # ── PK-4bis (pilier 5) : palettes de packs dans le sélecteur Spatial ─────
    # La fonction UI ne porte que les 5 presets (elle n'a pas accès au
    # registre de session) ; ce bloc une-fois au montage ajoute les palettes
    # de packs (« <pack_id>::<palette> », résolues côté resolvers —
    # spatial_color_ramp_hex / bulk_role_colors / cluster_palette). Même
    # pattern que mod_bulk_filter.R (PK-4). isolate() OBLIGATOIRE sur tout le
    # bloc : .tr lit global_data$i18n SANS isolate interne ici (le fix
    # a7a94ba n'a isolé que le .tr de mod_bulk_filter) — un appel .tr au
    # montage, hors consommateur réactif, aborterait et tuerait le montage
    # des modules suivants (même classe que le bug mesuré live 2026-11-10).
    .sp_pal_choices <- function(tr_fn) {
      pks <- shiny::isolate(global_data$packs %||% list())
      base_ch <- if (exists("ts_palette_choices", mode = "function")) {
        ts_palette_choices(tr = tr_fn)
      } else {
        stats::setNames(
          c("default", "okabeito", "viridis", "set2", "manual"),
          c(tr_fn("Défaut"), tr_fn("Okabe-Ito (daltonien)"),
            "Viridis", "Set2", tr_fn("Manuel")))
      }
      pk_ch <- if (exists("packs_palette_choices", mode = "function")) {
        pk <- packs_palette_choices(pks)
        if (length(pk) > 0L) stats::setNames(names(pk), unname(pk)) else character(0)
      } else character(0)
      c(base_ch, pk_ch)
    }
    shiny::isolate({
      updateSelectInput(session, "color_palette",
        choices = .sp_pal_choices(.tr))
    })

    # --------------------------------------------------------------------------
    # DSTV-2 B1 (2026-10-31) — SONDE DE VOCABULAIRE du module Spatial
    #
    # Le domaine légal des entrées de visualisation, publié côté module dans le
    # mécanisme vocab du drive (TS_DRIVE_VOCABULARY_KEYS$spatial, projeté par
    # ts_drive_project_vocabulary — keep-set fermé, choix verbatim D1). MÊME
    # closure pour les deux consommateurs (mod_bulk_pathways.R:296-321, le
    # précédent Slice 3) : le bloc `vocabulary` du fil (fusion snapshot,
    # drive_watcher) et la résolution d'index de l'applicateur — la rev
    # épinglée par l'agent et les choix résolus au battement d'application ne
    # peuvent pas diverger.
    #
    # Ce module n'a AUCUN bouton bound (TS_DRIVE_BUTTONS) : la voie registry
    # (`ts_drive_publish_token(..., vocab =)`) lui est fermée
    # (drive_watcher.R:2340-2342 refuse tout id hors boutons). La publication
    # passe donc par la voie §8.4 — les scalaires publiés sur global_data,
    # lus défensivement par le drive (le pattern DSTV-1b des packagers, nommé
    # réutilisable pour ce cas par la re-mesure §2) :
    #   global_data$ts_drive_vocabulary$spatial <- drive_vocabulary
    #
    # Lectures réactives (spatial_obj$sketch, shared_rv$deconv_props) sous
    # isolate() : la sonde est appelée depuis le batteur du poller et doit
    # suivre la règle des sondes d'état (jamais inscrire ses données dans le
    # jeu de dépendances du poller). Défauts honnêtes : liste vide = « pas de
    # données chargées » (même convention que `traits`, mod_bulk_wgcna).
    #
    # `color_by` est STATIQUE — exactement les choices de l'UI
    # (:22-30, les VALUES, jamais les libellés i18n, C13) — publié pour
    # DÉCLARATION : l'agent lit les valeurs légales sur le fil.
    #
    # `vocab_rev` : compteur MONOTONE posé par empreinte (le précédent
    # pathways) — la sonde est la seule scriptrice, aucun observateur
    # existant n'est touché, l'UI humaine ne change pas.
    drive_vocab_state <- new.env(parent = emptyenv())
    drive_vocab_state$rev <- 0L
    drive_vocab_state$fp  <- NULL
    drive_vocabulary <- function() {
      color_by_vals <- c("qc", "cluster", "deconv", "niche", "gene")
      genes <- tryCatch(
        shiny::isolate({
          g <- rownames(global_data$spatial_obj$sketch)
          if (is.character(g)) g else character(0)
        }),
        error = function(e) character(0))
      cts <- tryCatch(
        shiny::isolate({
          c <- setdiff(colnames(shared_rv$deconv_props), "id")
          if (is.character(c)) c else character(0)
        }),
        error = function(e) character(0))
      fp <- paste(c(length(color_by_vals), color_by_vals,
                    length(genes), genes,
                    length(cts), cts), collapse = "\u0001")
      if (!identical(fp, drive_vocab_state$fp)) {
        drive_vocab_state$rev <- drive_vocab_state$rev + 1L
        drive_vocab_state$fp  <- fp
      }
      list(color_by = color_by_vals, gene = genes, deconv_celltype = cts,
           vocab_rev = drive_vocab_state$rev)
    }
    global_data$ts_drive_vocabulary <- shiny::isolate({
      slot <- global_data$ts_drive_vocabulary %||% list()
      slot$spatial <- drive_vocabulary
      slot
    })

    
    # i18n: push translated labels/choices for build-time-frozen inputs on
    # every language change (values NEVER change; selection is preserved).
    observeEvent(global_data$language, {
      updateSelectInput(session, "color_by",
        label = .tr("Colorer par"),
        choices = stats::setNames(
          c("qc", "cluster", "deconv", "niche", "gene"),
          c(.tr("Metrique QC"), .tr("Cluster spatial"),
            .tr("Type cellulaire (deconvolution)"), .tr("Niche spatiale"),
            .tr("Gene"))))
      updateSliderInput(session, "alpha_range",
        label = .tr("Plage d'opacite (min-max)"))
      updateCheckboxInput(session, "scale_alpha_by_expr",
        label = .tr("Opacite proportionnelle a l'expression (SpatialFeaturePlot)"))
      updateCheckboxInput(session, "show_cluster_labels",
        label = .tr("Afficher les labels de cluster sur la carte (vignette: DimPlot label=TRUE)"))
      updateSliderInput(session, "pt_radius", label = .tr("Taille des points"))
      updateSliderInput(session, "pt_opacity",
        label = .tr("Opacite des points (hors mode Gene)"))
      updateRadioButtons(
        session, "point_z_order_dir",
        label = .tr("Sens ordre Z"),
        choices = stats::setNames(
          c("asc", "desc"),
          c(.tr("Croissant (haut au-dessus)"), .tr("Décroissant (bas au-dessus)"))
        ),
        selected = shiny::isolate(input$point_z_order_dir) %||% "asc"
      )
      updateCheckboxInput(session, "show_scale_bar",
        label = .tr("Barre d'échelle dynamique"))
      updateNumericInput(session, "scale_bar_um_per_unit",
        label = .tr("Calibration (µm / unité coord.)"))
      updateSelectInput(
        session, "scale_bar_pos",
        label = .tr("Position barre d'échelle"),
        choices = stats::setNames(
          c("bottomright", "bottomleft", "topright", "topleft"),
          c(.tr("Bas droite"), .tr("Bas gauche"),
            .tr("Haut droite"), .tr("Haut gauche"))
        ),
        selected = shiny::isolate(input$scale_bar_pos) %||% "bottomright"
      )
      updateSelectInput(session, "color_palette",
        label = .tr("Jeu de couleurs"),
        choices = .sp_pal_choices(.tr))
      updateCheckboxInput(session, "fixed_scale",
        label = .tr("Échelle de couleur fixe (point fixe min/max)"))
      updateCheckboxInput(session, "clip_quantiles",
        label = .tr("Borner les couleurs (q1-q99)"))
      updateCheckboxInput(session, "show_histology",
        label = .tr("Afficher l'image histologique (fond de coupe)"))
      updateSelectInput(session, "histology_resolution",
        label = .tr("Résolution du fond"))
      updateSliderInput(session, "histology_opacity",
        label = .tr("Opacité de l'image"))
      updateCheckboxInput(session, "show_static_export_preview",
        label = .tr("Afficher l'aperçu PNG (a cote de la carte interactive)"))
      updateTextInput(session, "viz_save_label",
        placeholder = .tr("Nom de cette vue (ex: Cluster 3 vs stroma)"))
      updateCheckboxInput(session, "plotly_orient_fix",
        label = .tr("Corriger l'orientation dans la vue interactive Plotly"))
      updateActionButton(session, "btn_add_to_report",
        label = paste("\u2795", .tr("Ajouter cette vue au rapport")))
      updateSelectizeInput(session, "highlight_clusters",
        label = .tr("Isoler cluster(s)"),
        options = list(placeholder = .tr("Tous les clusters")))
      updateActionButton(session, "btn_clear_selection",
        label = .tr("Effacer la sélection lasso"))
      updateActionButton(session, "btn_isolate_roi",
        label = .tr("\U0001f50d Isoler cette s\u00e9lection (ROI)"))
      updateActionButton(session, "btn_clear_roi", label = .tr("Vider la ROI"))
    }, ignoreInit = TRUE)

    osd_cfg_rv <- reactiveVal(NULL)
    osd_err_rv <- reactiveVal(NULL)
    osd_state  <- new.env(parent = emptyenv())
    osd_state$val <- NULL

    osd_tile_url <- session$registerDataObj(
      name = "osd_tile",
      data = list(state = osd_state),
      filterFunc = function(data, req) {
        q <- shiny::parseQueryString(req$QUERY_STRING %||% "")
        val <- data$state$val
        if (is.null(val)) {
          return(shiny::httpResponse(
            status = 404L,
            content_type = "text/plain",
            content = "No OME-NGFF config loaded"
          ))
        }
        lvl <- suppressWarnings(as.integer(q$level %||% 0L))
        tx  <- suppressWarnings(as.integer(q$x %||% 0L))
        ty  <- suppressWarnings(as.integer(q$y %||% 0L))
        if (is.na(lvl)) lvl <- 0L
        if (is.na(tx))  tx  <- 0L
        if (is.na(ty))  ty  <- 0L
        raw_png <- ts_osd_render_tile_png(val$meta$path, val$config, level = lvl, x = tx, y = ty)
        shiny::httpResponse(status = 200L, content_type = "image/png", content = raw_png)
      }
    )

    observeEvent(input$btn_build_osd_config, {
      raw_dir <- trimws(as.character(input$ome_ngff_dir %||% "")[1L])
      if (!nzchar(raw_dir)) {
        osd_state$val <- NULL
        osd_cfg_rv(NULL)
        osd_err_rv(.tr("Veuillez indiquer un dossier OME-NGFF (.zarr)."))
        return()
      }
      resolved_dir <- if (exists("ts_resolve_data_path", mode = "function")) {
        tryCatch(ts_resolve_data_path(raw_dir), error = function(e) raw_dir)
      } else {
        raw_dir
      }
      tryCatch({
        meta <- read_ome_ngff_metadata(resolved_dir)
        base_w <- 4096L; base_h <- 4096L
        zarr_lvl0 <- file.path(meta$path, meta$levels$path[1L], ".zarray")
        if (file.exists(zarr_lvl0)) {
          za <- tryCatch(jsonlite::fromJSON(zarr_lvl0, simplifyVector = TRUE), error = function(e) NULL)
          if (!is.null(za$shape) && length(za$shape) >= 2L) {
            base_h <- as.integer(za$shape[length(za$shape) - 1L])
            base_w <- as.integer(za$shape[length(za$shape)])
          }
        }
        cfg <- build_openseadragon_tile_config(
          meta,
          tile_size = as.integer(input$ome_ngff_tile_size %||% 256L),
          base_width = base_w,
          base_height = base_h
        )
        val <- list(meta = meta, config = cfg)
        osd_state$val <- val
        osd_cfg_rv(val)
        osd_err_rv(NULL)
        session$sendCustomMessage("biomentat_osd_init", list(
          containerId = session$ns("osd_viewer"),
          tileEndpoint = osd_tile_url,
          width = cfg$width,
          height = cfg$height,
          tileSize = cfg$tileSize,
          minLevel = cfg$minLevel,
          maxLevel = cfg$maxLevel
        ))
      }, error = function(e) {
        osd_cfg_rv(NULL)
        osd_err_rv(conditionMessage(e))
      })
    })

    output$osd_config_ui <- renderUI({
      err <- osd_err_rv()
      if (!is.null(err) && nzchar(err)) {
        return(div(class = "small text-danger mt-1", err))
      }
      val <- osd_cfg_rv()
      if (is.null(val)) return(NULL)
      cfg <- val$config
      tagList(
        div(
          class = "small text-success mt-1",
          sprintf("%s · %d niveau(x) · %dpx", cfg$type, length(cfg$levels), cfg$tileSize)
        ),
        div(
          id = session$ns("osd_viewer"),
          class = "border rounded mt-2",
          style = "width:100%;height:360px;background:#111;"
        ),
        tags$details(
          class = "mt-2",
          tags$summary(class = "small text-muted", .tr("Configuration JSON OpenSeadragon")),
          tags$pre(
            class = "small bg-white border rounded p-1 mt-1",
            style = "max-height:140px;overflow:auto;font-size:0.72em;",
            jsonlite::toJSON(cfg, auto_unbox = TRUE, pretty = TRUE)
          )
        )
      )
    })
    
    # --------------------------------------------------------------------------
    # Helper pour extraire les résolutions disponibles
    # --------------------------------------------------------------------------
    
    # --------------------------------------------------------------------------
    # Mise à jour dynamique des choix de résolution
    # --------------------------------------------------------------------------
    observe({
      hist_data <- global_data$spatial_obj$histology
      req(hist_data)
      
      res_choices <- get_available_resolutions(hist_data)
      if (length(res_choices) == 0) {
        # Si aucune résolution trouvée, on garde les valeurs par défaut
        res_choices <- c("hires", "lowres")
      }
      
      # FIX (audit step 3.12) : hires en premier / par defaut -- confirme
      # fiable en test utilisateur (lowres apparaissait systematiquement
      # trop petit/decale, voir R/utils_spatial_io.R::extract_histology_image()
      # pour le diagnostic complet). lowres reste choisissable manuellement.
      if ("hires" %in% res_choices) {
        res_choices <- c("hires", setdiff(res_choices, "hires"))
      }
      
      # Créer des noms lisibles (première lettre en majuscule)
      names(res_choices) <- tools::toTitleCase(res_choices)
      
      updateSelectInput(
        session,
        "histology_resolution",
        choices = res_choices,
        selected = if (input$histology_resolution %in% res_choices) {
          input$histology_resolution
        } else {
          res_choices[1]
        }
      )
    })
    
    # --------------------------------------------------------------------------
    # Layout reactif "Carte spatiale" (feedback UI) : la carte Plotly recupere
    # toute la largeur quand l'apercu PNG (case a cocher, deplacee dans la
    # sidebar) est decoche, au lieu de garder une colonne vide a 5/12. La case
    # elle-meme ne fait plus partie de cette carte -- voir la sidebar.
    # --------------------------------------------------------------------------
    output$carte_spatiale_layout_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      show_png <- isTRUE(input$show_static_export_preview)
      plotly_card <- card(
        full_screen = TRUE,
        fill = FALSE,
        card_header(.tr("Carte interactive (Plotly)")),
        card_body(
          fillable = FALSE,
          class = "p-0",
          plotly::plotlyOutput(ns("spatial_preview_plot"), height = if (show_png) "72vh" else "80vh")
        )
      )
      if (!show_png) return(plotly_card)

      layout_columns(
        col_widths = c(7, 5),
        fill = FALSE,
        plotly_card,
        card(
          full_screen = TRUE,
          fill = FALSE,
          card_header(.tr("Aperçu dynamique — export PNG")),
          card_body(
            fillable = FALSE,
            div(
              class = "text-muted mb-2",
              style = "font-size: 0.8rem;",
              .tr("Même moteur que le bouton Export PNG. Le fond est temporairement masqué, sans crash, pendant un changement de résolution invalide.")
            ),
            plotOutput(ns("static_export_preview"), height = "calc(72vh - 65px)")
          )
        )
      )
    })

    # --------------------------------------------------------------------------
    # Statut de la normalisation du sketch
    # --------------------------------------------------------------------------
    output$sketch_norm_status_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      req(global_data$spatial_obj$sketch)
      norm_used <- tryCatch(
        Seurat::DefaultAssay(global_data$spatial_obj$sketch),
        error = function(e) NA
      )
      label <- if (identical(norm_used, "SCT")) "SCTransform" else "LogNormalize"
      div(
        class = "alert alert-light",
        style = "font-size:0.8rem;padding:2px 8px;",
        .t_fmt(.tr("Normalisation du sketch : {norm}"), norm = label)
      )
    })
    
    # --------------------------------------------------------------------------
    # Overlay histologique (nouvelle version multi-résolution)
    # --------------------------------------------------------------------------
    histology_overlay <- reactive({
      hist_data <- global_data$spatial_obj$histology
      if (is.null(hist_data)) return(NULL)
      
      requested_resolution <- input$histology_resolution %||% "hires"
      
      hist_img <- tryCatch(
        get_histology_raster(
          hist_data = hist_data,
          resolution = requested_resolution
        ),
        error = function(e) {
          warning(
            "Lecture du fond histologique echouee : ",
            conditionMessage(e),
            call. = FALSE
          )
          NULL
        }
      )
      
      if (
        is.null(hist_img) ||
        is.null(hist_img$raw_raster) ||
        is.null(hist_img$rgba) ||
        is.null(hist_img$dim) ||
        length(hist_img$dim) < 2L
      ) {
        return(NULL)
      }
      
      scale_factor <- hist_img$scale_factor %||% 1
      if (!is.finite(scale_factor) || scale_factor <= 0) scale_factor <- 1
      
      bounds <- list(
        x = c(0, hist_img$dim[2L] / scale_factor),
        y = c(0, hist_img$dim[1L] / scale_factor)
      )
      
      data_uri <- tryCatch({
        raw_png <- png::writePNG(hist_img$rgba)
        
        if (requireNamespace("base64enc", quietly = TRUE)) {
          uri <- base64enc::dataURI(raw_png, mime = "image/png")
        } else if (requireNamespace("jsonlite", quietly = TRUE)) {
          uri <- paste0(
            "data:image/png;base64,",
            jsonlite::base64_enc(raw_png)
          )
        } else {
          NULL
        }
        
        # Nettoyage des retours à la ligne pour Plotly
        if (!is.null(uri)) {
          uri <- gsub("[\r\n[:space:]]+", "", uri)
        }
        
        uri
      }, error = function(e) {
        warning(
          "Encodage data URI histologique echoue : ",
          conditionMessage(e),
          call. = FALSE
        )
        NULL
      })
      
      list(
        raster_obj = hist_img$raw_raster,
        rgba = hist_img$rgba,
        data_uri = data_uri,
        bounds = bounds,
        resolution = hist_img$resolution,
        scale_factor = scale_factor,
        diag = tryCatch(
          diagnose_histology_raster(hist_img$raw_raster),
          error = function(e) NULL
        )
      )
    })
    
    # --------------------------------------------------------------------------
    # Statut de l'histologie (UI)
    # --------------------------------------------------------------------------
    output$histology_status_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      req(global_data$spatial_obj)
      
      hist_data <- global_data$spatial_obj$histology
      if (is.null(hist_data)) {
        return(
          div(
            class = "alert alert-light",
            style = "font-size:0.8rem;padding:2px 6px;",
            .tr("Image histologique indisponible.")
          )
        )
      }
      
      ov <- histology_overlay()
      
      if (is.null(ov) || is.null(ov$raster_obj)) {
        return(
          div(
            class = "alert alert-warning",
            style = "font-size:0.8rem;padding:2px 6px;",
            .tr("Le fond histologique n'a pas pu etre prepare pour cette résolution.")
          )
        )
      }
      
      if (is.null(ov$data_uri)) {
        return(
          div(
            class = "alert alert-warning",
            style = "font-size:0.8rem;padding:2px 6px;",
            .tr("Fond disponible pour l'export PNG, mais échec de l'encodage Plotly.")
          )
        )
      }
      
      div(
        class = "text-muted",
        style = "font-size:0.8rem;padding:2px 6px;",
        sprintf(
          .tr("Fond histologique OK — %s — %d x %d px — %.0f Ko"),
          ov$resolution,
          dim(ov$raster_obj)[2L],
          dim(ov$raster_obj)[1L],
          nchar(ov$data_uri) / 1024
        )
      )
    })
    
    # --------------------------------------------------------------------------
    # Téléchargement du fond brut (PNG)
    # --------------------------------------------------------------------------
    output$dl_histology_raw <- downloadHandler(
      filename = function() {
        paste0(
          "fond_histologique_",
          input$histology_resolution %||% "hires",
          "_",
          Sys.Date(),
          ".png"
        )
      },
      content = function(file) {
        hist_data <- global_data$spatial_obj$histology
        
        hist_img <- get_histology_raster(
          hist_data = hist_data,
          resolution = input$histology_resolution %||% "hires"
        )
        
        validate(
          need(
            !is.null(hist_img) && !is.null(hist_img$rgba),
            .tr("Aucune image histologique disponible.")
          )
        )
        
        png::writePNG(hist_img$rgba, file)
      }
    )
    
    # --------------------------------------------------------------------------
    # Fonction de construction d'une image Plotly à partir de l'overlay
    # Renvoie un objet image unique (list) ou NULL
    # --------------------------------------------------------------------------
    # ========================================================================
    #  make_plotly_histology_image (remplacé)
    # ========================================================================
    
    # ========================================================================
    #  compute_spatial_ranges (remplacé)
    # ========================================================================
    
    # --------------------------------------------------------------------------
    # Correctif d'orientation SCOPE PLOTLY UNIQUEMENT (audit step 3.11)
    # --------------------------------------------------------------------------
    # Applies ONLY where called explicitly below (spatial_preview_plot,
    # combined_spatial_df -> combined_spatial_plot/roi_zoom_plot/
    # roi_context_plot). Does NOT touch plot_df() itself, so build_raster_plot()
    # (static_export_preview + dl_png) and $coords (BANKSY/Moran, read
    # directly from global_data$spatial_obj$coords, never from this module)
    # are unaffected -- see sidebar checkbox comment for the diagnosis that
    # led here.
    swap_for_plotly <- function(df) {
      if (!isTRUE(input$plotly_orient_fix)) return(df)
      tmp <- df$x
      df$x <- df$y
      df$y <- tmp
      df
    }
    
    histology_overlay_plotly <- reactive({
      ov <- histology_overlay()
      if (is.null(ov) || !isTRUE(input$plotly_orient_fix)) return(ov)
      b <- ov$bounds
      ov$bounds <- list(x = b$y, y = b$x)
      ov
    })
    
    
    
    # --------------------------------------------------------------------------
    # Safe histology helpers for static ggplot rendering
    # --------------------------------------------------------------------------
    
    
    #' Convert an RGBA image to a ggplot-compatible raster safely
    #'
    #' @param hist_ov Histology overlay returned by histology_overlay().
    #' @param max_pixels Maximum number of pixels accepted for static rendering.
    #' @return A raster object or NULL.
    
    #' Guarantee finite non-degenerate coordinate ranges for ggplot/Plotly
    #'
    #' @param x Numeric vector.
    #' @param fallback Numeric length-two fallback range.
    #' @return Numeric length-two range.
    
    # --------------------------------------------------------------------------
    # Fonction de diagnostic (déjà présente)
    # --------------------------------------------------------------------------
    
    # --------------------------------------------------------------------------
    # Mise à jour de la liste des gènes (fusionné dans observeEvent line ~2265)
    # --------------------------------------------------------------------------

    # --------------------------------------------------------------------------
    # Raccourci "genes spatialement variables (Moran's I)" -- alimente le
    # champ de recherche de gene ci-dessus a partir des resultats calcules
    # dans l'onglet "1. QC & Autocorrelation". Cache tant que Moran's I n'a
    # jamais ete lance pour l'echantillon actif (shared_rv$moran_results
    # est deja reinitialise au changement d'echantillon par mod_spatial.R).
    # --------------------------------------------------------------------------
    output$moran_quickpick_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      req(shared_rv$moran_results, nrow(shared_rv$moran_results) > 0)
      top <- shared_rv$moran_results[order(-shared_rv$moran_results$moran_i), ]
      top <- top[!is.na(top$gene), , drop = FALSE]
      choices <- stats::setNames(
        top$gene,
        sprintf("%s (I = %.2f)", top$gene, top$moran_i)
      )
      tagList(
        selectInput(
          ns("moran_gene_pick"),
          .tr("Raccourci : gène spatialement variable (indice de Moran)"),
          choices = c(stats::setNames("", .tr("\u2014 choisir parmi le top Moran's I \u2014")),
                     utils::head(choices, 100))
        ),
        div(class = "text-muted", style = "font-size:0.8rem; margin-top:-8px;",
            .tr("Classes par indice de Moran decroissant (calcule onglet 1)."))
      )
    })

    observeEvent(input$moran_gene_pick, {
      req(nzchar(input$moran_gene_pick), global_data$spatial_obj$sketch)
      g <- input$moran_gene_pick
      all_genes <- rownames(global_data$spatial_obj$sketch)
      if (!g %in% all_genes) {
        showNotification(.t_fmt(.tr("Gene '{g}' introuvable dans le sketch actuel."), g = g),
                         type = "warning", duration = 6)
        return()
      }
      # ROBUSTESSE (feedback biologiste : "certains genes ne sont pas
      # synchronises") : pour un selectizeInput server-side, appeler
      # updateSelectizeInput() avec seulement `selected=` ne garantit pas que
      # le client affiche correctement une valeur qu'il n'a encore JAMAIS vue
      # via une recherche ajax (limitation connue de selectize en mode
      # server=TRUE). Re-fournir le jeu de choix COMPLET avec `server=TRUE`
      # a chaque appel enregistre `g` de facon fiable tout en preservant la
      # recherche libre ensuite (meme liste qu'a l'initialisation).
      updateSelectizeInput(session, "gene", choices = all_genes, selected = g, server = TRUE)
      updateSelectInput(session, "color_by", selected = "gene")
    }, ignoreInit = TRUE)

    # ── BH-28 : Global Gene Scratchpad hooks (Spatial) ────────────────────────
    output$scratchpad_quickpick_ui <- renderUI({
      global_data$language
      pad <- global_data$gene_scratchpad
      req(pad, length(pad$genes) > 0L, global_data$spatial_obj$sketch)
      matched <- ts_scratchpad_intersect(pad, rownames(global_data$spatial_obj$sketch),
                                         case_insensitive = TRUE, limit = 100L)
      if (length(matched) == 0L) return(NULL)
      selectInput(
        ns("scratchpad_gene_pick"),
        .tr("🧬 Depuis le Panier transversal"),
        choices = c(stats::setNames("", sprintf(.tr("\u2014 %d gène(s) du Panier \u2014"), length(matched))),
                    stats::setNames(matched, matched))
      )
    })

    observeEvent(input$scratchpad_gene_pick, {
      req(nzchar(input$scratchpad_gene_pick), global_data$spatial_obj$sketch)
      g <- input$scratchpad_gene_pick
      all_genes <- rownames(global_data$spatial_obj$sketch)
      if (!g %in% all_genes) return()
      updateSelectizeInput(session, "gene", choices = all_genes, selected = g, server = TRUE)
      updateSelectInput(session, "color_by", selected = "gene")
    }, ignoreInit = TRUE)

    observeEvent(global_data$cart_project_req, {
      req_obj <- global_data$cart_project_req
      req(is.list(req_obj), identical(req_obj$target, "spatial_viz"), global_data$spatial_obj$sketch)
      all_genes <- rownames(global_data$spatial_obj$sketch)
      matched <- ts_scratchpad_intersect(req_obj$genes %||% character(0), all_genes,
                                         case_insensitive = TRUE, limit = 10L)
      if (length(matched) == 0L) {
        showNotification(.tr("Aucun gène du Panier trouvé dans cet objet Spatial."), type = "warning", duration = 4)
        return()
      }
      updateSelectizeInput(session, "gene", choices = all_genes, selected = matched[1L], server = TRUE)
      updateSelectInput(session, "color_by", selected = "gene")
      showNotification(sprintf(.tr("🧬 Gène '%s' projeté sur la carte Spatiale."), matched[1L]),
                       type = "message", duration = 3)
    }, ignoreInit = TRUE)

    observeEvent(input$send_gene_to_scratchpad, {
      g <- trimws(input$gene %||% "")
      if (!nzchar(g)) {
        showNotification(.tr("Sélectionnez d'abord un gène spatial."), type = "warning", duration = 3)
        return()
      }
      global_data$gene_scratchpad <- ts_scratchpad_add(
        global_data$gene_scratchpad, g, source = "spatial_viz"
      )
      showNotification(sprintf(.tr("🧬 '%s' ajouté au Panier transversal."), g),
                       type = "message", duration = 3)
    })

    # --------------------------------------------------------------------------
    # "Ajouter au rapport" -- sauvegarde la CONFIG de la vue actuelle (pas une
    # image) dans shared_rv$saved_viz_list, cacheable/restaurable par
    # mod_spatial.R comme tout le reste. Rendue par le rapport (onglet 7) via
    # build_saved_viz_df() (R/utils_spatial_report.R).
    # --------------------------------------------------------------------------
    observeEvent(input$btn_add_to_report, {
      label <- trimws(input$viz_save_label %||% "")
      if (!nzchar(label)) label <- sprintf("Vue %s", format(Sys.time(), "%H:%M:%S"))
      cfg <- list(
        color_by = input$color_by, qc_metric = input$qc_metric %||% "nCount",
        gene = input$gene, deconv_celltype = input$deconv_celltype,
        show_cluster_labels = isTRUE(input$show_cluster_labels), created_at = Sys.time()
      )
      current <- shared_rv$saved_viz_list %||% list()
      current[[label]] <- cfg
      shared_rv$saved_viz_list <- current
      showNotification(.t_fmt(.tr("Vue '{label}' ajoutee au rapport."), label = label),
                       type = "message", duration = 4)
      updateTextInput(session, "viz_save_label", value = "")
    })


    output$saved_viz_list_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      lst <- shared_rv$saved_viz_list %||% list()
      if (length(lst) == 0) {
        return(div(class = "text-muted", style = "font-size:0.8rem; margin-top:4px;",
                   .tr("Aucune vue sauvegardee pour cet échantillon.")))
      }
      tagList(
        tags$ul(
          style = "font-size:0.8rem; padding-left:0.2rem; margin-top:4px; list-style:none;",
          lapply(names(lst), function(nm) {
            tags$li(style = "display:flex; justify-content:space-between; align-items:center; gap:6px; padding:1px 0;",
                    tags$span(nm),
                    tags$a(href = "#", class = "text-danger", title = .tr("Supprimer cette vue"),
                           style = "text-decoration:none; font-weight:bold;",
                           onclick = sprintf(
                             "Shiny.setInputValue('%s', {name: '%s', ts: Date.now()}, {priority:'event'}); return false;",
                             ns("viz_delete_target"), .esc_js(nm)
                           ),
                           "\u2715"))
          })
        ),
        actionLink(ns("btn_clear_saved_viz"), .tr("Vider toutes les vues sauvegardees"), style = "font-size:0.8rem;")
      )
    })

    # (b) Un seul input partage (JS passe {name:}) -- pas d'observer
    # dynamique par vue, donc pas de fuite d'observers au fil des ajouts.
    observeEvent(input$viz_delete_target, {
      target <- input$viz_delete_target$name
      req(nzchar(target %||% ""))
      current <- shared_rv$saved_viz_list %||% list()
      current[[target]] <- NULL
      shared_rv$saved_viz_list <- current
    })

    observeEvent(input$btn_clear_saved_viz, {
      shared_rv$saved_viz_list <- list()
    })
    
    # ── Palette PARTAGEE app-wide (vague 6) : ce module reste le panneau de
    # controle central ; toute autre vue Spatial lit shared_rv$color_palette /
    # manual_gradient / manual_discrete au lieu de recalculer sa propre palette.
    observeEvent(list(input$color_palette, input$grad_low, input$grad_high), {
      shared_rv$color_palette <- input$color_palette %||% "default"
      shared_rv$manual_gradient <- list(low = input$grad_low %||% "#2166AC", mid = "white",
                                        high = input$grad_high %||% "#B2182B")
    }, ignoreInit = FALSE)
    
    .current_discrete_kind <- reactive({
      switch(input$color_by %||% "qc", "cluster" = "cluster", "niche" = "niche", "deconv" = "celltype", NULL)
    })
    
    output$manual_discrete_picker_ui <- renderUI({
      kind <- .current_discrete_kind()
      req(kind)
      levels <- switch(kind,
                       "cluster" = if (!is.null(shared_rv$cluster_labels)) shared_rv$cluster_labels else NULL,
                       "niche"   = if (!is.null(shared_rv$niche_labels)) shared_rv$niche_labels else NULL,
                       "celltype" = if (!is.null(shared_rv$deconv_props)) setdiff(colnames(shared_rv$deconv_props), "id") else NULL
      )
      req(levels)
      levels <- sort(unique(as.character(levels)))
      defaults <- spatial_discrete_colors(levels, shared_rv, kind = kind)
      dynamic_manual_color_picker_ui(ns, kind, levels,
                                     current_colors = (shared_rv$manual_discrete %||% list())[[kind]],
                                     defaults = defaults)
    })
    
    lapply(c("cluster", "niche", "celltype", "dataset"), function(kind) {
      observeEvent(input[[paste0("manual_discrete_", kind, "_change")]], {
        ev <- input[[paste0("manual_discrete_", kind, "_change")]]
        req(ev$level, ev$color)
        md <- shared_rv$manual_discrete %||% list()
        cur <- md[[kind]] %||% stats::setNames(character(0), character(0))
        cur[ev$level] <- ev$color
        md[[kind]] <- cur
        shared_rv$manual_discrete <- md
      }, ignoreInit = TRUE)
    })
    
    # --------------------------------------------------------------------------
    # UI du type cellulaire pour la déconvolution
    # --------------------------------------------------------------------------
    output$deconv_celltype_ui <- renderUI({
      req(shared_rv$deconv_props)
      cts <- setdiff(colnames(shared_rv$deconv_props), "id")
      selectInput(ns("deconv_celltype"), NULL, choices = cts)
    })
    
    # FIX (crash "cannot coerce type 'closure'..."): relancer la deconvolution
    # avec une AUTRE methode change les noms de colonnes (RCTD garde les noms
    # bruts "T_CD4+_1" ; TransferData() les fait passer par la convention
    # Seurat qui remplace "_" par "-", ex "T-CD4+-1") -- input$deconv_celltype
    # cote serveur peut rester bloque sur l'ancienne valeur le temps d'un
    # aller-retour navigateur. Force une selection valide des que les
    # colonnes disponibles changent.
    observeEvent(shared_rv$deconv_props, {
      cts <- setdiff(colnames(shared_rv$deconv_props), "id")
      if (length(cts) == 0) return()
      if (is.null(input$deconv_celltype) || !input$deconv_celltype %in% cts) {
        updateSelectInput(session, "deconv_celltype", choices = cts, selected = cts[1])
      }
    }, ignoreInit = TRUE)
    
    # --------------------------------------------------------------------------
    # Données à afficher (plot_df)
    # --------------------------------------------------------------------------
    plot_df <- reactive({
      req(global_data$spatial_obj$sketch, global_data$spatial_obj$coords)
      sk_ids <- colnames(global_data$spatial_obj$sketch)
      coords <- global_data$spatial_obj$coords
      df <- coords[match(sk_ids, coords$id), c("id", "x", "y")]
      
      df$value <- tryCatch(
        switch(input$color_by,
               "cluster" = {
                 req(shared_rv$cluster_labels)
                 as.character(shared_rv$cluster_labels[df$id])
               },
               #ajout niche labels
               "niche" = {
                 req(shared_rv$niche_labels)
                 as.character(shared_rv$niche_labels[df$id])
               },
               "deconv" = {
                 req(shared_rv$deconv_props, input$deconv_celltype)
                 req(input$deconv_celltype %in% colnames(shared_rv$deconv_props))
                 m <- match(df$id, shared_rv$deconv_props$id)
                 shared_rv$deconv_props[[input$deconv_celltype]][m]
               },
               "qc" = {
                 req(shared_rv$qc_metrics)
                 m <- match(df$id, shared_rv$qc_metrics$id)
                 shared_rv$qc_metrics[[input$qc_metric]][m]
               },
               "gene" = {
                 req(input$gene)
                 sk <- global_data$spatial_obj$sketch
                 if (!"data" %in% SeuratObject::Layers(sk)) {
                   sk <- Seurat::NormalizeData(sk, verbose = FALSE)
                 }
                 as.numeric(SeuratObject::LayerData(sk, layer = "data")[input$gene, df$id])
               }
        ),
        error = function(e) {
          if (inherits(e, "shiny.silent.error")) stop(e)
          rep(NA_real_, nrow(df))
        }
      )
      
      df[stats::complete.cases(df[, c("x", "y")]), ]
    })

    # ── A-SP-06: dynamic Z-order column choices & deterministic row ordering ──
    observe({
      global_data$language
      ch_vals <- c("none", "value")
      ch_labs <- c(.tr("Aucun (ordre brut)"), .tr("Valeur affichée"))
      if (!is.null(shared_rv$qc_metrics) && is.data.frame(shared_rv$qc_metrics)) {
        qcols <- setdiff(colnames(shared_rv$qc_metrics), "id")
        if (length(qcols) > 0L) {
          ch_vals <- c(ch_vals, paste0("qc:", qcols))
          ch_labs <- c(ch_labs, paste0("QC: ", qcols))
        }
      }
      if (!is.null(shared_rv$cluster_labels)) {
        ch_vals <- c(ch_vals, "cluster")
        ch_labs <- c(ch_labs, .tr("Cluster spatial"))
      }
      if (!is.null(shared_rv$niche_labels)) {
        ch_vals <- c(ch_vals, "niche")
        ch_labs <- c(ch_labs, .tr("Niche spatiale"))
      }
      if (!is.null(shared_rv$deconv_props) && is.data.frame(shared_rv$deconv_props)) {
        dcols <- setdiff(colnames(shared_rv$deconv_props), "id")
        if (length(dcols) > 0L) {
          ch_vals <- c(ch_vals, paste0("deconv:", dcols))
          ch_labs <- c(ch_labs, paste0("Deconv: ", dcols))
        }
      }
      cur <- shiny::isolate(input$point_z_order_col) %||% "none"
      sel <- if (cur %in% ch_vals) cur else "none"
      updateSelectInput(
        session, "point_z_order_col",
        label = .tr("Ordre Z des points (colonne)"),
        choices = stats::setNames(ch_vals, ch_labs),
        selected = sel
      )
    })

    .apply_point_z_order <- function(df) {
      z_key <- input$point_z_order_col %||% "none"
      if (identical(z_key, "none") || !nzchar(z_key) ||
          !exists("ts_spatial_order_points", mode = "function") ||
          nrow(df) <= 1L) {
        return(df)
      }
      z_dir <- if (identical(input$point_z_order_dir, "desc")) "desc" else "asc"
      if (identical(z_key, "value") && "value" %in% colnames(df)) {
        return(ts_spatial_order_points(df, z_col = "value", direction = z_dir))
      }
      z_vec <- NULL
      if (startsWith(z_key, "qc:") && !is.null(shared_rv$qc_metrics)) {
        qc_col <- sub("^qc:", "", z_key)
        if (qc_col %in% colnames(shared_rv$qc_metrics)) {
          z_vec <- shared_rv$qc_metrics[[qc_col]][match(df$id, shared_rv$qc_metrics$id)]
        }
      } else if (identical(z_key, "cluster") && !is.null(shared_rv$cluster_labels)) {
        z_vec <- as.character(shared_rv$cluster_labels[df$id])
      } else if (identical(z_key, "niche") && !is.null(shared_rv$niche_labels)) {
        z_vec <- as.character(shared_rv$niche_labels[df$id])
      } else if (startsWith(z_key, "deconv:") && !is.null(shared_rv$deconv_props)) {
        dc_col <- sub("^deconv:", "", z_key)
        if (dc_col %in% colnames(shared_rv$deconv_props)) {
          z_vec <- shared_rv$deconv_props[[dc_col]][match(df$id, shared_rv$deconv_props$id)]
        }
      }
      if (is.null(z_vec) || length(z_vec) != nrow(df)) return(df)
      df$.ts_z_tmp <- z_vec
      df <- ts_spatial_order_points(df, z_col = ".ts_z_tmp", direction = z_dir)
      df$.ts_z_tmp <- NULL
      df
    }

    # ── A-SP-16: active transform-aware scale bar helper ──────────────────────
    .active_scale_bar_spec <- function(x_range, y_range, transform = NULL) {
      if (!isTRUE(input$show_scale_bar) ||
          !exists("ts_spatial_scale_bar_spec", mode = "function")) {
        return(NULL)
      }
      um_per_u <- suppressWarnings(as.numeric(input$scale_bar_um_per_unit %||% 1.0)[1L])
      if (!is.finite(um_per_u) || um_per_u <= 0) um_per_u <- 1.0
      pos_sb <- input$scale_bar_pos %||% "bottomright"
      if (!(pos_sb %in% c("bottomright", "bottomleft", "topright", "topleft"))) {
        pos_sb <- "bottomright"
      }
      tryCatch(
        ts_spatial_scale_bar_spec(
          x_range = x_range,
          y_range = y_range,
          units_per_coord = um_per_u,
          unit = "um",
          transform = transform,
          position = pos_sb
        ),
        error = function(e) NULL
      )
    }
    
    # --------------------------------------------------------------------------
    # Échelle d'opacité pour l'expression génique
    # --------------------------------------------------------------------------
    
    # --------------------------------------------------------------------------
    # Tri des labels de clusters
    # --------------------------------------------------------------------------
    
    # Couleur discrete partagee cluster/niche/generique. "default" renvoie
    # NULL depuis sc_discrete_colors() (R/palettes.R) -> repli Dark 3
    # inchange si l'utilisateur ne touche pas au selecteur.
    # (La 1ere definition morte de discrete_palette_colors() a ete supprimee :
    # la seconde, ci-dessous, ecrasait deja la premiere a chaque lancement.)
    cluster_palette <- function(cluster_vec) spatial_discrete_colors(cluster_vec, shared_rv, kind = "cluster")
    discrete_palette_colors <- function(lv) spatial_discrete_colors(lv, shared_rv, kind = if (identical(input$color_by, "niche")) "niche" else if (identical(input$color_by, "deconv")) "celltype" else "cluster")
    color_values <- function(df) {
      n <- nrow(df)
      if (n == 0L) return(character(0))

      add_alpha <- function(cols, alpha) {
        cols <- as.character(cols)
        alpha <- as.numeric(alpha)
        if (length(alpha) != length(cols)) alpha <- rep(1, length(cols))
        cols[is.na(cols) | !nzchar(cols)] <- "#CCCCCC"
        alpha[!is.finite(alpha)] <- 1
        alpha <- pmax(0, pmin(1, alpha))
        rgb <- grDevices::col2rgb(cols, alpha = FALSE)
        grDevices::rgb(red = rgb[1, ], green = rgb[2, ], blue = rgb[3, ],
                       alpha = round(alpha * 255), maxColorValue = 255)
      }

      if (is.numeric(df$value)) {
        valid <- is.finite(df$value)
        if (!any(valid)) return(rep("#CCCCCC", n))

        has_fixed <- isTRUE(input$fixed_scale) &&
          is.finite(input$fixed_scale_min %||% NA_real_) &&
          is.finite(input$fixed_scale_max %||% NA_real_) &&
          input$fixed_scale_max > input$fixed_scale_min

        vals_col <- if (!has_fixed && isTRUE(input$clip_quantiles)) {
          spatial_clip_quantile_values(df$value, clip_quantiles = TRUE)
        } else {
          df$value
        }

        domain <- if (has_fixed) {
          c(input$fixed_scale_min, input$fixed_scale_max)
        } else range(vals_col[valid])

        # Rampe 256 stops factorisee dans R/palettes.R::spatial_color_ramp_hex()
        # (meme logique, meme repli "viridis" pour la palette Défaut).
        pal <- leaflet::colorNumeric(palette = spatial_color_ramp_hex(shared_rv), domain = domain, na.color = "#CCCCCC")
        cols <- as.character(pal(vals_col))
        cols[!valid | is.na(cols) | !nzchar(cols)] <- "#CCCCCC"

        if (identical(input$color_by, "gene") && isTRUE(input$scale_alpha_by_expr)) {
          alpha <- scale_alpha_by_value(vals_col, input$alpha_range %||% c(0.15, 1))
          return(add_alpha(cols, alpha))
        }
        return(cols)
      }

      vals <- as.character(df$value)
      vals[is.na(vals) | !nzchar(vals)] <- NA_character_

      if (identical(input$color_by, "cluster")) {
        pal <- cluster_palette(vals)
        cols <- unname(pal[vals])
        cols[is.na(cols) | !nzchar(cols)] <- "#CCCCCC"
        return(cols)
      }

      lv <- sort(unique(stats::na.omit(vals)))
      if (length(lv) == 0L) return(rep("#CCCCCC", n))
      pal <- discrete_palette_colors(lv)
      cols <- unname(pal[vals])
      cols[is.na(cols) | !nzchar(cols)] <- "#CCCCCC"
      cols
    }
    
    # --------------------------------------------------------------------------
    # Carte spatiale interactive (Plotly)
    # --------------------------------------------------------------------------
    output$spatial_preview_plot <- plotly::renderPlotly({
      df <- plot_df()
      req(nrow(df) > 0)
      df <- swap_for_plotly(df)
      
      df_plot <- df
      df_plot$y_display <- -df_plot$y
      df_plot$colour <- color_values(df_plot)
      
      hist_ov <- histology_overlay_plotly()
      show_hist <- !is.null(hist_ov) && !is.null(hist_ov$data_uri) && isTRUE(input$show_histology)
      
      max_preview_cells <- if (isTRUE(show_hist)) 40000L else 150000L
      if (nrow(df_plot) > max_preview_cells) {
        set.seed(1)
        df_plot <- df_plot[sample.int(nrow(df_plot), max_preview_cells), , drop = FALSE]
      }
      df_plot <- .apply_point_z_order(df_plot)
      
      img_single <- if (show_hist) {
        make_plotly_histology_image(
          hist_ov = hist_ov,
          opacity = input$histology_opacity %||% 0.7
        )
      } else {
        NULL
      }
      
      plot_images <- if (!is.null(img_single)) list(img_single) else NULL
      
      spatial_ranges <- compute_spatial_ranges(
        df_all = df,
        hist_ov = hist_ov,
        show_hist = show_hist
      )
      
      trace_type <- if (isTRUE(show_hist)) "scatter" else "scattergl"
      
      sb_spec <- .active_scale_bar_spec(spatial_ranges$x, spatial_ranges$y)
      sb_pl <- if (!is.null(sb_spec) && exists("ts_spatial_scale_bar_plotly", mode = "function")) {
        ts_spatial_scale_bar_plotly(sb_spec)
      } else {
        NULL
      }

      p <- plotly::plot_ly(
        data = df_plot,
        x = ~x,
        y = ~y_display,
        key = ~id,
        type = trace_type,
        mode = "markers",
        marker = list(
          color = ~colour,
          size = input$pt_radius,
          opacity = input$pt_opacity %||% 0.85
        ),
        text = ~paste0(
          "ID: ", id,
          "<br>x: ", round(x, 1),
          "<br>y: ", round(-y_display, 1),
          "<br>Valeur: ", ifelse(is.na(value), "NA",
                                 if (is.numeric(value)) round(value, 3) else as.character(value)
          )
        ),
        hoverinfo = "text",
        source = ns("spatial_preview_src")
      ) |>
        plotly::layout(
          dragmode = "pan",
          margin = list(l = 10, r = 10, t = 10, b = 10),
          images = plot_images,
          shapes = if (!is.null(sb_pl)) sb_pl$shapes else NULL,
          annotations = if (!is.null(sb_pl)) sb_pl$annotations else NULL,
          plot_bgcolor = "rgba(0,0,0,0)",
          paper_bgcolor = "rgba(0,0,0,0)",
          xaxis = list(
            title = "",
            zeroline = FALSE,
            showgrid = FALSE,
            range = spatial_ranges$x
          ),
          yaxis = list(
            title = "",
            zeroline = FALSE,
            showgrid = FALSE,
            scaleanchor = "x",
            scaleratio = 1,
            range = spatial_ranges$y
          )
        )

      if (!is.null(sb_spec) && requireNamespace("htmlwidgets", quietly = TRUE)) {
        js_sb <- sprintf("
          function(el, x) {
            var uPerCoord = %.12g;
            var pos = '%s';
            if (el._tsScaleBarBound) return;
            el._tsScaleBarBound = true;
            function niceLen(r) {
              if (!isFinite(r) || r <= 0) return 1;
              var e = Math.floor(Math.log(r) / Math.LN10);
              var b = Math.pow(10, e);
              var f = r / b;
              var n = (f < 1.5) ? 1 : (f < 3.5) ? 2 : (f < 7.5) ? 5 : 10;
              return n * b;
            }
            el.on('plotly_relayout', function(ev) {
              if (el._tsUpdatingScaleBar || !el._fullLayout || !el._fullLayout.xaxis || !el._fullLayout.yaxis) return;
              var xr = el._fullLayout.xaxis.range;
              var yr = el._fullLayout.yaxis.range;
              if (!xr || !yr || xr.length < 2 || yr.length < 2) return;
              var xMin = Math.min(xr[0], xr[1]), xMax = Math.max(xr[0], xr[1]);
              var yMin = Math.min(yr[0], yr[1]), yMax = Math.max(yr[0], yr[1]);
              var sx = xMax - xMin, sy = yMax - yMin;
              if (!isFinite(sx) || !isFinite(sy) || sx <= 0 || sy <= 0) return;
              var phys = niceLen(sx * 0.18 * uPerCoord);
              var barC = phys / uPerCoord;
              var dispV = (phys >= 1000) ? (phys / 1000) : phys;
              var dispU = (phys >= 1000) ? 'mm' : '\\u00b5m';
              var lbl = (Math.abs(dispV - Math.round(dispV)) < 1e-9 ? Math.round(dispV) : Number(dispV.toPrecision(3))) + ' ' + dispU;
              var px = sx * 0.05, py = sy * 0.05;
              var isR = /right$/.test(pos), isT = /^top/.test(pos);
              var x0 = isR ? (xMax - px - barC) : (xMin + px);
              var x1 = x0 + barC;
              var yB = isT ? (yMax - py - 0.032 * sy) : (yMin + py);
              var tY = yB + 0.023 * sy;
              var bx = Math.max(barC * 0.14, sx * 0.012);
              var shapes = (el.layout.shapes || []).filter(function(s) { return s.name !== 'ts_scalebar_bg' && s.name !== 'ts_scalebar_line'; });
              shapes.push({type:'rect', xref:'x', yref:'y', x0:x0-bx, x1:x1+bx, y0:yB-sy*0.014, y1:yB+sy*0.048, fillcolor:'rgba(255,255,255,0.82)', line:{color:'rgba(15,23,42,0.18)', width:0.8}, layer:'above', name:'ts_scalebar_bg'});
              shapes.push({type:'line', xref:'x', yref:'y', x0:x0, x1:x1, y0:yB, y1:yB, line:{color:'#111827', width:3.5}, layer:'above', name:'ts_scalebar_line'});
              var ann = (el.layout.annotations || []).filter(function(a) { return a.name !== 'ts_scalebar_label'; });
              ann.push({x:(x0+x1)/2, y:tY, xref:'x', yref:'y', text:'<b>' + lbl + '</b>', showarrow:false, yanchor:'bottom', font:{size:11, color:'#111827'}, name:'ts_scalebar_label'});
              el._tsUpdatingScaleBar = true;
              Plotly.relayout(el, {shapes: shapes, annotations: ann}).then(function() { el._tsUpdatingScaleBar = false; }, function() { el._tsUpdatingScaleBar = false; });
            });
          }
        ", sb_spec$units_per_disp_coord, sb_spec$position)
        p <- htmlwidgets::onRender(p, js_sb)
      }
      
      if (
        identical(input$color_by, "cluster") &&
        isTRUE(input$show_cluster_labels) &&
        is.character(df_plot$value)
      ) {
        centroids <- stats::aggregate(cbind(x, y_display) ~ value, data = df_plot, FUN = mean)
        p <- p |>
          plotly::add_annotations(
            x = centroids$x,
            y = centroids$y_display,
            text = centroids$value,
            showarrow = FALSE,
            font = list(size = 13, color = "#1a1a1a"),
            bgcolor = "rgba(255,255,255,0.65)",
            bordercolor = "#666",
            borderwidth = 0.5
          )
      }
      
      p <- plotly::event_register(p, "plotly_selected")
      p <- plotly::event_register(p, "plotly_click")
      p
    })
    
    # --------------------------------------------------------------------------
    # Construction du rendu statique (ggplot) – corrigé pour utiliser le raster
    # --------------------------------------------------------------------------
    # --------------------------------------------------------------------------
    # Shared static plot builder: preview and exported PNG use the same object
    # --------------------------------------------------------------------------
    
    build_raster_plot <- function(df) {
      validate(
        shiny::need(is.data.frame(df) && nrow(df) > 0L, .tr("Aucune coordonnée spatiale exploitable.")),
        shiny::need(
          all(c("x", "y", "value") %in% colnames(df)),
          .tr("Les colonnes x, y ou value sont absentes.")
        )
      )
      
      df <- df[
        is.finite(df$x) & is.finite(df$y),
        ,
        drop = FALSE
      ]
      
      validate(
        shiny::need(nrow(df) > 0L, .tr("Aucune coordonnée spatiale finie à afficher."))
      )

      has_fixed <- isTRUE(input$fixed_scale) &&
        is.finite(input$fixed_scale_min %||% NA_real_) &&
        is.finite(input$fixed_scale_max %||% NA_real_) &&
        input$fixed_scale_max > input$fixed_scale_min

      if (!has_fixed && isTRUE(input$clip_quantiles) && is.numeric(df$value)) {
        df$value <- spatial_clip_quantile_values(df$value, clip_quantiles = TRUE)
      }
      df <- .apply_point_z_order(df)
      
      use_alpha_scale <- identical(input$color_by, "gene") &&
        isTRUE(input$scale_alpha_by_expr) &&
        is.numeric(df$value)
      
      p <- if (use_alpha_scale) {
        ggplot2::ggplot(
          df,
          ggplot2::aes(x = x, y = -y, color = value, alpha = value)
        )
      } else {
        ggplot2::ggplot(
          df,
          ggplot2::aes(x = x, y = -y, color = value)
        )
      }
      
      hist_ov <- histology_overlay()
      static_raster <- if (isTRUE(input$show_histology)) {
        safe_static_histology_raster(hist_ov)
      } else {
        NULL
      }
      
      show_hist <- !is.null(static_raster) && is_valid_histology_overlay(hist_ov)
      
      if (isTRUE(input$show_histology) && !show_hist) {
        # Deliberately do not stop the preview: spots remain visible while a
        # resolution is being recomputed or when a raster is too large for RAM.
        showNotification(
          .tr("Fond histologique temporairement indisponible pour l'aperçu PNG ; les spots restent affichés."),
          type = "warning",
          duration = 4
        )
      }
      
      if (show_hist) {
        b <- hist_ov$bounds
        
        p <- p + ggplot2::annotation_raster(
          raster = static_raster,
          xmin = b$x[1L],
          xmax = b$x[2L],
          ymin = -b$y[2L],
          ymax = -b$y[1L],
          interpolate = TRUE
        )
      }
      
      point_alpha <- input$pt_opacity %||% 0.85
      
      if (requireNamespace("scattermore", quietly = TRUE)) {
        p <- if (use_alpha_scale) {
          p + scattermore::geom_scattermore(
            pointsize = input$pt_radius
          )
        } else {
          p + scattermore::geom_scattermore(
            pointsize = input$pt_radius,
            alpha = point_alpha
          )
        }
      } else {
        p <- if (use_alpha_scale) {
          p + ggplot2::geom_point(
            size = input$pt_radius / 4
          )
        } else {
          p + ggplot2::geom_point(
            size = input$pt_radius / 4,
            alpha = point_alpha
          )
        }
      }
      
      if (use_alpha_scale) {
        p <- p + ggplot2::scale_alpha_continuous(
          range = input$alpha_range %||% c(0.15, 1),
          guide = "none"
        )
      }
      
      spatial_ranges <- compute_spatial_ranges(
        df_all = df,
        hist_ov = if (show_hist) hist_ov else NULL,
        show_hist = show_hist
      )
      
      spatial_ranges$x <- safe_plot_range(spatial_ranges$x)
      spatial_ranges$y <- safe_plot_range(spatial_ranges$y)
      
      p <- p +
        ggplot2::coord_fixed(
          xlim = spatial_ranges$x,
          ylim = spatial_ranges$y,
          expand = FALSE
        ) +
        ts_theme("void")

      sb_gg_spec <- .active_scale_bar_spec(spatial_ranges$x, spatial_ranges$y)
      if (!is.null(sb_gg_spec) && exists("ts_spatial_scale_bar_ggplot", mode = "function")) {
        p <- p + ts_spatial_scale_bar_ggplot(sb_gg_spec)
      }
      
      if (is.numeric(df$value)) {
        limits <- if (isTRUE(input$fixed_scale) &&
                      is.finite(input$fixed_scale_min %||% NA_real_) &&
                      is.finite(input$fixed_scale_max %||% NA_real_) &&
                      input$fixed_scale_max > input$fixed_scale_min) {
          c(input$fixed_scale_min, input$fixed_scale_max)
        } else NULL

        if (exists("spatial_continuous_scale", mode = "function")) {
          p + spatial_continuous_scale(shared_rv, aesthetic = "color",
                                       limits = limits, na.value = "#CCCCCC")
        } else if (identical(shared_rv$color_palette %||% input$color_palette %||% "default", "manual")) {
          mg <- shared_rv$manual_gradient %||% list()
          p + ggplot2::scale_color_gradient(
            low = mg$low %||% input$grad_low %||% "#2166AC",
            high = mg$high %||% input$grad_high %||% "#B2182B",
            limits = limits, na.value = "#CCCCCC"
          )
        } else {
          p + ggplot2::scale_color_viridis_c(na.value = "#CCCCCC", limits = limits)
        }
      } else {
        labels <- sort_cluster_labels(df$value)
        palette <- discrete_palette_colors(labels)
        p + ggplot2::scale_color_manual(values = palette, na.value = "#CCCCCC")
      }
    }
    
    # --------------------------------------------------------------------------
    # Shared static plot reactive
    # --------------------------------------------------------------------------
    
    static_export_plot <- reactive({
      global_data$plot_params  # refresh on Apply global plot params
      req(isTRUE(input$show_static_export_preview))
      
      df <- plot_df()
      req(nrow(df) > 0L)
      
      tryCatch(
        build_raster_plot(df),
        error = function(e) {
          if (!inherits(e, "shiny.silent.error")) {
            showNotification(
              paste(
                .tr("Aperçu PNG non généré :"),
                conditionMessage(e)
              ),
              type = "warning",
              duration = 6
            )
          }
          
          NULL
        }
      )
    })
    
    # --------------------------------------------------------------------------
    # Static PNG preview
    # --------------------------------------------------------------------------
    
    output$static_export_preview <- renderPlot(
      {
        global_data$language  # i18n: re-render on language switch
        p <- static_export_plot()
        
        validate(
          shiny::need(
            !is.null(p),
            .tr("Préparation de l'aperçu PNG…")
          )
        )
        
        print(p)
      },
      res = 110,
      bg = "white",
      execOnResize = FALSE
    )
    
    # --------------------------------------------------------------------------
    # PNG export: same rendering engine as the on-screen preview
    # --------------------------------------------------------------------------
    
    output$dl_png <- downloadHandler(
      filename = function() {
        paste0(
          "carte_spatiale_",
          input$color_by,
          "_",
          input$histology_resolution %||% "sans_fond",
          "_",
          Sys.Date(),
          ".png"
        )
      },
      content = function(file) {
        df <- plot_df()
        
        validate(
          shiny::need(nrow(df) > 0L, .tr("Aucune donnée à exporter."))
        )
        
        p <- build_raster_plot(df)
        
        ts_export_plot(
          filename = file,
          plot = p,
          width = 8,
          height = 8,
          dpi = 200,
          bg = "white"
        )
      }
    )
    
    # --------------------------------------------------------------------------
    # Téléchargement CSV
    # --------------------------------------------------------------------------
    output$dl_csv <- downloadHandler(
      filename = function() paste0("carte_spatiale_", input$color_by, "_", Sys.Date(), ".csv"),
      content = function(file) {
        df <- plot_df()
        validate(need(nrow(df) > 0, .tr("Aucune donnée a exporter.")))
        write.csv(df, file, row.names = FALSE)
      }
    )
    
    # --------------------------------------------------------------------------
    # UMAP asynchrone
    # --------------------------------------------------------------------------
    log_file <- spatial_log_path(session, "sketch_umap")
    tracker <- create_reactive_tracker(session, log_file)
    
    umap_task <- ExtendedTask$new(function(sketch_path, log_file) {
      mirai::mirai(
        {
          write_mirai_log(log_file, "Chargement du sketch...", 1, 5)
          sk <- readRDS(sketch_path)
          
          already_sct <- identical(Seurat::DefaultAssay(sk), "SCT")
          
          if (already_sct) {
            write_mirai_log(log_file, "Sketch deja normalise (SCTransform) — HVG/scale.data reutilises.", 2, 5)
          } else {
            write_mirai_log(log_file, "Normalisation + selection des HVG...", 2, 5)
            if (!"data" %in% SeuratObject::Layers(sk)) sk <- Seurat::NormalizeData(sk, verbose = FALSE)
            sk <- Seurat::FindVariableFeatures(sk, verbose = FALSE)
            sk <- Seurat::ScaleData(sk, verbose = FALSE)
          }
          
          write_mirai_log(log_file, "PCA...", 3, 5)
          sk <- Seurat::RunPCA(sk, npcs = 30, verbose = FALSE)
          
          write_mirai_log(log_file, "UMAP...", 4, 5)
          sk <- Seurat::RunUMAP(sk, dims = 1:30, verbose = FALSE)
          
          write_mirai_log(log_file, "Termine.", 5, 5)
          emb <- as.data.frame(Seurat::Embeddings(sk, "umap"))
          colnames(emb)[1:2] <- c("dim1", "dim2")
          emb$id <- rownames(emb)
          emb
        },
        sketch_path = sketch_path,
        log_file = log_file,
        .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(umap_task, "btn_compute_umap")
    
    observeEvent(input$btn_compute_umap, {
      req(global_data$spatial_obj$sketch)
      reset_log(log_file)
      tmp <- tempfile(fileext = ".rds")
      saveRDS(global_data$spatial_obj$sketch, tmp)
      umap_task$invoke(sketch_path = tmp, log_file = log_file)
    })
    
    observeEvent(umap_task$status(), {
      if (umap_task$status() == "success") {
        shared_rv$umap_df <- umap_task$result()
        showNotification(.tr("UMAP calcule."), type = "message", duration = 3)
      } else if (umap_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(umap_task)
        showNotification(.tr("Erreur pendant le calcul UMAP."), type = "error", duration = 10)
      }
    })
    
    output$umap_progress_text <- renderText({
      global_data$language  # i18n: re-render on language switch
      lines <- tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })
    
    # --------------------------------------------------------------------------
    # Graphique UMAP
    # --------------------------------------------------------------------------
    output$umap_plot <- plotly::renderPlotly({
      req(shared_rv$umap_df)
      emb <- shared_rv$umap_df
      emb$cluster <- if (!is.null(shared_rv$cluster_labels)) {
        as.character(shared_rv$cluster_labels[emb$id])
      } else {
        "sketch"
      }
      
      plotly::plot_ly(
        emb,
        x = ~dim1,
        y = ~dim2,
        color = ~cluster,
        colors = cluster_palette(emb$cluster),
        type = "scattergl",
        mode = "markers",
        marker = list(size = 5, opacity = 0.7)
      ) |>
        plotly::layout(
          margin = list(l = 20, r = 20, t = 20, b = 20),
          autosize = TRUE
        )
    })
    
    # --------------------------------------------------------------------------
    # Mode expert : sélection liée
    # --------------------------------------------------------------------------
    observeEvent(shared_rv$cluster_labels, {
      req(shared_rv$cluster_labels)
      updateSelectizeInput(
        session,
        "highlight_clusters",
        choices = sort_cluster_labels(shared_rv$cluster_labels),
        selected = character(0),
        server = FALSE
      )
    }, ignoreInit = FALSE)

    linked_selection <- reactiveVal(character(0))

    # D11 (2026-12-20): always reset lasso/linked selection when loading or switching
    # a spatial dataset so no phantom spot selection carries over; also refresh gene list.
    observeEvent(global_data$spatial_obj, {
      spatial_lasso_ids_rv(character(0))
      umap_lasso_ids_rv(character(0))
      linked_selection(character(0))
      if (!is.null(global_data$spatial_obj$sketch)) {
        updateSelectizeInput(
          session,
          "gene",
          choices = rownames(global_data$spatial_obj$sketch),
          server = TRUE
        )
      }
    }, ignoreInit = FALSE)

    # BK-80: Bridge local linked_selection with global_data$selection_bus
    observeEvent(linked_selection(), {
      if (!isTRUE(input$lock_selection %||% TRUE)) return()
      if (!exists("ts_selection_bus_publish", mode = "function")) return()
      bus <- isolate(global_data$selection_bus) %||% ts_selection_bus_init()
      global_data$selection_bus <- ts_selection_bus_publish(bus, ids = linked_selection(), source = "spatial_viz", mode = "replace")
    }, ignoreInit = TRUE)

    observeEvent(input$btn_panel_r_code, {
      code <- if (exists("ts_generate_panel_r_code", mode = "function")) {
        ts_generate_panel_r_code("spatial_viz", params = list(
          feature = input$feature_gene %||% "nCount_Spatial",
          pt_size = input$spot_size %||% 1.6
        ))
      } else "# Panel R code unavailable"
      showModal(modalDialog(
        title = .tr("Code R reproductible du panneau"),
        tags$pre(style = "max-height:360px;overflow:auto;background:#f8fafc;padding:12px;", code),
        easyClose = TRUE,
        footer = modalButton(.tr("Fermer"))
      ))
    })

    observeEvent(input$btn_project_cross_omics, {
      req(global_data$spatial_obj)
      sig <- global_data$cross_omics_signature %||% NULL
      if (is.null(sig) || length(sig$genes) == 0L) {
        showNotification(.tr("Aucune signature Cross-Omics publiée depuis Bulk Multi."), type = "warning")
        return()
      }
      res <- tryCatch(
        ts_project_signature_to_seurat(global_data$spatial_obj, genes = sig$genes, score_name = "CrossOmics_Sig"),
        error = function(e) { showNotification(e$message, type = "error"); NULL }
      )
      if (!is.null(res)) {
        global_data$spatial_obj <- res$object
        showNotification(sprintf("CrossOmics_Sig (%d gènes, %s)", res$n_matched, res$method), type = "message")
      }
    })
    
    selected_event_ids <- function(source_id) {
      ev <- tryCatch(
        suppressWarnings(plotly::event_data(
          event = "plotly_selected",
          source = source_id,
          session = session,
          priority = "event"
        )),
        error = function(e) NULL
      )
      
      if (is.null(ev) || nrow(ev) == 0L || !"key" %in% colnames(ev)) {
        return(character(0))
      }
      
      unique(as.character(ev$key[!is.na(ev$key)]))
    }
    
    spatial_lasso_ids_rv <- reactiveVal(character(0))
    umap_lasso_ids_rv <- reactiveVal(character(0))
    last_lasso_source_rv <- reactiveVal("spatial")

    combined_spatial_binned_df <- reactive({
      df <- combined_spatial_df()
      req(nrow(df) > 0L)
      bs <- suppressWarnings(as.numeric(input$combined_bin_size %||% 0)[1L])
      if (!is.finite(bs) || bs <= 0) {
        return(spatial_aggregate_bins(df, bin_size_um = 0))
      }
      spatial_aggregate_bins(df, bin_size_um = bs, value_col = "value")
    })

    observeEvent(
      if (is.null(global_data$spatial_obj)) NULL else tryCatch(
        suppressWarnings(plotly::event_data(
          event = "plotly_selected",
          source = ns("combined_spatial_src"),
          session = session,
          priority = "event"
        )),
        error = function(e) NULL
      ),
      {
        req(!is.null(global_data$spatial_obj), nrow(combined_spatial_binned_df()) > 0L)

        raw_ids <- selected_event_ids(ns("combined_spatial_src"))
        if (length(raw_ids) > 0L) {
          ids <- spatial_expand_bin_selection(raw_ids, combined_spatial_binned_df())
          spatial_lasso_ids_rv(ids)
          last_lasso_source_rv("spatial")
          comb <- spatial_combine_dual_lasso(
            spatial_ids = ids,
            umap_ids = umap_lasso_ids_rv(),
            mode = input$combined_lasso_mode %||% "replace",
            last_source = "spatial"
          )
          linked_selection(comb)
        }
      },
      ignoreInit = TRUE
    )
    
    observeEvent(
      if (is.null(global_data$spatial_obj)) NULL else tryCatch(
        suppressWarnings(plotly::event_data(
          event = "plotly_selected",
          source = ns("combined_umap_src"),
          session = session,
          priority = "event"
        )),
        error = function(e) NULL
      ),
      {
        req(output$combined_umap_plot, nrow(combined_umap_df()) > 0L)

        ids <- selected_event_ids(ns("combined_umap_src"))
        if (length(ids) > 0L) {
          umap_lasso_ids_rv(ids)
          last_lasso_source_rv("umap")
          comb <- spatial_combine_dual_lasso(
            spatial_ids = spatial_lasso_ids_rv(),
            umap_ids = ids,
            mode = input$combined_lasso_mode %||% "replace",
            last_source = "umap"
          )
          linked_selection(comb)
        }
      },
      ignoreInit = TRUE
    )

    observeEvent(input$combined_lasso_mode, {
      sp_ids <- spatial_lasso_ids_rv()
      um_ids <- umap_lasso_ids_rv()
      if (length(sp_ids) > 0L || length(um_ids) > 0L) {
        comb <- spatial_combine_dual_lasso(
          spatial_ids = sp_ids,
          umap_ids = um_ids,
          mode = input$combined_lasso_mode %||% "replace",
          last_source = last_lasso_source_rv()
        )
        linked_selection(comb)
      }
    }, ignoreInit = TRUE)
    
    observeEvent(input$highlight_clusters, {
      selected_clusters <- as.character(input$highlight_clusters %||% character(0))
      
      if (length(selected_clusters) == 0L) {
        spatial_lasso_ids_rv(character(0))
        umap_lasso_ids_rv(character(0))
        linked_selection(character(0))
        return()
      }
      
      req(shared_rv$cluster_labels)
      
      ids <- names(shared_rv$cluster_labels)[
        as.character(shared_rv$cluster_labels) %in% selected_clusters
      ]
      
      linked_selection(unique(as.character(ids)))
    }, ignoreInit = TRUE)
    
    observeEvent(input$btn_clear_selection, {
      spatial_lasso_ids_rv(character(0))
      umap_lasso_ids_rv(character(0))
      linked_selection(character(0))
      updateSelectizeInput(
        session,
        "highlight_clusters",
        selected = character(0),
        server = FALSE
      )
    })

    observeEvent(input$btn_pin_roi_cart, {
      hl <- highlighted_ids()
      if (length(hl) == 0L) {
        showNotification(.tr("Aucune sélection à épingler. Utilisez le lasso."), type = "warning")
        return()
      }
      roi_lbl <- sprintf("ROI_%d_spots", length(hl))
      pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
      global_data$gene_scratchpad <- ts_cart_add_item(pad, "rois", roi_lbl)
      showNotification(sprintf("%s: %s", .tr("📌 Épingler ROI au Panier"), roi_lbl),
                       type = "message", duration = 3)
    })

    output$combined_bin_summary_ui <- renderUI({
      global_data$language
      bdf <- combined_spatial_binned_df()
      raw_df <- combined_spatial_df()
      req(nrow(raw_df) > 0L)
      bs <- suppressWarnings(as.numeric(input$combined_bin_size %||% 0)[1L])
      res_lbl <- if (!is.finite(bs) || bs <= 0) .tr("Natif (spots)") else sprintf("%g \u00b5m", bs)
      hl <- highlighted_ids()
      sm <- spatial_summarize_lasso_selection(raw_df, hl)
      div(
        class = "d-flex flex-wrap gap-2 align-items-center mb-2",
        tags$span(class = "badge text-bg-light border",
                  sprintf("%s: %s (%d -> %d)", .tr("Bins"), res_lbl, nrow(raw_df), nrow(bdf))),
        tags$span(class = "badge text-bg-light border",
                  sprintf("%s: %s", .tr("Mode Dual Lasso"), input$combined_lasso_mode %||% "replace")),
        if (sm$n_selected > 0L) {
          tags$span(class = "badge text-bg-primary",
                    sprintf("%d / %d spots (%.1f%%)%s",
                            sm$n_selected, sm$n_total, sm$pct_tissue,
                            if (!is.na(sm$top_cluster)) sprintf(" · Top: %s (%.0f%%)", sm$top_cluster, sm$top_cluster_pct) else ""))
        }
      )
    })
    
    highlighted_ids <- reactive({
      unique(as.character(linked_selection() %||% character(0)))
    })
    
    apply_highlight_alpha <- function(df) {
      ids <- highlighted_ids()
      
      if (length(ids) == 0L) {
        return(rep(0.85, nrow(df)))
      }
      
      ifelse(df$id %in% ids, 0.95, 0.08)
    }
    
    combined_spatial_df <- reactive({
      df <- plot_df()
      req(nrow(df) > 0L)
      df <- swap_for_plotly(df)  # every consumer of this reactive is Plotly-only
      
      df$cluster <- if (!is.null(shared_rv$cluster_labels)) {
        as.character(shared_rv$cluster_labels[df$id])
      } else {
        NA_character_
      }
      
      df
    })
    
    combined_umap_df <- reactive({
      req(shared_rv$umap_df)
      emb <- shared_rv$umap_df
      emb$cluster <- if (!is.null(shared_rv$cluster_labels)) {
        as.character(shared_rv$cluster_labels[emb$id])
      } else {
        NA_character_
      }
      emb
    })
    
    output$highlight_debug_ui <- renderUI({
      global_data$language  # i18n: re-render on language switch
      hl <- highlighted_ids()
      if (length(hl) == 0) return(NULL)
      
      n_spatial <- sum(combined_spatial_df()$id %in% hl)
      n_umap <- if (!is.null(shared_rv$umap_df)) sum(combined_umap_df()$id %in% hl) else NA
      
      div(
        class = "text-info style-sm mt-1",
        style = "font-size:0.8rem;",
        sprintf(
          .tr("\u2139\ufe0f %d cellule(s) s\u00e9lectionn\u00e9e(s) / isolee(s) (Spatial: %s, UMAP: %s)"),
          length(hl),
          paste0(n_spatial, " pts"),
          if (is.na(n_umap)) .tr("non calcule") else paste0(n_umap, " pts")
        )
      )
    })
    
    # --------------------------------------------------------------------------
    # Vue combinée : spatial
    # --------------------------------------------------------------------------
    output$combined_spatial_plot <- plotly::renderPlotly({
      df <- combined_spatial_binned_df()
      req(nrow(df) > 0L)
      
      df$y_display <- -df$y
      df$colour <- color_values(df)
      
      hl <- highlighted_ids()
      alpha_vec <- if (length(hl) == 0L) {
        rep(0.85, nrow(df))
      } else if ("member_ids" %in% colnames(df)) {
        vapply(df$member_ids, function(mids) {
          if (any(mids %in% hl)) 0.95 else 0.08
        }, numeric(1))
      } else {
        ifelse(df$id %in% hl, 0.95, 0.08)
      }
      
      add_alpha <- function(hex_col, alpha) {
        hex_col <- ifelse(is.na(hex_col) | !nzchar(hex_col), "#CCCCCC", hex_col)
        rgb_mat <- grDevices::col2rgb(hex_col, alpha = FALSE)
        
        grDevices::rgb(
          red = rgb_mat[1L, ],
          green = rgb_mat[2L, ],
          blue = rgb_mat[3L, ],
          alpha = pmax(0, pmin(255, round(alpha * 255))),
          maxColorValue = 255
        )
      }
      
      df$colour <- add_alpha(df$colour, alpha_vec)
      pt_base <- suppressWarnings(as.numeric(input$pt_radius %||% 6)[1L])
      if (!is.finite(pt_base) || pt_base <= 0) pt_base <- 6
      df$marker_size <- if ("n_spots" %in% colnames(df) && any(df$n_spots > 1L)) {
        pmin(22, pt_base * sqrt(pmax(1, df$n_spots)))
      } else {
        rep(pt_base, nrow(df))
      }
      
      hist_ov <- histology_overlay_plotly()
      show_hist <- !is.null(hist_ov) &&
        !is.null(hist_ov$data_uri) &&
        isTRUE(input$show_histology)
      
      # Construction de l'image unique, puis empaquetage dans une liste
      hist_image <- if (show_hist) {
        make_plotly_histology_image(
          hist_ov = hist_ov,
          opacity = input$histology_opacity %||% 0.7
        )
      } else {
        NULL
      }
      
      img <- if (!is.null(hist_image)) list(hist_image) else NULL
      
      ranges <- compute_spatial_ranges(
        df_all = df,
        hist_ov = hist_ov,
        show_hist = show_hist
      )
      
      trace_type <- if (show_hist) "scatter" else "scattergl"

      # D11: strip list-column `member_ids` and non-finite coordinates before plotly serialization
      df <- df[is.finite(df$x) & is.finite(df$y_display), , drop = FALSE]
      req(nrow(df) > 0L)
      plot_df <- data.frame(
        id = as.character(df$id),
        x = as.numeric(df$x),
        y_display = as.numeric(df$y_display),
        colour = as.character(df$colour),
        marker_size = as.numeric(df$marker_size),
        hover_text = paste0(
          "ID : ", df$id,
          "<br>Valeur : ",
          ifelse(
            is.na(df$value),
            "NA",
            if (is.numeric(df$value)) round(df$value, 3) else as.character(df$value)
          ),
          "<br>Cluster : ",
          ifelse(is.na(df$cluster), "NA", as.character(df$cluster))
        ),
        stringsAsFactors = FALSE
      )

      p <- plotly::plot_ly(
        data = plot_df,
        x = ~x,
        y = ~y_display,
        key = ~id,
        type = trace_type,
        mode = "markers",
        marker = list(
          color = ~colour,
          size = ~marker_size,
          opacity = 1
        ),
        text = ~hover_text,
        hoverinfo = "text",
        source = ns("combined_spatial_src")
      ) |>
        plotly::layout(
          dragmode = "lasso",
          margin = list(l = 10, r = 10, t = 10, b = 10),
          images = img,
          plot_bgcolor = "rgba(0,0,0,0)",
          paper_bgcolor = "rgba(0,0,0,0)",
          xaxis = list(
            title = "",
            zeroline = FALSE,
            showgrid = FALSE,
            range = ranges$x
          ),
          yaxis = list(
            title = "",
            zeroline = FALSE,
            showgrid = FALSE,
            scaleanchor = "x",
            scaleratio = 1,
            range = ranges$y
          )
        )
      
      if (
        identical(input$color_by, "cluster") &&
        isTRUE(input$show_cluster_labels) &&
        any(!is.na(df$cluster))
      ) {
        centroids <- stats::aggregate(
          cbind(x, y_display) ~ cluster,
          data = df[!is.na(df$cluster), , drop = FALSE],
          FUN = mean
        )
        
        p <- p |>
          plotly::add_annotations(
            x = centroids$x,
            y = centroids$y_display,
            text = centroids$cluster,
            showarrow = FALSE,
            font = list(size = 11, color = "#1A1A1A"),
            bgcolor = "rgba(255,255,255,0.65)",
            bordercolor = "#666666",
            borderwidth = 0.5
          )
      }
      
      plotly::event_register(p, "plotly_selected")
    })
    
    # --------------------------------------------------------------------------
    # Vue combinée : UMAP
    # --------------------------------------------------------------------------
    output$combined_umap_plot <- plotly::renderPlotly({
      df <- combined_umap_df()
      req(nrow(df) > 0)
      
      pal <- cluster_palette(df$cluster)
      alpha_vec <- apply_highlight_alpha(df)
      
      encode_rgba <- function(hex_col, alpha) {
        hex_col <- ifelse(is.na(hex_col) | !nzchar(hex_col), "#CCCCCC", hex_col)
        rgb_mat <- grDevices::col2rgb(hex_col, alpha = FALSE)
        sprintf(
          "rgba(%d,%d,%d,%.3f)",
          rgb_mat[1, 1], rgb_mat[2, 1], rgb_mat[3, 1], alpha
        )
      }
      
      df$colour <- mapply(function(cl, a) {
        hex <- if (!is.na(cl) && cl %in% names(pal)) pal[[cl]] else "#CCCCCC"
        encode_rgba(hex, a)
      }, df$cluster, alpha_vec)
      
      p <- plotly::plot_ly(
        source = ns("combined_umap_src")
      ) |>
        plotly::layout(
          dragmode = "lasso",
          margin = list(l = 10, r = 10, t = 10, b = 10),
          xaxis = list(title = "UMAP_1", zeroline = FALSE, showgrid = FALSE),
          yaxis = list(title = "UMAP_2", zeroline = FALSE, showgrid = FALSE)
        )
      
      df <- df[is.finite(df$dim1) & is.finite(df$dim2), , drop = FALSE]
      req(nrow(df) > 0L)

      for (cl in sort_cluster_labels(df$cluster)) {
        df_cl <- df[!is.na(df$cluster) & as.character(df$cluster) == cl, , drop = FALSE]
        if (nrow(df_cl) == 0L) next
        p <- p |>
          plotly::add_trace(
            data = df_cl,
            x = ~dim1,
            y = ~dim2,
            key = ~id,
            type = "scattergl",
            mode = "markers",
            name = cl,
            legendgroup = cl,
            marker = list(color = ~colour, size = 5),
            text = ~paste0("ID: ", id, "<br>Cluster: ", cluster),
            hoverinfo = "text"
          )
      }
      
      p <- plotly::event_register(p, "plotly_selected")
      p <- plotly::event_register(p, "plotly_click")
      p
    })

    # ── BK-66: Spatial Split Curtain Slider (60 FPS CSS wipe + H&E) ──────────
    observe({
      choices <- spatial_curtain_available_layers(global_data$spatial_obj, shared_rv)
      req(length(choices) > 0L)
      cur_a <- isolate(input$curtain_layer_a)
      cur_b <- isolate(input$curtain_layer_b)
      sel_a <- if (!is.null(cur_a) && cur_a %in% choices) cur_a else choices[1L]
      sel_b <- if (!is.null(cur_b) && cur_b %in% choices) cur_b else if (length(choices) >= 2L) choices[2L] else choices[1L]
      updateSelectInput(session, "curtain_layer_a", choices = choices, selected = sel_a)
      updateSelectInput(session, "curtain_layer_b", choices = choices, selected = sel_b)
    })

    .curtain_layer_colors <- function(layer_res) {
      vals <- layer_res$values
      if (length(vals) == 0L) return(character(0))
      if (isTRUE(layer_res$is_discrete)) {
        cols <- spatial_discrete_colors(as.character(vals), shared_rv, kind = "cluster")
        if (is.null(cols)) {
          lv <- sort(unique(as.character(vals[!is.na(vals)])))
          pal <- grDevices::hcl.colors(max(1L, length(lv)), palette = "Dark 3")
          cols <- pal[match(as.character(vals), lv)]
          cols[is.na(cols)] <- "#CCCCCC"
        }
        return(as.character(cols))
      }
      v_num <- suppressWarnings(as.numeric(vals))
      rng <- range(v_num, na.rm = TRUE)
      if (!all(is.finite(rng))) return(rep("#CCCCCC", length(v_num)))
      if (rng[1L] == rng[2L]) rng <- rng + c(-0.5, 0.5)
      pal_fn <- leaflet::colorNumeric(
        palette = spatial_color_ramp_hex(shared_rv),
        domain = rng,
        na.color = "#CCCCCC"
      )
      pal_fn(v_num)
    }

    .render_curtain_layer <- function(layer_key, side_tag, source_id) {
      req(global_data$spatial_obj$sketch, global_data$spatial_obj$coords)
      sk_ids <- colnames(global_data$spatial_obj$sketch)
      coords <- global_data$spatial_obj$coords
      df <- coords[match(sk_ids, coords$id), c("id", "x", "y"), drop = FALSE]
      df <- df[stats::complete.cases(df[, c("x", "y")]), , drop = FALSE]
      req(nrow(df) > 0L)

      layer_res <- spatial_curtain_resolve_layer(layer_key, df$id, global_data$spatial_obj, shared_rv)
      df$value <- layer_res$values
      df$colour <- .curtain_layer_colors(layer_res)
      df <- swap_for_plotly(df)
      df$y_display <- -df$y

      hist_ov <- histology_overlay_plotly()
      show_hist <- !is.null(hist_ov) && !is.null(hist_ov$data_uri) && isTRUE(input$curtain_show_histology)
      img_single <- if (show_hist) {
        make_plotly_histology_image(hist_ov = hist_ov, opacity = input$histology_opacity %||% 0.7)
      } else NULL
      plot_images <- if (!is.null(img_single)) list(img_single) else NULL
      spatial_ranges <- compute_spatial_ranges(df_all = df, hist_ov = hist_ov, show_hist = show_hist)
      trace_type <- if (isTRUE(show_hist)) "scatter" else "scattergl"

      plotly::plot_ly(
        data = df,
        x = ~x,
        y = ~y_display,
        type = trace_type,
        mode = "markers",
        name = paste0(side_tag, ": ", layer_res$label),
        marker = list(
          color = ~colour,
          size = input$pt_radius %||% 6,
          opacity = input$pt_opacity %||% 0.85
        ),
        text = ~paste0("ID: ", id, "<br>", side_tag, " (", layer_res$label, "): ", value),
        hoverinfo = "text",
        source = source_id
      ) |>
        plotly::layout(
          images = plot_images,
          showlegend = FALSE,
          plot_bgcolor = "rgba(0,0,0,0)",
          paper_bgcolor = "rgba(0,0,0,0)",
          margin = list(l = 10, r = 10, t = 10, b = 10),
          xaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, range = spatial_ranges$x),
          yaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, range = spatial_ranges$y,
                       scaleanchor = "x", scaleratio = 1)
        )
    }

    output$curtain_plot_a <- plotly::renderPlotly({
      .render_curtain_layer(input$curtain_layer_a, "A", ns("curtain_a_src"))
    })

    output$curtain_plot_b <- plotly::renderPlotly({
      .render_curtain_layer(input$curtain_layer_b, "B", ns("curtain_b_src"))
    })

    output$spatial_dual_scale_plot <- renderPlot({
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      validate(need(is.data.frame(df) && nrow(df) > 0L,
                    "Load a spatial dataset to render Dual-Scale & Niche Hulls."))
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
      validate(need(!is.na(x_c) && !is.na(y_c), "Spatial coordinates (x/y) not found."))
      num_cols <- setdiff(names(df)[vapply(df, is.numeric, logical(1))], c(x_c, y_c))
      sig_a <- if (nzchar(input$dual_signal_a %||% "") && input$dual_signal_a %in% names(df)) input$dual_signal_a else if (length(num_cols) > 0L) num_cols[1L] else names(df)[vapply(df, is.numeric, logical(1))][1L]
      sig_b <- if (nzchar(input$dual_signal_b %||% "") && input$dual_signal_b %in% names(df)) input$dual_signal_b else if (length(num_cols) >= 2L) num_cols[2L] else sig_a
      nc <- if (nzchar(input$dual_niche_col %||% "") && input$dual_niche_col %in% names(df)) input$dual_niche_col else NULL
      ts_spatial_dual_scale_plot(df, x_col = x_c, y_col = y_c,
                                 signal_a_col = sig_a, signal_b_col = sig_b,
                                 niche_col = nc) +
        ggplot2::coord_fixed(ratio = 1) +
        ggplot2::theme(plot.margin = ggplot2::margin(6, 6, 6, 6))
    }, height = 500, res = 96)

    output$spatial_ext_view_plot <- renderPlot({
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      validate(need(is.data.frame(df) && nrow(df) > 0L,
                    .tr("Chargez un jeu spatial pour afficher Voronoi / Hexbin / Multi-Grid.")))
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
      validate(need(!is.na(x_c) && !is.na(y_c), .tr("Coordonnées spatiales (x/y) introuvables.")))
      mode <- input$ext_view_mode %||% "voronoi"
      num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
      num_cols <- setdiff(num_cols, c(x_c, y_c))
      fill_c <- input$ext_fill_col %||% ""
      if (!nzchar(fill_c) || !(fill_c %in% names(df))) {
        fill_c <- if (length(num_cols) > 0L) num_cols[1L] else setdiff(names(df), c(x_c, y_c))[1L]
      }
      p_ext <- if (identical(mode, "voronoi")) {
        req(exists("ts_plot_spatial_voronoi", mode = "function"))
        validate(need(!is.na(fill_c) && fill_c %in% names(df), .tr("Aucune colonne de remplissage disponible.")))
        ts_plot_spatial_voronoi(df, fill_col = fill_c, x_col = x_c, y_col = y_c)
      } else if (identical(mode, "hexbin")) {
        req(exists("ts_plot_spatial_hexbin", mode = "function"))
        ts_plot_spatial_hexbin(df, x_col = x_c, y_col = y_c, bins = as.integer(input$ext_bins %||% 30L))
      } else if (identical(mode, "multigrid")) {
        req(exists("ts_plot_spatial_multi_grid", mode = "function"))
        validate(need(!is.na(fill_c) && fill_c %in% names(df), .tr("Aucune colonne numérique disponible pour Multi-Grid.")))
        samp_c <- intersect(c("sample_id", "sample", "orig.ident", "slice"), names(df))[1L]
        if (is.na(samp_c)) {
          df$.ts_sample_id <- "Sample 1"
          samp_c <- ".ts_sample_id"
        }
        ts_plot_spatial_multi_grid(df, value_col = fill_c, sample_col = samp_c, x_col = x_c, y_col = y_c)
      } else {
        req(exists("ts_spatial_composite_score", mode = "function"),
            exists("ts_plot_spatial_composite_score", mode = "function"))
        mat_cols <- head(num_cols, 6L)
        validate(need(length(mat_cols) >= 2L, .tr("Colonnes numériques insuffisantes pour Composite Score.")))
        mat <- t(as.matrix(df[, mat_cols, drop = FALSE]))
        colnames(mat) <- rownames(df)
        sc <- ts_spatial_composite_score(mat, genes = rownames(mat), method = "z_score")
        ts_plot_spatial_composite_score(df, score_res = sc, x_col = x_c, y_col = y_c)
      }
      p_ext +
        (if (identical(mode, "voronoi") || identical(mode, "hexbin")) ggplot2::coord_fixed(ratio = 1) else NULL) +
        ggplot2::theme(plot.margin = ggplot2::margin(6, 6, 6, 6))
    }, height = 500, res = 96)

    output$spatial_stier_core_plot <- renderPlot({
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      validate(need(is.data.frame(df) && nrow(df) > 1L,
                    .tr("Chargez un jeu spatial pour afficher les vues de densité, ROI et QC FOV.")))
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
      mode <- input$stier_sp_mode %||% "auto_density"
      num_cols <- setdiff(names(df)[vapply(df, is.numeric, logical(1L))], c(x_c, y_c))
      raw_cat_cols <- setdiff(names(df)[!vapply(df, is.numeric, logical(1L))], c(x_c, y_c))
      id_pat <- "^(barcode|barcodes|cell_id|spot_id|cell|spot|id|rowname|rownames|X|\\.\\.\\..*)$"
      max_levels <- max(2L, min(30L, floor(nrow(df) * 0.5)))
      cat_cols <- raw_cat_cols[
        !grepl(id_pat, raw_cat_cols, ignore.case = TRUE) &
        vapply(raw_cat_cols, function(nm) {
          ux <- unique(df[[nm]])
          ux <- ux[!is.na(ux) & nzchar(as.character(ux))]
          length(ux) >= 1L && length(ux) <= max_levels
        }, logical(1L))
      ]
      pref_cat <- intersect(c("cluster", "seurat_clusters", "cell_type", "celltype", "domain", "niche", "annotation", "group", "sample_id", "sample", "slice"), cat_cols)
      if (length(pref_cat) > 0L) {
        cat_cols <- c(pref_cat, setdiff(cat_cols, pref_cat))
      }

      p_stier <- if (identical(mode, "auto_density")) {
        req(exists("ts_plot_spatial_auto_density", mode = "function"))
        validate(need(!is.na(x_c) && !is.na(y_c), .tr("Coordonnées spatiales (x/y) introuvables.")))
        c_col <- if (length(cat_cols) > 0L) cat_cols[1L] else if (length(num_cols) > 0L) num_cols[1L] else NULL
        thr <- as.integer(input$stier_sp_threshold %||% 5000L)
        ts_plot_spatial_auto_density(df, x_col = x_c, y_col = y_c, color_col = c_col, threshold = thr)
      } else if (identical(mode, "concentric_roi")) {
        req(exists("ts_spatial_concentric_infiltration", mode = "function"),
            exists("ts_plot_spatial_concentric_infiltration", mode = "function"))
        validate(need(!is.na(x_c) && !is.na(y_c), .tr("Coordonnées spatiales (x/y) introuvables.")))
        roi_sel <- tryCatch(roi_ids(), error = function(e) NULL)
        if (!is.null(roi_sel) && length(roi_sel) > 0L && length(roi_sel) < nrow(df)) {
          df$.ts_in_roi <- rownames(df) %in% roi_sel | seq_len(nrow(df)) %in% roi_sel
        } else {
          cx <- stats::median(df[[x_c]], na.rm = TRUE)
          cy <- stats::median(df[[y_c]], na.rm = TRUE)
          rad <- sqrt((df[[x_c]] - cx)^2 + (df[[y_c]] - cy)^2)
          df$.ts_in_roi <- rad <= stats::quantile(rad, 0.35, na.rm = TRUE)
        }
        grp_col <- if (length(cat_cols) > 0L) cat_cols[1L] else NULL
        res <- ts_spatial_concentric_infiltration(
          df, roi_col = ".ts_in_roi", roi_value = TRUE,
          x_col = x_c, y_col = y_c, group_col = grp_col, n_bins = 10L
        )
        ts_plot_spatial_concentric_infiltration(res, metric = "density")
      } else if (identical(mode, "treemap")) {
        req(exists("ts_spatial_treemap_layout", mode = "function"),
            exists("ts_plot_spatial_treemap", mode = "function"))
        validate(need(length(cat_cols) >= 1L, .tr("Aucune colonne catégorielle disponible pour Treemap.")))
        p_col <- cat_cols[1L]
        c_col <- if (length(cat_cols) >= 2L) cat_cols[2L] else NULL
        lay <- ts_spatial_treemap_layout(df, parent_col = p_col, child_col = c_col)
        ts_plot_spatial_treemap(lay)
      } else {
        req(exists("ts_spatial_qc_outlier_strip", mode = "function"),
            exists("ts_plot_spatial_qc_outlier_strip", mode = "function"))
        validate(need(length(num_cols) >= 1L, .tr("Aucune colonne numérique disponible pour QC FOV.")))
        fov_c <- intersect(c("fov", "FOV", "sample_id", "sample", "orig.ident", "slice"), names(df))[1L]
        if (is.na(fov_c)) fov_c <- NULL
        neg_cols <- grep("neg|blank|ctrl|control|codeword", num_cols, ignore.case = TRUE, value = TRUE)
        res <- ts_spatial_qc_outlier_strip(
          df, fov_col = fov_c, metric_cols = head(num_cols, 6L),
          neg_probe_cols = neg_cols, z_thresh = as.numeric(input$stier_sp_zthresh %||% 2.5)
        )
        ts_plot_spatial_qc_outlier_strip(res)
      }
      if (mode %in% c("auto_density", "concentric_roi")) {
        p_stier <- p_stier + ggplot2::coord_fixed(ratio = 1)
      }
      p_stier + ggplot2::theme(plot.margin = ggplot2::margin(6, 6, 6, 6))
    }, height = 500, res = 96)

    # ── Wave 2 Spatial S-Tier Extensions (SP-02, SP-05, SP-07, SP-11) ────────
    output$sp_ext_boundaries_plot <- renderPlot({
      global_data$language
      req(exists("ts_plot_spatial_boundaries", mode = "function"))
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      validate(need(
        is.data.frame(df) && nrow(df) > 0L,
        .tr("Chargez un jeu spatial pour afficher les frontières cellule/noyau.")
      ))
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
      validate(need(!is.na(x_c) && !is.na(y_c), .tr("Coordonnées spatiales (x/y) introuvables.")))
      if (nrow(df) > 1500L) {
        set.seed(42L)
        df <- df[sample.int(nrow(df), 1500L), , drop = FALSE]
      }
      fill_c <- if ("value" %in% names(df) && any(!is.na(df$value))) {
        "value"
      } else if ("cluster" %in% names(df) && any(!is.na(df$cluster))) {
        "cluster"
      } else {
        NULL
      }
      c_rad <- suppressWarnings(as.numeric(input$sp_ext_cell_radius %||% 1.0)[1L])
      validate(need(is.finite(c_rad) && c_rad > 0, .tr("Le rayon cellule doit être strictement positif.")))
      n_rat <- suppressWarnings(as.numeric(input$sp_ext_nucleus_ratio %||% 0.45)[1L])
      validate(need(is.finite(n_rat) && n_rat > 0 && n_rat < 1, .tr("Le ratio noyau doit être compris entre 0 et 1.")))
      ts_plot_spatial_boundaries(
        coords = df,
        fill_col = fill_c,
        mode = input$sp_ext_boundary_mode %||% "both",
        x_col = x_c,
        y_col = y_c,
        cell_radius = c_rad,
        nucleus_ratio = n_rat
      )
    }, res = 100)

    output$sp_ext_intensity_hist_plot <- renderPlot({
      global_data$language
      req(exists("ts_plot_spatial_intensity_hist", mode = "function"))
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      validate(need(
        is.data.frame(df) && nrow(df) > 0L,
        .tr("Chargez un jeu spatial pour afficher l'histogramme d'intensité.")
      ))
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
      vals <- if ("value" %in% names(df) && is.numeric(df$value) && any(is.finite(df$value))) {
        df$value
      } else {
        num_cols <- setdiff(names(df)[vapply(df, is.numeric, logical(1L))], c(x_c, y_c))
        validate(need(length(num_cols) >= 1L, .tr("Aucune variable numérique disponible pour l'histogramme.")))
        df[[num_cols[1L]]]
      }
      sc <- input$sp_ext_hist_scale %||% "linear"
      if (identical(sc, "log10")) {
        validate(need(any(is.finite(vals) & vals > 0), .tr("Aucune valeur strictement positive disponible pour l'échelle log10.")))
      } else {
        validate(need(any(is.finite(vals)), .tr("Aucune valeur numérique finie disponible pour l'histogramme.")))
      }
      wlow_raw <- suppressWarnings(as.numeric(input$sp_ext_hist_wlow %||% NA_real_)[1L])
      whigh_raw <- suppressWarnings(as.numeric(input$sp_ext_hist_whigh %||% NA_real_)[1L])
      wlow <- if (is.finite(wlow_raw)) wlow_raw else NULL
      whigh <- if (is.finite(whigh_raw)) whigh_raw else NULL
      if (!is.null(wlow) && !is.null(whigh)) {
        validate(need(wlow <= whigh, .tr("Le seuil bas doit être inférieur ou égal au seuil haut.")))
      }
      if (identical(sc, "log10")) {
        if (!is.null(wlow)) validate(need(wlow > 0, .tr("Le seuil bas doit être > 0 en échelle log10.")))
        if (!is.null(whigh)) validate(need(whigh > 0, .tr("Le seuil haut doit être > 0 en échelle log10.")))
      }
      bins <- suppressWarnings(as.integer(input$sp_ext_hist_bins %||% 40L)[1L])
      if (!is.finite(bins) || is.na(bins)) bins <- 40L
      ts_plot_spatial_intensity_hist(
        values = vals,
        scale = sc,
        window_low = wlow,
        window_high = whigh,
        bins = bins
      )
    }, res = 100)

    output$sp_ext_obsset_summary <- renderText({
      global_data$language
      req(exists("ts_spatial_obsset_boolean", mode = "function"))
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      validate(need(
        is.data.frame(df) && nrow(df) > 0L,
        .tr("Chargez un jeu spatial pour évaluer les ensembles booléens.")
      ))
      op <- input$sp_ext_bool_op %||% "AND"
      parse_ids <- function(txt) {
        s <- trimws(as.character(txt %||% "")[1L])
        if (!nzchar(s)) return(character(0))
        parts <- trimws(unlist(strsplit(s, ",", fixed = TRUE), use.names = FALSE))
        unique(parts[nzchar(parts)])
      }
      set_a <- parse_ids(input$sp_ext_bool_set_a)
      set_b <- parse_ids(input$sp_ext_bool_set_b)
      all_ids <- if ("id" %in% names(df)) as.character(df$id) else as.character(seq_len(nrow(df)))
      if (length(set_a) > 0L || length(set_b) > 0L) {
        sets_list <- Filter(function(x) length(x) > 0L, list(set_a, set_b))
        res <- ts_spatial_obsset_boolean(sets_list, op = op, universe = all_ids)
        src_note <- .tr("Source : IDs saisis manuellement")
      } else {
        x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
        y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
        validate(need(!is.na(x_c) && !is.na(y_c), .tr("Coordonnées spatiales (x/y) introuvables.")))
        mask_a <- is.finite(df[[x_c]]) & df[[x_c]] >= stats::median(df[[x_c]], na.rm = TRUE)
        mask_b <- is.finite(df[[y_c]]) & df[[y_c]] >= stats::median(df[[y_c]], na.rm = TRUE)
        res <- ts_spatial_obsset_boolean(list(mask_a, mask_b), op = op)
        src_note <- .tr("Source : quadrants par défaut (x >= médiane, y >= médiane)")
      }
      pct <- if (length(all_ids) > 0L) (100 * res$n_selected / length(all_ids)) else 0
      paste(
        src_note,
        sprintf("Opérateur : %s | Ensembles : %d", res$op, res$n_sets),
        sprintf("Sélectionnés : %d / %d (%.1f%%)", res$n_selected, length(all_ids), pct),
        sep = "\n"
      )
    })

    sp_ext_bookmark_rv <- reactiveVal(NULL)

    observeEvent(input$sp_ext_btn_bookmark_encode, {
      req(exists("ts_spatial_bookmark_encode", mode = "function"),
          exists("ts_spatial_bookmark_decode", mode = "function"))
      state <- list(
        color_by = input$color_by %||% "qc",
        color_palette = input$color_palette %||% "default",
        pt_radius = as.numeric(input$pt_radius %||% 6),
        pt_opacity = as.numeric(input$pt_opacity %||% 0.85),
        boundary_mode = input$sp_ext_boundary_mode %||% "both",
        hist_scale = input$sp_ext_hist_scale %||% "linear",
        obsset_op = input$sp_ext_bool_op %||% "AND"
      )
      enc <- tryCatch(ts_spatial_bookmark_encode(state), error = function(e) {
        sp_ext_bookmark_rv(list(error = conditionMessage(e)))
        NULL
      })
      req(!is.null(enc))
      updateTextInput(session, "sp_ext_bookmark_input", value = enc)
      dec <- tryCatch(ts_spatial_bookmark_decode(enc), error = function(e) NULL)
      sp_ext_bookmark_rv(list(encoded = enc, decoded = dec, error = NULL))
    })

    observeEvent(input$sp_ext_btn_bookmark_decode, {
      req(exists("ts_spatial_bookmark_decode", mode = "function"))
      raw_txt <- trimws(as.character(input$sp_ext_bookmark_input %||% "")[1L])
      if (!nzchar(raw_txt)) {
        sp_ext_bookmark_rv(list(error = .tr("Veuillez saisir ou encoder un signet URL-safe.")))
        return()
      }
      dec <- tryCatch(ts_spatial_bookmark_decode(raw_txt), error = function(e) {
        sp_ext_bookmark_rv(list(error = conditionMessage(e)))
        NULL
      })
      req(!is.null(dec))
      sp_ext_bookmark_rv(list(encoded = raw_txt, decoded = dec, error = NULL))
    })

    output$sp_ext_bookmark_output <- renderText({
      global_data$language
      info <- sp_ext_bookmark_rv()
      if (is.null(info)) {
        return(.tr("Cliquez sur 'Encoder la vue actuelle' pour générer un signet URL-safe."))
      }
      if (!is.null(info$error) && nzchar(info$error)) {
        return(paste0(.tr("Erreur signet : "), info$error))
      }
      dec_lines <- if (is.list(info$decoded) && length(info$decoded) > 0L) {
        paste(sprintf("  %s = %s", names(info$decoded), vapply(info$decoded, function(v) paste(as.character(v), collapse = ","), character(1L))), collapse = "\n")
      } else {
        "  (empty)"
      }
      paste(
        sprintf("Signet (%d car.) : %s", nchar(info$encoded), info$encoded),
        .tr("État décodé :"),
        dec_lines,
        sep = "\n"
      )
    })

    # ── Wave 1 A-Minus Spatial Extensions (AM-SP-07 Deconv Pies, AM-SP-11 QV) ──
    output$sp_ext_deconv_pies_plot <- renderPlot({
      global_data$language
      req(exists("ts_plot_spatial_deconv_pies", mode = "function"))
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      validate(need(
        is.data.frame(df) && nrow(df) > 0L,
        .tr("Chargez un jeu spatial pour afficher les camemberts de déconvolution.")
      ))
      props <- shared_rv$deconv_props
      validate(need(
        is.data.frame(props) && nrow(props) > 0L && ncol(props) >= 2L,
        .tr("Lancez d'abord la déconvolution pour générer les proportions cellulaires par spot.")
      ))
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
      validate(need(!is.na(x_c) && !is.na(y_c), .tr("Coordonnées spatiales (x/y) introuvables.")))
      id_vec <- if ("id" %in% names(df)) as.character(df$id) else rownames(df)
      p_ids <- if ("id" %in% names(props)) as.character(props$id) else rownames(props)
      ct_cols <- setdiff(names(props), "id")
      ct_cols <- ct_cols[vapply(props[ct_cols], is.numeric, logical(1L))]
      validate(need(length(ct_cols) >= 1L, .tr("Aucune colonne numérique de type cellulaire dans deconv_props.")))
      common <- intersect(id_vec, p_ids)
      validate(need(length(common) >= 1L, .tr("Aucun identifiant de spot commun entre coordonnées et déconvolution.")))
      idx_c <- match(common, id_vec)
      idx_p <- match(common, p_ids)
      coords_sub <- data.frame(
        x = as.numeric(df[[x_c]][idx_c]),
        y = as.numeric(df[[y_c]][idx_c]),
        row.names = common,
        stringsAsFactors = FALSE
      )
      prop_mat <- as.matrix(props[idx_p, ct_cols, drop = FALSE])
      rownames(prop_mat) <- common
      max_sp <- suppressWarnings(as.integer(input$sp_ext_pie_max_spots %||% 400L)[1L])
      if (!is.finite(max_sp) || max_sp < 20L) max_sp <- 400L
      if (nrow(coords_sub) > max_sp) {
        sub_i <- unique(as.integer(round(seq.int(1L, nrow(coords_sub), length.out = max_sp))))
        coords_sub <- coords_sub[sub_i, , drop = FALSE]
        prop_mat <- prop_mat[sub_i, , drop = FALSE]
      }
      ts_plot_spatial_deconv_pies(
        coords_df = coords_sub,
        prop_mat = prop_mat,
        title = .tr("Carte en camemberts de déconvolution")
      )
    }, res = 100)

    .sp_ext_qv_res <- reactive({
      req(exists("ts_spatial_transcript_qv_qc", mode = "function"))
      tx_df <- NULL
      f_in <- input$sp_ext_qv_file
      if (!is.null(f_in) && !is.null(f_in$datapath) && nzchar(f_in$datapath) && file.exists(f_in$datapath)) {
        ext <- tolower(tools::file_ext(f_in$name %||% f_in$datapath))
        sep <- if (ext %in% c("tsv", "txt")) "\t" else ","
        tx_df <- tryCatch(
          utils::read.delim(f_in$datapath, sep = sep, stringsAsFactors = FALSE, check.names = FALSE),
          error = function(e) e
        )
        if (inherits(tx_df, "error")) return(list(error = conditionMessage(tx_df)))
      } else if (!is.null(global_data$spatial_obj$transcripts) &&
                 is.data.frame(global_data$spatial_obj$transcripts)) {
        tx_df <- global_data$spatial_obj$transcripts
      } else {
        return(list(error = .tr("Importez une table de transcrits CSV/TSV (colonnes qv et feature_name) pour le QC QV.")))
      }
      qv_col <- intersect(c("qv", "QV", "qual", "quality"), names(tx_df))[1L]
      gene_col <- intersect(c("feature_name", "gene", "target", "feature"), names(tx_df))[1L]
      if (is.na(qv_col) || is.na(gene_col)) {
        return(list(error = .tr("Colonnes requises introuvables : qv et feature_name (ou gene).")))
      }
      tx_df[[qv_col]] <- suppressWarnings(as.numeric(tx_df[[qv_col]]))
      qv_thr <- suppressWarnings(as.numeric(input$sp_ext_qv_thresh %||% 20)[1L])
      if (!is.finite(qv_thr)) qv_thr <- 20
      b_pat <- as.character(input$sp_ext_qv_blank_pat %||% "(?i)^(NegControl|Blank|BLANK_|Unassigned|DEPRECATED)")[1L]
      res <- tryCatch(
        ts_spatial_transcript_qv_qc(
          tx_df = tx_df,
          qv_col = qv_col,
          gene_col = gene_col,
          qv_thresh = qv_thr,
          blank_pattern = b_pat
        ),
        error = function(e) e
      )
      if (inherits(res, "error")) return(list(error = conditionMessage(res)))
      list(result = res, error = NULL)
    })

    output$sp_ext_qv_qc_plot <- renderPlot({
      global_data$language
      req(exists("ts_plot_spatial_qv_qc", mode = "function"))
      st <- .sp_ext_qv_res()
      validate(need(is.null(st$error) && !is.null(st$result), st$error %||% .tr("Erreur QC QV.")))
      ts_plot_spatial_qv_qc(st$result)
    }, res = 100)

    output$sp_ext_qv_qc_summary <- renderText({
      global_data$language
      st <- .sp_ext_qv_res()
      if (!is.null(st$error)) return(st$error)
      s <- st$result$summary
      sprintf(
        "n = %d | %s : %d (%.1f%%) | QV < %g : %d (%.1f%%) | Blank : %d (%.1f%%)",
        s$n_total, .tr("Retenus"), s$n_retained, s$pct_retained,
        s$qv_thresh, s$n_low_qv, s$pct_low_qv, s$n_blank, s$pct_blank
      )
    })

    # ── Wave 1B Spatial S-Tier Controls (SP-06, SP-08..10, SP-13, SP-14) ─────
    output$sp_w1b_coordspace_out <- renderText({
      global_data$language
      req(exists("ts_spatial_coord_space", mode = "function"),
          exists("ts_spatial_toggle_link", mode = "function"))
      all_keys <- c("zoom", "gene", "selection", "layer")
      active_keys <- input$sp_w1b_link_keys %||% character(0)
      sp <- ts_spatial_coord_space(c("spatial", "embedding"), linked_keys = all_keys)
      for (k in all_keys) {
        on <- k %in% active_keys
        sp <- ts_spatial_toggle_link(sp, "spatial", k, linked = on)
        sp <- ts_spatial_toggle_link(sp, "embedding", k, linked = on)
      }
      paste(
        sprintf("Panels: %s", paste(sp$panel_ids, collapse = ", ")),
        sprintf("Linked keys: %s", if (length(active_keys) > 0L) paste(active_keys, collapse = ", ") else "(none)"),
        sep = "\n"
      )
    })

    output$sp_w1b_trimode_out <- renderText({
      global_data$language
      req(exists("ts_spatial_trimode_state", mode = "function"))
      st <- ts_spatial_trimode_state(input$sp_w1b_trimode %||% "mixed")
      sprintf(
        "mode=%s | spatial=%.0f%% (show=%s) | embedding=%.0f%% (show=%s)",
        st$mode, 100 * st$spatial_width, st$show_spatial,
        100 * st$embedding_width, st$show_embedding
      )
    })

    output$sp_w1b_coordsys_out <- renderText({
      global_data$language
      req(exists("ts_spatial_coordsys_registry", mode = "function"),
          exists("ts_spatial_apply_coordsys", mode = "function"))
      sc <- suppressWarnings(as.numeric(input$sp_w1b_scale %||% 1.0)[1L])
      if (!is.finite(sc) || sc <= 0) sc <- 1.0
      reg <- ts_spatial_coordsys_registry(list(
        raw = list(scale_x = 1, scale_y = 1),
        um_scaled = list(scale_x = sc, scale_y = sc),
        rotated_90 = list(rotation = pi / 2, scale_x = sc, scale_y = sc)
      ))
      target <- input$sp_w1b_coordsys %||% "raw"
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      if (is.data.frame(df) && nrow(df) > 0L) {
        x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
        y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
        if (!is.na(x_c) && !is.na(y_c)) {
          tr_df <- ts_spatial_apply_coordsys(utils::head(df, 200L), reg, target_sys = target, x_col = x_c, y_col = y_c)
          rx <- range(tr_df[[x_c]], na.rm = TRUE)
          ry <- range(tr_df[[y_c]], na.rm = TRUE)
          sb_txt <- ""
          if (exists("ts_spatial_scale_bar_spec", mode = "function")) {
            um_u <- suppressWarnings(as.numeric(input$scale_bar_um_per_unit %||% 1.0)[1L])
            if (!is.finite(um_u) || um_u <= 0) um_u <- 1.0
            sb <- tryCatch(
              ts_spatial_scale_bar_spec(rx, ry, units_per_coord = um_u, unit = "um",
                                        transform = reg, target_sys = target),
              error = function(e) NULL
            )
            if (!is.null(sb)) {
              sb_txt <- sprintf(" | scale_bar=%s (lin_scale=%.3g)", sb$label, sb$linear_scale)
            }
          }
          return(sprintf("coordsys=%s | x=[%.2f, %.2f] | y=[%.2f, %.2f]%s",
                         target, rx[1L], rx[2L], ry[1L], ry[2L], sb_txt))
        }
      }
      sprintf("coordsys=%s (scale=%.2f) — %s", target, sc, .tr("Chargez un jeu spatial pour apercevoir les coordonnées transformées."))
    })

    output$sp_w1b_layer_out <- renderText({
      global_data$language
      req(exists("ts_spatial_layer_stack", mode = "function"),
          exists("ts_spatial_layer_update", mode = "function"))
      stk <- ts_spatial_layer_stack()
      ln <- input$sp_w1b_layer_name %||% "points"
      vis <- isTRUE(input$sp_w1b_layer_vis)
      op <- suppressWarnings(as.numeric(input$sp_w1b_layer_opacity %||% 1.0)[1L])
      if (!is.finite(op)) op <- 1.0
      stk <- ts_spatial_layer_update(stk, name = ln, visible = vis, opacity = max(0, min(1, op)))
      lines <- vapply(stk$order, function(nm) {
        ly <- stk$layers[[nm]]
        sprintf("  %s: visible=%s opacity=%.2f", nm, ly$visible, ly$opacity)
      }, character(1L))
      paste(c("Layer stack (z-order):", lines), collapse = "\n")
    })

    .build_sp_w1b_roi_hull_plot <- function() {
      req(exists("ts_spatial_group_to_roi_polygons", mode = "function"))
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      if (!is.data.frame(df) || nrow(df) < 3L) return(NULL)
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), names(df))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), names(df))[1L]
      if (is.na(x_c) || is.na(y_c)) return(NULL)
      g_c <- if ("cluster" %in% names(df)) {
        "cluster"
      } else {
        cat_cols <- setdiff(names(df)[!vapply(df, is.numeric, logical(1L))], c(x_c, y_c, "id"))
        if (length(cat_cols) > 0L) cat_cols[1L] else NULL
      }
      if (is.null(g_c)) {
        df$.ts_roi_grp <- "All"
        g_c <- ".ts_roi_grp"
      }
      hulls <- ts_spatial_group_to_roi_polygons(df, group_col = g_c, x_col = x_c, y_col = y_c)
      p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_c]], y = .data[[y_c]], color = as.factor(.data[[g_c]]))) +
        ggplot2::geom_point(alpha = 0.55, size = 1.4) +
        ggplot2::labs(
          title = .tr("Enveloppes convexes ROI par groupe (SP-13)"),
          x = x_c,
          y = y_c,
          color = g_c,
          fill = g_c
        ) +
        ts_theme("minimal", base_size = 11)
      if (nrow(hulls) > 0L) {
        p <- p + ggplot2::geom_polygon(
          data = hulls,
          ggplot2::aes(x = .data$x, y = .data$y, group = .data$roi_id, fill = .data$group),
          alpha = 0.16,
          linewidth = 0.7,
          color = "#0F172A",
          inherit.aes = FALSE
        )
      }
      gj_polys <- sp_geojson_imported_rv()
      if (is.data.frame(gj_polys) && nrow(gj_polys) > 0L) {
        p <- p + ggplot2::geom_polygon(
          data = gj_polys,
          ggplot2::aes(x = .data$x, y = .data$y, group = .data$roi_id),
          fill = "#F59E0B", alpha = 0.20, color = "#B45309", linewidth = 0.9,
          linetype = "dashed", inherit.aes = FALSE
        )
      }
      p
    }

    output$sp_w1b_roi_hull_plot <- renderPlot({
      global_data$language
      p <- .build_sp_w1b_roi_hull_plot()
      validate(need(!is.null(p), .tr("Chargez un jeu spatial (>= 3 points) pour calculer les enveloppes convexes.")))
      p
    }, res = 100)

    output$sp_w1b_dl_svg <- downloadHandler(
      filename = function() sprintf("biomentat_spatial_roi_hulls_%s.svg", format(Sys.Date(), "%Y%m%d")),
      content = function(file) {
        req(exists("ts_spatial_export_svg", mode = "function"))
        p <- .build_sp_w1b_roi_hull_plot()
        if (is.null(p)) {
          p <- ggplot2::ggplot() +
            ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No spatial ROI hulls loaded") +
            ts_theme("void")
        }
        ts_spatial_export_svg(p, path = file, width = 8, height = 6)
      }
    )
    
    # --------------------------------------------------------------------------
    # ROI
    # --------------------------------------------------------------------------
    roi_ids <- reactiveVal(NULL)
    sp_geojson_imported_rv <- reactiveVal(NULL)

    # ── A-SP-05 (TissUUmaps 3): GeoJSON region annotations I/O ──────────────
    output$sp_w1b_dl_geojson <- downloadHandler(
      filename = function() sprintf("biomentat_spatial_rois_%s.geojson", format(Sys.Date(), "%Y%m%d")),
      content = function(file) {
        req(exists("ts_spatial_roi_to_geojson", mode = "function"),
            exists("ts_spatial_group_to_roi_polygons", mode = "function"))
        df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
        polys <- sp_geojson_imported_rv()
        if (is.null(polys) && is.data.frame(df) && nrow(df) >= 3L) {
          r_ids <- roi_ids()
          if (!is.null(r_ids) && length(r_ids) >= 3L) {
            sub_r <- df[df$id %in% r_ids, , drop = FALSE]
            sub_r$.ts_roi <- "Selected_ROI"
            polys <- ts_spatial_group_to_roi_polygons(sub_r, group_col = ".ts_roi", x_col = "x", y_col = "y")
          } else {
            g_col <- if ("cluster" %in% colnames(df) && any(!is.na(df$cluster))) "cluster" else {
              df$.ts_roi <- "All"; ".ts_roi"
            }
            polys <- ts_spatial_group_to_roi_polygons(df, group_col = g_col, x_col = "x", y_col = "y")
          }
        }
        if (is.null(polys)) {
          polys <- data.frame(roi_id = character(0), x = numeric(0), y = numeric(0), stringsAsFactors = FALSE)
        }
        ts_spatial_roi_to_geojson(polys, path = file)
      }
    )

    observeEvent(input$sp_w1b_upload_geojson, {
      fi <- input$sp_w1b_upload_geojson
      req(fi, fi$datapath, file.exists(fi$datapath),
          exists("ts_spatial_geojson_to_roi", mode = "function"))
      polys <- tryCatch(
        ts_spatial_geojson_to_roi(fi$datapath, allowed_roots = dirname(fi$datapath)),
        error = function(e) {
          showNotification(paste(.tr("Erreur:"), conditionMessage(e)), type = "error", duration = 8)
          NULL
        }
      )
      if (!is.null(polys)) {
        sp_geojson_imported_rv(polys)
        showNotification(
          sprintf("%s (%d ROI)", .tr("Régions GeoJSON importées"), length(unique(polys$roi_id))),
          type = "message", duration = 4
        )
      }
    })

    observeEvent(input$sp_w1b_apply_geojson_roi, {
      polys <- sp_geojson_imported_rv()
      req(is.data.frame(polys), nrow(polys) >= 3L,
          exists("ts_spatial_points_in_roi_geojson", mode = "function"))
      df <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      req(is.data.frame(df), nrow(df) > 0L)
      res <- tryCatch(ts_spatial_points_in_roi_geojson(df, polys, x_col = "x", y_col = "y"), error = function(e) NULL)
      if (!is.null(res) && length(res$matched_ids) > 0L) {
        linked_selection(res$matched_ids)
        roi_ids(res$matched_ids)
        showNotification(
          sprintf("%s (%d spots)", .tr("Régions GeoJSON appliquées à la sélection"), length(res$matched_ids)),
          type = "message", duration = 4
        )
      }
    })

    output$sp_w1b_geojson_status <- renderText({
      global_data$language
      polys <- sp_geojson_imported_rv()
      if (!is.data.frame(polys) || nrow(polys) == 0L) return("")
      sprintf("%s: %d ROI (%d vertices) — %s",
              .tr("Régions GeoJSON importées"),
              length(unique(polys$roi_id)), nrow(polys),
              paste(utils::head(unique(polys$roi_id), 6L), collapse = ", "))
    })

    # ── A-SP-01 (TissUUmaps 3): Spot Inspector (Raw Patch & Channel Trace) ──
    observe({
      req(global_data$spatial_obj$sketch)
      ids <- colnames(global_data$spatial_obj$sketch)
      cur <- shiny::isolate(input$spot_inspector_id) %||% ""
      sel <- if (nzchar(cur) && cur %in% ids) cur else utils::head(ids, 1L)
      updateSelectizeInput(session, "spot_inspector_id", choices = ids, selected = sel, server = TRUE)
    })

    observeEvent(
      if (is.null(global_data$spatial_obj)) NULL else tryCatch(
        suppressWarnings(plotly::event_data(
          event = "plotly_click",
          source = ns("spatial_preview_src"),
          session = session,
          priority = "event"
        )),
        error = function(e) NULL
      ),
      {
        ev <- tryCatch(
          suppressWarnings(plotly::event_data("plotly_click", source = ns("spatial_preview_src"), session = session)),
          error = function(e) NULL
        )
        if (is.data.frame(ev) && nrow(ev) >= 1L && "key" %in% colnames(ev)) {
          clicked_id <- as.character(ev$key[1L])
          if (nzchar(clicked_id)) {
            updateSelectizeInput(session, "spot_inspector_id", selected = clicked_id, server = TRUE)
          }
        }
      },
      ignoreInit = TRUE
    )

    spot_inspector_obj <- reactive({
      sid <- as.character(input$spot_inspector_id %||% "")[1L]
      req(nzchar(sid), global_data$spatial_obj$coords,
          exists("ts_spatial_spot_inspector_data", mode = "function"))
      sk <- global_data$spatial_obj$sketch
      expr_mat <- if (!is.null(sk)) {
        tryCatch({
          if (!("data" %in% SeuratObject::Layers(sk))) sk <- Seurat::NormalizeData(sk, verbose = FALSE)
          SeuratObject::LayerData(sk, layer = "data")
        }, error = function(e) NULL)
      } else NULL
      hist_ov <- tryCatch(histology_overlay(), error = function(e) NULL)
      tryCatch(
        ts_spatial_spot_inspector_data(
          spot_id = sid,
          coords = global_data$spatial_obj$coords,
          expr_mat = expr_mat,
          qc_df = shared_rv$qc_metrics,
          cluster_labels = shared_rv$cluster_labels,
          niche_labels = shared_rv$niche_labels,
          hist_ov = hist_ov,
          top_n_genes = 12L
        ),
        error = function(e) NULL
      )
    })

    output$spot_inspector_plot <- renderPlot({
      global_data$language
      obj <- spot_inspector_obj()
      validate(need(
        !is.null(obj),
        .tr("Cliquez sur un spot de la carte interactive ou choisissez un identifiant pour inspecter son patch histologique et ses canaux.")
      ))
      req(exists("ts_plot_spatial_spot_inspector", mode = "function"))
      ts_plot_spatial_spot_inspector(obj, tr = .tr)
    }, res = 100)

    output$dl_spot_inspector_csv <- downloadHandler(
      filename = function() {
        sid <- gsub("[^A-Za-z0-9_-]+", "_", as.character(input$spot_inspector_id %||% "spot")[1L])
        sprintf("spot_inspector_%s_%s.csv", sid, format(Sys.Date(), "%Y%m%d"))
      },
      content = function(file) {
        obj <- spot_inspector_obj()
        df_out <- if (!is.null(obj) && is.data.frame(obj$channel_df)) obj$channel_df else {
          data.frame(channel = character(0), spot_value = numeric(0),
                     tissue_mean = numeric(0), log2_ratio = numeric(0))
        }
        utils::write.csv(df_out, file, row.names = FALSE)
      }
    )

    # ── A-SP-04 (TissUUmaps 3): Feature Space 2D/3D <-> Tissue linked brushing
    sp_fs_feature_choices <- reactive({
      ch_vals <- character(0)
      ch_labs <- character(0)
      if (is.data.frame(shared_rv$qc_metrics)) {
        qcols <- setdiff(colnames(shared_rv$qc_metrics), "id")
        qcols <- qcols[vapply(shared_rv$qc_metrics[qcols], is.numeric, logical(1L))]
        if (length(qcols) > 0L) {
          ch_vals <- c(ch_vals, paste0("qc:", qcols))
          ch_labs <- c(ch_labs, paste0("QC: ", qcols))
        }
      }
      if (is.data.frame(shared_rv$deconv_props)) {
        dcols <- setdiff(colnames(shared_rv$deconv_props), "id")
        dcols <- dcols[vapply(shared_rv$deconv_props[dcols], is.numeric, logical(1L))]
        if (length(dcols) > 0L) {
          ch_vals <- c(ch_vals, paste0("deconv:", dcols))
          ch_labs <- c(ch_labs, paste0("Deconv: ", dcols))
        }
      }
      if (!is.null(global_data$spatial_obj$sketch)) {
        gs <- utils::head(rownames(global_data$spatial_obj$sketch), 500L)
        if (length(gs) > 0L) {
          ch_vals <- c(ch_vals, paste0("gene:", gs))
          ch_labs <- c(ch_labs, paste0("Gene: ", gs))
        }
      }
      stats::setNames(ch_vals, ch_labs)
    })

    observe({
      global_data$language
      ch <- sp_fs_feature_choices()
      if (length(ch) < 2L) return()
      cur_x <- shiny::isolate(input$sp_fs_x) %||% ""
      cur_y <- shiny::isolate(input$sp_fs_y) %||% ""
      cur_z <- shiny::isolate(input$sp_fs_z) %||% "none"
      sel_x <- if (cur_x %in% unname(ch)) cur_x else unname(ch)[1L]
      sel_y <- if (cur_y %in% unname(ch)) cur_y else unname(ch)[2L]
      ch_z <- c(stats::setNames("none", .tr("Aucun (2D)")), ch)
      sel_z <- if (cur_z %in% unname(ch_z)) cur_z else "none"
      updateSelectizeInput(session, "sp_fs_x", choices = ch, selected = sel_x, server = TRUE)
      updateSelectizeInput(session, "sp_fs_y", choices = ch, selected = sel_y, server = TRUE)
      updateSelectizeInput(session, "sp_fs_z", choices = ch_z, selected = sel_z, server = TRUE)
    })

    sp_fs_obj <- reactive({
      req(global_data$spatial_obj$coords, input$sp_fs_x, input$sp_fs_y,
          exists("ts_spatial_feature_space_df", mode = "function"))
      sk <- global_data$spatial_obj$sketch
      expr_mat <- if (!is.null(sk)) {
        tryCatch({
          if (!("data" %in% SeuratObject::Layers(sk))) sk <- Seurat::NormalizeData(sk, verbose = FALSE)
          SeuratObject::LayerData(sk, layer = "data")
        }, error = function(e) NULL)
      } else NULL
      tryCatch(
        ts_spatial_feature_space_df(
          coords = global_data$spatial_obj$coords,
          expr_mat = expr_mat,
          qc_df = shared_rv$qc_metrics,
          deconv_df = shared_rv$deconv_props,
          cluster_labels = shared_rv$cluster_labels,
          x_feat = input$sp_fs_x,
          y_feat = input$sp_fs_y,
          z_feat = input$sp_fs_z %||% "none",
          selected_ids = highlighted_ids()
        ),
        error = function(e) NULL
      )
    })

    output$sp_fs_3d_sliders_ui <- renderUI({
      fs <- sp_fs_obj()
      req(!is.null(fs), isTRUE(fs$is_3d))
      rx <- range(fs$df$fx, na.rm = TRUE)
      ry <- range(fs$df$fy, na.rm = TRUE)
      rz <- range(fs$df$fz, na.rm = TRUE)
      div(
        class = "d-flex flex-wrap gap-3 mb-2 p-2 border rounded bg-light",
        sliderInput(ns("sp_fs_x_range"), fs$x_label, min = floor(rx[1L] * 100) / 100,
                    max = ceiling(rx[2L] * 100) / 100, value = rx, width = "200px"),
        sliderInput(ns("sp_fs_y_range"), fs$y_label, min = floor(ry[1L] * 100) / 100,
                    max = ceiling(ry[2L] * 100) / 100, value = ry, width = "200px"),
        sliderInput(ns("sp_fs_z_range"), fs$z_label, min = floor(rz[1L] * 100) / 100,
                    max = ceiling(rz[2L] * 100) / 100, value = rz, width = "200px")
      )
    })

    observeEvent(input$btn_sp_fs_apply_3d, {
      fs <- sp_fs_obj()
      req(!is.null(fs), exists("ts_spatial_feature_space_brush", mode = "function"))
      ids <- ts_spatial_feature_space_brush(
        fs,
        x_range = input$sp_fs_x_range,
        y_range = input$sp_fs_y_range,
        z_range = input$sp_fs_z_range
      )
      linked_selection(ids)
    })

    observeEvent(
      if (is.null(global_data$spatial_obj)) NULL else tryCatch(
        suppressWarnings(plotly::event_data(
          event = "plotly_selected",
          source = ns("sp_fs_src"),
          session = session,
          priority = "event"
        )),
        error = function(e) NULL
      ),
      {
        ids <- selected_event_ids(ns("sp_fs_src"))
        if (length(ids) > 0L) linked_selection(ids)
      },
      ignoreInit = TRUE
    )

    observeEvent(
      if (is.null(global_data$spatial_obj)) NULL else tryCatch(
        suppressWarnings(plotly::event_data(
          event = "plotly_selected",
          source = ns("sp_fs_tissue_src"),
          session = session,
          priority = "event"
        )),
        error = function(e) NULL
      ),
      {
        ids <- selected_event_ids(ns("sp_fs_tissue_src"))
        if (length(ids) > 0L) linked_selection(ids)
      },
      ignoreInit = TRUE
    )

    output$sp_fs_plot <- plotly::renderPlotly({
      fs <- sp_fs_obj()
      validate(need(!is.null(fs), .tr("Chargez un jeu spatial pour explorer le Feature Space 2D/3D lié au tissu.")))
      req(exists("ts_plot_spatial_feature_space_plotly", mode = "function"))
      pal <- cluster_palette(fs$df$cluster)
      ts_plot_spatial_feature_space_plotly(fs, palette = pal, source = ns("sp_fs_src"))
    })

    output$sp_fs_tissue_plot <- plotly::renderPlotly({
      df <- combined_spatial_df()
      validate(need(is.data.frame(df) && nrow(df) > 0L,
                    .tr("Chargez un jeu spatial pour explorer le Feature Space 2D/3D lié au tissu.")))
      df$y_display <- -df$y
      pal <- cluster_palette(df$cluster)
      hl <- highlighted_ids()
      alphas <- if (length(hl) > 0L) ifelse(df$id %in% hl, 0.96, 0.14) else rep(0.85, nrow(df))
      hex_v <- unname(pal[as.character(df$cluster)])
      hex_v[is.na(hex_v) | !nzchar(hex_v)] <- "#475569"
      rgb_m <- grDevices::col2rgb(hex_v, alpha = FALSE)
      df$rgba_col <- sprintf("rgba(%d,%d,%d,%.3f)", rgb_m[1L, ], rgb_m[2L, ], rgb_m[3L, ], alphas)

      p <- plotly::plot_ly(
        data = df,
        x = ~x, y = ~y_display, key = ~id,
        type = "scattergl", mode = "markers",
        marker = list(color = ~rgba_col, size = input$pt_radius %||% 6),
        text = ~sprintf("ID: %s<br>Cluster: %s", id, cluster),
        hoverinfo = "text",
        source = ns("sp_fs_tissue_src")
      ) |>
        plotly::layout(
          dragmode = "lasso",
          margin = list(l = 10, r = 10, t = 10, b = 10),
          xaxis = list(title = "", zeroline = FALSE, showgrid = FALSE),
          yaxis = list(title = "", zeroline = FALSE, showgrid = FALSE, scaleanchor = "x", scaleratio = 1)
        )
      plotly::event_register(p, "plotly_selected")
    })
    
    # FIX (audit step 3.12 -- multi-echantillons dans l'onglet 4): switching
    # the active dataset (mod_spatial.R's selector) already resets shared_rv
    # (QC/clusters/deconv/ROI) and now ALSO restores/clears shared_rv$umap_df
    # centrally (see mod_spatial.R's .cacheable_fields -- feedback biologiste:
    # le sketch-UMAP se perdait a chaque changement d'echantillon). This
    # module's OWN local state -- roi_ids (indices into the PREVIOUS
    # dataset's coordinates) -- is NOT part of that cache (ROI stays tightly
    # coupled to this module's own local reactive state, not safely
    # restorable, see roi_ids below) and is still reset here explicitly.
    .spatial_viz_roi_server(
      input = input,
      output = output,
      session = session,
      global_data = global_data,
      shared_rv = shared_rv,
      roi_ids = roi_ids,
      highlighted_ids = highlighted_ids,
      combined_spatial_df = combined_spatial_df,
      histology_overlay_plotly = histology_overlay_plotly
    )
    
  })
}

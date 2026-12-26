# ==============================================================================
# modules/session/mod_help_guide.R
# Track 2b Slice 3 — Extracted from app.R server():
#   - Didactic Help Guide modal (input$help_btn)
# ==============================================================================

register_help_guide_server <- function(input, output, session, global_data) {
  observeEvent(input$help_btn, {
    .tr_h <- function(k) { tr <- global_data$i18n; if (is.null(tr)) return(k); tryCatch(.strip_i18n_html(tr$t(k)), error=function(e) k) }
    .app_ver <- if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.7.0"
    showModal(modalDialog(
      
      title = div(
        class = "d-flex justify-content-between align-items-center w-100 gap-2",
        span(paste0(.tr_h("📖 Guide d'Utilisation - Biomentat"), " ", .app_ver)),
        tags$button(type = "button", class = "btn-close",
                    `data-bs-dismiss` = "modal", `aria-label` = "Close")
      ),
      
      size = "l",
      
      easyClose = TRUE,
      
      
      
      tags$div(
        style = "max-height: 70vh; overflow-y: auto; padding-right: 6px;",
        
        h4(.tr_h("🎯 Workflow Recommandé"), style = "color: #2C3E50;"),
        
        
        
        h5(.tr_h("1️⃣ Importation des Données")),
        
        p(.tr_h("Utilisez le menu 'Import Données' pour charger vos fichiers :")),
        
        tags$ul(
          
          tags$li(.tr_h("Single-Cell: Dossiers 10X CellRanger, fichiers .rds, .h5, .h5ad")),
          
          tags$li(.tr_h("RNA Bulk: Matrices de counts (CSV/TSV) + Métadonnées optionnelles")),
          
          tags$li(.tr_h("Spatial: Visium / Xenium / CosMx — converti automatiquement en matrice BPCells sur disque + échantillon RAM (\"sketch\"). Importez plusieurs échantillons pour activer l'onglet \"5. Multi-échantillons\" (comparaison/ intégration Harmony conjointe)."))
          
        ),
        
        
        
        tags$div(class = "alert alert-info", style = "font-size: 0.9rem;",
                 
                 bsicons::bs_icon("lightbulb"), 
                 
                 .tr_h("Astuce: Pour Harmony (correction de batch), importez 2 échantillons ou plus dans l'onglet Single-Cell (ou Spatial, voir \"Multi-échantillons\").")
                 
        ),
        
        
        
        h5(.tr_h("Multi-échantillons (Single-Cell)")),
        
        tags$ul(
          
          tags$li(.tr_h("Importez plusieurs dossiers 10X / fichiers .rds / .h5 dans une même session : chaque import devient un échantillon distinct (orig.ident).")),
          
          tags$li(.tr_h("Harmony s'applique automatiquement sur l'identité d'échantillon (orig.ident) dès que ≥ 2 échantillons sont détectés (choisissez Harmony comme méthode de réduction).")),
          
          tags$li(.tr_h("Les analyses aval (pseudobulk, Milo, scCODA) exploitent l'identité d'échantillon pour éviter la pseudo-réplication."))
          
        ),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("2️⃣ Analyse Single-Cell")),
        
        p(.tr_h("Suivez le workflow numéroté dans la barre latérale :")),
        
        tags$ol(
          
          tags$li(.tr_h("Pipeline: QC → Normalisation → Réduction dimensionnelle (UMAP/PCA/t-SNE/Harmony)")),
          
          tags$li(.tr_h("Annotation: Identification automatique des types cellulaires (SingleR)")),
          
          tags$li(.tr_h("Visualisation: Choix de plots interactifs (DimPlot, Violin, Heatmap, etc.)")),
          
          tags$li(.tr_h("Marqueurs: Recherche de gènes différentiels par cluster"))
          
        ),
        
        
        
        tags$div(class = "alert alert-success", style = "font-size: 0.9rem;",
                 
                 bsicons::bs_icon("star"), 
                 
                 .tr_h("Nouvelle fonctionnalité: Cliquez directement sur un gène dans le tableau des marqueurs pour l'ajouter automatiquement à la visualisation !")
                 
        ),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("3️⃣ Analyses Bulk et Spatial")),
        
        tags$ul(
          
          tags$li(.tr_h("Bulk RNA: Analyse différentielle avec DESeq2/edgeR")),
          
          tags$li(.tr_h("Spatial: Pipeline auto (1 clic) OU QC → Clustering (BANKSY, asynchrone) → Deconvolution (RCTD/Label Transfer/STdeconvolve, asynchrone) → Visualisation spatiale → Multi-échantillons (intégration Harmony conjointe, asynchrone) → Export (paquet .zip / script R reproductible)"))
          
        ),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("💾 Gestion de la Mémoire")),
        
        p(.tr_h("Le bouton Nettoyer RAM permet de libérer la mémoire entre les analyses. Pour le Spatial, les calculs lourds (clustering, déconvolution, intégration multi-échantillons) s'exécutent dans des processus séparés (mirai).")),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("📚 Ressources")),
        
        tags$ul(
          
          tags$li(tags$a(.tr_h("Documentation Seurat"), 
                         
                         href = "https://satijalab.org/seurat/", 
                         
                         target = "_blank")),
          
          tags$li(tags$a(.tr_h("SingleR Guide"), 
                         
                         href = "https://bioconductor.org/packages/release/bioc/vignettes/SingleR/inst/doc/SingleR.html", 
                         
                         target = "_blank"))
          
        )
        
      ),
      
      
      
      footer = tagList(

        modalButton(.tr_h("Fermer"))

        # P3-ÉTAPE 1 : « Réinitialiser l'App » est DÉMÉNAGÉ dans la sidebar
        # Système (au-dessus du bouton Guide/Aide) — arbitrage opérateur ;
        # l'action (modal de confirmation -> confirm_reset) est inchangée.

      )
      
    ))
    
  })
}

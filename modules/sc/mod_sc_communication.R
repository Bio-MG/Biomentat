# =============================================================================
# mod_sc_communication.R — Communication cellule-cellule 4D-1 + 4D-2
# (Stage 11 : import et validation / Stage 12 : exploration, vues, exports)
# =============================================================================
# Stage 11 : le module ORCHESTRE uniquement — parseurs par source (CellChat
# table, CellChat objet .rds, CellPhoneDB means/pvalues), harmonisation des
# identites (exact match), QC d'import, statut canonique, provenance et
# exports residuent dans R/sc/sc_communication.R.
# Stage 12 : les vues (DotPlot, heatmap pathways, reseau circulaire,
# centralite) sont des CONSOMMATRICES pures du resultat canonique via
# R/sc/sc_communication_views.R ; les filtres sont des operations d'affichage
# (la table canonique n'est jamais modifiee) et sont capturés dans la
# provenance a l'export. Le type de score et la methode source sont affiches
# sur chaque vue — les scores de sources differentes ne sont jamais compares.
# Aucun calcul CellPhoneDB, aucune inference sur les imports, aucun matching
# flou. Depuis CC-5 le module peut aussi CALCULER (source « Calculer dans
# l'application ») : c'est le moteur R/sc/sc_communication_engine.R qui fait le
# calcul — le module ne fait qu'orchestrer, et le resultat est depose
# EXACTEMENT comme un import (regle des deux voies : meme forme, donc memes
# vues et memes exports, sans qu'aucun n'ait eu a changer).
# =============================================================================
# ⚠️ Coordination B4/freeze (2026-10-30) : ce fichier ne doit contenir AUCUNE
# affectation top-level hors ses 3 fonctions d'orchestration — gel
# test-communication-contract-freeze.R:140-145 (helper :23-35, sans filtre
# point). La carte des sous-panneaux 2F/2L (`.comm_drawer_groups`) vit donc
# EN LOCAL de fonction, en DEUX exemplaires jumelles (rendu tiroir dans
# mod_sc_communication_output_ui, observateurs de saut dans le serveur),
# égalité verrouillée par test-mod-sc-communication-ui.R — même motif que le
# defaut `comm_source` « déclaré ici ET repris par le repli serveur » (:34-36).
# =============================================================================

mod_sc_communication_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-light",
        style = "font-size:0.9em;border-left:3px solid #2980B9;",
         i18n$t("Communication cellule-cellule — import de resultats externes (CellChat / CellPhoneDB / LIANA) ou calcul CellChat / LIANA dans l'application. "),
        i18n$t("Aucun score recompose. Les scores de sources differentes ne sont pas comparables.")),

    accordion(
      id = ns("comm_config_accordion"),
      open = "comm_config_panel",
      accordion_panel(
        title = tagList(icon("sliders"), " ", i18n$t("Source des résultats")),
        value = "comm_config_panel",
    # Le moteur natif (CC-5) n'est pas un repli mais la voie NORMALE : il est
    # donc propose EN TETE et SELECTIONNE par defaut (decision utilisateur du
    # 2026-09-16). Les quatre sources d'import restent disponibles, dans leur
    # ordre d'origine. ⚠️ Le defaut est DECLARE ici ET repris par le repli
    # serveur (`input$comm_source %||% ...`) : les deux doivent rester
    # d'accord — garde test-sc-communication-engine-ui.R.
    radioButtons(ns("comm_source"), i18n$t("Source des résultats"),
                 choices = setNames(
                   c("cellchat_engine", "cellchat", "cellchat_object", "cellphonedb", "liana", "liana_engine"),
                   c(.tr_plain("Calculer dans l'application (CellChat)"),
                     .tr_plain("CellChat (table exportee)"),
                     .tr_plain("Objet CellChat (.rds, resultats deja calcules)"),
                     .tr_plain("CellPhoneDB (means.txt)"),
                     .tr_plain("LIANA (rangs agreges)"),
                     .tr_plain("Calculer dans l'application (LIANA)"))),
                 selected = "cellchat_engine"),

    conditionalPanel(
      condition = "input.comm_source == 'cellchat'", ns = ns,
      fileInput(ns("comm_cellchat_file"), i18n$t("Table CellChat exportée (CSV/TSV)"),
                accept = c(".csv", ".tsv", ".txt"), width = "100%",
                buttonLabel = i18n$t("Parcourir...")),
      div(class = "small text-muted mb-2",
          i18n$t("Colonnes attendues : source, target, ligand, receptor, prob (pathway/pval optionnels)."))
    ),

    conditionalPanel(
      condition = "input.comm_source == 'cellchat_object'", ns = ns,
      fileInput(ns("comm_cellchat_obj"), i18n$t("Objet CellChat sauvegarde (.rds)"),
                accept = c(".rds", ".RDS", ".rda", ".RData"), width = "100%",
                buttonLabel = i18n$t("Parcourir...")),
      div(class = "small text-muted mb-2",
          i18n$t("Extraction des résultats déjà calculés (net$prob) — aucune méthode CellChat n'est relancee. La colonne pathway reste vide pour cette route."))
    ),

    conditionalPanel(
      condition = "input.comm_source == 'cellphonedb'", ns = ns,
      fileInput(ns("comm_cpdb_means"), i18n$t("CellPhoneDB means.txt (requis)"),
                accept = c(".txt", ".tsv", ".csv"), width = "100%",
                buttonLabel = i18n$t("Parcourir...")),
      fileInput(ns("comm_cpdb_pvalues"), i18n$t("CellPhoneDB pvalues.txt (optionnel)"),
                accept = c(".txt", ".tsv", ".csv"), width = "100%",
                buttonLabel = i18n$t("Parcourir...")),
      div(class = "small text-muted mb-2",
          i18n$t("Format v2 : colonne interacting_pair (ligand|receptor) + une colonne par paire sender|receiver."))
    ),

    # ── CCC 7-8 route (b) : import de RANGS LIANA produits hors de l'app ────
    # Aucune inference : l'app lit une table agregee deja calculee. Deux choix
    # EXPLICITES sont exiges (mode d'agregation + colonne de rang) car ni l'un
    # ni l'autre n'est deductible du contenu du fichier.
    conditionalPanel(
      condition = "input.comm_source == 'liana'", ns = ns,
      fileInput(ns("comm_liana_file"), i18n$t("Table LIANA agregee (CSV/TSV)"),
                accept = c(".csv", ".tsv", ".txt"), width = "100%",
                buttonLabel = i18n$t("Parcourir...")),
      radioButtons(ns("comm_liana_mode"), i18n$t("Mode d'agregation LIANA (requis)"),
                   choices = setNames(c("specificity", "magnitude"),
                                      c(.tr_plain("Specificite — l'interaction est-elle spécifique de ces types cellulaires ?"),
                                        .tr_plain("Magnitude — l'interaction est-elle abondante ?"))),
                   selected = character(0)),
      selectInput(ns("comm_liana_rank"), i18n$t("Colonne de rang à importer (requis)"),
                  choices = character(0), width = "100%"),
      div(class = "small text-muted mb-2",
          i18n$t("Colonnes de rang : mean_rank, aggregate_rank ou {méthode}.rank. Dans LIANA, rang 1 = meilleur (inverse de prob) : aucun score n'est reconstitue, et les modes specificite/magnitude ne sont pas comparables entre eux."))
    ),

    # ── CC-5 : Path B — calculer CellChat DANS l'application ──────────────────
    # Le moteur (R/sc/sc_communication_engine.R) produit EXACTEMENT la meme forme
    # qu'un import (les 12 champs canoniques du contrat Stage 11) et le resultat
    # est depose au MEME endroit : toutes les vues et tous les exports sont donc
    # conserves SANS modification. Regle des deux voies : la moindre divergence
    # de forme entre import et calcul serait un BUG, pas une variante.
    conditionalPanel(
      condition = "input.comm_source == 'cellchat_engine'", ns = ns,
      selectInput(ns("comm_engine_species"), i18n$t("Espece (base ligand-recepteur)"),
                  choices = setNames(c("human", "mouse"),
                                     c(.tr_plain("Humain (CellChatDB.human)"),
                                       .tr_plain("Souris (CellChatDB.mouse)"))),
                  selected = character(0), width = "100%"),
      div(class = "small text-muted mb-2",
          i18n$t("Choix OBLIGATOIRE : la base ligand-recepteur en decoule, elle ne se devine pas à partir des données.")),
      numericInput(ns("comm_engine_seed"), i18n$t("Graine"),
                   value = TS_CELLCHAT_SEED_DEFAULT, min = 1, step = 1, width = "100%"),
      numericInput(ns("comm_engine_nboot"), i18n$t("Nombre de permutations"),
                   value = TS_CELLCHAT_NBOOT_DEFAULT, min = 1, step = 1, width = "100%"),
      div(class = "small text-muted mb-2",
          i18n$t("Les p-values viennent d'une permutation : la graine est un paramètre du calcul, elle est tracee dans la provenance. Plus de permutations = calcul plus long.")),
      selectInput(ns("comm_engine_condition_col"),
                  i18n$t("Colonne de condition (CellChat par condition)"),
                  choices = character(0), selected = character(0), width = "100%"),
      div(class = "small text-muted mb-2",
          i18n$t("Optionnel : sélectionnez une colonne de condition (≥ 2 modalités) pour calculer un objet CellChat par condition et alimenter la comparaison CC-2."))
    ),

    conditionalPanel(
      condition = "input.comm_source == 'liana_engine'", ns = ns,
      div(class = "small text-muted mb-2",
          i18n$t("LIANA natif : les résultats sont calculés par échantillon biologique.")),
      selectInput(ns("comm_liana_sample_col"), i18n$t("Colonne d'echantillon (LIANA)"),
                  choices = character(0), selected = character(0), width = "100%"),
      selectInput(ns("comm_liana_condition_col"), i18n$t("Colonne de condition (LIANA)"),
                  choices = character(0), selected = character(0), width = "100%"),
      div(class = "small text-muted mb-2",
          i18n$t("La colonne d'identites utilise le selecteur commun.")),
      selectInput(ns("comm_liana_method"), i18n$t("Methode LIANA"),
                  choices = setNames(TS_LIANA_METHOD_DEFAULT, TS_LIANA_METHOD_DEFAULT),
                  selected = TS_LIANA_METHOD_DEFAULT, width = "100%"),
      selectInput(ns("comm_liana_resource"), i18n$t("Ressource LIANA"),
                  choices = setNames(TS_LIANA_RESOURCE_DEFAULT, TS_LIANA_RESOURCE_DEFAULT),
                  selected = TS_LIANA_RESOURCE_DEFAULT, width = "100%"),
      numericInput(ns("comm_liana_seed"), i18n$t("Graine LIANA"),
                   value = TS_LIANA_SEED_DEFAULT, min = 1, step = 1, width = "100%"),
      numericInput(ns("comm_liana_min_cells"), i18n$t("Cellules minimum par echantillon"),
                   value = TS_LIANA_MIN_CELLS_DEFAULT, min = 1, step = 1, width = "100%"),
      div(class = "small text-muted mb-2",
          i18n$t("La graine et le minimum de cellules sont des paramètres du calcul et sont conservés dans la provenance.")),
      actionButton(ns("comm_compute_liana"), i18n$t("Lancer le calcul LIANA"),
                   class = "btn-primary w-100", icon = icon("cogs")),
      shinyjs::hidden(actionButton(
        ns("btn_cancel_liana"),
        i18n$t("Annuler le calcul"),
        icon = icon("stop"),
        class = "btn-outline-danger btn-sm w-100 mt-1"
      )),
      selectInput(ns("comm_active_sample"), i18n$t("Echantillon actif (LIANA)"),
                  choices = character(0), width = "100%"),
      div(class = "small text-muted mt-1", textOutput(ns("comm_collection_status")))
    ),

    hr(),
    selectInput(ns("comm_identity_column"),
                i18n$t("Colonne d'identites cellulaires (Seurat)"),
                choices = character(0), width = "100%"),
    # CQF-2 (fiche SC_COMM_QUICKFIXES_PROPOSAL_2026-11-02 §3) : indice passif
    # sous le sélecteur — purement informatif, jamais bloquant (aucun validate).
    div(class = "small text-muted mb-2",
        textOutput(ns("comm_identity_hint"))),
    div(class = "small text-muted mb-2",
        i18n$t("Harmonisation par exact match uniquement : aucun renommage de populations, labels sans correspondance listes integralement.")),
    # 3E (O28, spéc §2.17) : pointeur VISIBLE vers la surface propose/valide —
    # le constat 3E est précisément que l'échec de l'exact match restait
    # discret. Changement minimal : une ligne de plus, même style.
    div(class = "small text-muted mb-2",
        i18n$t("Correspondances proposees : sous-onglet « Harmonisation identites » (validation explicite avant application).")),
    # Le bouton d'import n'a pas de sens pour la source « calcul dans
    # l'application » : il lancerait la branche import sur une entree absente.
    conditionalPanel(
      condition = "input.comm_source == 'cellchat' || input.comm_source == 'cellchat_object' || input.comm_source == 'cellphonedb' || input.comm_source == 'liana'", ns = ns,
      actionButton(ns("comm_import"), i18n$t("Importer et valider"),
                   class = "btn-primary w-100", icon = icon("check"))
    ),
    conditionalPanel(
      condition = "input.comm_source == 'cellchat_engine'", ns = ns,
      actionButton(ns("comm_compute"), i18n$t("Lancer le calcul CellChat"),
                   class = "btn-primary w-100", icon = icon("cogs")),
      actionButton(ns("comm_compute_by_condition"),
                   i18n$t("Lancer CellChat par condition (CC-2)"),
                   class = "btn-outline-primary w-100 mt-2",
                   icon = icon("layer-group")),
      shinyjs::hidden(actionButton(
        ns("btn_cancel_cellchat"),
        i18n$t("Annuler le calcul"),
        icon = icon("stop"),
        class = "btn-outline-danger btn-sm w-100 mt-1"
      ))
    )
      )
    ),
    div(class = "small text-muted mt-1", textOutput(ns("comm_status"))),
    hr(),
    downloadButton(ns("dl_comm_table"), i18n$t("Exporter table canonique (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_filtered"), i18n$t("Exporter table filtree (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_mapping"), i18n$t("Exporter harmonisation identites (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_summary"), i18n$t("Exporter resume d'import (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_liana_manifest"), i18n$t("Exporter manifeste des echantillons (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_liana_condition_summary"), i18n$t("Exporter resume des conditions (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_centrality"), i18n$t("Exporter centralite (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_rds"), i18n$t("Exporter résultat valide (RDS)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_comm_graphml"), i18n$t("Exporter reseau (GraphML)"), class = "btn-sm btn-outline-info w-100 mt-1"),
    downloadButton(ns("dl_comm_sif"), i18n$t("Exporter reseau (SIF)"), class = "btn-sm btn-outline-info w-100 mt-1")
  )
}

mod_sc_communication_output_ui <- function(id) {
  ns <- NS(id)
  # 2F (O28, spéc §2.14) + 2L (O28, spéc §2.23 point 2) : carte des 14
  # sous-panneaux CCC en 4 groupes thématiques — consommée par le tiroir
  # offcanvas (boutons de saut 2L) ; les mêmes groupes structurent le navset
  # via les `value` ASCII explicites posés plus bas. ⚠️ JUMELLE : la même
  # carte est redéclarée EN LOCAL dans mod_sc_communication_server (pas de
  # constante top-level — gel test-communication-contract-freeze.R:140-145) ;
  # toute modification doit être faite AUX DEUX endroits — égalité verrouillée
  # par test-mod-sc-communication-ui.R. Ordre INTERNE du groupe 3 : l'ordre
  # physique du code est conservé (Schema source → Harmonisation identites →
  # QC import) — la surface 3E/B5 (« Harmonisation identites ») n'est pas
  # déplacée.
  .comm_drawer_groups <- list(
    "Exploration des interactions" = list(
      list(value = "ccc_tab_interactions", label = "Table interactions"),
      list(value = "ccc_tab_table_filtres", label = "Table (filtres)"),
      list(value = "ccc_tab_dotplot", label = "DotPlot"),
      list(value = "ccc_tab_heatmap", label = "Heatmap pathways"),
      list(value = "ccc_tab_reseau", label = "Réseau"),
      list(value = "ccc_tab_centralite", label = "Centralité"),
      list(value = "ccc_tab_comparaison", label = "Comparaison")),
    "Contextes multi-modaux" = list(
      list(value = "ccc_tab_spatial", label = "Contexte spatial"),
      list(value = "ccc_tab_trajectoire", label = "Contexte trajectoire"),
      list(value = "ccc_tab_velocite", label = "Contexte vélocité"),
      list(value = "ccc_tab_perturbation", label = "Perturbation (in silico)"),
      list(value = "ccc_tab_nichenet", label = "NicheNet (cibles)"),
      list(value = "ccc_tab_synthese", label = "Synthèse multi-modale")),
    "Traçabilité & qualité" = list(
      list(value = "ccc_tab_schema", label = "Schema source"),
      list(value = "ccc_tab_harmonisation", label = "Harmonisation identites"),
      list(value = "ccc_tab_qc_import", label = "QC import")),
    "Documentation & méthodes" = list(
      list(value = "ccc_tab_limites", label = "Limites"))
  )
  card(
    full_screen = TRUE,
    # 2L (O28, spéc §2.23 point 2 — re-scopé par le re-sweep 1920×1080 du
    # 2026-10-30 : la rétractabilité de la sidebar existe déjà en natif bslib,
    # sonde 420→0→420 px) : pastille ouvrant le tiroir offcanvas secondaire
    # (navigation panneaux + résumé de filtrage) SANS replier la sidebar ni
    # dérouler l'accordéon de filtres 2I. Arbitrage avec 2I : les filtres
    # restent dans l'accordéon (une seule instance), le tiroir ne les duplique
    # pas — il porte le résumé et l'accès direct aux panneaux.
    card_header(
      div(class = "d-flex justify-content-between align-items-center gap-2",
          tags$span(i18n$t("Communication cellule-cellule — résultats importés")),
          tags$button(type = "button",
                      class = "btn btn-sm btn-outline-secondary flex-shrink-0",
                      `data-bs-toggle` = "offcanvas",
                      `data-bs-target` = paste0("#", ns("comm_drawer")),
                      `aria-controls` = ns("comm_drawer"),
                      icon("list-ul"), " ", i18n$t("Navigation & filtres")))
    ),
    # ── Filtres d'affichage (operations d'affichage, captures en provenance
    # a l'export — la table canonique du resultat n'est jamais modifiee) ────
    # 2I (O28, spéc §2.20 point 1) : la zone de filtres STATIQUE (couche L4 du
    # goulot vertical : 276 px mesurés à 1920×1080, re-sweep du 2026-10-30,
    # bas de pile 754 px) devient un accordéon FERMÉ par défaut — ~276 px
    # rendus au boot. Les ids des inputs (comm_f_*) sont INCHANGÉS : les
    # filtres restent des opérations d'affichage, câblées à l'identique côté
    # serveur (comm_filtered), et les inputs restent lisibles panne replié.
    div(class = "m-2",
      accordion(
        id = ns("comm_filters_accordion"),
        open = FALSE,
        accordion_panel(
          title = tagList(icon("filter"), " ", i18n$t("Filtres d'interaction")),
          value = "comm_filters_panel",
          fluidRow(
            column(3, numericInput(ns("comm_f_score_min"), i18n$t("Score minimum (importé)"),
                                   value = NULL, min = 0, width = "100%")),
            column(3, numericInput(ns("comm_f_pmax"), i18n$t("P-value maximum (importée)"),
                                   value = NULL, min = 0, max = 1, width = "100%")),
            column(6, selectizeInput(ns("comm_f_pathways"), i18n$t("Pathways"),
                                     choices = character(0), multiple = TRUE,
                                     options = list(placeholder = .tr_plain("Tous"))))),
          fluidRow(
            column(3, numericInput(ns("comm_f_rank_max"), i18n$t("Rang maximum (importé)"),
                                   value = NULL, min = 0, width = "100%"))),
          fluidRow(
            column(4, selectizeInput(ns("comm_f_senders"), i18n$t("Senders"),
                                     choices = character(0), multiple = TRUE,
                                     options = list(placeholder = .tr_plain("Tous")))),
            column(4, selectizeInput(ns("comm_f_receivers"), i18n$t("Receivers"),
                                     choices = character(0), multiple = TRUE,
                                     options = list(placeholder = .tr_plain("Tous")))),
            column(4, checkboxInput(ns("comm_f_include_self"),
                                    i18n$t("Inclure les auto-interactions"), value = TRUE))),
          div(class = "small text-muted", textOutput(ns("comm_filter_summary")))
        )
      )
    ),
    # ── 2F (O28, spéc §2.14) : les 14 sous-onglets consécutifs (wrap 3 lignes
    # à 1920×1080, re-sweep du 2026-10-30 — couche L5 du goulot 2I) sont
    # regroupés en 4 nav_menu thématiques (.comm_drawer_groups, une seule
    # source de vérité). Les contenus des panneaux sont INCHANGÉS (surfaces
    # 3E/B5 « Harmonisation identites » et 2G « Limites » respectées verbatim) ;
    # les `value` ASCII explicites sont consommés par le tiroir 2L.
    # P0.4 k1/k2 (2026-11-14, mesures live 1920×1080) : géométrie de la carte.
    # Les DT passent en height="auto" + fill=FALSE — une hauteur fixe < au
    # contenu paginé (~807 px pour 15 lignes) fait DÉBORDER le wrapper
    # DataTables sur le plot voisin (chevauchements 407 px mesurés : Centralité,
    # Perturbation, Contexte vélocité). DotPlot/Heatmap passent en fill=TRUE —
    # la carte s'étire au viewport (~135 px de blanc mort mesuré sous les
    # boutons PNG/PDF sinon). Contrat verrouillé par test-mod-sc-communication-ui.R.
    navset_tab(
      id = ns("comm_tabs"),
      nav_menu(i18n$t("Exploration des interactions"),
        nav_panel(i18n$t("Table interactions"), value = "ccc_tab_interactions",
                  uiOutput(ns("comm_empty_hint")),
                  DT::dataTableOutput(ns("comm_table"), height = "auto", fill = FALSE)),
        nav_panel(i18n$t("Table (filtres)"), value = "ccc_tab_table_filtres",
                  DT::dataTableOutput(ns("comm_table_filtered"), height = "auto", fill = FALSE)),
        nav_panel(i18n$t("DotPlot"), value = "ccc_tab_dotplot",
                div(class = "m-2",
                    numericInput(ns("comm_dotplot_top_n"),
                                 i18n$t("Top N paires (DotPlot, 0 = toutes)"),
                                 value = 25L, min = 0L, max = 200L, step = 5L, width = "240px")),
                plotOutput(ns("comm_dotplot"), fill = TRUE),
                fluidRow(
                  column(6, downloadButton(ns("dl_comm_dotplot_png"), i18n$t("PNG"), class = "btn-sm btn-outline-secondary")),
                  column(6, downloadButton(ns("dl_comm_dotplot_pdf"), i18n$t("PDF"), class = "btn-sm btn-outline-secondary"))),
                tags$hr(class = "my-3"),
                div(class = "m-2",
                    h5(i18n$t("Vérification d'expression L-R (single-cell)")),
                    div(class = "small text-muted mb-2",
                        i18n$t("Vérifie la proportion et le niveau d'expression des gènes ligand/récepteur dans l'objet Seurat courant.")),
                    selectInput(ns("comm_lr_verify_pair"),
                                i18n$t("Interaction à vérifier"),
                                choices = character(0),
                                width = "100%")),
                plotOutput(ns("comm_lr_verify_plot"), height = "340px")),
      nav_panel(i18n$t("Heatmap pathways"), value = "ccc_tab_heatmap",
                div(class = "d-flex flex-wrap align-items-end gap-3 m-2",
                    numericInput(ns("comm_heatmap_top_n"),
                                 i18n$t("Top N voies (Heatmap, 0 = toutes)"),
                                 value = 25L, min = 0L, max = 200L, step = 5L, width = "240px"),
                    selectInput(ns("comm_pathway_role"), i18n$t("Rôle (voie)"),
                                choices = c("both", "outgoing", "incoming"),
                                selected = "both", width = "240px")),
                plotOutput(ns("comm_heatmap"), fill = TRUE),
                fluidRow(
                  column(6, downloadButton(ns("dl_comm_heatmap_png"), i18n$t("PNG"), class = "btn-sm btn-outline-secondary")),
                  column(6, downloadButton(ns("dl_comm_heatmap_pdf"), i18n$t("PDF"), class = "btn-sm btn-outline-secondary")))),
      nav_panel(i18n$t("Réseau"), value = "ccc_tab_reseau",
                div(class = "m-2",
                    numericInput(ns("comm_circle_top_n"),
                                 i18n$t("Top N arêtes (Réseau, 0 = toutes)"),
                                 value = 25L, min = 0L, max = 200L, step = 5L, width = "240px")),
                plotOutput(ns("comm_circle"), height = "520px"),
                fluidRow(
                  column(6, downloadButton(ns("dl_comm_circle_png"), i18n$t("PNG"), class = "btn-sm btn-outline-secondary")),
                  column(6, downloadButton(ns("dl_comm_circle_pdf"), i18n$t("PDF"), class = "btn-sm btn-outline-secondary"))),
                tags$hr(class = "my-3"),
                div(class = "m-2",
                    h5(i18n$t("Flux alluviaux (Sender -> Intermédiaire -> Receiver)")),
                    fluidRow(class = "align-items-end",
                      column(4, selectInput(ns("comm_alluvial_middle_by"),
                                            i18n$t("Tier intermédiaire"),
                                            choices = setNames(c("pathway", "ligand"),
                                                               c(.tr_plain("Voie de signalisation"),
                                                                 .tr_plain("Ligand"))),
                                            selected = "pathway",
                                            width = "100%")),
                      column(4, numericInput(ns("comm_alluvial_top_n"),
                                             i18n$t("Top N intermédiaires (Alluvial)"),
                                             value = 10L, min = 2L, max = 30L, step = 1L,
                                             width = "100%")))),
                plotOutput(ns("comm_alluvial_plot"), height = "420px"),
                fluidRow(
                  column(6, downloadButton(ns("dl_comm_alluvial_png"), i18n$t("PNG"), class = "btn-sm btn-outline-secondary")),
                  column(6, downloadButton(ns("dl_comm_alluvial_pdf"), i18n$t("PDF"), class = "btn-sm btn-outline-secondary")))),
      nav_panel(i18n$t("Centralité"), value = "ccc_tab_centralite",
                div(class = "small text-muted m-2",
                    i18n$t("Centralité dérivée du réseau, descriptive — ce n'est pas un contrôle biologique.")),
                fluidRow(class = "mx-2 align-items-center",
                  column(6, checkboxInput(ns("comm_centrality_hide_minor"),
                                          i18n$t("Masquer les rôles « minor » / inactifs"),
                                          value = FALSE)),
                  column(6, numericInput(ns("comm_centrality_top_n"),
                                         i18n$t("Top N voies (Centralité, 0 = toutes)"),
                                         value = 25L, min = 0L, max = 200L, step = 5L, width = "240px"))),
                # P0.4 harmonisation (2026-11-14, demande opérateur) : plot
                # AU-DESSUS de la table — synthèse graphique d'abord, détail
                # tabulaire ensuite (règle homogène sur tous les panneaux
                # mixtes de la carte ; verrou test-mod-sc-communication-ui.R).
                # CC-1 : dot plot des rôles (voie × groupe) — affiché quand les
                # rôles CellChat du moteur sont présents, message i18n sinon.
                plotOutput(ns("comm_centrality_plot"), height = "420px"),
                DT::dataTableOutput(ns("comm_centrality"), height = "auto", fill = FALSE),
                div(class = "mt-3",
                    plotOutput(ns("comm_centrality_quadrant_plot"), height = "420px"))),
      # CC-2 (O34/D3) : comparaison inter-conditions des runs CellChat de
      # session (mergeCellChat + rankNet + similarité). Conditionnée à ≥ 2
      # runs complets dans le registre (message i18n propre sinon) — fiche
      # CCC 2026-11-03 §CC-2, voie drawer D2.
      nav_panel(i18n$t("Comparaison"), value = "ccc_tab_comparaison",
                div(class = "small text-muted m-2",
                    i18n$t("Comparaison inter-conditions (CC-2) : au moins 2 runs CellChat complets de cette session sont requis. Les objets retenus sont amputés de la matrice brute (@data) — les vues comparatives n'en dépendent pas.")),
                uiOutput(ns("ccc_comp_selector_ui")),
                div(class = "mx-2",
                    checkboxInput(ns("ccc_comp_lift"),
                                  i18n$t("Aligner automatiquement les groupes (liftCellChat, CC-3)"),
                                  value = TRUE)),
                actionButton(ns("btn_ccc_compare"), i18n$t("Lancer la comparaison"),
                             class = "btn-primary btn-sm m-2", icon = icon("scale-balanced")),
                uiOutput(ns("ccc_comp_warnings_ui")),
                h6(i18n$t("Flux d'information par voie (@netP$prob — équivalent rankNet)"), class = "m-2 text-muted"),
                plotOutput(ns("ccc_comp_flow_plot"), height = "380px"),
                DT::dataTableOutput(ns("ccc_comp_ranknet"), height = "auto", fill = FALSE),
                h6(i18n$t("Matrice de similarité des réseaux (opt-in TS_CCC_SIMILARITY=1)"), class = "m-2 text-muted"),
                DT::dataTableOutput(ns("ccc_comp_similarity"), height = "auto", fill = FALSE),
                tags$hr(class = "my-3"),
                plotOutput(ns("ccc_cond_diff_plot"), height = "420px"),
                DT::dataTableOutput(ns("ccc_cond_diff_table"), height = "auto", fill = FALSE))
      ),
      nav_menu(i18n$t("Contextes multi-modaux"),
      # ── Contextes V1.x (roadmap CCC avancée : contrainte/ordre/contexte —
      # consommateurs purs, aucun recalcul ; docs/ROADMAP_CCC_ADVANCED.md) ──
      nav_panel(i18n$t("Contexte spatial"), value = "ccc_tab_spatial",
                mod_sc_communication_spatial_ui(ns("spatial"))),
      nav_panel(i18n$t("Contexte trajectoire"), value = "ccc_tab_trajectoire",
                mod_sc_communication_trajectory_ui(ns("trajectory"))),
      nav_panel(i18n$t("Contexte vélocité"), value = "ccc_tab_velocite",
                mod_sc_communication_velocity_ui(ns("velocity_ctx"))),
      nav_panel(i18n$t("Perturbation (in silico)"), value = "ccc_tab_perturbation",
                mod_sc_communication_perturbation_ui(ns("perturbation"))),
      nav_panel(i18n$t("NicheNet (cibles)"), value = "ccc_tab_nichenet",
                mod_sc_communication_nichenet_ui(ns("nichenet"))),
      nav_panel(i18n$t("Synthèse multi-modale"), value = "ccc_tab_synthese",
                div(class = "small text-muted border-start border-3 border-info ps-2 py-1 mb-2",
                    icon("layer-group"), " ",
                    strong(i18n$t("Convergence des contextes (filtrage exploratoire)")), " — ",
                    i18n$t("triangulation descriptive des contextes calculés (Spatial, Trajectoire, Vélocité, Perturbation) ; jamais une p-value statistique.")),
                div(class = "d-flex flex-wrap align-items-center justify-content-between gap-2 mb-2",
                    div(class = "small text-muted", textOutput(ns("synth_status"), inline = TRUE)),
                    div(class = "d-flex gap-2",
                        downloadButton(ns("synth_dl_csv"), i18n$t("Exporter CSV"),
                                       class = "btn-outline-secondary btn-sm"))),
                plotOutput(ns("synth_plot"), height = "380px"),
                div(class = "mt-3",
                    DT::dataTableOutput(ns("synth_table"), height = "auto", fill = FALSE)))
      ),
      nav_menu(i18n$t("Traçabilité & qualité"),
      nav_panel(i18n$t("Schema source"), value = "ccc_tab_schema",
                DT::dataTableOutput(ns("comm_schema"), height = "auto", fill = FALSE),
                div(class = "small text-muted mt-2", textOutput(ns("comm_schema_note")))),
      nav_panel(i18n$t("Harmonisation identites"), value = "ccc_tab_harmonisation",
                # ── 3E (O28, spéc §2.17) : surface de validation propose/valide ──
                # DT éditable pré-rempli avec les correspondances exactes et
                # suggérées (preuve par ligne : rule/distance/status/detail) ;
                # l'utilisateur édite ou vide « identite validee », puis
                # applique AVEC confirmation (modal). Rien n'est appliqué
                # sans cette validation explicite — la voie exact match
                # historique reste en vigueur tant que rien n'est validé.
                # (Région disjointe de l'onglet « Limites » — 3D, réservé B2.)
                div(class = "small text-muted m-2",
                    textOutput(ns("comm_mapping_hint"))),
                fluidRow(
                  column(4, actionButton(ns("comm_propose_identities"),
                                         i18n$t("Proposer des correspondances"),
                                         class = "btn-info btn-sm w-100",
                                         icon = icon("magic"))),
                  column(4, actionButton(ns("comm_apply_identities"),
                                         i18n$t("Appliquer le mapping valide"),
                                         class = "btn-primary btn-sm w-100",
                                         icon = icon("check")))
                ),
                br(),
                DT::dataTableOutput(ns("comm_proposals"), height = "auto", fill = FALSE),
                hr(),
                DT::dataTableOutput(ns("comm_mapping"), height = "auto", fill = FALSE)),
      nav_panel(i18n$t("QC import"), value = "ccc_tab_qc_import",
                uiOutput(ns("comm_qc")))
      ),
      nav_menu(i18n$t("Documentation & méthodes"),
      nav_panel(i18n$t("Limites"), value = "ccc_tab_limites",
                # 2G (O28) : les 5 bannières `alert-*` empilées (constat 2G,
                # packet round-7 : 1 warning, 2 info, 2 light) sont regroupées en
                # UNE carte synthétique à puces thématiques (spéc §2.15).
                # ⚠️ Coordination 3D (batch B2, 2026-10-31) : le TEXTE de la 5ᵉ
                # puce (objet RDS CellChat) ÉTAIT la bannière partagée avec le
                # constat 3D — B3 l'avait reproduite verbatim ; B2 corrige
                # désormais le drift UI/code : le moteur résout le mapping
                # ligand-receptor → pathway par appariement EXACT sur
                # @LR$LRsig (sc_communication_engine.R:260-268) et remonte un
                # engine_failure explicite quand @LR$LRsig est absent
                # (sc_communication_engine.R:238-243). L'ancien texte (« …n'est
                # pas reconstitue ») contredisait le moteur — verrou test
                # test-mod-sc-communication-ui.R mis à jour en conséquence.
                # La hiérarchie de sévérité d'origine est conservée via la
                # couleur des puces (warning > info > light).
                card(
                  id = ns("comm_attn_card"),
                  card_header(i18n$t("Points d'attention — lecture des résultats")),
                  # §H.10f (2026-11-14) : les badges longue-libellé débordaient
                  # du badge coloré (Bootstrap badge = white-space: nowrap par
                  # défaut). Class scoping : retour à la ligne DANS le badge,
                  # jamais à travers.
                  tags$style(HTML(sprintf(
                    paste0(
                      "#%1$s .ts-attn-badge { display: inline-block; white-space: normal; text-align: left; line-height: 1.35; } ",
                      "#%1$s .ts-attn-badge.bg-warning { background-color: #fff3cd !important; color: #664d03 !important; border: 1px solid #ffecb5; } ",
                      "#%1$s .ts-attn-badge.bg-info { background-color: #cff4fc !important; color: #055160 !important; border: 1px solid #b6effb; } ",
                      "#%1$s .ts-attn-badge.bg-secondary { background-color: #e2e3e5 !important; color: #2b2f32 !important; border: 1px solid #d3d6d8; }"
                    ),
                    ns("comm_attn_card")
                  ))),
                  card_body(
                    tags$ul(class = "list-unstyled m-0",
                            tags$li(class = "mb-2",
                                    tags$span(class = "badge bg-warning text-dark me-2 ts-attn-badge",
                                              "⚠️ ", i18n$t("Validité technique vs biologique")),
                                    i18n$t("Validite technique uniquement : un import valide n'implique aucune validite biologique.")),
                            tags$li(class = "mb-2",
                                    tags$span(class = "badge bg-info text-dark me-2 ts-attn-badge",
                                              "⚖️ ", i18n$t("Comparabilité des scores")),
                                    i18n$t("Les scores ne sont pas compares entre sources differentes (CellChat vs CellPhoneDB).")),
                            tags$li(class = "mb-2",
                                    tags$span(class = "badge bg-info text-dark me-2 ts-attn-badge",
                                              "🔗 ", i18n$t("Causalité")),
                                    i18n$t("Une association ligand-receptor n'etablit aucune causalite.")),
                            tags$li(class = "mb-2",
                                    tags$span(class = "badge bg-secondary text-white me-2 ts-attn-badge",
                                              "🏷️ ", i18n$t("Labels cellulaires")),
                                    i18n$t("Les labels sans correspondance exacte dans la colonne choisie sont conserves tels quels et listes — jamais renommes.")),
                            tags$li(class = "mb-0",
                                    tags$span(class = "badge bg-secondary text-white me-2 ts-attn-badge",
                                              "🧬 ", i18n$t("Objets RDS CellChat")),
                                    # 3D (O28, spéc §2.16) : texte aligné sur le moteur —
                                    # appariement EXACT (jamais « non reconstitué ») :
                                    i18n$t("Objet CellChat (.rds) : extraction de résultats déjà calculés uniquement ; les paires ligand-receptor sont appariées EXACTEMENT sur @LR$LRsig (ligand, receptor, pathway_name) — aucune reconstruction heuristique ; un @LR$LRsig absent est remonté comme « engine_failure » explicite."))))))
      ),
    ),
    # ── 2L (O28, spéc §2.23 point 2) : tiroir offcanvas secondaire (droite) ──
    # Re-scope du re-sweep 1920×1080 (2026-10-30) : la rétractabilité sidebar
    # est déjà native (bslib collapse-toggle, sonde 420→0→420 px) — ce que le
    # constat 2L demande EN PLUS est l'accès aux panneaux SANS replier le
    # workflow. Tiroir Bootstrap 5 natif (.offcanvas.offcanvas-end, déclenché
    # par la pastille de l'en-tête de carte) : résumé de filtrage vivant +
    # sauts directs vers les 14 panneaux groupés comme en 2F. Les filtres eux-
    # mêmes ne sont PAS dupliqués (instance unique dans l'accordéon 2I).
    tags$div(
      id = ns("comm_drawer"), class = "offcanvas offcanvas-end", tabindex = "-1",
      `aria-labelledby` = ns("comm_drawer_title"),
      tags$div(class = "offcanvas-header",
               h5(id = ns("comm_drawer_title"), class = "offcanvas-title",
                  icon("list-ul"), " ", i18n$t("Navigation CCC")),
               tags$button(type = "button", class = "btn-close",
                           `data-bs-dismiss` = "offcanvas",
                           # FIX A11Y (CCC-DRAW-OPT suite, 2026-11-11) : dans un
                           # ATTRIBUT, le $t() BUILD-TIME renvoie un shiny.tag
                           # span → le HTML brut <span class="i18n"> atterrissait
                           # dans l'attribut (le shim JS i18n ne passe pas sur les
                           # attributs ; même famille que le boot-fail CQF-3
                           # 173c43e ; reporté STATUS §0 CQF-V). .tr_plain = strip
                           # span (global.R) — texte plat au build, motif des
                           # choices radioButtons plus haut.
                           `aria-label` = .tr_plain("Fermer"))),
      tags$div(class = "offcanvas-body",
        h6(i18n$t("Filtres d'interaction")),
        # P4 (CCC-DRAW-OPT 2026-11-11) : aria-live — les lecteurs d'écran
        # annoncent les changements de filtrage résumés ici.
        # P3 (CCC-DRAW-OPT suite, 2026-11-11) : le résumé du tiroir est la
        # LISTE COMPACTE serveur (uiOutput, tags$ul 2 colonnes — auto-revue
        # O3 : la phrase sprintf dense wrappe mal à 400 px). aria-live reste
        # sur le CONTAINER.
        div(class = "small text-muted", `aria-live` = "polite",
            uiOutput(ns("comm_filter_summary_drawer"))),
        hr(),
        # P1+P2 (CCC-DRAW-OPT 2026-11-11) : navigation rendue DYNAMIQUEMENT
        # (serveur, output$comm_drawer_nav) — marqueur « où suis-je ? » sur le
        # panneau courant + compteur de panneaux par groupe.
        uiOutput(ns("comm_drawer_nav"))
      )
    )
  )
}

mod_sc_communication_server <- function(id, global_data, shared_rv = NULL) {
  moduleServer(id, function(input, output, session) {
    # Passe de fix frontière (2026-11-01) — liaison C15 : le serveur appelle
    # ns() (notification comm_apply_confirm) ; sans cette liaison, l'erreur
    # « impossible de trouver la fonction "ns" » ne levait QU'À L'AFFICHAGE
    # (garde statique test-release-hardening.R C15, héritage round 7).
    ns <- session$ns
    # ── i18n proxy ──────────────────────────────────────────────────────────
    .tr <- function(key) {
      tr <- isolate(global_data$i18n)
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # ── i18n : retraduire les choix des options de résultats au changement de langue ──
    observeEvent(global_data$language, {
      updateRadioButtons(session, "comm_source",
                         choices = setNames(
                           c("cellchat_engine", "cellchat", "cellchat_object",
                             "cellphonedb", "liana", "liana_engine"),
                           c(.tr("Calculer dans l'application (CellChat)"),
                             .tr("CellChat (table exportee)"),
                             .tr("Objet CellChat (.rds, resultats deja calcules)"),
                             .tr("CellPhoneDB (means.txt)"),
                             .tr("LIANA (rangs agreges)"),
                             .tr("Calculer dans l'application (LIANA)"))))
      updateSelectInput(session, "comm_engine_species",
                        choices = setNames(
                          c("human", "mouse"),
                          c(.tr("Humain (CellChatDB.human)"),
                            .tr("Souris (CellChatDB.mouse)"))))
      updateSelectInput(session, "comm_alluvial_middle_by",
                        choices = setNames(
                          c("pathway", "ligand"),
                          c(.tr("Voie de signalisation"),
                            .tr("Ligand"))),
                        selected = input$comm_alluvial_middle_by %||% "pathway")
    }, ignoreInit = TRUE)

    # 2L (O28, spéc §2.23 point 2) : carte des sous-panneaux pour les sauts du
    # tiroir offcanvas. ⚠️ JUMELLE de la carte déclarée en local dans
    # mod_sc_communication_output_ui (pas de constante top-level — gel
    # test-communication-contract-freeze.R:140-145) ; toute modification doit
    # être faite AUX DEUX endroits — égalité verrouillée par
    # test-mod-sc-communication-ui.R.
    .comm_drawer_groups <- list(
      "Exploration des interactions" = list(
        list(value = "ccc_tab_interactions", label = "Table interactions"),
        list(value = "ccc_tab_table_filtres", label = "Table (filtres)"),
        list(value = "ccc_tab_dotplot", label = "DotPlot"),
        list(value = "ccc_tab_heatmap", label = "Heatmap pathways"),
        list(value = "ccc_tab_reseau", label = "Réseau"),
        list(value = "ccc_tab_centralite", label = "Centralité"),
        list(value = "ccc_tab_comparaison", label = "Comparaison")),
      "Contextes multi-modaux" = list(
        list(value = "ccc_tab_spatial", label = "Contexte spatial"),
        list(value = "ccc_tab_trajectoire", label = "Contexte trajectoire"),
        list(value = "ccc_tab_velocite", label = "Contexte vélocité"),
        list(value = "ccc_tab_perturbation", label = "Perturbation (in silico)"),
        list(value = "ccc_tab_nichenet", label = "NicheNet (cibles)"),
        list(value = "ccc_tab_synthese", label = "Synthèse multi-modale")),
      "Traçabilité & qualité" = list(
        list(value = "ccc_tab_schema", label = "Schema source"),
        list(value = "ccc_tab_harmonisation", label = "Harmonisation identites"),
        list(value = "ccc_tab_qc_import", label = "QC import")),
      "Documentation & méthodes" = list(
        list(value = "ccc_tab_limites", label = "Limites"))
    )

    # Libelle francais d'un etat de validite (fallback = code d'etat).
    .status_label <- function(st) {
      lab <- communication_status_labels()
      if (is.character(st) && length(st) == 1L && st %in% names(lab)) lab[[st]] else st
    }

    # Plot d'erreur standardise (message de validation exploitable).
    .error_plot <- function(e) {
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = conditionMessage(e), size = 5, colour = "red") +
        ggplot2::theme_void()
    }

    comm_state <- reactiveValues(
      result = NULL,
      object_fingerprint = NULL,
      collection = NULL,
      active_sample = NULL,
      context_cells = NULL,
      # CC-2 : registre comparatif de session — les objets CellChat retenus
      # par le moteur (champ cellchat_object) empilés par run complet, avec
      # un libellé affichable ; + le dernier résultat comparatif (rankNet/
      # similarité). Session-scoped : purgés avec l'état de résultat.
      ccc_registry = NULL,
      ccc_comparison = NULL,
      # PAS 1 (idéation saves 2026-11-17) : état LÉGER des contextes CCC —
      # paramètres de vue + sélections de paire des tiroirs
      # velocity/spatial/trajectory, écrits par chaque tiroir au calcul du
      # contexte (les params qui ONT PRODUIT le contexte affiché). JAMAIS
      # d'objet plot ni de résultat ici : au restore, les tiroirs se
      # re-paramètrent et les contextes se recalculent depuis les résultats
      # déjà sauvegardés (auto-calc Lane 3b). Miroir snapshot :
      # shared_rv$communication_ctx_view (observeEvent ci-dessous).
      ctx_view = NULL,
      ctx_results = list(spatial = NULL, trajectory = NULL,
                         velocity = NULL, perturbation = NULL)
    )
    # i18n-safe STATE : rv NULL tant qu'aucun statut métier n'a été écrit —
    # le placeholder est rendu à l'affichage dans la langue COURANTE (les deux
    # sorties ci-dessous lisent global_data$language pour re-rendre).
    comm_status_rv <- reactiveVal(NULL)

    output$comm_status <- renderText({
      # R-3bis (idiome repo, cf. mod_bulk.R fix 2026-11-06) : une sortie
      # invalidée pendant que son panneau est caché ne livre JAMAIS son
      # payload ensuite — mesuré aussi ici (achèvement async CellChat :
      # comm_table livrée, comm_status perdue). La lecture du miroir de
      # feuille active fait RE-EXÉCUTER le render quand l'opérateur navigue
      # dans le drawer — livraison garantie à l'ouverture.
      state_get(shared_rv, "comm_tabs_current")
      global_data$language                # i18n : re-rendu au changement de langue
      v <- comm_status_rv()
      if (is.null(v)) .tr("En attente d'import de résultats de communication...") else v
    })

    output$comm_empty_hint <- renderUI({
      state_get(shared_rv, "comm_tabs_current")
      global_data$language                # i18n : re-rendu au changement de langue
      if (!is.null(comm_state$result)) return(NULL)
      div(
        class = "small text-muted border-start border-3 border-secondary ps-2 py-1 mb-2",
        icon("circle-info"), " ", comm_status_rv() %||% .tr("En attente d'import de résultats de communication...")
      )
    })

    # R-3bis : publier la feuille active du drawer comm_tabs — consommée par
    # les renders des contextes (zéro voie parallèle : une seule source de
    # visibilité pour tout le drawer).
    observeEvent(input$comm_tabs, {
      shared_rv$comm_tabs_current <- input$comm_tabs
    }, ignoreNULL = TRUE)

    output$comm_collection_status <- renderText({
      collection <- comm_state$collection
      if (is.null(collection)) return(.tr("Aucune collection LIANA."))
      manifest <- liana_collection_sample_manifest(collection)
      conditions <- liana_collection_condition_summary(collection)
      .t_fmt(
        .tr("Collection LIANA : statut {status} — {n} echantillon(s), {c} condition(s)."),
        status = as.character(collection$status %||% NA_character_),
        n = nrow(manifest), c = nrow(conditions)
      )
    })

    # ── Lecture CSV/TSV explicite (check.names = FALSE : les colonnes de
    # paires CellPhoneDB "A|B" ne doivent jamais etre mangles en "A.B") ────
    .read_table_auto <- function(path) {
      ext <- tolower(tools::file_ext(path))
      read_fn <- switch(ext,
        "csv" = function(p) utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE, comment.char = ""),
        function(p) utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "")
      )
      tryCatch(read_fn(path), error = function(e) {
        stop(sprintf(
          "Lecture du fichier impossible (%s) : %s",
          basename(path), conditionMessage(e)
        ), call. = FALSE)
      })
    }

    # Garde de peremption avant tout rendu/export (etat derive du contrat).
    .check_fingerprint <- function() {
      req(global_data$sc_obj)
      req(comm_state$object_fingerprint)
      current_fp <- velocity_object_fingerprint(global_data$sc_obj)
      if (!identical(comm_state$object_fingerprint, current_fp)) {
        stale_msg <- .status_label("stale_against_current_seurat_object")
        showNotification(stale_msg, type = "error", duration = 8)
        shiny::validate(shiny::need(FALSE, stale_msg))
      }
      invisible(TRUE)
    }

    # ── Choix de la colonne d'identites, synchronise avec l'objet Seurat ───
    # UN SEUL observateur par declencheur (garde anti-duplication) : reset du
    # resultat (aucun import ne survit a un changement d'objet — resultat
    # perime par construction) + resynchronisation des choix de colonne.
    observeEvent(global_data$sc_obj, {
      .clear_result_state()
      comm_status_rv(.tr("Objet Seurat modifie : réimportez la table de communication."))
      updateSelectInput(session, "comm_identity_column", choices = character(0),
                        selected = character(0))
      updateSelectInput(session, "comm_liana_sample_col", choices = character(0),
                        selected = character(0))
      updateSelectInput(session, "comm_liana_condition_col", choices = character(0),
                        selected = character(0))
      updateSelectInput(session, "comm_engine_condition_col", choices = character(0),
                        selected = character(0))
      obj <- global_data$sc_obj
      if (is.null(obj)) return()
      meta_cols <- colnames(obj@meta.data)
      # CQF-2 (fiche SC_COMM_QUICKFIXES_PROPOSAL_2026-11-02 §3) : choix GROUPÉS
      # (optgroups natifs) — annotation SingleR EN TÊTE, puis seurat_clusters,
      # puis le reste. AUCUNE colonne retirée (principe LIANA : proposées,
      # jamais imposées) ; le défaut reste seurat_clusters (zéro changement de
      # choix). Motif d'annotation : point unique sc_communication_input.R.
      # Libellés via .tr() en variables d'appel : aucune valeur de choices
      # n'est un appel traduit (convention C13).
      updateSelectInput(session, "comm_identity_column",
                        choices = .comm_identity_choice_groups(
                          meta_cols,
                          label_annot = .tr("Annotation (SingleR)"),
                          label_clusters = .tr("Clusters"),
                          label_rest = .tr("Autres colonnes")),
                        selected = if ("seurat_clusters" %in% meta_cols) "seurat_clusters" else meta_cols[1])
      opt_choices <- c(setNames("", .tr("(aucune)")), setNames(meta_cols, meta_cols))
      default_sample <- if ("sample_id" %in% meta_cols) "sample_id" else if ("orig.ident" %in% meta_cols) "orig.ident" else ""
      cond_cands <- c("condition", "Condition", "treatment", "group", "status", "phenotype", "disease")
      cond_hit <- cond_cands[cond_cands %in% meta_cols]
      default_cond <- if (length(cond_hit) > 0L) cond_hit[1L] else ""
      updateSelectInput(session, "comm_liana_sample_col", choices = opt_choices,
                        selected = default_sample)
      updateSelectInput(session, "comm_liana_condition_col", choices = opt_choices,
                        selected = default_cond)
      updateSelectInput(session, "comm_engine_condition_col", choices = opt_choices,
                        selected = default_cond)
    }, ignoreInit = TRUE)

    # ── CQF-2 : indice passif sous le sélecteur d'identités ─────────────────
    # Si la colonne sélectionnée est numérique ou préfixée cluster, les paires
    # CellChat restent numérotées : pointer vers l'annotation SingleR. Jamais
    # bloquant (aucun validate/need — purement informatif) ; chaîne vide sinon.
    output$comm_identity_hint <- renderText({
      col <- input$comm_identity_column
      obj <- global_data$sc_obj
      if (is.null(obj) || is.null(col) || length(col) != 1L || !nzchar(col)) {
        return("")
      }
      meta <- tryCatch(obj@meta.data, error = function(e) NULL)
      if (is.null(meta) || !col %in% colnames(meta)) return("")
      if (.comm_identity_is_cluster_like(col, is.numeric(meta[[col]]))) {
        .tr(paste0(
          "Colonne de clusters \u2014 les paires seront num\u00e9rot\u00e9es. ",
          "Lancez l'annotation (SingleR) pour des types cellulaires nomm\u00e9s."))
      } else ""
    })

    # ── Colonnes de rang LIANA : proposees depuis l'en-tete du fichier ─────
    # La liste est PROPOSEE, jamais imposee : comme le mode d'agregation, le
    # choix reste explicite (aucun element preselectionne). On met en avant les
    # colonnes qui ressemblent a des rangs ; si aucune n'est reconnue, on
    # propose TOUTES les colonnes — le parseur diagnostiquera un choix
    # inexploitable plutot que d'interdire l'import.
    observeEvent(input$comm_liana_file, {
      f <- input$comm_liana_file
      tab <- if (is.null(f)) NULL else
        tryCatch(.read_table_auto(f$datapath), error = function(e) NULL)
      nms <- if (is.null(tab)) character(0) else colnames(tab)
      rank_like <- grep("(^mean_rank$)|(^aggregate_rank$)|(\\.rank$)",
                        nms, value = TRUE, ignore.case = TRUE)
      updateSelectInput(session, "comm_liana_rank",
                        choices = if (length(rank_like)) rank_like else nms,
                        selected = character(0))
    }, ignoreInit = TRUE)

    .view_object <- function() {
      if (is.null(comm_state$collection)) global_data$sc_obj else NULL
    }

    .liana_ui_stop <- function(state, message) {
      stop(errorCondition(
        paste0("Moteur LIANA — ", message),
        class = c("liana_engine_error", "error", "condition"),
        state = state
      ))
    }

    .import_ui_stop <- function(state, message) {
      stop(errorCondition(
        paste0("Import communication — ", message),
        class = c("communication_import_error", "error", "condition"),
        state = state
      ))
    }

    .clear_result_state <- function() {
      comm_state$result <- NULL
      comm_state$object_fingerprint <- NULL
      comm_state$collection <- NULL
      comm_state$active_sample <- NULL
      comm_state$context_cells <- NULL
      # §H.9b : la signature de calcul vit avec le résultat qu'elle décrit.
      comm_state$compute_signature <- NULL
      # CC-2 : le registre comparatif vit dans le MÊME contexte que le run
      # (un nouveau jeu de données invalide la comparaison en cours) — purgé
      # avec le reste, jamais conservé au-delà du contexte.
      comm_state$ccc_registry <- NULL
      comm_state$ccc_comparison <- NULL
      # PAS 1 (idéation saves 2026-11-17) : l'état léger des contextes vit
      # avec le résultat qu'il paramètre — purgé avec lui, et son miroir
      # snapshot avec (un nouveau jeu repart à vide, jamais de params d'un
      # ancien monde ré-appliqués à un nouveau résultat).
      comm_state$ctx_view <- NULL
      shared_rv$communication_result <- NULL
      shared_rv$communication_collection <- NULL
      shared_rv$active_communication_sample <- NULL
      # Lane 3 : purger AUSSI les miroirs snapshot (registre + comparatif).
      shared_rv$communication_ccc_registry <- NULL
      shared_rv$communication_ccc_comparison <- NULL
      shared_rv$communication_ctx_view <- NULL
      updateNumericInput(session, "comm_f_score_min", value = NA)
      updateNumericInput(session, "comm_f_pmax", value = NA)
      updateNumericInput(session, "comm_f_rank_max", value = NA)
      updateSelectizeInput(session, "comm_f_pathways", choices = character(0),
                           selected = character(0))
      updateSelectizeInput(session, "comm_f_senders", choices = character(0),
                           selected = character(0))
      updateSelectizeInput(session, "comm_f_receivers", choices = character(0),
                           selected = character(0))
      updateSelectInput(session, "comm_active_sample", choices = character(0),
                        selected = character(0))
      # 3E (O28) : aucune proposition de mapping ne survit a un reset d'etat
      # (elles ne seraient plus a jour face au resultat courant).
      prop_rv(NULL)
      .prop_apply_pending_rv(NULL)
      invisible(NULL)
    }

    # ── Filtres reactifs (operation d'affichage uniquement) ────────────────
    .num_filter <- function(x) {
      if (is.null(x) || length(x) != 1L || is.na(x)) NA_real_ else as.numeric(x)
    }
    comm_filtered <- reactive({
      req(comm_state$result)
      ct <- comm_state$result$canonical_table
      has_rank <- !is.null(ct) && "rank" %in% colnames(ct)
      has_score <- !is.null(ct) && "score" %in% colnames(ct) && any(!is.na(ct$score))
      r_max <- .num_filter(input$comm_f_rank_max)
      s_min <- .num_filter(input$comm_f_score_min)
      if (!is.na(r_max) && !has_rank) r_max <- NA_real_
      if (!is.na(s_min) && !has_score) s_min <- NA_real_
      communication_apply_filters(comm_state$result, list(
        score_min    = s_min,
        rank_max     = r_max,
        p_value_max  = .num_filter(input$comm_f_pmax),
        pathways     = input$comm_f_pathways %||% character(0),
        senders      = input$comm_f_senders %||% character(0),
        receivers    = input$comm_f_receivers %||% character(0),
        include_self = isTRUE(input$comm_f_include_self)
      ))
    })

    # Résumé de filtrage : UNE source réactive, DEUX sorties (ligne sous les
    # filtres 2I + tiroir offcanvas 2L) — même texte, aucune divergence.
    .filter_summary_txt <- reactive({
      req(comm_state$result)
      fs <- comm_filtered()$summary
      sprintf(
        .tr("%d interaction(s) affichée(s) sur %d — retirées : score %d, rang %d, p-value %d, pathway %d, sender %d, receiver %d, auto %d"),
        fs$n_after, fs$n_before, fs$dropped_score, fs$dropped_rank,
        fs$dropped_p_value, fs$dropped_pathway, fs$dropped_sender,
        fs$dropped_receiver, fs$dropped_self
      )
    })

    output$comm_filter_summary <- renderText({ .filter_summary_txt() })

    # P3 (CCC-DRAW-OPT suite, 2026-11-11) : résumé du TIROIR en liste compacte
    # 2 colonnes (auto-revue O3 — la phrase sprintf 8-métriques wrappe mal à
    # 400 px) ; chaque li = compteur fort + label i18n. Même source réactive
    # (.filter_summary_txt / comm_filtered) — zéro divergence possible sur les
    # CHIFFRES, seule la FORME diffère (phrase 2I vs liste tiroir).
    output$comm_filter_summary_drawer <- renderUI({
      req(comm_state$result)
      fs <- comm_filtered()$summary
      li <- function(n, lab) tags$li(tags$strong(n), " ", lab)
      tags$ul(class = "list-unstyled mb-0",
              style = "column-count:2;column-gap:1.5rem;",
              li(paste0(fs$n_after, " / ", fs$n_before),
                 .tr("Interactions affichées")),
              li(fs$dropped_score, .tr("Retirées par score")),
              li(fs$dropped_rank, .tr("Retirées par rang")),
              li(fs$dropped_p_value, .tr("Retirées par p-value")),
              li(fs$dropped_pathway, .tr("Retirées par pathway")),
              li(fs$dropped_sender, .tr("Retirées par sender")),
              li(fs$dropped_receiver, .tr("Retirées par receiver")),
              li(fs$dropped_self, .tr("Retirées — auto-interactions")))
    })

    # ── CCC-DRAW-OPT (2026-11-11, boost mode) : P1 « où suis-je ? » + P2
    # compteur par groupe — la navigation du tiroir 2L est rendue
    # DYNAMIQUEMENT : input$comm_tabs (le `value` ASCII posé par 2F,
    # indépendant de la traduction) pilote le marqueur du panneau courant ;
    # le tiroir reste ouvert après le saut (verdict re-sweep 1920) et le
    # marqueur se met à jour à chaque navigation. Les compteur badges P2
    # densifient les 4 groupes (14 panneaux). JUMELLE de la carte côté UI
    # (égalité verrouillée test-mod-sc-communication-ui.R) consommée telle
    # quelle — aucune divergence possible sur le contenu.
    output$comm_drawer_nav <- renderUI({
      global_data$language  # re-rendu au changement de langue (motif du module)
      sel <- input$comm_tabs %||% ""
      lapply(names(.comm_drawer_groups), function(grp) {
        items <- .comm_drawer_groups[[grp]]
        tags$div(class = "mb-3",
          h6(.tr(grp),
             tags$span(class = "badge text-bg-secondary ms-1", length(items))),
          lapply(items, function(pn) {
            active <- identical(sel, pn$value)
            actionButton(ns(paste0("comm_jump_", pn$value)),
                         label = if (active)
                           tagList(tags$span(class = "text-primary", "\u25B8 "),
                                   .tr(pn$label))
                         else .tr(pn$label),
                         class = paste("btn btn-link btn-sm text-start p-0 d-block mb-1",
                                       if (active) "fw-bold"))
          }))
      })
    })

    # ── 3F (O28, spéc §2.18 point 4) : normalisation contextuelle des filtres
    # score / rang selon la source détectée. Un rang n'est pas un score
    # (communication_apply_filters REFUSE score_min + rank_max simultanés) :
    # l'intitulé et les bornes du filtre suivent donc la colonne qui EXISTE
    # dans la table canonique de la source — jamais un label générique qui
    # invite à saisir un rang dans le filtre score (refus moteur à la clé).
    # Bornes calculées SUR la table importée (aucune borne fabriquée) ; les
    # valeurs saisies ne sont jamais écrasées (seuls label/min/max bougent).
    observeEvent(comm_state$result, {
      r <- comm_state$result
      has_shinyjs <- requireNamespace("shinyjs", quietly = TRUE)
      .toggle_filter <- function(input_id, enabled) {
        if (!has_shinyjs) return(invisible(NULL))
        tryCatch(
          if (isTRUE(enabled)) shinyjs::enable(input_id) else shinyjs::disable(input_id),
          error = function(e) NULL
        )
      }
      f_score_id <- paste0("comm_f_", "score_min")
      f_rank_id  <- paste0("comm_f_", "rank_max")
      f_pmax_id <- "comm_f_pmax"
      if (is.null(r)) {
        updateNumericInput(session, "comm_f_score_min",
                           label = .tr("Score minimum (importé)"), min = 0)
        updateNumericInput(session, "comm_f_rank_max",
                           label = .tr("Rang maximum (importé)"), min = 0)
        .toggle_filter(f_score_id, TRUE)
        .toggle_filter(f_rank_id, TRUE)
        .toggle_filter(f_pmax_id, TRUE)
        return()
      }
      src <- as.character(r$source_method %||% NA_character_)
      t <- tryCatch(r$canonical_table, error = function(e) NULL)
      has_pval <- !is.null(t) && "p_value" %in% colnames(t) && any(is.finite(t$p_value))
      .toggle_filter(f_pmax_id, has_pval)
      score_max <- if (!is.null(t) && "score" %in% colnames(t) && any(!is.na(t$score)))
        suppressWarnings(max(t$score, na.rm = TRUE)) else NA_real_
      rank_max <- if (!is.null(t) && "rank" %in% colnames(t) && any(!is.na(t$rank)))
        suppressWarnings(max(t$rank, na.rm = TRUE)) else NA_real_
      if (identical(src, "liana")) {
        updateNumericInput(session, "comm_f_score_min",
                           label = .tr("Score minimum — sans objet pour LIANA (un rang n'est pas un score : utiliser Rang maximum)"),
                           min = 0)
        if (!is.na(rank_max)) {
          updateNumericInput(session, "comm_f_rank_max",
                             label = .tr("Rang agrégé [1 - N] (1 = plus significatif)"),
                             min = 1, max = rank_max)
        }
        .toggle_filter(f_score_id, FALSE)
        .toggle_filter(f_rank_id, TRUE)
      } else if (identical(src, "cellphonedb")) {
        updateNumericInput(session, "comm_f_score_min",
                           label = .tr("Moyenne d'expression [0.0 - Max]"),
                           min = 0, max = if (!is.na(score_max)) score_max else NA)
        updateNumericInput(session, "comm_f_rank_max",
                           label = .tr("Rang maximum — sans objet pour CellPhoneDB (utiliser le score)"),
                           min = 0)
        .toggle_filter(f_score_id, TRUE)
        .toggle_filter(f_rank_id, FALSE)
      } else {
        # cellchat (import, objet ou moteur) et défaut : probabilité [0.0 - 1.0].
        updateNumericInput(session, "comm_f_score_min",
                           label = .tr("Probabilité de communication [0.0 - 1.0]"),
                           min = 0, max = 1)
        updateNumericInput(session, "comm_f_rank_max",
                           label = .tr("Rang maximum — sans objet pour CellChat (utiliser le score)"),
                           min = 0)
        .toggle_filter(f_score_id, TRUE)
        .toggle_filter(f_rank_id, FALSE)
      }
    })

    # ── 2L (O28, spéc §2.23 point 2) : saut direct vers un sous-panneau CCC
    # depuis le tiroir offcanvas. nav_select vise les `value` ASCII posés par
    # 2F (indépendants de la traduction) ; le tiroir RESTE OUVERT après le saut
    # (accès aux panneaux sans replier le workflow — verdict re-sweep).
    lapply(.comm_drawer_groups, function(grp) {
      lapply(grp, function(pn) {
        observeEvent(input[[paste0("comm_jump_", pn$value)]], {
          nav_select("comm_tabs", selected = pn$value)
        })
      })
    })

    # Lane 3 (2026-11-14) : alimentation des filtres d'affichage — UN SEUL
    # helper partagé par le dépôt (.store_result) ET la réhydratation
    # (hook lane 3 ci-dessous) : zéro voie parallèle.
    .refresh_display_filters <- function(canonical) {
      updateNumericInput(session, "comm_f_score_min", value = NA)
      updateNumericInput(session, "comm_f_pmax", value = NA)
      updateNumericInput(session, "comm_f_rank_max", value = NA)
      t0 <- canonical$canonical_table
      sender_nodes <- ifelse(!is.na(t0$sender_mapped), t0$sender_mapped, t0$sender)
      receiver_nodes <- ifelse(!is.na(t0$receiver_mapped), t0$receiver_mapped, t0$receiver)
      updateSelectizeInput(session, "comm_f_pathways",
                           choices = sort(unique(stats::na.omit(t0$pathway))),
                           selected = character(0))
      updateSelectizeInput(session, "comm_f_senders",
                           choices = sort(unique(sender_nodes)),
                           selected = character(0))
      updateSelectizeInput(session, "comm_f_receivers",
                           choices = sort(unique(receiver_nodes)),
                           selected = character(0))
      # 3E (O28) : un nouveau depot invalide les propositions en attente.
      prop_rv(NULL)
      .prop_apply_pending_rv(NULL)
    }

    .collapse_config_panel <- function() {
      tryCatch(
        bslib::accordion_panel_close(
          "comm_config_accordion",
          values = "comm_config_panel",
          session = session
        ),
        error = function(e) NULL
      )
    }

    # Depot d'un resultat canonique : IDENTIQUE pour les deux voies (import =
    # Path A, calcul = Path B). Factorise parce que la regle des deux voies
    # exige que les deux chemins deposent le resultat au MEME endroit — sinon
    # elles divergeraient, et une divergence est un bug.
    .store_result <- function(canonical, obj, append_provenance = TRUE,
                              collection = NULL, active_sample = NULL) {
      # §H.9b : tout dépôt purge la signature de recalcul — elle ne décrit
      # plus le résultat affiché ; .apply_cellchat_result la repose pour la
      # voie CellChat (un import ou un run LIANA la rend caduque).
      comm_state$compute_signature <- NULL
      context_cells <- NULL
      if (!is.null(collection) && length(active_sample) == 1L &&
          !is.na(active_sample) && nzchar(as.character(active_sample))) {
        manifest <- liana_collection_sample_manifest(collection)
        sample_index <- which(as.character(manifest$sample_key) ==
                              as.character(active_sample))
        if (length(sample_index) == 1L) {
          sample_id <- as.character(manifest$sample_id[[sample_index]])
          sample_col <- as.character(collection$sample_col)
          meta <- obj@meta.data
          if (length(sample_col) == 1L && !is.na(sample_col) &&
              sample_col %in% colnames(meta)) {
            context_cells <- rownames(meta)[
              trimws(as.character(meta[[sample_col]])) == sample_id
            ]
          }
          used_cells <- canonical$engine$cells_used_ids
          if (length(used_cells)) context_cells <- as.character(used_cells)
        }
      }
      if (!is.null(collection) && length(active_sample) == 1L &&
          !is.na(active_sample) && nzchar(as.character(active_sample))) {
        collection$active_sample_key <- as.character(active_sample)
      }
      comm_state$result <- canonical
      comm_state$object_fingerprint <- velocity_object_fingerprint(obj)
      comm_state$collection <- collection
      comm_state$active_sample <- active_sample
      comm_state$context_cells <- context_cells
      # CC-2 (O34/D3) : enregistrement au registre comparatif — runs CellChat
      # complets seulement (objet retenu présent, netP calculé). Le libellé
      # porte l'ordre, l'heure et le nombre de voies ; l'override manuel
      # n'existe pas en v1 (aucune UX nouvelle au-delà du panneau).
      if (identical(canonical$source_method, "cellchat") &&
          !is.null(canonical$cellchat_object)) {
        reg <- comm_state$ccc_registry %||% list()
        idx <- length(reg) + 1L
        lbl <- sprintf("%s %d (%s) — %s voies",
                       .tr("Run"), idx, format(Sys.time(), "%H:%M"),
                       format(canonical$engine$n_pathways_significant %||% 0L))
        reg[[lbl]] <- list(label = lbl, object = canonical$cellchat_object,
                           result = canonical, ts = Sys.time())
        comm_state$ccc_registry <- reg
        # Lane 3 : le registre vit AUSSI dans l'état partagé — le snapshot de
        # session l'embarque (Comparaison CC-2 survive au reload).
        shared_rv$communication_ccc_registry <- reg
      }
      shared_rv$communication_result <- canonical
      shared_rv$communication_collection <- collection
      shared_rv$active_communication_sample <- active_sample
      if (isTRUE(append_provenance)) {
        provenance_append(shared_rv, canonical$provenance)
      }
      .refresh_display_filters(canonical)
    }

    # Lane 3 (2026-11-14) : réhydratation depuis un snapshot de session —
    # app.R pose shared_rv$communication_restore (one-shot) au chargement d'un
    # snapshot portant results$communication. NI ré-inféré NI recalculé :
    # l'état voyage tel quel (objet CellChat inclus), les filtres passent par
    # le MÊME helper que le dépôt, le registre CC-2 restauré N'EST PAS
    # re-registré (il y est déjà).
    observeEvent(shared_rv$communication_restore, {
      rs <- shared_rv$communication_restore
      shared_rv$communication_restore <- NULL  # one-shot
      if (!is.list(rs) || is.null(rs$result)) return()
      # §H.9b : un résultat RESTAURÉ n'est pas un calcul de cette session —
      # la signature de recalcul ne le décrit pas.
      comm_state$compute_signature <- NULL
      comm_state$result <- rs$result
      # garde d'obsolescence : fingerprint recalculé SUR l'objet restauré —
      # le snapshot porte datasets et résultats du même monde.
      comm_state$object_fingerprint <-
        if (!is.null(global_data$sc_obj)) velocity_object_fingerprint(global_data$sc_obj) else NULL
      comm_state$collection <- rs$collection
      comm_state$active_sample <- rs$active_sample
      comm_state$ccc_registry <- rs$ccc_registry
      comm_state$ccc_comparison <- rs$ccc_comparison
      # PAS 1 (idéation saves 2026-11-17) : l'état léger des contextes voyage
      # avec le résultat — les tiroirs (observateurs sur comm_state$ctx_view)
      # re-paramètrent leurs entrées ; absent des snapshots antérieurs =
      # NULL propre (dégradation honnête, rien n'est ré-inféré). Payload
      # non-liste (snapshot corrompu) = NULL aussi, jamais de junk propagée.
      comm_state$ctx_view <- if (is.list(rs$ctx_view)) rs$ctx_view else NULL
      if (!is.list(rs$ctx_view)) shared_rv$communication_ctx_view <- NULL
      shared_rv$communication_result <- rs$result
      shared_rv$communication_collection <- rs$collection
      shared_rv$active_communication_sample <- rs$active_sample
      shared_rv$communication_ccc_registry <- rs$ccc_registry
      shared_rv$communication_ccc_comparison <- rs$ccc_comparison
      .refresh_display_filters(rs$result)
      comm_status_rv(.tr("Résultats restaurés depuis la session sauvegardée — ni ré-inférés ni recalculés."))
    }, ignoreNULL = TRUE)

    # PAS 1 (idéation saves 2026-11-17) : miroir snapshot de l'état léger des
    # contextes — UNE source (comm_state$ctx_view, écrite par les tiroirs au
    # calcul du contexte), UN canal (shared_rv$communication_ctx_view, lu par
    # app.R save_session_btn). La purge du miroir se fait dans
    # .clear_result_state (le observeEvent ignore le NULL, convention repo).
    observeEvent(comm_state$ctx_view, {
      shared_rv$communication_ctx_view <- comm_state$ctx_view
    }, ignoreNULL = TRUE)

    # ── Import + validation (orchestration uniquement) ─────────────────────
    observeEvent(input$comm_import, {
      req(global_data$sc_obj)
      tryCatch({
        # §H.9b : un import remplace le résultat affiché — la purge de la
        # signature de recalcul se fait au dépôt (.store_result), point
        # unique ; aucune ligne ici (une règle, un endroit).
        src <- input$comm_source %||% "cellchat_engine"
        if (identical(src, "cellchat_engine") || identical(src, "liana_engine")) {
           .import_ui_stop(
             "invalid_schema",
             .tr("Les sources natives ne sont pas importables : utilisez « Lancer le calcul CellChat » ou « Lancer le calcul LIANA ».")
           )
        }
        # CHRYSALIS 2E : garde d'entree explicite (message FR dans le canal
        # d'erreur au lieu d'un req() silencieux).
        obj <- assert_seurat(global_data$sc_obj, context = "communication import")

        identity_col <- input$comm_identity_column
        if (is.null(identity_col) || !nzchar(identity_col)) {
           .import_ui_stop(
             "invalid_input",
             "Choisissez d'abord la colonne de metadonnees Seurat decrivant les identites des populations."
           )
        }
        assert_metadata_column(obj, identity_col, context = "communication import")

        warnings_all <- character(0)

        if (identical(src, "cellchat")) {
          req(input$comm_cellchat_file)
          tab <- .read_table_auto(input$comm_cellchat_file$datapath)
          parsed <- parse_cellchat_import(tab, source_file = input$comm_cellchat_file$name)
          files <- list(table = input$comm_cellchat_file$name)
        } else if (identical(src, "cellchat_object")) {
          req(input$comm_cellchat_obj)
          parsed <- parse_cellchat_object(input$comm_cellchat_obj$datapath,
                                          source_file = input$comm_cellchat_obj$name)
          files <- list(object = input$comm_cellchat_obj$name)
        } else if (identical(src, "cellphonedb")) {
          req(input$comm_cpdb_means)
          means <- .read_table_auto(input$comm_cpdb_means$datapath)
          pvals <- NULL
          files <- list(means = input$comm_cpdb_means$name)
          if (!is.null(input$comm_cpdb_pvalues)) {
            pvals <- .read_table_auto(input$comm_cpdb_pvalues$datapath)
            files$pvalues <- input$comm_cpdb_pvalues$name
          }
          parsed <- parse_cellphonedb_import(means, pvals, source_file = input$comm_cpdb_means$name)
        } else if (identical(src, "liana")) {
          # ── LIANA (CCC 7-8 route (b)) : import de RANGS produits hors de
          # l'app. Les deux choix ci-dessous sont EXIGES — ni le mode
          # d'agregation ni la colonne de rang ne sont deductibles du fichier,
          # et un defaut implicite produirait un artefact d'analyse.
          req(input$comm_liana_file)
          if (is.null(input$comm_liana_mode) || !nzchar(input$comm_liana_mode)) {
             .import_ui_stop(
               "invalid_input",
               paste0(
                 "Choisissez le mode d'agregation LIANA (specificite ou magnitude) : ",
                 "les deux repondent a des questions differentes et ne sont pas ",
                 "comparables entre elles."
               )
             )
          }
          rank_col <- input$comm_liana_rank
          if (is.null(rank_col) || !nzchar(rank_col)) {
             .import_ui_stop(
               "invalid_input",
               paste0(
                 "Choisissez la colonne de rang LIANA a importer (mean_rank, ",
                 "aggregate_rank ou {methode}.rank) — la route (b) importe des ",
                 "rangs : sans rang, il n'y a pas de mesure."
               )
             )
          }
          liana_tab <- .read_table_auto(input$comm_liana_file$datapath)
          parsed <- parse_liana_import(
            liana_tab, rank_column = rank_col,
            aggregation_mode = input$comm_liana_mode,
            source_file = input$comm_liana_file$name
          )
          files <- list(table = input$comm_liana_file$name)
        } else {
           .import_ui_stop(
             "invalid_schema",
             sprintf(.tr("Source d'import inconnue : %s."), as.character(src)[1L])
           )
        }
        warnings_all <- c(warnings_all, parsed$warnings)

        # Harmonisation des identites : vecteur d'identites extrait de la
        # colonne EXPLICITEMENT choisie (exact match, jamais de renommage).
        identities <- unique(as.character(obj@meta.data[[identity_col]]))
        harm <- harmonize_communication_identities(
          parsed$table, identities, identity_col, context = "communication import"
        )
        warnings_all <- c(warnings_all, harm$warnings)

        # QC d'import : comptages avant/apres, duplications, auto-interactions.
        qcr <- communication_import_qc(harm$table)
        warnings_all <- c(warnings_all, qcr$warnings)

        if (nrow(qcr$table) == 0L) {
           .import_ui_stop(
             "invalid_input",
             "Toutes les lignes ont ete supprimees au QC (sender/receiver/ligand/receptor vides) : aucun resultat canonique produit."
           )
        }

        # Resultat canonique — contrat documente dans
        # docs/contracts/COMMUNICATION_RESULT_CONTRACT.md. Provenance PRODUITE
        # ici puis appendee a l'etat partage (regle 7 AGENTS.md).
        canonical <- finalize_communication_result(
          canonical_table = qcr$table,
          source_method   = unique(qcr$table$source_method)[1L],
          source_files    = files,
          identity_column = identity_col,
          identity_mapping = harm$mapping,
          identity_summary = harm$summary,
          column_mapping  = parsed$column_mapping,
          qc              = qcr$counts,
          n_input_rows    = parsed$n_input_rows,
          seurat_obj      = obj,
          extra_warnings  = warnings_all,
          # Route LIANA : la table porte un agregat inter-methodes calcule par
          # LIANA (mean_rank/aggregate_rank). L'app n'agrege rien — elle MARQUE
          # (NULL pour les autres sources -> FALSE).
          external_consensus = isTRUE(parsed$external_consensus),
          analysis_id     = "sc-communication-import"
        )
        .store_result(canonical, obj)

        msg <- sprintf(
          paste0("Import OK : %d lignes canoniques (%d lignes source). ",
                 "Source : %s. Colonne d'identites : %s. ",
                 "Labels harmonises : %d/%d."),
          canonical$input_summary$n_rows_canonical,
          canonical$input_summary$n_rows_input,
          unique(qcr$table$source_method)[1L], identity_col,
          harm$summary$n_labels_matched, harm$summary$n_labels
        )
        if (harm$summary$n_labels_unmatched > 0L) {
          msg <- paste0(msg, "\n", sprintf(
            "%d label(s) sans correspondance (conserves tels quels) : %s",
            harm$summary$n_labels_unmatched,
            paste(utils::head(harm$summary$unmatched_labels, 5), collapse = ", ")
          ))
        }
        comm_status_rv(paste0("[", .status_label(canonical$status), "]\n", msg))
        .collapse_config_panel()
        showNotification(.tr("Import communication valide."), type = "message", duration = 4)
        # ── 3E (O28) : signal VISIBLE quand l'exact match laisse des labels
        # non mappés (le constat 3E est que cet échec restait discret) —
        # notification warning distincte du succès, orientant vers la surface
        # de validation du sous-onglet « Harmonisation identites ».
        if (harm$summary$n_labels_unmatched > 0L) {
          showNotification(
            sprintf(
              .tr("Harmonisation : %d label(s) sans correspondance exacte — propositions de correspondance dans le sous-onglet « Harmonisation identites »."),
              harm$summary$n_labels_unmatched
            ),
            type = "warning", duration = 8
          )
        }

       }, error = function(e) {
         .clear_result_state()
         st <- communication_error_state(e)
         detail <- if (is.na(st)) conditionMessage(e) else
           paste0(conditionMessage(e), " [etat : ", st, "]")
         comm_status_rv(paste(.tr("Erreur import communication :"), detail))
         showNotification(
           paste(.tr("Erreur import communication :"), detail),
           type = "error", duration = 10
         )
       })
    })

    # ── Lane async opt-in (2026-11-14, §M priorité 3) : le calcul CellChat ──
    # part en daemon — MÊME pattern que LIANA P1-6b ci-dessous (validé en
    # production) : ExtendedTask + pool unique + mirai (moteur sourcé
    # idempotent, chemins absolus) + timeout + garde de ré-entrée + repli
    # synchrone TRACÉ + observateur d'achèvement. Avant : TOUT le calcul
    # tournait dans le process Shiny (gel de session mesuré chez l'opérateur).
    # Le moteur est worker-safe par construction (INVARIANT
    # sc_communication_engine.R : « future forcé sequential à l'INTÉRIEUR du
    # job, mirai reste le seul orchestrateur »).
    # Triage suite de fond 2026-11-14 : `.sc_project_root()` (session_checkpoint.R)
    # n'est PAS sourcé par tous les fichiers qui montent ce module (testServer
    # optin-handoff mesuré sur le même motif dans mod_sc_velocity.R). Défensive,
    # PAS une re-dérivation : en app, .sc_project_root existe et le fallback
    # getwd() est la racine du projet (l'app y est lancée).
    .ts_sc_daemon_root <- function() {
      if (exists(".sc_project_root", where = globalenv(), inherits = FALSE)) {
        return(get(".sc_project_root", envir = globalenv())())
      }
      getwd()
    }
    ext_task_cls_cellchat <- if (exists("ExtendedTask", where = asNamespace("shiny"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("shiny"))
    } else if (exists("ExtendedTask", where = asNamespace("bslib"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("bslib"))
    } else {
      get0("ExtendedTask", envir = globalenv())
    }
    cellchat_core_deps <- c(
      file.path(.ts_sc_daemon_root(), "tools", "pkg_skeleton", "R", "error_state.R"),
      file.path(.ts_sc_daemon_root(), "tools", "pkg_skeleton", "R", "sc_communication.R"),
      file.path(.ts_sc_daemon_root(), "tools", "pkg_skeleton", "R", "sc_communication_input.R"),
      file.path(.ts_sc_daemon_root(), "tools", "pkg_skeleton", "R", "sc_communication_engine.R")
    )
    # §H.9b : signature de la DERNIÈRE invocation CellChat — la voie async
    # la relit à l'achèvement (l'objet args du mirai n'est pas relisibles par
    # l'observateur) ; posée à l'invoke, consommée au dépôt.
    last_cellchat_sig <- reactiveVal(NULL)
    auto_run_comm_pending <- reactiveVal(FALSE)
    if (!is.null(shared_rv)) {
      observeEvent(state_get(shared_rv, "auto_run_comm_token"), {
        tok <- state_get(shared_rv, "auto_run_comm_token")
        if (is.null(tok) || !nzchar(as.character(tok))) return()
        obj <- global_data$sc_obj
        if (is.null(obj)) return()
        auto_run_comm_pending(TRUE)
        updateRadioButtons(session, "comm_source", selected = "cellchat_engine")
        sp <- input$comm_engine_species %||% ""
        if (!nzchar(sp)) {
          g_sample <- utils::head(rownames(obj), 200L)
          sp <- if (length(g_sample) > 0L && mean(grepl("^[A-Z0-9-]+$", g_sample)) > 0.5) "human" else "mouse"
          updateSelectInput(session, "comm_engine_species", selected = sp)
        }
        id_col <- input$comm_identity_column %||% ""
        if (!nzchar(id_col) || !id_col %in% colnames(obj@meta.data)) {
          mcols <- colnames(obj@meta.data)
          id_col <- if ("seurat_clusters" %in% mcols) "seurat_clusters" else mcols[1]
          if (!is.null(id_col) && nzchar(id_col)) {
            updateSelectInput(session, "comm_identity_column", selected = id_col)
          }
        }
        tryCatch({
          if (!cellchat_engine_available()) {
            showNotification(.tr("CellChat non installé — calcul ignoré."), type = "warning", duration = 6)
            auto_run_comm_pending(FALSE)
            return()
          }
          cc_input <- build_cellchat_input(obj, group_by = id_col, species = sp)
          args <- list(seed = as.integer(input$comm_engine_seed %||% 1L),
                       nboot = as.integer(input$comm_engine_nboot %||% 100L),
                       seurat_obj = obj)
          cc_sig <- list(fingerprint = velocity_object_fingerprint(obj),
                         identity = id_col, seed = args$seed,
                         nboot = args$nboot, species = sp)
          last_cellchat_sig(cc_sig)
          pool_ok <- isTRUE(tryCatch(ensure_app_daemons(), error = function(e) FALSE))
          if (!is.null(cellchat_task) && pool_ok) {
            showNotification(
              .tr("Calcul CellChat en daemon (auto-pipeline)…"),
              type = "message", duration = 6)
            cellchat_task$invoke(cc_input, args)
          } else {
            result <- run_cellchat(cc_input, seed = args$seed, nboot = args$nboot, seurat_obj = obj)
            .apply_cellchat_result(result, obj, compute_signature = cc_sig)
            auto_run_comm_pending(FALSE)
          }
        }, error = function(e) {
          auto_run_comm_pending(FALSE)
          showNotification(paste(.tr("Erreur calcul communication :"), conditionMessage(e)),
                           type = "error", duration = 8)
        })
      }, ignoreInit = TRUE)
    }
    cellchat_handle <- if (exists("ts_async_handle_new", mode = "function")) ts_async_handle_new() else NULL
    cellchat_task <- if (!is.null(ext_task_cls_cellchat) && requireNamespace("mirai", quietly = TRUE)) {
      t <- ext_task_cls_cellchat$new(function(cc_input, args, deps = cellchat_core_deps) {
        ensure_app_daemons()
        m <- mirai::mirai(
          {
            # ORDRE DES DEPS MESURÉ (E2E daemon 2026-11-14) : input.R AVANT
            # engine.R — run_cellchat vérifie exists(assert_cellchat_input) et
            # le check tirait quand l'ordre était (engine, error_state).
            # sc_communication.R fournira finalize_communication_result().
            for (f in deps) if (file.exists(f)) source(f, local = FALSE, encoding = "UTF-8")
            run_cellchat(cc_input,
                         seed = args$seed, nboot = args$nboot,
                         seurat_obj = args$seurat_obj,
                         on_progress = function(msg) NULL)
          },
          cc_input = cc_input, args = args, deps = cellchat_core_deps,
          .timeout = TS_SC_AUTO_PIPELINE_TIMEOUT_S * 1000L
        )
        if (exists("ts_async_handle_track", mode = "function")) ts_async_handle_track(cellchat_handle, m) else m
      })
      tryCatch(bslib::bind_task_button(t, "comm_compute"), error = function(e) NULL)
      t
    } else {
      NULL
    }

    .apply_cellchat_result <- function(result, obj, compute_signature = NULL) {
      # MÊMES surfaces que le chemin synchrone (CC-5) : depot + statut + notif.
      # §H.9b : la signature de calcul est (re)posée APRÈS le dépôt — elle
      # décrit le résultat AFFICHÉ ; .store_result l'a purgée avec l'ancien
      # état (tout dépôt non-CellChat la rend caduque).
      .store_result(result, obj)
      if (!is.null(compute_signature)) comm_state$compute_signature <- compute_signature
      eng <- result$engine
      msg <- sprintf(
        paste0("Calcul OK : %s interactions, %s populations, %s voies ",
               "significatives. Moteur %s %s — base %s (%s) — graine %s, ",
               "%s permutations."),
        format(eng$n_interactions), format(eng$n_populations),
        format(eng$n_pathways_significant), eng$engine, eng$engine_version,
        eng$database, eng$database_version, format(eng$seed), format(eng$nboot)
      )
      comm_status_rv(paste0("[", .status_label(result$status), "]\n", msg))
      .collapse_config_panel()
      showNotification(.tr("Calcul CellChat termine."), type = "message", duration = 4)
    }

    .validate_cellchat_ui_common <- function() {
      obj <- assert_seurat(global_data$sc_obj, context = "communication engine")
      identity_col <- input$comm_identity_column
      if (is.null(identity_col) || !nzchar(identity_col)) {
        stop(errorCondition(
          "Choisissez d'abord la colonne de metadonnees Seurat decrivant les identites des populations.",
          class = c("cellchat_engine_error", "error", "condition"),
          state = "invalid_input"
        ))
      }
      if (!identity_col %in% colnames(obj@meta.data)) {
        stop(errorCondition(
          sprintf("Colonne d'identites absente : %s.", identity_col),
          class = c("cellchat_engine_error", "error", "condition"),
          state = "invalid_input"
        ))
      }
      species <- input$comm_engine_species
      if (is.null(species) || !nzchar(species)) {
        stop(errorCondition(
          paste0("Choisissez l'espece : la base ligand-recepteur en ",
                 "decoule et ne se devine pas a partir des donnees."),
          class = c("cellchat_engine_error", "error", "condition"),
          state = "invalid_input"
        ))
      }
      if (!cellchat_engine_available()) {
        stop(errorCondition(
          paste0(
            "Le package 'CellChat' n'est pas installe : le calcul dans ",
            "l'application est impossible. Il est distribue uniquement sur ",
            "GitHub — remotes::install_github(\"jinworks/CellChat\"). L'import ",
            "de resultats externes reste disponible sans cette dependance."
          ),
          class = c("cellchat_engine_error", "error", "condition"),
          state = "missing_dependency"
        ))
      }
      list(obj = obj, identity_col = identity_col, species = species)
    }

    # ── CC-5 : calcul CellChat DANS l'application (Path B) ──────────────────
    # Meme depot, memes vues, memes exports que l'import : le resultat du
    # moteur EST un resultat canonique (regle des deux voies). Aucune vue ni
    # aucun export n'a eu a changer — c'est la preuve que la forme est bonne.
    observeEvent(input$comm_compute, {
      req(global_data$sc_obj)
      # garde de ré-entrée (P1-6b) : un calcul déjà en vol ne relance pas
      if (!is.null(cellchat_task) && identical(cellchat_task$status(), "running")) return(invisible())
      tryCatch({
        common <- .validate_cellchat_ui_common()
        obj <- common$obj
        identity_col <- common$identity_col
        species <- common$species

        cc_input <- build_cellchat_input(obj, group_by = identity_col,
                                         species = species)
        args <- list(seed = as.integer(input$comm_engine_seed),
                     nboot = as.integer(input$comm_engine_nboot),
                     seurat_obj = obj)

        # §H.9b (2026-11-14) : garde anti-recalcul REDONDANT — mesuré chez
        # l'opérateur : 3 inférences IDENTIQUES enchaînées (19:39/19:41/19:43,
        # ~95 s + ~1,2 Gio de coercition CHACUNE) = 5 min perdues pour le même
        # résultat. Un clic dont les paramètres décrivent EXACTEMENT le
        # résultat déjà affiché est refusé avec le remède (graine/permutations
        # ou import externe) ; tout autre clic passe — la garde n'est PAS un
        # blocage général, elle ne cible que l'identité parfaite des 4
        # paramètres (empreinte objet, colonne d'identités, graine, nboot).
        # La signature est POSE PAR .apply_cellchat_result au dépôt (elle
        # décrit le résultat AFFICHÉ, pas l'intention) et purgée par
        # .store_result — tout autre dépôt (import, LIANA) la rend caduque.
        cc_sig <- list(fingerprint = velocity_object_fingerprint(obj),
                       identity    = identity_col,
                       seed        = args$seed,
                       nboot       = args$nboot,
                       species     = species)
        if (!is.null(comm_state$compute_signature) &&
            identical(comm_state$compute_signature, cc_sig)) {
          showNotification(
            .tr("Résultat CellChat déjà présent pour CES paramètres (même objet, identités, graine, permutations) — recalcul refusé. Changez la graine ou les permutations pour recalculer."),
            type = "warning", duration = 10)
          return(invisible())
        }
        last_cellchat_sig(cc_sig)

        pool_ok <- isTRUE(tryCatch(ensure_app_daemons(), error = function(e) FALSE))
        if (!is.null(cellchat_task) && pool_ok) {
          # ASYNC : le calcul part en daemon — la session reste réactive ;
          # l'application du résultat a lieu à l'achèvement (observateur
          # cellchat_task$status() ci-dessous, mêmes surfaces que le synchrone).
          showNotification(
            .tr("Calcul CellChat en daemon — la session reste réactive pendant le calcul…"),
            type = "message", duration = 6)
          cellchat_task$invoke(cc_input, args)
        } else {
          # Repli synchrone TRACÉ (jamais muet — convention run_job).
          showNotification(.tr("Worker mirai indisponible — exécution synchrone : l'interface restera bloquée pendant le calcul."),
                           type = "warning", duration = 8)
          result <- withProgress(message = .tr("Calcul CellChat en cours..."),
                                 value = 0, {
            run_cellchat(cc_input,
                         seed  = args$seed,
                         nboot = args$nboot,
                         seurat_obj = obj,
                         on_progress = function(msg) incProgress(0, detail = msg))
          })
          .apply_cellchat_result(result, obj, compute_signature = cc_sig)
        }

      }, error = function(e) {
        .clear_result_state()
        # Les erreurs du moteur sont CLASSEES (6 etats) : on affiche l'etat EN
        # PLUS du texte — « no_interactions » ou « invalid_parameters » ne se
        # devinent pas dans un message generique.
        st <- cellchat_engine_error_state(e)
        detail <- if (is.na(st)) conditionMessage(e) else
          paste0(conditionMessage(e), " [etat : ", st, "]")
        comm_status_rv(paste(.tr("Erreur calcul communication :"), detail))
        showNotification(paste(.tr("Erreur calcul communication :"), detail),
                         type = "error", duration = 10)
      })
    })

    # Achèvement async CellChat : application du résultat / erreur classée —
    # mêmes surfaces que le chemin synchrone (statut, notification, purge).
    if (!is.null(cellchat_task)) {
      observeEvent(cellchat_task$status(), {
        st <- cellchat_task$status()
        if (identical(st, "success")) {
          if (exists("ts_async_handle_is_cancelled", mode = "function") &&
              isTRUE(ts_async_handle_is_cancelled(cellchat_handle))) {
            return()
          }
          tryCatch({
            # §H.9b : la signature posée à l'INVOKE est reposee au depot —
            # la garde de recalcul décrit le résultat affiché.
            .apply_cellchat_result(cellchat_task$result(), global_data$sc_obj,
                                   compute_signature = last_cellchat_sig())
            if (isTRUE(auto_run_comm_pending())) {
              auto_run_comm_pending(FALSE)
              if (!is.null(global_data$spatial_obj) ||
                  (!is.null(global_data$sc_obj) && length(Seurat::Reductions(global_data$sc_obj)) > 0L)) {
                try(shinyjs::click("spatial-spc_compute"), silent = TRUE)
              }
              if (!is.null(state_get(shared_rv, "traj_res"))) {
                try(shinyjs::click("trajectory-trj_compute"), silent = TRUE)
              }
              if (!is.null(state_get(shared_rv, "velocity_result"))) {
                try(shinyjs::click("velocity_ctx-vel_compute"), silent = TRUE)
              }
            }
          }, error = function(e) {
            .clear_result_state()
            stt <- cellchat_engine_error_state(e)
            detail <- if (is.na(stt)) conditionMessage(e) else
              paste0(conditionMessage(e), " [etat : ", stt, "]")
            comm_status_rv(paste(.tr("Erreur calcul communication :"), detail))
            showNotification(paste(.tr("Erreur calcul communication :"), detail),
                             type = "error", duration = 10)
          })
        } else if (identical(st, "error")) {
          .clear_result_state()
          err <- tryCatch(cellchat_task$result(), error = function(e) e)
          detail <- if (inherits(err, "error")) conditionMessage(err) else as.character(err)
          stt <- if (inherits(err, "error")) cellchat_engine_error_state(err) else NA_character_
          detail <- if (is.na(stt)) detail else
            paste0(detail, " [etat : ", stt, "]")
          comm_status_rv(paste(.tr("Erreur calcul communication :"), detail))
          showNotification(paste(.tr("Erreur calcul communication :"), detail),
                           type = "error", duration = 10)
        }
      })
    }

    # ── CC-2 (W1.2) : CellChat par condition sur objet Seurat fusionne ──────
    # Meme architecture ExtendedTask + mirai + repli synchrone trace que
    # cellchat_task ; la signature de .apply_cellchat_result reste figee.
    cellchat_cond_handle <- if (exists("ts_async_handle_new", mode = "function")) ts_async_handle_new() else NULL
    cellchat_batch_task <- if (!is.null(ext_task_cls_cellchat) && requireNamespace("mirai", quietly = TRUE)) {
      t <- ext_task_cls_cellchat$new(function(obj, args, deps = cellchat_core_deps) {
        ensure_app_daemons()
        m <- mirai::mirai(
          {
            for (f in deps) if (file.exists(f)) source(f, local = FALSE, encoding = "UTF-8")
            run_cellchat_by_condition(
              obj,
              condition_col = args$condition_col,
              group_by = args$identity_col,
              species = args$species,
              seed = args$seed,
              nboot = args$nboot,
              on_progress = function(msg) NULL
            )
          },
          obj = obj, args = args, deps = cellchat_core_deps,
          .timeout = TS_SC_AUTO_PIPELINE_TIMEOUT_S * 1000L
        )
        if (exists("ts_async_handle_track", mode = "function")) ts_async_handle_track(cellchat_cond_handle, m) else m
      })
      tryCatch(bslib::bind_task_button(t, "comm_compute_by_condition"), error = function(e) NULL)
      observe({
        cc_run <- (!is.null(cellchat_task) && identical(cellchat_task$status(), "running")) ||
                  identical(t$status(), "running")
        shinyjs::toggle("btn_cancel_cellchat", condition = cc_run)
      })
      observeEvent(input$btn_cancel_cellchat, {
        if (exists("ts_async_handle_cancel", mode = "function")) {
          ts_async_handle_cancel(cellchat_handle)
          ts_async_handle_cancel(cellchat_cond_handle)
        }
        comm_status_rv(.tr("Calcul annulé."))
        showNotification(.tr("Calcul annulé."), type = "warning", duration = 5)
      })
      t
    } else {
      NULL
    }

    .apply_cellchat_batch_result <- function(batch_res, obj) {
      if (!is.list(batch_res) || is.null(batch_res$conditions) ||
          length(batch_res$conditions) < 1L || is.null(batch_res$results)) {
        stop(errorCondition(
          "Resultat CellChat par condition invalide ou vide.",
          class = c("cellchat_engine_error", "error", "condition"),
          state = "engine_failure"
        ))
      }
      prev_reg <- comm_state$ccc_registry %||% list()
      first_cond <- batch_res$conditions[[1L]]
      first_res <- batch_res$results[[first_cond]]
      .apply_cellchat_result(first_res, obj)

      reg <- prev_reg
      for (cond in batch_res$conditions) {
        res_c <- batch_res$results[[cond]]
        if (is.null(res_c) || is.null(res_c$cellchat_object)) next
        base_lbl <- sprintf("%s — %s voies", cond,
                            format(res_c$engine$n_pathways_significant %||% 0L))
        lbl <- base_lbl
        suffix <- 2L
        while (lbl %in% names(reg)) {
          lbl <- sprintf("%s (%d)", base_lbl, suffix)
          suffix <- suffix + 1L
        }
        reg[[lbl]] <- list(label = lbl, object = res_c$cellchat_object,
                           result = res_c, ts = Sys.time())
      }
      comm_state$ccc_registry <- reg
      shared_rv$communication_ccc_registry <- reg

      if (length(batch_res$conditions) > 1L) {
        for (cond in batch_res$conditions[-1L]) {
          res_c <- batch_res$results[[cond]]
          if (!is.null(res_c) && !is.null(res_c$provenance)) {
            provenance_append(
              shared_rv,
              res_c$provenance
            )
          }
        }
      }

      msg <- sprintf(
        .tr("Calcul CellChat par condition terminé : %d condition(s) ajoutée(s) au registre comparatif."),
        length(batch_res$conditions)
      )
      comm_status_rv(paste0("[", .status_label(first_res$status), "]\n", msg))
      if (length(batch_res$warnings) > 0L) {
        showNotification(paste(batch_res$warnings, collapse = " | "),
                         type = "warning", duration = 8)
      }
      invisible(batch_res)
    }

    observeEvent(input$comm_compute_by_condition, {
      req(global_data$sc_obj)
      if (!is.null(cellchat_batch_task) && identical(cellchat_batch_task$status(), "running")) {
        return(invisible())
      }
      tryCatch({
        common <- .validate_cellchat_ui_common()
        obj <- common$obj
        identity_col <- common$identity_col
        species <- common$species

        condition_col <- input$comm_engine_condition_col
        if (is.null(condition_col) || !nzchar(condition_col)) {
          stop(errorCondition(
            .tr("Choisissez la colonne de condition pour le calcul CellChat par condition."),
            class = c("cellchat_engine_error", "error", "condition"),
            state = "invalid_input"
          ))
        }
        if (!condition_col %in% colnames(obj@meta.data)) {
          stop(errorCondition(
            sprintf("Colonne de condition absente : %s.", condition_col),
            class = c("cellchat_engine_error", "error", "condition"),
            state = "invalid_input"
          ))
        }
        cond_vals <- trimws(as.character(obj@meta.data[[condition_col]]))
        cond_vals <- unique(cond_vals[!is.na(cond_vals) & nzchar(cond_vals)])
        if (length(cond_vals) < 2L) {
          stop(errorCondition(
            sprintf("Au moins 2 conditions distinctes non vides requises dans '%s' (trouve : %d).",
                    condition_col, length(cond_vals)),
            class = c("cellchat_engine_error", "error", "condition"),
            state = "invalid_input"
          ))
        }

        args <- list(
          condition_col = condition_col,
          identity_col = identity_col,
          species = species,
          seed = as.integer(input$comm_engine_seed),
          nboot = as.integer(input$comm_engine_nboot)
        )

        pool_ok <- isTRUE(tryCatch(ensure_app_daemons(), error = function(e) FALSE))
        if (!is.null(cellchat_batch_task) && pool_ok) {
          showNotification(
            .tr("Calcul CellChat par condition en daemon — la session reste réactive pendant le calcul…"),
            type = "message", duration = 6
          )
          cellchat_batch_task$invoke(obj, args)
        } else {
          showNotification(
            .tr("Worker mirai indisponible — exécution synchrone : l'interface restera bloquée pendant le calcul."),
            type = "warning", duration = 8
          )
          batch_res <- withProgress(
            message = .tr("Calcul CellChat par condition en cours..."),
            value = 0,
            {
              run_cellchat_by_condition(
                obj,
                condition_col = args$condition_col,
                group_by = args$identity_col,
                species = args$species,
                seed = args$seed,
                nboot = args$nboot,
                on_progress = function(msg) incProgress(0, detail = msg)
              )
            }
          )
          .apply_cellchat_batch_result(batch_res, obj)
        }
      }, error = function(e) {
        st <- cellchat_engine_error_state(e)
        detail <- if (is.na(st)) conditionMessage(e) else
          paste0(conditionMessage(e), " [etat : ", st, "]")
        comm_status_rv(paste(.tr("Erreur calcul CellChat par condition :"), detail))
        showNotification(paste(.tr("Erreur calcul CellChat par condition :"), detail),
                         type = "error", duration = 10)
      })
    })

    if (!is.null(cellchat_batch_task)) {
      observeEvent(cellchat_batch_task$status(), {
        st <- cellchat_batch_task$status()
        if (identical(st, "success")) {
          if (exists("ts_async_handle_is_cancelled", mode = "function") &&
              isTRUE(ts_async_handle_is_cancelled(cellchat_cond_handle))) {
            return()
          }
          tryCatch({
            .apply_cellchat_batch_result(cellchat_batch_task$result(), global_data$sc_obj)
          }, error = function(e) {
            stt <- cellchat_engine_error_state(e)
            detail <- if (is.na(stt)) conditionMessage(e) else
              paste0(conditionMessage(e), " [etat : ", stt, "]")
            comm_status_rv(paste(.tr("Erreur calcul CellChat par condition :"), detail))
            showNotification(paste(.tr("Erreur calcul CellChat par condition :"), detail),
                             type = "error", duration = 10)
          })
        } else if (identical(st, "error")) {
          err <- tryCatch(cellchat_batch_task$result(), error = function(e) e)
          detail <- if (inherits(err, "error")) conditionMessage(err) else as.character(err)
          stt <- if (inherits(err, "error")) cellchat_engine_error_state(err) else NA_character_
          detail <- if (is.na(stt)) detail else
            paste0(detail, " [etat : ", stt, "]")
          comm_status_rv(paste(.tr("Erreur calcul CellChat par condition :"), detail))
          showNotification(paste(.tr("Erreur calcul CellChat par condition :"), detail),
                           type = "error", duration = 10)
        }
      })
    }

    # ── P1-6b (2026-11-07, plan post-E2E #6) : LIANA par échantillon → ──────
    # worker mirai (mesuré E2E : >2h15min SYNCHRONE sur 16 échantillons ×
    # 27,5k cellules, session bloquée pendant tout le calcul). Même pattern
    # que le pipeline manuel (mod_sc_pipeline.R, P1-6a) : ExtendedTask +
    # pool unique + bind_task_button + repli synchrone TRACÉ. Le moteur est
    # déjà PUR (run_liana_by_sample, sc_communication_engine.R) — il n'est
    # PAS dans le preload daemons (spatial_async.R, Lane A intouché) : il
    # part avec la tâche (source idempotent, chemins absolus).
    ext_task_cls_liana <- if (exists("ExtendedTask", where = asNamespace("shiny"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("shiny"))
    } else if (exists("ExtendedTask", where = asNamespace("bslib"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("bslib"))
    } else {
      get0("ExtendedTask", envir = globalenv())
    }
    liana_core_deps <- c(
      file.path(.ts_sc_daemon_root(), "tools", "pkg_skeleton", "R", "sc_communication_engine.R"),
      file.path(.ts_sc_daemon_root(), "tools", "pkg_skeleton", "R", "error_state.R")
    )
    liana_handle <- if (exists("ts_async_handle_new", mode = "function")) ts_async_handle_new() else NULL
    liana_task <- if (!is.null(ext_task_cls_liana) && requireNamespace("mirai", quietly = TRUE)) {
      t <- ext_task_cls_liana$new(function(obj, args, deps = liana_core_deps) {
        ensure_app_daemons()
        m <- mirai::mirai(
          {
            for (f in deps) if (file.exists(f)) source(f, local = FALSE, encoding = "UTF-8")
            run_liana_by_sample(
              obj,
              sample_col = args$sample_col,
              condition_col = args$condition_col,
              idents_col = args$idents_col,
              method = args$method,
              resource = args$resource,
              seed = args$seed,
              min_cells = args$min_cells,
              on_progress = function(msg) NULL
            )
          },
          obj = obj, args = args, deps = liana_core_deps,
          .timeout = TS_SC_AUTO_PIPELINE_TIMEOUT_S * 1000L
        )
        if (exists("ts_async_handle_track", mode = "function")) ts_async_handle_track(liana_handle, m) else m
      })
      tryCatch(bslib::bind_task_button(t, "comm_compute_liana"), error = function(e) NULL)
      observe({
        shinyjs::toggle("btn_cancel_liana", condition = identical(t$status(), "running"))
      })
      observeEvent(input$btn_cancel_liana, {
        if (exists("ts_async_handle_cancel", mode = "function")) {
          ts_async_handle_cancel(liana_handle)
        }
        comm_status_rv(.tr("Calcul annulé."))
        showNotification(.tr("Calcul annulé."), type = "warning", duration = 5)
      })
      t
    } else {
      NULL
    }

    # Application du résultat (async ET repli synchrone) — section C de
    # l'observer historique, verbatim.
    .apply_liana_result <- function(collection, obj) {
      manifest <- liana_collection_sample_manifest(collection)
      keys <- as.character(manifest$sample_key)
      if (!length(keys)) {
        .liana_ui_stop("no_interactions", .tr("La collection LIANA ne contient aucun echantillon."))
      }
      first_key <- keys[[1L]]
      first_result <- liana_collection_active(collection, first_key)
      .store_result(first_result, obj, collection = collection,
                    active_sample = first_key)
      if (length(keys) > 1L) {
        for (key in keys[-1L]) {
          sample_result <- liana_collection_active(collection, key)
          provenance_append(shared_rv, sample_result$provenance)
        }
      }
      provenance_append(shared_rv, collection$provenance)

      updateSelectInput(session, "comm_active_sample", choices = keys,
                        selected = first_key)
      condition_summary <- liana_collection_condition_summary(collection)
      msg <- .t_fmt(
        .tr("Collection LIANA : statut {status} — {n} echantillon(s), {c} condition(s)."),
        status = as.character(collection$status %||% NA_character_),
        n = length(keys), c = nrow(condition_summary)
      )
      comm_status_rv(paste0("[", as.character(collection$status %||% NA_character_), "]\n", msg))
      .collapse_config_panel()
      showNotification(.tr("Calcul LIANA termine."), type = "message", duration = 4)
    }

    observeEvent(input$comm_compute_liana, {
      req(global_data$sc_obj)
      # garde re-entrance (P1-6b) : un calcul déjà en vol ne relance pas
      if (!is.null(liana_task) && identical(liana_task$status(), "running")) return(invisible())
      tryCatch({
        obj <- assert_seurat(global_data$sc_obj, context = "moteur LIANA")

        identity_col <- input$comm_identity_column
        if (is.null(identity_col) || !nzchar(identity_col)) {
          .liana_ui_stop(
            "invalid_input",
            .tr("Choisissez d'abord la colonne de metadonnees Seurat decrivant les identites des populations.")
          )
        }
        if (!identity_col %in% colnames(obj@meta.data)) {
          .liana_ui_stop("invalid_input", sprintf("Colonne d'identites absente : %s.", identity_col))
        }

        sample_col <- input$comm_liana_sample_col
        if (is.null(sample_col) || !nzchar(sample_col)) {
          .liana_ui_stop("invalid_input", .tr("Choisissez la colonne d'echantillon LIANA."))
        }
        if (!sample_col %in% colnames(obj@meta.data)) {
          .liana_ui_stop("invalid_input", sprintf("Colonne d'echantillon absente : %s.", sample_col))
        }

        condition_col <- input$comm_liana_condition_col
        if (is.null(condition_col) || !nzchar(condition_col)) {
          .liana_ui_stop("invalid_input", .tr("Choisissez la colonne de condition LIANA."))
        }
        if (!condition_col %in% colnames(obj@meta.data)) {
          .liana_ui_stop("invalid_input", sprintf("Colonne de condition absente : %s.", condition_col))
        }

        if (!liana_engine_available()) {
          stop(errorCondition(
            .tr("Le moteur LIANA natif n'est pas disponible : installez les paquets requis."),
            class = c("liana_engine_error", "error", "condition"),
            state = "missing_dependency"
          ))
        }

        method <- input$comm_liana_method %||% TS_LIANA_METHOD_DEFAULT
        resource <- input$comm_liana_resource %||% TS_LIANA_RESOURCE_DEFAULT
        args <- list(sample_col = sample_col, condition_col = condition_col,
                     idents_col = identity_col, method = method,
                     resource = resource,
                     seed = as.integer(input$comm_liana_seed),
                     min_cells = as.integer(input$comm_liana_min_cells))

        pool_ok <- isTRUE(tryCatch(ensure_app_daemons(), error = function(e) FALSE))
        if (!is.null(liana_task) && pool_ok) {
          # ASYNC (P1-6b) : le calcul part en daemon — la session reste
          # réactive ; l'application du résultat a lieu à l'achèvement.
          liana_task$invoke(obj, args)
        } else {
          # Repli synchrone TRACÉ (jamais muet — convention run_job)
          showNotification(.tr("Worker mirai indisponible — exécution synchrone : l'interface restera bloquée pendant le calcul."),
                           type = "warning", duration = 8)
          collection <- withProgress(
            message = .tr("Calcul LIANA par echantillon en cours..."),
            value = 0,
            {
              run_liana_by_sample(
                obj,
                sample_col = sample_col,
                condition_col = condition_col,
                idents_col = identity_col,
                method = method,
                resource = resource,
                seed = as.integer(input$comm_liana_seed),
                min_cells = as.integer(input$comm_liana_min_cells),
                on_progress = function(msg) incProgress(0, detail = msg)
              )
            }
          )
          .apply_liana_result(collection, obj)
        }
      }, error = function(e) {
        .clear_result_state()
        st <- liana_engine_error_state(e)
        detail <- if (is.na(st)) conditionMessage(e) else
          paste0(conditionMessage(e), " [etat : ", st, "]")
        comm_status_rv(paste(.tr("Erreur calcul LIANA :"), detail))
        showNotification(paste(.tr("Erreur calcul LIANA :"), detail),
                         type = "error", duration = 10)
      })
    })

    # Achèvement async (P1-6b) : application du résultat / erreur classée —
    # mêmes surfaces que le chemin synchrone (statut, notification, purge).
    if (!is.null(liana_task)) {
      observeEvent(liana_task$status(), {
        st <- liana_task$status()
        if (identical(st, "success")) {
          if (exists("ts_async_handle_is_cancelled", mode = "function") &&
              isTRUE(ts_async_handle_is_cancelled(liana_handle))) {
            return()
          }
          tryCatch({
            .apply_liana_result(liana_task$result(), global_data$sc_obj)
          }, error = function(e) {
            .clear_result_state()
            stt <- liana_engine_error_state(e)
            detail <- if (is.na(stt)) conditionMessage(e) else
              paste0(conditionMessage(e), " [etat : ", stt, "]")
            comm_status_rv(paste(.tr("Erreur calcul LIANA :"), detail))
            showNotification(paste(.tr("Erreur calcul LIANA :"), detail),
                             type = "error", duration = 10)
          })
        } else if (identical(st, "error")) {
          .clear_result_state()
          err <- tryCatch(liana_task$result(), error = function(e) e)
          detail <- if (inherits(err, "error")) conditionMessage(err) else as.character(err)
          comm_status_rv(paste(.tr("Erreur calcul LIANA :"), detail))
          showNotification(paste(.tr("Erreur calcul LIANA :"), detail),
                           type = "error", duration = 10)
        }
      })
    }

    observeEvent(input$comm_active_sample, {
      req(global_data$sc_obj, comm_state$collection, input$comm_active_sample)
      key <- as.character(input$comm_active_sample)
      tryCatch({
        keys <- as.character(liana_collection_sample_manifest(comm_state$collection)$sample_key)
        if (!key %in% keys) {
          stop(.tr("Echantillon actif absent de la collection LIANA."), call. = FALSE)
        }
        active_result <- liana_collection_active(comm_state$collection, key)
        .store_result(active_result, global_data$sc_obj,
                      append_provenance = FALSE,
                      collection = comm_state$collection,
                      active_sample = key)
        comm_status_rv(.t_fmt(.tr("Echantillon actif : {name}"), name = key))
      }, error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 8)
      })
    }, ignoreInit = TRUE)

    # ── Vues (consommatrices pures du resultat canonique) ──────────────────
    .round_comm_dt <- function(dt, df) {
      float_cols <- names(df)[vapply(df, function(col) is.numeric(col) && !is.integer(col), logical(1))]
      if (length(float_cols) > 0L) {
        dt <- DT::formatRound(dt, columns = float_cols, digits = 4L)
      }
      dt
    }

    .prep_comm_dt_df <- function(df) {
      if (!is.data.frame(df) || nrow(df) == 0L) return(df)
      drop_if_empty <- intersect(c("p_adjusted", "source_file"), colnames(df))
      if (length(drop_if_empty) == 0L) return(df)
      is_empty <- vapply(drop_if_empty, function(col) {
        vals <- df[[col]]
        all(is.na(vals) | !nzchar(trimws(as.character(vals))))
      }, logical(1))
      to_drop <- drop_if_empty[is_empty]
      if (length(to_drop) > 0L) {
        df <- df[, setdiff(colnames(df), to_drop), drop = FALSE]
        # SCI-24: when p_adjusted is absent, explicitly label raw p_value as unadjusted in display table.
        if ("p_adjusted" %in% to_drop && "p_value" %in% colnames(df)) {
          colnames(df)[colnames(df) == "p_value"] <- "p_value (unadjusted)"
        }
      }
      df
    }

    output$comm_table <- DT::renderDataTable({
      req(comm_state$result)
      .check_fingerprint()
      df <- .prep_comm_dt_df(comm_state$result$canonical_table)
      dt <- ts_datatable(
        df,
        page_length = 15L,
        filename_base = "sc_comm_canonical_table"
      )
      .round_comm_dt(dt, df)
    })

    output$comm_table_filtered <- DT::renderDataTable({
      req(comm_state$result)
      .check_fingerprint()
      df <- .prep_comm_dt_df(comm_filtered()$table)
      dt <- ts_datatable(
        df,
        page_length = 15L,
        filename_base = "sc_comm_filtered_table",
        filter = "none"
      )
      .round_comm_dt(dt, df)
    })

    # Panier L-R (W2.2 §11.8 Gem #5) : lignes DT sélectionnées, sinon
    # interactions filtrées -> shared_rv$ccc_gene_basket (affichage seul).
    observe({
      if (is.null(shared_rv)) return(invisible(NULL))
      res <- comm_state$result
      if (is.null(res)) return(invisible(NULL))
      basket <- tryCatch({
        if (!exists("build_communication_basket_selection", mode = "function")) {
          NULL
        } else {
          tbl <- comm_filtered()$table
          idx <- input$comm_table_filtered_rows_selected
          if (length(idx) > 0L && is.data.frame(tbl)) {
            tbl <- tbl[intersect(as.integer(idx), seq_len(nrow(tbl))), , drop = FALSE]
          }
          sel_cols <- intersect(c("sender", "receiver", "ligand", "receptor", "pathway"),
                                colnames(tbl))
          sel <- lapply(stats::setNames(sel_cols, sel_cols),
                        function(cn) unique(as.character(tbl[[cn]])))
          if (is.data.frame(tbl) && nrow(tbl) == 0L) sel <- list(ligand = "\u0001none")
          build_communication_basket_selection(res, selection = sel)
        }
      }, error = function(e) NULL)
      shared_rv$ccc_gene_basket <- basket
    })
    .pathway_role <- function() {
      r <- input$comm_pathway_role %||% "both"
      if (!r %in% c("both", "outgoing", "incoming")) "both" else r
    }
    .parse_top_n <- function(val) {
      if (!is.null(val) && is.finite(val) && val > 0) as.integer(val) else NULL
    }

    output$comm_dotplot <- renderPlot({
      req(comm_state$result)
      .check_fingerprint()
      tryCatch(
        plot_communication_dotplot(comm_state$result, comm_filtered()$table,
                                   seurat_obj = .view_object(),
                                   top_n_pairs = .parse_top_n(input$comm_dotplot_top_n)),
        error = function(e) .error_plot(e)
      )
    })

    output$comm_heatmap <- renderPlot({
      req(comm_state$result)
      .check_fingerprint()
      tryCatch(
        plot_communication_pathway_heatmap(comm_state$result, comm_filtered()$table,
                                           seurat_obj = .view_object(),
                                           top_n_pathways = .parse_top_n(input$comm_heatmap_top_n),
                                           role = .pathway_role()),
        error = function(e) .error_plot(e)
      )
    })

    output$comm_circle <- renderPlot({
      req(comm_state$result)
      .check_fingerprint()
      tryCatch(
        plot_communication_circle(comm_state$result, comm_filtered()$table,
                                  seurat_obj = .view_object(),
                                  top_n_edges = .parse_top_n(input$comm_circle_top_n)),
        error = function(e) .error_plot(e)
      )
    })

    .build_alluvial_plot <- function() {
      mid <- input$comm_alluvial_middle_by %||% "pathway"
      if (!mid %in% c("pathway", "ligand")) mid <- "pathway"
      top_n <- .parse_top_n(input$comm_alluvial_top_n) %||% 10L
      plot_communication_alluvial(comm_state$result, comm_filtered()$table,
                                  seurat_obj = .view_object(),
                                  top_n_pathways = top_n,
                                  middle_by = mid)
    }

    output$comm_alluvial_plot <- renderPlot({
      req(comm_state$result)
      .check_fingerprint()
      tryCatch(.build_alluvial_plot(), error = function(e) .error_plot(e))
    })

    observe({
      res <- tryCatch(comm_filtered(), error = function(e) NULL)
      tbl <- if (is.list(res)) res$table else NULL
      if (is.null(tbl) || !is.data.frame(tbl) || nrow(tbl) == 0L) {
        updateSelectInput(session, "comm_lr_verify_pair",
                          choices = character(0), selected = character(0))
        return()
      }
      s_vec <- if ("sender_mapped" %in% colnames(tbl)) {
        ifelse(!is.na(tbl$sender_mapped) & nzchar(trimws(tbl$sender_mapped)),
               as.character(tbl$sender_mapped), as.character(tbl$sender))
      } else {
        as.character(tbl$sender)
      }
      r_vec <- if ("receiver_mapped" %in% colnames(tbl)) {
        ifelse(!is.na(tbl$receiver_mapped) & nzchar(trimws(tbl$receiver_mapped)),
               as.character(tbl$receiver_mapped), as.character(tbl$receiver))
      } else {
        as.character(tbl$receiver)
      }
      pairs <- unique(sprintf("%s -> %s | %s -> %s",
                              s_vec, r_vec,
                              as.character(tbl$ligand),
                              as.character(tbl$receptor)))
      pairs <- pairs[!is.na(pairs) & nzchar(trimws(pairs))]
      if (length(pairs) > 200L) pairs <- utils::head(pairs, 200L)
      cur <- isolate(input$comm_lr_verify_pair)
      sel <- if (!is.null(cur) && cur %in% pairs) cur else if (length(pairs) > 0L) pairs[1L] else character(0)
      updateSelectInput(session, "comm_lr_verify_pair", choices = pairs, selected = sel)
    })

    output$comm_lr_verify_plot <- renderPlot({
      req(comm_state$result)
      .check_fingerprint()
      sc_obj <- global_data$sc_obj
      if (is.null(sc_obj)) {
        return(.error_plot(simpleError(.tr("Objet Seurat indisponible pour la vérification d'expression L-R."))))
      }
      pair_str <- input$comm_lr_verify_pair
      if (is.null(pair_str) || !nzchar(trimws(pair_str))) {
        return(.error_plot(simpleError(.tr("Aucune interaction sélectionnée pour la vérification L-R."))))
      }
      parts <- strsplit(pair_str, " | ", fixed = TRUE)[[1L]]
      if (length(parts) != 2L) {
        return(.error_plot(simpleError(.tr("Format d'interaction L-R invalide."))))
      }
      sr <- strsplit(parts[1L], " -> ", fixed = TRUE)[[1L]]
      lr <- strsplit(parts[2L], " -> ", fixed = TRUE)[[1L]]
      if (length(sr) != 2L || length(lr) != 2L) {
        return(.error_plot(simpleError(.tr("Format d'interaction L-R invalide."))))
      }
      id_col <- comm_state$result$identity_column %||% input$comm_identity_column
      if (is.null(id_col) || !nzchar(trimws(id_col))) {
        return(.error_plot(simpleError(.tr("Colonne d'identités cellulaires non définie."))))
      }
      tryCatch({
        lr_res <- build_communication_lr_expression(
          seurat_obj = sc_obj,
          sender = trimws(sr[1L]),
          receiver = trimws(sr[2L]),
          ligand = trimws(lr[1L]),
          receptor = trimws(lr[2L]),
          identity_column = id_col
        )
        plot_communication_lr_expression(lr_res)
      }, error = function(e) .error_plot(e))
    })

    # CC-1 : la vue Centralité consomme les RÔLES CellChat (moteur, quand
    # l'extraction a tourné) et retombe sur la vue dérivée sinon — un seul
    # calcul, partagé par la table et l'export CSV (jamais deux sources).
    comm_centrality_df <- reactive({
      req(comm_state$result)
      roles <- comm_state$result$cellchat_roles
      df <- if (!is.null(roles) && is.data.frame(roles) && nrow(roles) > 0L) roles
      else build_communication_centrality(comm_state$result, comm_filtered()$table)
      if (isTRUE(input$comm_centrality_hide_minor) && is.data.frame(df) && "role" %in% colnames(df)) {
        df <- df[as.character(df$role) != "minor", , drop = FALSE]
      }
      df
    })

    output$comm_centrality <- DT::renderDataTable({
      req(comm_state$result)
      .check_fingerprint()
      df <- comm_centrality_df()
      dt <- ts_datatable(
        df,
        page_length = 15L,
        filename_base = "sc_comm_centrality",
        filter = "none",
        extra_options = list(scrollX = TRUE)
      )
      num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
      if (length(num_cols) > 0L) {
        dt <- DT::formatRound(dt, columns = num_cols, digits = 3L)
      }
      dt
    })

    output$comm_centrality_plot <- renderPlot({
      req(comm_state$result)
      roles <- comm_state$result$cellchat_roles
      validate(need(
        !is.null(roles) && is.data.frame(roles) && nrow(roles) > 0L,
        .tr("Roles CellChat indisponibles (voie import ou centralite non calculée) — vue derivee seule.")
      ))
      plot_communication_roles_dot(
        roles,
        hide_minor = isTRUE(input$comm_centrality_hide_minor),
        top_n_pathways = .parse_top_n(input$comm_centrality_top_n)
      )
    })

    output$comm_centrality_quadrant_plot <- renderPlot({
      req(comm_state$result)
      roles <- comm_state$result$cellchat_roles
      validate(need(
        !is.null(roles) && is.data.frame(roles) && nrow(roles) > 0L,
        .tr("Roles CellChat indisponibles (voie import ou centralite non calculée) — vue derivee seule.")
      ))
      if (isTRUE(input$comm_centrality_hide_minor) && "role" %in% colnames(roles)) {
        roles <- roles[as.character(roles$role) != "minor", , drop = FALSE]
      }
      pw <- input$comm_f_pathways
      pw_arg <- if (!is.null(pw) && length(pw) == 1L && nzchar(pw)) pw else NULL
      tryCatch(
        plot_communication_centrality_quadrant(roles, pathway = pw_arg),
        error = function(e) .error_plot(e)
      )
    })

    # ── CC-2 (O34/D3) : comparaison inter-conditions — consommateur du ──────
    # registre de session (objets retenus par le moteur). rankNet +
    # computeNetSimilarityPairwise tournent SYNCHRONES sur les slots netP
    # (léger — la mesure RAM §9.3 documente la surface) ; le registre exige
    # ≥ 2 runs complets, message i18n propre sinon (fiche §CC-2). Les DT
    # portent l'export CSV natif via ts_datatable(filename_base=) — D6 :
    # helper existant, aucune route drive nouvelle.
    output$ccc_comp_selector_ui <- renderUI({
      reg <- comm_state$ccc_registry
      if (is.null(reg) || length(reg) == 0L) {
        return(div(class = "small text-muted m-2",
                   .tr("Comparaison indisponible : au moins 2 runs CellChat (moteur) complets de cette session sont requis. Utilisez « Lancer CellChat par condition (CC-2) » sur un objet multi-conditions ou lancez le calcul sur deux objets.")))
      }
      lbls <- names(reg)
      tagList(
        if (length(reg) < 2L) {
          div(class = "small text-muted mb-2",
              .tr("Comparaison indisponible : au moins 2 runs CellChat (moteur) complets de cette session sont requis. Utilisez « Lancer CellChat par condition (CC-2) » sur un objet multi-conditions ou lancez le calcul sur deux objets."))
        },
        shiny::selectInput(session$ns("ccc_comp_pick"),
                           .tr("Objets à comparer (≥ 2)"),
                           choices = lbls,
                           selected = utils::tail(lbls, min(2L, length(lbls))),
                           multiple = TRUE),
        fluidRow(
          column(6, shiny::textInput(session$ns("ccc_reg_rename_val"), label = NULL,
                                     placeholder = .tr("Nouveau nom du run sélectionné"))),
          column(3, shiny::actionButton(session$ns("btn_ccc_rename"), .tr("Renommer"),
                                        class = "btn-sm btn-outline-secondary w-100")),
          column(3, shiny::actionButton(session$ns("btn_ccc_remove"), .tr("Supprimer"),
                                        class = "btn-sm btn-outline-danger w-100"))
        )
      )
    })

    observeEvent(input$btn_ccc_rename, {
      reg <- comm_state$ccc_registry
      pick <- input$ccc_comp_pick %||% character(0)
      new_lbl <- trimws(input$ccc_reg_rename_val %||% "")
      if (is.null(reg) || length(pick) != 1L) {
        showNotification(.tr("Sélectionnez exactement 1 run à renommer."),
                         type = "warning", duration = 5)
        return()
      }
      if (!nzchar(new_lbl)) {
        showNotification(.tr("Saisissez un nouveau nom non vide."),
                         type = "warning", duration = 5)
        return()
      }
      old_lbl <- pick[1L]
      if (new_lbl %in% setdiff(names(reg), old_lbl)) {
        showNotification(.tr("Ce nom de run existe déjà dans le registre."),
                         type = "warning", duration = 5)
        return()
      }
      idx <- match(old_lbl, names(reg))
      if (is.na(idx)) return()
      reg[[idx]]$label <- new_lbl
      names(reg)[idx] <- new_lbl
      comm_state$ccc_registry <- reg
      shared_rv$communication_ccc_registry <- reg
      showNotification(sprintf(.tr("Run renommé en « %s »."), new_lbl),
                       type = "message", duration = 4)
    })

    observeEvent(input$btn_ccc_remove, {
      reg <- comm_state$ccc_registry
      pick <- input$ccc_comp_pick %||% character(0)
      if (is.null(reg) || length(pick) == 0L) {
        showNotification(.tr("Sélectionnez au moins 1 run à supprimer du registre."),
                         type = "warning", duration = 5)
        return()
      }
      reg <- reg[setdiff(names(reg), pick)]
      comm_state$ccc_registry <- if (length(reg) > 0L) reg else NULL
      shared_rv$communication_ccc_registry <- comm_state$ccc_registry
      showNotification(sprintf(.tr("%d run(s) retiré(s) du registre."), length(pick)),
                       type = "message", duration = 4)
    })

    observeEvent(input$btn_ccc_compare, {
      reg <- comm_state$ccc_registry
      pick <- input$ccc_comp_pick %||% character(0)
      if (is.null(reg) || length(pick) < 2L) {
        showNotification(.tr("Sélectionnez au moins 2 runs dans le registre de comparaison."),
                         type = "warning", duration = 8)
        return()
      }
      objs <- lapply(pick, function(l) reg[[l]]$object)
      names(objs) <- pick
      res <- tryCatch(
        run_ccc_comparison(objs, labels = pick, lift_identities = isTRUE(input$ccc_comp_lift)),
        error = function(e) e
      )
      if (inherits(res, "error")) {
        st <- cellchat_engine_error_state(res)
        detail <- if (is.na(st)) conditionMessage(res) else
          paste0(conditionMessage(res), " [etat : ", st, "]")
        showNotification(paste(.tr("Erreur comparaison CCC :"), detail),
                         type = "error", duration = 10)
        return()
      }
      comm_state$ccc_comparison <- res
      # Lane 3 : le dernier comparatif voyage dans le snapshot de session.
      shared_rv$communication_ccc_comparison <- res
      if (length(res$warnings) > 0L) {
        showNotification(paste(res$warnings, collapse = " | "),
                         type = "warning", duration = 8)
      }
      showNotification(.tr("Comparaison CCC terminée."), type = "message", duration = 4)
    })

    output$ccc_comp_warnings_ui <- renderUI({
      cmp <- comm_state$ccc_comparison
      if (is.null(cmp) || length(cmp$warnings) == 0L) return(NULL)
      div(
        class = "border border-warning rounded bg-warning-subtle text-dark small p-2 m-2",
        tags$ul(class = "mb-0", lapply(cmp$warnings, tags$li))
      )
    })

    output$ccc_comp_flow_plot <- renderPlot({
      state_get(shared_rv, "comm_tabs_current")
      cmp <- comm_state$ccc_comparison
      req(cmp, cmp$flow_table)
      plot_ccc_comparison_flow(cmp, top_n = 25L)
    })

    output$ccc_comp_ranknet <- DT::renderDataTable({
      cmp <- comm_state$ccc_comparison
      if (is.null(cmp) || is.null(cmp$flow_table)) {
        return(ts_datatable(data.frame(info = .tr("Flux d'information par voie indisponible.")),
                            page_length = 10L,
                            filename_base = "sc_comm_ccc_ranknet", filter = "none"))
      }
      # Table comparative = flux d'information par voie calculé depuis
      # @netP$prob (substitution mesurée de la table rankNet vide en
      # CellChat 2.2.0.9001 — voir run_ccc_comparison).
      dt <- ts_datatable(cmp$flow_table, page_length = 15L,
                         filename_base = "sc_comm_ccc_ranknet",
                         filter = "none", scroll_x = TRUE)
      num_cols <- names(cmp$flow_table)[vapply(cmp$flow_table, is.numeric, logical(1))]
      if (length(num_cols) > 0L) {
        dt <- DT::formatRound(dt, columns = num_cols, digits = 3L)
      }
      dt
    })

    output$ccc_comp_similarity <- DT::renderDataTable({
      cmp <- comm_state$ccc_comparison
      if (is.null(cmp) || is.null(cmp$similarity)) {
        msg <- if (!is.null(cmp) &&
                   !identical(Sys.getenv("TS_CCC_SIMILARITY", unset = "0"), "1")) {
          .tr("Matrice de similarité désactivée par défaut (opt-in TS_CCC_SIMILARITY=1 — risque de blocage CellChat 2.2.0.9001).")
        } else {
          .tr("Matrice de similarité indisponible (calcul refusé ou non exécuté).")
        }
        return(ts_datatable(data.frame(info = msg),
                            page_length = 10L,
                            filename_base = "sc_comm_ccc_similarity", filter = "none"))
      }
      df <- as.data.frame(round(cmp$similarity, 3))
      df$condition <- rownames(df)
      ts_datatable(df[, c("condition", setdiff(colnames(df), "condition")), drop = FALSE],
                   page_length = 10L, filename_base = "sc_comm_ccc_similarity",
                   filter = "none", scroll_x = TRUE)
    })

    # ── W2.2 §11.8 Gem #1 : comparaison différentielle Condition A vs B ─────
    ccc_cond_diff_res <- reactive({
      if (!exists("build_communication_condition_diff", mode = "function")) {
        return(NULL)
      }
      tryCatch({
        pair <- NULL
        reg <- comm_state$ccc_registry
        if (is.list(reg) && length(reg) >= 2L) {
          pick <- input$ccc_comp_pick %||% character(0)
          pick <- intersect(as.character(pick), names(reg))
          if (length(pick) < 2L) pick <- utils::tail(names(reg), 2L)
          e1 <- reg[[pick[1L]]]
          e2 <- reg[[pick[2L]]]
          r1 <- if (is.list(e1)) e1$result else NULL
          r2 <- if (is.list(e2)) e2$result else NULL
          if (is.list(r1) && is.list(r2)) {
            pair <- list(
              res_a = r1,
              res_b = r2,
              label_a = as.character(e1$label %||% pick[1L])[1L],
              label_b = as.character(e2$label %||% pick[2L])[1L]
            )
          }
        }
        if (is.null(pair)) {
          col <- comm_state$collection
          if (is.list(col) && is.list(col$results) && length(col$results) >= 2L) {
            nms <- names(col$results)
            if (is.null(nms)) nms <- sprintf("Cond_%d", seq_along(col$results))
            pair <- list(
              res_a = col$results[[1L]],
              res_b = col$results[[2L]],
              label_a = as.character(nms[1L])[1L],
              label_b = as.character(nms[2L])[1L]
            )
          }
        }
        if (is.null(pair)) return(NULL)
        build_communication_condition_diff(
          res_a = pair$res_a,
          res_b = pair$res_b,
          label_a = pair$label_a,
          label_b = pair$label_b
        )
      }, error = function(e) NULL)
    })

    output$ccc_cond_diff_plot <- renderPlot({
      state_get(shared_rv, "comm_tabs_current")
      if (!exists("plot_communication_condition_diff", mode = "function")) {
        return(NULL)
      }
      df <- ccc_cond_diff_res()
      req(df)
      tryCatch(
        plot_communication_condition_diff(df, top_n = 25L),
        error = function(e) .error_plot(e)
      )
    })

    output$ccc_cond_diff_table <- DT::renderDataTable({
      state_get(shared_rv, "comm_tabs_current")
      df <- ccc_cond_diff_res()
      req(df)
      dt <- ts_datatable(
        as.data.frame(df),
        page_length = 15L,
        filename_base = "sc_comm_condition_diff",
        filter = "none",
        scroll_x = TRUE
      )
      .round_comm_dt(dt, df)
    })

    output$comm_schema <- DT::renderDataTable({
      req(comm_state$result)
      cm <- comm_state$result$column_mapping %||% list()
      df <- data.frame(
        champ_canonique = names(cm),
        colonne_source = vapply(cm, paste, character(1), collapse = " / "),
        stringsAsFactors = FALSE
      )
      ts_datatable(df, page_length = 15L, filename_base = "sc_comm_column_mapping",
                   filter = "none", scroll_x = FALSE)
    })

    output$comm_schema_note <- renderText({
      req(comm_state$result)
      .tr("Mapping resolu de façon deterministe a l'import — aucune conversion supposee entre schemas incompatibles.")
    })

    output$comm_mapping <- DT::renderDataTable({
      req(comm_state$result)
      req(comm_state$result$identity_mapping)
      ts_datatable(
        comm_state$result$identity_mapping,
        page_length = 15L,
        filename_base = "sc_comm_identity_mapping"
      )
    })

    # ── 3E (O28, spéc §2.17) : surface de validation propose/valide ──────────
    # Propositions PURES (propose_communication_identity_mapping — aucune
    # application possible de ce cote) affichées dans un DT éditable pré-rempli ;
    # application UNIQUEMENT via apply_communication_identity_mapping avec un
    # mapping explicitement validé (colonne « identite validee » + modal de
    # confirmation). Aucun effet sans validation : la voie exact match
    # historique reste en vigueur tant que rien n'est appliqué.
    prop_rv <- shiny::reactiveVal(NULL)
    .prop_apply_pending_rv <- shiny::reactiveVal(NULL)

    output$comm_mapping_hint <- renderText({
      .tr("Propositions pre-remplies (exact + suggerees, preuve par ligne). Editez ou videz la colonne « identite validee », puis appliquez avec confirmation : rien n'est applique sans validation et l'exact match reste en vigueur.")
    })

    # DT éditable : seule la colonne « identite validee » est éditable —
    # les colonnes de preuve (rule/distance/status/detail) restent lisibles.
    output$comm_proposals <- DT::renderDataTable({
      p <- prop_rv()
      req(p)
      ts_datatable(
        p,
        page_length = 10L,
        filename_base = "sc_comm_identity_proposals",
        editable = list(
          target = "column",
          indices = which(colnames(p) == "identity_validee") - 1L
        )
      )
    })

    observeEvent(input$comm_proposals_cell_edit, {
      info <- input$comm_proposals_cell_edit
      p <- prop_rv()
      req(p, info$row, !is.null(info$col))
      editable_idx <- which(colnames(p) == "identity_validee") - 1L
      if (!identical(as.integer(info$col), as.integer(editable_idx))) return()
      val <- trimws(as.character(info$value))
      p[info$row, "identity_validee"] <- if (nzchar(val)) val else NA_character_
      prop_rv(p)
    })

    observeEvent(input$comm_propose_identities, {
      # Garde explicite (leçon 3C : un req() silencieux n'oriente personne) :
      # sans résultat importé, la surface n'a rien à proposer — dire-le.
      if (is.null(comm_state$result)) {
        showNotification(
          .tr("Aucun résultat importé — importez d'abord une table de communication."),
          type = "warning", duration = 6
        )
        return()
      }
      tryCatch({
        r <- comm_state$result
        # Surface limitée aux resultats IMPORTES : la voie calculée dans
        # l'application (CellChat/LIANA natifs) harmonise déjà sur la colonne
        # de l'objet lui-même — un re-mapping n'y a pas d'objet.
        if (!isTRUE(r$provenance$import_only)) {
          showNotification(
            .tr("Mapping interactif disponible pour les resultats importes uniquement."),
            type = "warning", duration = 6
          )
          return()
        }
        obj <- assert_seurat(global_data$sc_obj,
                             context = "propositions d'identites communication")
        identities <- unique(as.character(obj@meta.data[[r$identity_column]]))
        m <- r$identity_mapping
        p <- propose_communication_identity_mapping(
          labels = m$label,
          seurat_identities = identities,
          roles = m$roles
        )
        # Pré-remplissage : SEULES les suggestions (status "proposed") sont
        # pré-copiées ; les exact match (déjà en vigueur) et les lignes
        # ambiguës/non appariées restent vides = ne seront PAS appliquées
        # sans édition explicite de l'utilisateur.
        p$identity_validee <- ifelse(p$status == "proposed",
                                     p$candidate_identity, NA_character_)
        prop_rv(p)
      }, error = function(e) {
        showNotification(
          paste(.tr("Erreur propositions d'identites :"), conditionMessage(e)),
          type = "error", duration = 10
        )
      })
    })

    observeEvent(input$comm_apply_identities, {
      # Garde explicite (leçon 3C) : aucune proposition en attente = rien à
      # valider — l'exact match reste en vigueur, et c'est DIT.
      if (is.null(prop_rv())) {
        showNotification(
          .tr("Aucune proposition en attente — cliquez d'abord sur « Proposer des correspondances »."),
          type = "warning", duration = 6
        )
        return()
      }
      p <- prop_rv()
      req(comm_state$result)
      am <- p[!is.na(p$identity_validee) &
                nzchar(trimws(as.character(p$identity_validee))),
              c("label", "identity_validee"), drop = FALSE]
      colnames(am) <- c("label", "identity")
      if (nrow(am) == 0L) {
        showNotification(
          .tr("Aucune correspondance validee — rien a appliquer (l'exact match reste en vigueur)."),
          type = "warning", duration = 6
        )
        return()
      }
      .prop_apply_pending_rv(am)
      # Confirmation EXPLICITE : la modal liste exactement ce qui sera appliqué.
      showModal(modalDialog(
        title = .tr("Confirmer le mapping d'identites valide"),
        tags$p(.tr("Ces paires seront appliquees a la table canonique (aucune autre modification) :")),
        tags$ul(lapply(seq_len(nrow(am)), function(i) {
          row <- p[p$label == am$label[i], , drop = FALSE]
          ev <- if (nrow(row)) sprintf("[%s — %s]", row$rule[1], row$status[1]) else ""
          tags$li(sprintf("%s -> %s %s", am$label[i], am$identity[i], ev))
        })),
        tags$p(.tr("Les identites inconnues de la colonne choisie seront refusees ; une identite vide vaut « laisser non-apparie ».")),
        footer = tagList(
          modalButton(.tr("Annuler")),
          actionButton(ns("comm_apply_confirm"), .tr("Appliquer"),
                       class = "btn-primary")
        ),
        easyClose = TRUE
      ))
    })

    observeEvent(input$comm_apply_confirm, {
      removeModal()
      am <- .prop_apply_pending_rv()
      r <- comm_state$result
      req(am, r)
      tryCatch({
        obj <- assert_seurat(global_data$sc_obj,
                             context = "application du mapping d'identites")
        .check_fingerprint()
        identities <- unique(as.character(obj@meta.data[[r$identity_column]]))
        mapped <- apply_communication_identity_mapping(
          r$canonical_table, identities, r$identity_column, am
        )
        qcr <- communication_import_qc(mapped$table)
        canonical <- finalize_communication_result(
          canonical_table = qcr$table,
          source_method   = unique(qcr$table$source_method)[1L],
          source_files    = r$input_summary$files,
          identity_column = r$identity_column,
          identity_mapping = mapped$mapping,
          identity_summary = mapped$summary,
          column_mapping  = r$column_mapping,
          qc              = qcr$counts,
          n_input_rows    = r$input_summary$n_rows_input,
          seurat_obj      = obj,
          extra_warnings  = c(mapped$warnings, qcr$warnings),
          external_consensus = isTRUE(r$provenance$is_external_consensus),
          analysis_id     = "sc-communication-import"
        )
        .store_result(canonical, obj)
        prop_rv(NULL)
        .prop_apply_pending_rv(NULL)
        showNotification(
          sprintf(.tr("Mapping d'identites applique : %d paire(s) validee(s)."),
                  nrow(am)),
          type = "message", duration = 5
        )
      }, error = function(e) {
        # validate() (garde de péremption .check_fingerprint) : erreur
        # silencieuse shiny, déjà notifiée — ne pas doubler la notification.
        if (inherits(e, "shiny.silent.error")) return()
        showNotification(
          paste(.tr("Erreur application du mapping :"), conditionMessage(e)),
          type = "error", duration = 10
        )
      })
    })

    output$comm_qc <- renderUI({
      req(comm_state$result)
      r <- comm_state$result
      qc <- r$qc %||% list()
      ids <- r$identity_summary %||% list()

      .row <- function(k, v) tags$tr(tags$th(style = "width:65%;", k), tags$td(v))
      rows <- list(
        .row(.tr("Lignes source (avant conversion)"), as.character(r$input_summary$n_rows_input)),
        .row(.tr("Lignes canoniques (après QC)"), as.character(r$input_summary$n_rows_canonical)),
        .row(.tr("Lignes supprimées (champs requis vides)"), as.character(qc$n_dropped_required_fields %||% 0L)),
        .row(.tr("Auto-interactions (sender = receiver)"), as.character(qc$n_self_interactions %||% 0L)),
        .row(.tr("Interactions dupliquees (conservees et flagees)"), as.character(qc$n_duplicate_interactions %||% 0L)),
        .row(.tr("Pathways manquants"), as.character(qc$n_pathway_missing %||% 0L)),
        .row(.tr("P-values hors [0,1]"), as.character(qc$n_p_value_out_of_range %||% 0L)),
        .row(.tr("Labels sources distincts"), as.character(ids$n_labels %||% NA_integer_)),
        .row(.tr("Labels harmonises (exact match)"), as.character(ids$n_labels_matched %||% NA_integer_)),
        .row(.tr("Labels sans correspondance"), as.character(ids$n_labels_unmatched %||% NA_integer_))
      )
      warn <- r$warnings %||% character(0)
      disc <- r$disclosure
      if (is.null(disc) && exists("ts_stat_disclosure", mode = "function")) {
        src_m <- as.character(r$provenance$source_method %||% r$source_method %||% "")[1L]
        tbl <- r$canonical_table
        has_padj_na <- is.data.frame(tbl) && ("p_adjusted" %in% colnames(tbl)) && any(is.na(tbl$p_adjusted))
        if (identical(tolower(src_m), "liana") || isTRUE(has_padj_na)) {
          disc <- tryCatch(
            ts_stat_disclosure(
              method = if (nzchar(src_m)) toupper(src_m) else "CCC import",
              test = if (identical(tolower(src_m), "liana")) "aggregate_rank / rank-based" else NA_character_,
              adjustment = "none",
              adjustment_na_reason = "imported table does not expose adjusted p-values for all rows",
              p_adjusted_has_na = isTRUE(has_padj_na),
              n = r$input_summary$n_rows_canonical %||% NULL
            ),
            error = function(e) NULL
          )
        }
      }
      tagList(
        if (!is.null(disc) && exists("ts_format_stat_disclosure", mode = "function") &&
            exists("ts_stat_disclosure_badge_class", mode = "function")) {
          div(class = paste("alert py-2 px-3 m-3", ts_stat_disclosure_badge_class(disc)),
              style = "font-size:0.8em;",
              icon("shield-halved"), " ",
              ts_format_stat_disclosure(disc, format = "text"))
        },
        div(class = "m-3",
            tags$table(class = "table table-sm table-bordered",
                       tags$tbody(lapply(rows, function(rw) rw)))),
        if (length(warn)) div(class = "m-3", h6(.tr("Avertissements produits a l'import")),
                              tags$ul(lapply(warn, function(w) tags$li(w))))
      )
    })

    # ── Exports (traces par analysis_id ; filtres captures en provenance) ──
    .export_figure <- function(plot_fn, file) {
      .check_fingerprint()
      p <- plot_fn()
      ts_export_plot(file, p, width = 8, height = 6.5, dpi = 300)
    }

    # Chaque export filtre PRODUIT une entree de provenance (filtres figes
    # dans les parametres) appended a l'etat partage — jamais reconstruite.
    .append_filter_provenance <- function() {
      fs <- comm_filtered()
      provenance_append(
        shared_rv,
        build_communication_filter_provenance(comm_state$result, fs)
      )
    }

    output$dl_comm_table <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_import_table", "csv"),
      content = function(file) {
        req(comm_state$result)
        .check_fingerprint()
        utils::write.csv(comm_state$result$canonical_table, file, row.names = FALSE)
      }
    )

    output$dl_comm_filtered <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_filtered_table", "csv"),
      content = function(file) {
        req(comm_state$result)
        .check_fingerprint()
        fs <- comm_filtered()
        .append_filter_provenance()
        df <- build_communication_filtered_export(
          comm_state$result, fs$table, fs$description
        )
        utils::write.csv(df, file, row.names = FALSE)
      }
    )

    output$dl_comm_graphml <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_network", "graphml"),
      content = function(file) {
        req(comm_state$result)
        .check_fingerprint()
        fs <- comm_filtered()
        .append_filter_provenance()
        write_sc_comm_graphml(fs$table, file)
      }
    )

    output$dl_comm_sif <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_network", "sif"),
      content = function(file) {
        req(comm_state$result)
        .check_fingerprint()
        fs <- comm_filtered()
        .append_filter_provenance()
        write_sc_comm_sif(fs$table, file)
      }
    )

    output$dl_comm_centrality <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_centrality", "csv"),
      content = function(file) {
        req(comm_state$result)
        .check_fingerprint()
        .append_filter_provenance()
        utils::write.csv(comm_centrality_df(), file, row.names = FALSE)
      }
    )

    output$dl_comm_dotplot_png <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_dotplot", "png"),
      content = function(file) .export_figure(function() {
        plot_communication_dotplot(comm_state$result, comm_filtered()$table,
                                   seurat_obj = .view_object(),
                                   top_n_pairs = .parse_top_n(input$comm_dotplot_top_n))
      }, file)
    )
    output$dl_comm_dotplot_pdf <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_dotplot", "pdf"),
      content = function(file) .export_figure(function() {
        plot_communication_dotplot(comm_state$result, comm_filtered()$table,
                                   seurat_obj = .view_object(),
                                   top_n_pairs = .parse_top_n(input$comm_dotplot_top_n))
      }, file)
    )
    output$dl_comm_heatmap_png <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_pathway_heatmap", "png"),
      content = function(file) .export_figure(function() {
        plot_communication_pathway_heatmap(comm_state$result, comm_filtered()$table,
                                           seurat_obj = .view_object(),
                                           top_n_pathways = .parse_top_n(input$comm_heatmap_top_n),
                                           role = .pathway_role())
      }, file)
    )
    output$dl_comm_heatmap_pdf <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_pathway_heatmap", "pdf"),
      content = function(file) .export_figure(function() {
        plot_communication_pathway_heatmap(comm_state$result, comm_filtered()$table,
                                           seurat_obj = .view_object(),
                                           top_n_pathways = .parse_top_n(input$comm_heatmap_top_n),
                                           role = .pathway_role())
      }, file)
    )
    output$dl_comm_circle_png <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_circle_network", "png"),
      content = function(file) .export_figure(function() {
        plot_communication_circle(comm_state$result, comm_filtered()$table,
                                  seurat_obj = .view_object(),
                                  top_n_edges = .parse_top_n(input$comm_circle_top_n))
      }, file)
    )
    output$dl_comm_circle_pdf <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_circle_network", "pdf"),
      content = function(file) .export_figure(function() {
        plot_communication_circle(comm_state$result, comm_filtered()$table,
                                  seurat_obj = .view_object(),
                                  top_n_edges = .parse_top_n(input$comm_circle_top_n))
      }, file)
    )
    output$dl_comm_alluvial_png <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_alluvial", "png"),
      content = function(file) .export_figure(.build_alluvial_plot, file)
    )
    output$dl_comm_alluvial_pdf <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_alluvial", "pdf"),
      content = function(file) .export_figure(.build_alluvial_plot, file)
    )

    output$dl_comm_mapping <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_identity_mapping", "csv"),
      content = function(file) {
        req(comm_state$result)
        .check_fingerprint()
        df <- build_communication_identity_mapping_export(comm_state$result)
        utils::write.csv(df, file, row.names = FALSE)
      }
    )

    output$dl_comm_summary <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_import_summary", "csv"),
      content = function(file) {
        req(comm_state$result)
        .check_fingerprint()
        df <- build_communication_import_summary(comm_state$result)
        utils::write.csv(df, file, row.names = FALSE)
      }
    )

    output$dl_comm_liana_manifest <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "liana_sample_manifest", "csv"),
      content = function(file) {
        req(comm_state$collection)
        .check_fingerprint()
        utils::write.csv(liana_collection_sample_manifest(comm_state$collection),
                         file, row.names = FALSE)
      }
    )

    output$dl_comm_liana_condition_summary <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "liana_condition_summary", "csv"),
      content = function(file) {
        req(comm_state$collection)
        .check_fingerprint()
        utils::write.csv(liana_collection_condition_summary(comm_state$collection),
                         file, row.names = FALSE)
      }
    )

    output$dl_comm_rds <- downloadHandler(
      filename = function() communication_export_filename(comm_state$result, "communication_result", "rds"),
       content = function(file) {
         req(comm_state$result)
         .check_fingerprint()
         payload <- comm_state$result
         if (!is.null(comm_state$collection)) {
           payload <- list(
             type = "liana_collection",
             collection = comm_state$collection,
             active_sample = comm_state$active_sample,
             active_result = comm_state$result
           )
         }
         saveRDS(payload, file)
       }
     )

    # ── Contextes V1.x (roadmap CCC avancée) : sous-modules montés dans le
    # panneau existant — consommateurs du résultat canonique (comm_state est
    # partagé par référence), aucun recalcul de score, aucun nouveau panneau
    # latéral (friction UX n°2). ────────────────────────────────────────────
    mod_sc_communication_spatial_server("spatial", comm_state, global_data, shared_rv)
    mod_sc_communication_trajectory_server("trajectory", comm_state, global_data, shared_rv)
    mod_sc_communication_velocity_server("velocity_ctx", comm_state, global_data, shared_rv)
    mod_sc_communication_perturbation_server("perturbation", comm_state, global_data, shared_rv)
    mod_sc_communication_nichenet_server("nichenet", comm_state, global_data, shared_rv)

    # ── 5e pill : Synthèse multi-modale (consommateur pur) ───────────────────
    comm_synthesis <- reactive({
      req(comm_state$result)
      flt <- tryCatch(comm_filtered()$table, error = function(e) NULL)
      cr <- comm_state$ctx_results %||% list()
      build_communication_multimodal_synthesis(
        communication_result = comm_state$result,
        spatial_ctx = cr$spatial %||% NULL,
        trajectory_ctx = cr$trajectory %||% NULL,
        velocity_ctx = cr$velocity %||% NULL,
        perturbation_ctx = cr$perturbation %||% NULL,
        filtered_table = flt
      )
    })

    output$synth_status <- renderText({
      state_get(shared_rv, "comm_tabs_current")
      if (is.null(comm_state$result)) {
        return(.tr("Aucun résultat de communication importé ou calculé."))
      }
      syn <- comm_synthesis()
      sprintf(
        .tr("%d/%d contextes calculés — %d paire(s) — filtrage exploratoire (pas une p-value)."),
        as.integer(syn$qc$n_contexts_active %||% 0L), 4L,
        as.integer(syn$qc$n_pairs %||% 0L)
      )
    })

    output$synth_plot <- renderPlot({
      state_get(shared_rv, "comm_tabs_current")
      req(comm_state$result)
      plot_communication_multimodal_synthesis(comm_synthesis(), top_n = 20L)
    })

    output$synth_table <- DT::renderDT({
      state_get(shared_rv, "comm_tabs_current")
      req(comm_state$result)
      pt <- comm_synthesis()$pair_table
      dt <- ts_datatable(
        pt,
        page_length = 15L,
        filename_base = "sc_comm_multimodal_synthesis",
        filter = "none",
        scroll_x = TRUE
      )
      num_cols <- intersect(
        c("mean_imported_score", "spatial_frac", "traj_corr",
          "velocity_recv_mean", "pert_delta_score"),
        colnames(pt)
      )
      if (length(num_cols)) {
        dt <- DT::formatRound(dt, columns = num_cols, digits = 4L)
      }
      dt
    })

    output$synth_dl_csv <- downloadHandler(
      filename = function() "communication_multimodal_synthesis.csv",
      content = function(file) {
        req(comm_state$result)
        utils::write.csv(comm_synthesis()$pair_table, file, row.names = FALSE)
      }
    )

    # Expose state for tests (optional)
    return(comm_state)
  })
}

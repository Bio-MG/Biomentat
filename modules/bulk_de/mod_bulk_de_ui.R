# =============================================================================
# mod_bulk_de_ui.R — Bulk Child 2: all UI builders (i18n Phase 3.1)
# =============================================================================
# Pure UI-builder functions (no server logic, no reactivity) extracted
# verbatim from the pre-refactor monolithic mod_bulk_de.R. Kept together in
# one file since they are low-complexity and share no state — splitting them
# further would add file-count without reducing real complexity.
#
# i18n Phase 3.1:
#   - STATIC labels via i18n$t()
#   - Choice display names via .tr_plain() inside stats::setNames() (never
#     i18n$t() inside setNames() — would emit <span> and crash at UI build time)
#   - Choice VALUES stay stable ASCII
# =============================================================================


# ── UI: sidebar controls ──────────────────────────────────────────────────────

mod_bulk_de_ui <- function(id) {
  ns <- NS(id)
  tagList(
    selectInput(ns("condition_col"), i18n$t("Variable de Condition (principale)"), choices = NULL),
    selectizeInput(ns("covariates"), i18n$t("Covariables additionnelles (optionnel)"),
                   choices = NULL, multiple = TRUE,
                   options = list(placeholder = "Ex: batch, sex")),

    verbatimTextOutput(ns("design_formula_preview")),

    uiOutput(ns("de_readiness_check")),
    uiOutput(ns("no_rep_active_banner")),

    fluidRow(
      column(6, selectInput(ns("group_ref"),    i18n$t("Groupe R\u00e9f\u00e9rence"), choices = NULL)),
      column(6, selectInput(ns("group_target"), i18n$t("Groupe Cible"),     choices = NULL))
    ),

    selectInput(ns("de_engine"), i18n$t("Moteur Statistique"), choices = NULL),
    div(style = "display:flex;align-items:center;gap:6px;",
        checkboxInput(ns("shrink_lfc"), i18n$t("Shrinkage LFC (apeglm) \u2014 DESeq2 uniquement"), value = TRUE),
        tooltip(bsicons::bs_icon("info-circle"),
                i18n$t("R\u00e9duit les Log2FC artificiellement \u00e9lev\u00e9s sur les g\u00e8nes \u00e0 faible expression (haute variance d'\u00e9chantillonnage). Recommand\u00e9 pour le classement/visualisation ; laissez activ\u00e9 sauf besoin sp\u00e9cifique."))),

    # GEMS PA v1 (fiche 2026-11-04 §PA, D1/D2) — options sur le panneau DE
    # EXISTANT, pas d'UX nouvelle (pas de nouveau panneau/onglet). Deux
    # options moteur limma : bloc apparié (duplicateCorrelation) + seuil FC
    # du test treat. Choices du pair_col remplis côté serveur (mod_bulk_de_
    # engine.R, observateur condition_col) avec AUTO-DÉTECTION (D2 : auto +
    # avertissement i18n + override manuel = ce select).
    selectInput(ns("pair_col"), i18n$t("Colonne d'appariement (blocs)"),
                choices = stats::setNames("", i18n_plain("Aucun appariement (ind\u00e9pendant)")),
                selected = ""),
    tooltip(bsicons::bs_icon("info-circle"),
            i18n$t("Designs appari\u00e9s/bloqu\u00e9s : chaque bloc (ex: patient) porte un \u00e9chantillon de chaque groupe — analys\u00e9 par duplicateCorrelation au lieu d'un mod\u00e8le \u00ab ind\u00e9pendants \u00bb faux (moteur limma uniquement). La d\u00e9tection automatique pr\u00e9s\u00e9lectionne un candidat quand les m\u00e9tadonn\u00e9es en contiennent un.")),
    div(style = "display:flex;align-items:center;gap:6px;",
        numericInput(ns("treat_lfc"), i18n$t("Seuil FC du test TREAT (limma)"), value = 0, min = 0, step = 0.1),
        tooltip(bsicons::bs_icon("info-circle"),
                i18n$t("Teste contre un seuil de Fold-Change : seuls les g\u00e8nes dont |Log2FC| d\u00e9passe ce seuil peuvent \u00eatre significatifs (\u00e9limine les \u00ab significatifs triviaux \u00bb). 0 = test classique (eBayes)."))),

    # Plan sans r\u00e9plicat (n = p) : d\u00e9tection + contournement attest\u00e9.
    # Rendu c\u00f4t\u00e9 serveur (le diagnostic d\u00e9pend de la colonne condition
    # choisie) — voir mod_bulk_de_run.R::output$no_rep_bypass_ui.
    uiOutput(ns("no_rep_bypass_ui")),

    fluidRow(
      column(6, numericInput(ns("lfc_thresh"),  i18n$t("Seuil |Log2FC|"), value = 1,    min = 0, step = 0.1)),
      column(6, numericInput(ns("padj_thresh"), i18n$t("Seuil p-adj"),    value = 0.05, min = 0, max = 1, step = 0.01))
    ),

    # STAT-Q1 — correction pour tests multiples. Choix déclarés dans
    # config/defaults.R (TS_PADJ_METHODS) : jamais de liste en dur ici.
    # "fdr" est volontairement absent (alias de BH dans p.adjust.methods).
    selectInput(ns("padj_method"), i18n$t("M\u00e9thode de correction (p-adj)"),
                choices  = stats::setNames(TS_PADJ_METHODS, TS_PADJ_METHODS),
                selected = TS_PADJ_METHOD_DEFAULT),
    helpText(style = "font-size:0.78em;",
             i18n$t("S'applique aux tests DE (DESeq2/edgeR/limma) et \u00e0 l'enrichissement. Pour DESeq2, changer la m\u00e9thode recalcule p-adj \u00e0 partir du mod\u00e8le d\u00e9j\u00e0 ajust\u00e9 \u2014 sans r\u00e9ajustement.")),

    # PLOT-S1 — apparence des graphiques (thème + base_size). Résolu par
    # ts_theme() (R/plotting/theme.R) et appliqué à Volcano / MA / Heatmap.
    # Le défaut (minimal, 11) reproduit EXACTEMENT le rendu antérieur.
    hr(),
    h6(i18n$t("Apparence des graphiques"), style = "font-weight:bold;"),
    selectInput(ns("plot_theme"), i18n$t("Thème"),
                choices = stats::setNames(
                  TS_THEME_CHOICES,
                  c(.tr_plain("Minimal"), .tr_plain("Classique"),
                    .tr_plain("BW"), .tr_plain("Vide")))),
    sliderInput(ns("base_size"), i18n$t("Taille de police (base)"),
                min = 10, max = 20, value = TS_BASE_SIZE_DEFAULT, step = 1),

    textInput(ns("contrast_name"), i18n$t("Nom du contraste (auto si vide)"), placeholder = "Ex: KO_vs_WT"),

    actionButton(ns("run_de"), tagList(icon("play"), i18n$t("Lancer l'Analyse Diff\u00e9rentielle")),
                 class = "btn-success w-100"),
    shinyjs::hidden(
      actionButton(ns("btn_cancel_de"), i18n$t("\u26d4 Annuler le calcul DE"),
                   class = "btn-outline-danger btn-sm w-100 mt-1")
    ),

    uiOutput(ns("pairwise_btn_ui")),

    actionButton(ns("run_multimethod"),
                 tagList(icon("scale-balanced"), i18n$t("Comparer DESeq2 / edgeR / limma-voom")),
                 class = "btn-outline-warning w-100 mt-1"),
    helpText(i18n$t("Lance le M\u00caME contraste (Cible/R\u00e9f\u00e9rence ci-dessus) avec les 3 moteurs, puis calcule un consensus de rang \u2014 voir l'onglet \"Multi-m\u00e9thodes\".")),

    hr(),

    div(
      class = "border rounded p-2 mb-2", style = "background:#fff8e1;",
      checkboxInput(ns("adhoc_mode"),
                    tags$strong(tagList("\U0001f3af", i18n$t("Contraste Ad-hoc (s\u00e9lection manuelle d'\u00e9chantillons)"))),
                    value = FALSE),
      conditionalPanel(
        condition = "input.adhoc_mode == true", ns = ns,
        helpText(style = "font-size:0.8em;",
                 i18n$t("Ignore la colonne condition \u2014 reconstruit une m\u00e9tadonn\u00e9e minimale \u00e0 la vol\u00e9e.")),
        splitLayout(
          checkboxGroupInput(ns("adhoc_group_a"), i18n$t("Groupe A"), choices = NULL),
          checkboxGroupInput(ns("adhoc_group_b"), i18n$t("Groupe B"), choices = NULL)
        ),
        textInput(ns("adhoc_contrast_name"), i18n$t("Nom du contraste"), placeholder = "Ex: KO_vs_WT"),
        uiOutput(ns("adhoc_readiness")),
        actionButton(ns("run_de_adhoc"), tagList(icon("play"), i18n$t("Lancer l'Analyse (Ad-hoc)")),
                     class = "btn-warning w-100")
      )
    ),

    hr(),
    h6(i18n$t("Contrastes calcul\u00e9s:"), style = "font-weight:bold;"),
    selectInput(ns("active_contrast_view"), NULL, choices = NULL),
    div(class = "small text-muted mt-1", textOutput(ns("de_status")))
  )
}


# ── UI: Contrast Bar (B2-D, round 5 ; DE-STICKY fix 2026-11-08) ───────────────
# Barre de sélection montée EN TÊTE des onglets de visualisation DE
# (Volcano / MA-Plot / Heatmap) via le slot `header` du navset « Résultats
# Bulk RNA-seq » (mod_bulk.R) : changer de contraste actif n'exige plus
# l'aller-retour vers la sidebar Étape 2. `active_contrast_sticky` est un
# MIROIR de `active_contrast_view` (SOURCE DE VÉRITÉ, sidebar Étape 2) — la
# synchro bidirectionnelle (2 observers, garde !identical sur isolate) vit
# dans mod_bulk_de_run.R. Choix remplis côté serveur sur la même reactive
# shared_rv$contrasts que la synchro sidebar du moteur. ZÉRO changement
# statistique : pure navigation d'affichage.
# FIX 2026-11-08 (feedback opérateur : la barre masquait les menus de scroll
# des résultats bulk qui passaient DERRIÈRE elle) : `sticky-top` +
# `z-index:1000` RETIRÉS — la barre reste en tête du navset mais défile avec
# le contenu ; plus rien ne passe sous elle. Le changement de contraste en
# cours de scroll demande un retour en haut (le sélecteur sidebar Étape 2
# reste disponible en parallèle) — arbitrage opérateur assumé.
mod_bulk_de_contrast_bar_ui <- function(id) {
  ns <- NS(id)
  # FIX UX (2026-11-29, demande opérateur « panel way thinner ») : la barre
  # passait de ~90 px (label empilé + select 320 px) à UNE rangée compacte
  # (~40 px) — label inline + select 260 px, padding réduit. ET elle
  # n'apparaît plus que sur les onglets qui CONSOMMENT le contraste DE
  # (conditionalPanel, condition client-side sur input['bulk-main_tabs'] :
  # plus de barre vide au-dessus de QC/PCA/Signatures/Résumé). Le
  # conditionalPanel masque/affiche le MÊME nœud DOM — le select n'est jamais
  # re-rendu, la synchro bidirectionnelle B2-D (mod_bulk_de_run.R) reste
  # intacte et l'input ne repasse jamais par "".
  conditionalPanel(
    condition = paste0(
      "['tab_volcano','tab_ma','tab_de_diag','tab_heatmap','tab_table','tab_updown',",
      "'tab_multimethod','tab_dtu'].includes(input['bulk-main_tabs'])"
    ),
    div(class = "bulk-contrast-bar bg-light border-bottom py-0 px-2 mb-1 d-flex align-items-center gap-2",
        style = "min-height: 32px;",
        tags$span(class = "small fw-semibold text-muted text-nowrap",
                  i18n$t("Contraste actif")),
        div(style = "margin-bottom: 0; line-height: 1;",
            class = "bulk-contrast-select-wrap",
            selectInput(ns("active_contrast_sticky"), NULL,
                        choices = NULL, width = "240px")))
  )
}


# ── UI: Volcano Plot tab ──────────────────────────────────────────────────────

mod_bulk_de_volcano_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE,
    fill = FALSE,
    card_header("Volcano Plot"),
    card_body(
      fillable = FALSE,
      uiOutput(ns("sync_warning_banner")),
      fluidRow(
        column(4, checkboxInput(ns("volcano_interactive"), i18n$t("Interactif (Plotly \u2014 survol pour d\u00e9tails g\u00e8ne)"), value = FALSE)),
        column(3, checkboxInput(ns("volcano_gpu_canvas"), i18n$t("Canvas GPU (plotomics)"), value = FALSE)),
        column(5, selectizeInput(ns("volcano_drilldown_gene"),
                                 i18n$t("Inspecter un gène (clic ou recherche)"),
                                 choices = NULL,
                                 options = list(placeholder = .tr_plain("Cliquer un point ou choisir un gène..."))))
      ),
      div(
        class = "d-flex flex-wrap gap-2 align-items-end border rounded p-2 mb-2 bg-light",
        selectInput(
          ns("volcano_named_theme"),
          i18n$t("Th\u00e8me Curtain"),
          choices = stats::setNames(
            c("curtain_default", "nature_clean", "dark_slate", "high_contrast_cb", "pastel_minimal"),
            c(.tr_plain("Curtain par d\u00e9faut"),
              .tr_plain("Nature \u00e9pur\u00e9"),
              .tr_plain("Ardoise sombre"),
              .tr_plain("Contraste \u00e9lev\u00e9 (daltonisme)"),
              .tr_plain("Pastel minimal"))
          ),
          selected = "curtain_default",
          width = "210px"
        ),
        textInput(
          ns("volcano_highlight_genes"),
          i18n$t("G\u00e8nes surlign\u00e9s (Curtain)"),
          value = "",
          placeholder = "Ex: TP53, MYC, EGFR",
          width = "220px"
        ),
        div(
          class = "mb-3",
          downloadButton(
            ns("dl_volcano_session_json"),
            i18n$t("Exporter Volcano JSON"),
            class = "btn-sm btn-outline-primary"
          )
        ),
        fileInput(
          ns("volcano_session_json_upload"),
          i18n$t("Importer Volcano JSON"),
          accept = c(".json"),
          width = "220px"
        )
      ),
      uiOutput(ns("volcano_session_status_ui")),
      uiOutput(ns("volcano_container")),
      uiOutput(ns("volcano_drilldown_card")),
      uiOutput(ns("generic_omics_viz_ui")),
      tags$details(
        class = "mt-2 mb-2 border rounded p-2 bg-light",
        tags$summary(
          style = "cursor:pointer;font-weight:600;font-size:0.85em;",
          i18n$t("Distributions & Effets (Lollipop / Dumbbell / Raincloud / Ridgeline)")
        ),
        div(
          class = "mt-2",
          selectInput(
            ns("lotc_viz_mode"),
            i18n$t("Mode de visualisation"),
            choices = stats::setNames(
              c("lollipop", "dumbbell", "raincloud", "ridgeline"),
              c("Diverging Lollipop (ggtext)",
                "Condition Dumbbell (ggtext)",
                "Raincloud Distribution",
                "Ridgeline Distribution")
            ),
            selected = "lollipop",
            width = "300px"
          ),
          plotOutput(ns("plot_bulk_lotc"), height = "420px")
        )
      ),
      tags$details(
        class = "mt-2 mb-2 border rounded p-2 bg-light",
        tags$summary(
          style = "cursor:pointer;font-weight:600;font-size:0.85em;",
          i18n$t("Hotspots de mutations protéiques (Lollipop maftools)")
        ),
        div(
          class = "mt-2",
          div(
            class = "d-flex flex-wrap gap-2 align-items-end mb-2",
            fileInput(
              ns("maf_lollipop_file"),
              i18n$t("Table mutations (MAF / TSV / CSV)"),
              accept = c(".maf", ".tsv", ".csv", ".txt"),
              width = "260px"
            ),
            actionButton(
              ns("maf_lollipop_demo"),
              i18n$t("Charger exemple TP53"),
              class = "btn-sm btn-outline-primary mb-3"
            ),
            selectInput(
              ns("maf_lollipop_gene"),
              i18n$t("Gène (Lollipop)"),
              choices = NULL,
              width = "160px"
            ),
            numericInput(
              ns("maf_lollipop_top_lbl"),
              i18n$t("Top hotspots étiquetés"),
              value = 8L, min = 0L, max = 30L, step = 1L,
              width = "155px"
            ),
            downloadButton(ns("dl_maf_lollipop_png"), i18n$t("Export Lollipop (PNG)"),
                           class = "btn-sm btn-outline-secondary mb-3"),
            downloadButton(ns("dl_maf_lollipop_csv"), i18n$t("Export hotspots (CSV)"),
                           class = "btn-sm btn-outline-info mb-3")
          ),
          plotOutput(ns("maf_lollipop_plot"), height = "420px")
        )
      ),
      fluidRow(
        column(6, selectInput(ns("volcano_export_fmt"), i18n$t("Format export"),
                              choices = ts_export_format_choices_ui())),
        column(6, div(style = "margin-top:25px;",
                      downloadButton(ns("dl_volcano_png"), i18n$t("Export Volcano (statique)"),
                                     class = "btn-sm btn-secondary w-100")))
      )
    )
  )
}


# ── UI: MA-Plot tab ────────────────────────────────────────────────────────────

mod_bulk_de_ma_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE,
    fill = FALSE,
    card_header("MA-Plot"),
    card_body(
      fillable = FALSE,
      checkboxInput(ns("ma_interactive"), i18n$t("Interactif (Plotly \u2014 survol pour d\u00e9tails g\u00e8ne)"), value = FALSE),
      helpText(style = "font-size:0.8em;",
              i18n$t("Couleurs (Significatif / Non-sig.) : rouge = significatif selon les seuils log2FC / padj actifs, gris = non significatif.")),
      uiOutput(ns("ma_container")),
      fluidRow(
        column(6, selectInput(ns("ma_export_fmt"), i18n$t("Format export"),
                              choices = ts_export_format_choices_ui())),
        column(6, div(style = "margin-top:25px;",
                      downloadButton(ns("dl_ma_png"), i18n$t("Export MA-Plot (statique)"),
                                     class = "btn-sm btn-secondary w-100")))
      )
    )
  )
}


# ── UI: Heatmap tab ────────────────────────────────────────────────────────────

mod_bulk_de_heatmap_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE, fill = FALSE,
    card_header("Heatmap"),
    card_body(
      fillable = FALSE,
      uiOutput(ns("sync_warning_banner_heatmap")),
      tags$details(
        class = "mb-2 border rounded p-2 bg-light",
        tags$summary(
          style = "cursor:pointer;font-weight:600;font-size:0.85em;",
          i18n$t("Paramètres Heatmap (cliquer pour afficher / masquer)")
        ),
        div(
          class = "mt-2",
          fluidRow(
            column(4, numericInput(ns("heatmap_top_n"), i18n$t("Top N g\u00e8nes (par p-adj)"), value = 30, min = 2, max = 200)),
            column(4, selectizeInput(ns("heatmap_annot"), i18n$t("Annotation colonnes"), choices = NULL,
                                     options = list(placeholder = "\u2014", allowEmptyOption = TRUE))),
            column(4, selectInput(ns("heatmap_direction"), i18n$t("Sous-ensemble"),
                                  choices = stats::setNames(c("all","sig","up","down","ns"),
                                    c(.tr_plain("Tous (par p-adj)"), .tr_plain("Significatifs (Up+Down)"),
                                      .tr_plain("Up-r\u00e9gul\u00e9s"), .tr_plain("Down-r\u00e9gul\u00e9s"), .tr_plain("Non-significatifs")))))
          ),
          # PLOT-S4 — reglages de clustering exposes par ts_complex_heatmap().
          # Les libelles de choix sont des termes techniques (euclidean, ward.D2…)
          # identiques en FR et EN : pas de cle i18n a ajouter pour eux.
          fluidRow(
            column(4, selectInput(ns("heatmap_clust_distance"), i18n$t("Distance de clustering"),
                                  choices = stats::setNames(TS_HEATMAP_DISTANCES, TS_HEATMAP_DISTANCES),
                                  selected = "euclidean")),
            column(4, selectInput(ns("heatmap_clust_method"), i18n$t("Méthode de clustering"),
                                  choices = stats::setNames(TS_HEATMAP_METHODS, TS_HEATMAP_METHODS),
                                  selected = "complete")),
            column(4, numericInput(ns("heatmap_k_row"),
                                   i18n$t("Découpage en k groupes de lignes (0 = aucun)"),
                                   value = 0, min = 0, max = 20, step = 1))
          ),
          checkboxInput(ns("heatmap_clip_quantiles"), i18n$t("Borner les couleurs (q1-q99)"), value = FALSE)
        )
      ),
      uiOutput(ns("heatmap_capability_badge")),
      plotOutput(ns("plot_heatmap"), height = "660px"),
      fluidRow(
        column(6, selectInput(ns("heatmap_export_fmt"), i18n$t("Format export"),
                              choices = ts_export_format_choices_ui())),
        column(6, div(style = "margin-top:25px;",
                      downloadButton(ns("dl_heatmap"), tagList("\U0001f4e5", i18n$t("Export Heatmap")),
                                     class = "btn-sm btn-secondary w-100")))
      )
    )
  )
}


# ── UI: Table DE tab ───────────────────────────────────────────────────────────

mod_bulk_de_table_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE,
    max_height  = "1080px",
    card_header(i18n$t("Table DE")),
    div(
      style = "display:flex;justify-content:flex-end;gap:5px;margin-bottom:5px;flex-wrap:wrap;",
      actionButton(ns("send_de_to_scratchpad"), i18n$t("🧬 Top DE -> Panier"), class = "btn-sm btn-outline-info"),
      downloadButton(ns("dl_de_csv"),     "CSV",     class = "btn-sm btn-primary"),
      downloadButton(ns("dl_de_excel"),   "Excel",   class = "btn-sm btn-success"),
      downloadButton(ns("dl_de_parquet"), "Parquet", class = "btn-sm btn-outline-secondary"),
      downloadButton(ns("dl_de_rnk"),     "GSEA .rnk", class = "btn-sm btn-outline-secondary")
    ),
    DTOutput(ns("table_de")),
    uiOutput(ns("table_de_linked_panel"))
  )
}


# ── UI: Résumé Up/Down tab (barchart, all computed contrasts) ────────────────

mod_bulk_de_summary_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE,
    fill = FALSE,
    card_header(i18n$t("R\u00e9sum\u00e9 Up/Down")),
    card_body(
      fillable = FALSE,
      div(class = "alert alert-light", style = "font-size:0.85em;border-left:3px solid #18BC9C;",
          bsicons::bs_icon("info-circle"),
          " ", i18n$t("Nombre de g\u00e8nes Up / Down par contraste calcul\u00e9, selon les seuils |Log2FC| / p-adj actuels (\u00c9tape 2) \u2014 se met \u00e0 jour en direct si vous changez les seuils, sans recalcul DE.")),
      div(style = "flex-shrink:0;", plotOutput(ns("plot_updown"), height = "620px")),
      div(class = "mt-2", downloadButton(ns("dl_updown_png"), i18n$t("Export PNG"), class = "btn-sm btn-secondary")),
      hr(),
      h6(i18n$t("Table r\u00e9capitulative"), style = "font-weight:bold;"),
      DTOutput(ns("table_updown")),
      div(class = "mt-2", downloadButton(ns("dl_updown_csv"), i18n$t("Export CSV"), class = "btn-sm btn-info"))
    )
  )
}


# ── UI: Venn/UpSet tab (compare gene sets across contrasts) ──────────────────

mod_bulk_de_venn_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE,
    fill = FALSE,
    card_header("Venn / UpSet"),
    card_body(
      fillable = FALSE,
      div(class = "alert alert-light", style = "font-size:0.85em;border-left:3px solid #9B59B6;",
         bsicons::bs_icon("info-circle"),
         " ", i18n$t("Compare les g\u00e8nes significatifs ENTRE plusieurs contrastes (utile apr\u00e8s un run Pairwise auto). Seuils utilis\u00e9s : ceux du panneau \u00c9tape 2 (|Log2FC| / p-adj) \u2014 se mettent \u00e0 jour en direct si vous les changez, sans recalcul DE.")),
      uiOutput(ns("venn_gate_message")),
      fluidRow(
        column(7, selectizeInput(ns("venn_contrasts"), i18n$t("Contrastes \u00e0 comparer"),
                                 choices = NULL, multiple = TRUE,
                                 options = list(maxItems = 6, placeholder = .tr_plain("2 \u00e0 6 contrastes")))),
        column(5, radioButtons(ns("venn_type"), i18n$t("Type de diagramme"),
                               choices = stats::setNames(c("upset","venn"),
                                 c(.tr_plain("UpSet (recommand\u00e9)"), .tr_plain("Venn (2-4 contrastes)"))),
                               selected = "upset"))
      ),
      checkboxInput(ns("venn_direction_aware"),
                   i18n$t("Distinguer Up / Down (chaque contraste devient 2 ensembles)"), value = FALSE),
      div(style = "min-width:600px;overflow-x:auto;height:580px;",
         plotOutput(ns("venn_plot"), height = "560px")),
      fluidRow(
        column(6, downloadButton(ns("dl_venn_png"), i18n$t("Export PNG"), class = "btn-sm btn-secondary w-100")),
        column(6, downloadButton(ns("dl_venn_genes_csv"), i18n$t("Export g\u00e8nes par intersection (CSV)"),
                                 class = "btn-sm btn-info w-100"))
      ),
      hr(),
      h6(i18n$t("Table des intersections"), style = "font-weight:bold;"),
      div(style = "min-height:200px;overflow-y:auto;",
          DTOutput(ns("venn_intersection_table")))
    )
  )
}


# ── UI: Multi-méthodes tab (getAllDE + rankConsensus + Venn 3-méthodes) ──────

mod_bulk_de_multimethod_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE,
    fill = FALSE,
    card_header(i18n$t("Multi-m\u00e9thodes (DESeq2 / edgeR / limma-voom)")),
    card_body(
      fillable = FALSE,
      div(class = "alert alert-light", style = "font-size:0.85em;border-left:3px solid #F39C12;",
         bsicons::bs_icon("info-circle"),
         " ", i18n$t("Compare le M\u00caME contraste (Cible/R\u00e9f\u00e9rence du panneau \u00c9tape 2) avec les 3 moteurs statistiques disponibles. Le consensus de rang moyenne le classement p-value de chaque m\u00e9thode \u2014 un g\u00e8ne coh\u00e9rent entre m\u00e9thodes (rang faible, m\u00eame sens du Log2FC) est un candidat plus robuste qu'un g\u00e8ne significatif sur une seule m\u00e9thode.")),

      uiOutput(ns("multimethod_status_ui")),

      navset_tab(
        nav_panel(
          i18n$t("Venn / UpSet (m\u00e9thodes)"),
          radioButtons(ns("mm_venn_type"), i18n$t("Type de diagramme"),
                      choices = stats::setNames(c("upset","venn"),
                        c(.tr_plain("UpSet (recommand\u00e9)"), .tr_plain("Venn (2-3 m\u00e9thodes)"))),
                      selected = "upset", inline = TRUE),
          plotOutput(ns("mm_venn_plot"), height = "480px"),
          downloadButton(ns("dl_mm_venn_png"), i18n$t("Export PNG"), class = "btn-sm btn-secondary mt-2")
        ),
        nav_panel(
          i18n$t("Alluvial (DESeq2 / edgeR / limma)"),
          plotOutput(ns("mm_alluvial_plot"), height = "480px"),
          downloadButton(ns("dl_mm_alluvial_png"), i18n$t("Export PNG"), class = "btn-sm btn-secondary mt-2")
        ),
        nav_panel(
          i18n$t("Table consensus"),
          helpText(i18n$t("Tri\u00e9e par rang moyen (mean_rank) \u2014 les g\u00e8nes les plus consistants entre m\u00e9thodes apparaissent en premier.")),
          DTOutput(ns("mm_consensus_table")),
          downloadButton(ns("dl_mm_consensus_csv"), i18n$t("Export CSV"), class = "btn-sm btn-info mt-2")
        ),
        nav_panel(
          i18n$t("UpSet multi-modèles (filtres dynamiques)"),
          div(
            class = "alert alert-light small mb-2",
            i18n$t("Ajustez les seuils par modèle (|Log2FC|, p-adj, direction) pour filtrer dynamiquement les intersections UpSet (OmicNavigator).")
          ),
          uiOutput(ns("mm_upset_rules_ui")),
          div(
            class = "d-flex flex-wrap gap-2 align-items-end my-2",
            numericInput(
              ns("mm_upset_min_size"),
              i18n$t("Taille min. intersection"),
              value = 1L, min = 1L, max = 500L, step = 1L,
              width = "170px"
            ),
            selectInput(
              ns("mm_upset_combo_sel"),
              i18n$t("Intersection à surligner"),
              choices = stats::setNames("", .tr_plain("Aucune")),
              selected = "",
              width = "260px"
            ),
            actionButton(
              ns("mm_upset_pin_btn"),
              i18n$t("📌 Épingler cette intersection au Panier"),
              class = "btn-sm btn-outline-primary mb-3"
            ),
            downloadButton(
              ns("dl_mm_upset_png"),
              i18n$t("Export UpSet (PNG)"),
              class = "btn-sm btn-outline-secondary mb-3"
            ),
            downloadButton(
              ns("dl_mm_upset_csv"),
              i18n$t("Export intersections (CSV)"),
              class = "btn-sm btn-outline-info mb-3"
            )
          ),
          plotOutput(ns("mm_upset_filter_plot"), height = "500px"),
          DTOutput(ns("mm_upset_filter_table"))
        )
      )
    )
  )
}


# ── UI: DTU tab (Differential Transcript Usage via edgeR::diffSpliceDGE) ──────

mod_bulk_de_dtu_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE,
    fill = FALSE,
    card_header(i18n$t("DTU \u2014 Usage diff\u00e9rentiel de transcrits (Isoformes)")),
    card_body(
      fillable = FALSE,
      div(class = "alert alert-light", style = "font-size:0.85em;border-left:3px solid #18BC9C;",
          bsicons::bs_icon("info-circle"),
          " ", i18n$t("D\u00e9tecte les basculements d'isoformes (edgeR::diffSpliceDGE) sur une matrice de comptages au niveau transcrit avec une table de correspondance transcript_id -> gene_id.")),
      fluidRow(
        column(5, fileInput(ns("dtu_tx2gene_file"),
                            i18n$t("Table tx2gene (CSV/TSV : transcript_id, gene_id)"),
                            accept = c(".csv", ".tsv", ".txt"))),
        column(4, selectInput(ns("dtu_test_method"),
                              i18n$t("Test statistique DTU"),
                              choices = stats::setNames(
                                c("Simes", "F", "t"),
                                c(.tr_plain("Simes (g\u00e8ne)"),
                                  .tr_plain("F-test (g\u00e8ne)"),
                                  .tr_plain("t-test (transcrit)"))
                              ),
                              selected = "Simes")),
        column(3, div(style = "margin-top:24px;",
                      actionButton(ns("run_dtu"), i18n$t("Lancer l'analyse DTU"),
                                   icon = icon("dna"), class = "btn-primary w-100")))
      ),
      fluidRow(
        class = "mt-2 align-items-center",
        column(5, radioButtons(
          ns("dtu_tx2gene_source"), i18n$t("Source tx2gene int\u00e9gr\u00e9e"),
          choices = stats::setNames(
            c("auto", "org_hs", "org_mm", "txdb", "gtf"),
            c(.tr_plain("Auto-d\u00e9tection hors-ligne (ENST / ENSMUST / RefSeq / UCSC)"),
              .tr_plain("Humain (org.Hs.eg.db)"),
              .tr_plain("Souris (org.Mm.eg.db)"),
              .tr_plain("UCSC hg19 (TxDb)"),
              .tr_plain("Fichier GTF/GFF"))
          ),
          selected = "auto", inline = TRUE
        )),
        column(4, conditionalPanel(
          condition = sprintf("input['%s'] == 'gtf'", ns("dtu_tx2gene_source")),
          fileInput(ns("dtu_gtf_file"), i18n$t("Fichier GTF/GFF"),
                    accept = c(".gtf", ".gff", ".gff3", ".gz"))
        )),
        column(3, actionButton(
          ns("btn_build_tx2gene"), i18n$t("G\u00e9n\u00e9rer la table tx2gene"),
          icon = icon("wand-magic-sparkles"), class = "btn-outline-primary btn-sm w-100"
        ))
      ),
      verbatimTextOutput(ns("dtu_tx2gene_preview"), placeholder = TRUE),
      verbatimTextOutput(ns("dtu_status"), placeholder = TRUE),
      navset_tab(
        nav_panel(i18n$t("G\u00e8nes DTU"), DTOutput(ns("dtu_gene_table"))),
        nav_panel(i18n$t("Transcrits / Isoformes"), DTOutput(ns("dtu_tx_table"))),
        nav_panel(
          i18n$t("Graphiques DTU"),
          layout_columns(
            col_widths = c(6, 6),
            fill = FALSE,
            div(plotOutput(ns("dtu_volcano_plot"), height = "460px")),
            div(
              selectInput(ns("dtu_plot_gene"), i18n$t("G\u00e8ne \u00e0 inspecter (isoformes)"), choices = NULL),
              plotOutput(ns("dtu_gene_plot"), height = "400px")
            )
          )
        )
      )
    )
  )
}

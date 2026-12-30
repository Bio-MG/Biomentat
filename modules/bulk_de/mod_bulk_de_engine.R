# =============================================================================
# mod_bulk_de_engine.R — Bulk Child 2: control-plane / shared plumbing
# (i18n Phase 3.1 — central language observer)
# =============================================================================
# Owns everything that is NOT specific to "running a DE contrast" or to one
# particular output tab:
#   - DE engine availability + selection (DESeq2/edgeR/limma-voom)
#   - Metadata-driven choices (condition_col, covariates, heatmap_annot)
#   - group_ref/group_target sync when condition_col changes
#   - Design formula preview + proactive readiness/validation banner
#   - Mirroring scalars (lfc_thresh, padj_thresh, heatmap_top_n,
#     heatmap_annot, active_condition_col) to shared_rv, read by
#     mod_bulk_report.R across module namespaces
#   - "Contraste actif" selector sync (keeps the dropdown in sync with
#     shared_rv$contrasts regardless of WHO wrote it — run_de, pairwise, or
#     the auto-pipeline in mod_bulk.R writing shared_rv$contrasts directly)
#   - de_status text output
#   - .de_make_helpers(): factory for the two small closures shared by
#     mod_bulk_de_run.R, mod_bulk_de_pairwise.R and mod_bulk_de_multimethod.R
#     (design_str(), register_contrast()) — single source of truth instead
#     of duplicating them in three files.
#
# i18n Phase 3.1:
#   - One central observeEvent(global_data$language) pushes ALL DE input
#     labels/choices via update*Input (all .de_*_server share same session).
#   - Engine availability + de_status translated via session-scoped .tr().
#   - Static choice labels use .tr_plain() pattern (values stay ASCII).
#
# Depends on helpers_bulk.R: validate_bulk_design(), check_design_confounding().
# Depends on global.R: has_limma, .strip_i18n_html, .tr_plain, .t_fmt.
# =============================================================================

#' Clauses i18n-safe decrivant les genes exclus du test (STAT-Q3)
#'
#' Retourne des CLES de traduction + un compteur, jamais une phrase : la phrase
#' est composee au rendu, dans la langue courante (meme patron que
#' multimethod_status_rv / mapping_summary_data, voir plus bas). Les clauses a 0
#' sont OMISES — l'utilisateur ne voit que ce qui concerne le contraste affiche.
#'
#' Vit ici (et non dans R/) parce que ce sont des libelles d'interface ; le
#' COMPTAGE, lui, est du domaine et vit dans de_exclusion_counts().
#'
#' @param counts liste renvoyee par de_exclusion_counts().
#' @return liste de list(key = <texte FR>, n = <entier>), eventuellement vide.
.de_exclusion_clauses <- function(counts) {
  out <- list()
  if (isTRUE(counts$n_cooks > 0))
    out[[length(out) + 1]] <- list(
      key = "{n} g\u00e8ne(s) exclu(s) du test (outlier Cook's distance)",
      n   = counts$n_cooks)
  if (isTRUE(counts$n_zero > 0))
    out[[length(out) + 1]] <- list(
      key = "{n} g\u00e8ne(s) non exprim\u00e9(s)",
      n   = counts$n_zero)
  if (isTRUE(counts$n_filtered > 0))
    out[[length(out) + 1]] <- list(
      key = "{n} g\u00e8ne(s) \u00e9cart\u00e9(s) par le filtrage ind\u00e9pendant (faible expression)",
      n   = counts$n_filtered)
  out
}

#' Build the two small closures shared across the DE sub-modules
#'
#' @param input Shiny `input` object for the "de" module namespace.
#' @param shared_rv reactiveValues shared across bulk sibling modules.
#' @return list(design_str = function(), register_contrast = function(name, res, engine),
#'   remember_padj_ctx = function(...))
.de_make_helpers <- function(input, shared_rv) {
  design_str <- function() {
    terms <- unique(c(input$covariates, input$condition_col))
    paste0("~ ", paste(terms, collapse = " + "))
  }
  # M13 : le moteur estampillé sur le RÉSULTAT, pas sur la sélection courante.
  # Le sous-titre des 3 onglets de visualisation lit cet attribut : il décrit
  # donc le contraste affiché même si l'utilisateur change `de_engine` après
  # coup (ou si le contraste vient du panneau pairwise / du mode sans réplicat).
  register_contrast <- function(name, res, engine = NULL) {
    current <- shared_rv$contrasts %||% list()
    parts <- strsplit(as.character(name), "_vs_", fixed = TRUE)[[1]]
    if (length(parts) == 2L && nzchar(parts[1]) && nzchar(parts[2])) {
      rev_name <- paste0(parts[2], "_vs_", parts[1])
      if (rev_name %in% names(current) && !identical(rev_name, name)) {
        current[[rev_name]] <- NULL
        if (!is.null(shared_rv$de_padj_ctx) && rev_name %in% names(shared_rv$de_padj_ctx)) {
          pctx <- shared_rv$de_padj_ctx
          pctx[[rev_name]] <- NULL
          shared_rv$de_padj_ctx <- pctx
        }
        if (identical(shared_rv$active_contrast, rev_name)) {
          shared_rv$active_contrast <- name
        }
      }
    }
    current[[name]] <- bulk_de_stamp_engine(res, engine)
    shared_rv$contrasts <- current
  }
  # STAT-Q1 — enregistre de quoi RECALCULER padj à partir du dds DÉJÀ ajusté
  # (DESeq2::results() seul, jamais de DESeq() relancé) quand l'utilisateur
  # change la méthode de correction. Stocké PAR CONTRASTE, sinon le recalcul
  # « live » casserait dès qu'on bascule sur un autre contraste. Seuls les
  # contrastes DESeq2 en ont un : edgeR/limma n'ont pas de modèle en cache à
  # ré-interroger, leur méthode est figée au moment du run.
  remember_padj_ctx <- function(name, dds, condition_col, group_target, group_ref,
                                shrink, method) {
    ctx <- shared_rv$de_padj_ctx %||% list()
    ctx[[name]] <- list(dds = dds, condition_col = condition_col,
                        group_target = group_target, group_ref = group_ref,
                        shrink = isTRUE(shrink), method = method)
    shared_rv$de_padj_ctx <- ctx
  }
  list(design_str = design_str, register_contrast = register_contrast,
       remember_padj_ctx = remember_padj_ctx)
}

#' Control-plane server logic (see file header for scope)
#' @param input,output,session,ns Standard Shiny module pieces (from the
#'   PARENT moduleServer(id, ...) call in mod_bulk_de.R — this is a plain R
#'   function, not a nested Shiny module, so it shares the exact same
#'   reactive namespace as every other `.de_*_server()` sibling function).
#' @param global_data,shared_rv App-wide and bulk-wide reactiveValues.
.de_engine_server <- function(input, output, session, ns, global_data, shared_rv) {

  # ── Engine availability (graceful degradation, language-aware) ─────────
  available_engines <- reactive({
    global_data$language
    .trl <- function(key) { tr <- global_data$i18n; if (is.null(tr)) return(key)
                            tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key) }
    c(
      if (requireNamespace("DESeq2", quietly = TRUE)) stats::setNames(c("deseq2"), c(.trl("DESeq2 (recommand\u00e9)"))),
      if (requireNamespace("edgeR",  quietly = TRUE)) c("edgeR" = "edger"),
      if (has_limma)                                  c("limma-voom" = "limma"),
      if (has_limma && bulk_dream_available())        c("limma-dream" = "dream"),
      if (exists("run_bulk_mnar_de", mode = "function")) stats::setNames(c("mnar"), c(.trl("PolySTest MNAR/MAR (NAs / prot\u00e9omique)"))),
      if (exists("run_generic_omics_de", mode = "function")) stats::setNames(c("generic_omics"), c(.trl("Omics g\u00e9n\u00e9rique (limma / Welch t)")))
    )
  })

  .default_de_engine <- function(eng, bulk_obj) {
    if (length(eng) == 0L) return(character(0))
    if (identical(bulk_obj$data_type, "generic_omics") || isFALSE(bulk_obj$is_count_matrix)) {
      mod <- tolower(as.character(bulk_obj$omics_modality %||% bulk_obj$modality %||% ""))
      if (mod %in% c("lipidomics", "metabolomics") && "generic_omics" %in% eng) {
        return("generic_omics")
      }
      if (anyNA(bulk_obj$counts) && "mnar" %in% eng) return("mnar")
      if ("generic_omics" %in% eng) return("generic_omics")
    }
    eng[1L]
  }

  observe({
    eng <- available_engines()
    .trl <- function(key) { tr <- global_data$i18n; if (is.null(tr)) return(key)
                            tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key) }
    # FIX (audit GUI 2026-11-22, captures B08-B15) : validate(need(...)) TUAIT
    # l'observer au premier passage quand l'init différée [F2] n'avait pas
    # encore attaché edgeR/limma (les modules sont créés avant l'attachement
    # des paquets d'analyse) — le sélecteur restait bloqué sur DESeq2 pour
    # toute la session, car seule la variable de langue peut re-déclencher cet
    # observer. On re-sonde au cycle suivant au lieu d'abandonner.
    if (length(eng) == 0) {
      invalidateLater(1000, session)
      return()
    }
    sel <- .default_de_engine(eng, shiny::isolate(global_data$bulk_obj))
    updateSelectInput(session, "de_engine", choices = eng, selected = sel)
  })

  # ── i18n (Phase 3.1): central label push for the whole DE namespace ────
  # All .de_*_server() functions share this moduleServer's session/input, so
  # one observer pushes labels for every DE input on language switch.
  observeEvent(global_data$language, {
    .trl <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }
    updateSelectInput(session, "condition_col", label = .trl("Variable de Condition (principale)"))
    updateSelectizeInput(session, "covariates", label = .trl("Covariables additionnelles (optionnel)"))
    updateSelectInput(session, "group_ref",    label = .trl("Groupe R\u00e9f\u00e9rence"))
    updateSelectInput(session, "group_target", label = .trl("Groupe Cible"))
    updateSelectInput(session, "de_engine",    label = .trl("Moteur Statistique"))
    # SCI-26: surface missing optional 'apeglm' directly on the checkbox label.
    shrink_lbl <- .trl("Shrinkage LFC (apeglm) \u2014 DESeq2 uniquement")
    if (!requireNamespace("apeglm", quietly = TRUE)) {
      shrink_lbl <- paste0(shrink_lbl, " [apeglm absent]")
    }
    updateCheckboxInput(session, "shrink_lfc",  label = shrink_lbl)
    updateNumericInput(session, "lfc_thresh",   label = .trl("Seuil |Log2FC|"))
    updateNumericInput(session, "padj_thresh",  label = .trl("Seuil p-adj"))
    updateSelectInput(session, "padj_method",   label = .trl("M\u00e9thode de correction (p-adj)"))
    updateSelectInput(session, "plot_theme",    label = .trl("Th\u00e8me"),
      choices = stats::setNames(TS_THEME_CHOICES,
        c(.trl("Minimal"), .trl("Classique"), .trl("BW"), .trl("Vide"))))
    updateSliderInput(session, "base_size",     label = .trl("Taille de police (base)"))
    updateTextInput(session, "contrast_name",    label = .trl("Nom du contraste (auto si vide)"))
    updateTextInput(session, "adhoc_contrast_name", label = .trl("Nom du contraste"))
    updateCheckboxGroupInput(session, "adhoc_group_a", label = .trl("Groupe A"))
    updateCheckboxGroupInput(session, "adhoc_group_b", label = .trl("Groupe B"))
    # heatmap tab inputs
    updateNumericInput(session, "heatmap_top_n", label = .trl("Top N g\u00e8nes (par p-adj)"))
    updateSelectizeInput(session, "heatmap_annot", label = .trl("Annotation colonnes"))
    updateSelectInput(session, "heatmap_direction", label = .trl("Sous-ensemble"),
      choices = stats::setNames(c("all","sig","up","down","ns"),
        c(.trl("Tous (par p-adj)"), .trl("Significatifs (Up+Down)"),
          .trl("Up-r\u00e9gul\u00e9s"), .trl("Down-r\u00e9gul\u00e9s"), .trl("Non-significatifs"))))
    updateSelectInput(session, "heatmap_export_fmt", label = .trl("Format export"))
    updateCheckboxInput(session, "heatmap_clip_quantiles", label = .trl("Borner les couleurs (q1-q99)"))
    # venn tab
    updateSelectizeInput(session, "venn_contrasts", label = .trl("Contrastes \u00e0 comparer"),
      options = list(maxItems = 6, placeholder = .trl("2 \u00e0 6 contrastes")))
    updateRadioButtons(session, "venn_type", label = .trl("Type de diagramme"),
      choices = stats::setNames(c("upset","venn"),
        c(.trl("UpSet (recommand\u00e9)"), .trl("Venn (2-4 contrastes)"))))
    updateCheckboxInput(session, "venn_direction_aware",
      label = .trl("Distinguer Up / Down (chaque contraste devient 2 ensembles)"))
    # multimethod tab
    updateRadioButtons(session, "mm_venn_type", label = .trl("Type de diagramme"),
      choices = stats::setNames(c("upset","venn"),
        c(.trl("UpSet (recommand\u00e9)"), .trl("Venn (2-3 m\u00e9thodes)"))))
  }, ignoreInit = TRUE)

  # ── Helper: sync covariates, group_ref/group_target & pair_col ───────────
  .sync_cond_dependents <- function(meta, cond_col, bulk_obj, reset_groups = FALSE) {
    cat_cols <- if (is.null(meta) || !ncol(meta)) character(0) else {
      cc <- names(meta)[vapply(meta, function(x) is.character(x) || is.factor(x), logical(1))]
      if (length(cc) == 0) names(meta) else cc
    }
    covar_cols <- setdiff(cat_cols, cond_col)
    covar_selected <- if (isTRUE(reset_groups)) {
      character(0)
    } else {
      setdiff(input$covariates %||% character(0), cond_col)
    }
    updateSelectizeInput(session, "covariates", choices = covar_cols,
                         selected = covar_selected, server = TRUE)

    if (is.null(bulk_obj) || is.null(meta) || !length(cond_col) ||
        !nzchar(cond_col[1L]) || !(cond_col[1L] %in% colnames(meta))) {
      updateSelectInput(session, "group_ref", choices = character(0), selected = "")
      updateSelectInput(session, "group_target", choices = character(0), selected = "")
      updateSelectInput(session, "pair_col", choices = character(0), selected = "")
      return(invisible(NULL))
    }

    lvls <- unique(stats::na.omit(as.character(meta[[cond_col[1L]]])))
    .trl <- function(key) { tr <- global_data$i18n; if (is.null(tr)) return(key)
                            tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key) }
    if (length(lvls) >= 2L) {
      keep <- !isTRUE(reset_groups) &&
        nzchar(input$group_ref %||% "") && nzchar(input$group_target %||% "") &&
        input$group_ref %in% lvls && input$group_target %in% lvls
      updateSelectInput(session, "group_ref",
                        choices = lvls,
                        selected = if (keep) input$group_ref else lvls[1L])
      updateSelectInput(session, "group_target",
                        choices = lvls,
                        selected = if (keep) input$group_target else lvls[min(2L, length(lvls))])
      if (!keep && (nzchar(input$group_ref %||% "") || nzchar(input$group_target %||% ""))) {
        shared_rv$de_decl_valid <- FALSE
      }
    } else {
      updateSelectInput(session, "group_ref", choices = character(0), selected = "")
      updateSelectInput(session, "group_target", choices = character(0), selected = "")
    }

    cat_cols_pa <- names(meta)[vapply(meta, function(x) is.character(x) || is.factor(x), logical(1))]
    pair_supported <- !identical(bulk_obj$data_type, "generic_omics") &&
      !isFALSE(bulk_obj$is_count_matrix)
    cand <- if (pair_supported) {
      tryCatch(bulk_detect_pair_col(meta, cond_col[1L],
                                    covariates = covar_selected),
               error = function(e) NULL)
    } else {
      NULL
    }
    pair_choices <- stats::setNames(c("", cat_cols_pa),
                                    c(.trl("Aucun appariement (indépendant)"), cat_cols_pa))
    updateSelectInput(session, "pair_col", choices = pair_choices,
                      selected = if (!is.null(cand)) cand else "")
    if (!is.null(cand) && !identical(cand, input$pair_col)) {
      eng_now <- tryCatch(shiny::isolate(available_engines()), error = function(e) character(0))
      if ("limma" %in% eng_now && !identical(input$de_engine, "limma")) {
        updateSelectInput(session, "de_engine", selected = "limma")
      }
      msg <- .trl("Design apparié détecté — colonne « {col} » présélectionnée comme bloc (duplicateCorrelation, moteur limma). Modifiable dans « Colonne d'appariement ».")
      showNotification(gsub("{col}", cand, msg, fixed = TRUE),
                       id = "pa_pair_detect", type = "warning", duration = 12)
    }
    invisible(NULL)
  }

  # ── Refresh metadata-driven choices when bulk_obj changes ────────────────
  # BULK-2 (fix 2026-11-06) : PAS de req() sur les métadonnées — un jeu sans
  # colonnes exploitables VIDE les sélecteurs (honnêteté) au lieu d'aborter
  # l'observer et laisser les choix de l'ère précédente.
  observeEvent(global_data$bulk_obj, {
    meta <- global_data$bulk_obj$metadata
    cat_cols <- if (is.null(meta) || !ncol(meta)) character(0) else {
      cc <- names(meta)[vapply(meta, function(x) is.character(x) || is.factor(x), logical(1))]
      if (length(cc) == 0) names(meta) else cc
    }

    .pick_default_condition_col <- function(m, cols) {
      if (is.null(m) || !length(cols)) return(character(0))
      pref <- c("condition", "group", "treatment", "status", "phenotype", "class")
      n_r <- nrow(m)
      valid <- cols[vapply(cols, function(cn) {
        vals <- unique(stats::na.omit(as.character(m[[cn]])))
        length(vals) >= 2L && length(vals) < n_r
      }, logical(1))]
      if (length(valid) > 0L) {
        hit <- valid[tolower(valid) %in% pref]
        if (length(hit) > 0L) return(hit[1L])
        return(valid[1L])
      }
      cols[1L]
    }
    def_cond <- .pick_default_condition_col(meta, cat_cols)
    updateSelectInput(session, "condition_col", choices = cat_cols, selected = def_cond)
    # FIX (audit GUI 2026-11-22, captures B08-B09) : la variable de condition
    # ne peut jamais être sa propre covariable — exclure des choix + purger la
    # sélection au chargement d'un dataset. Le purge AU CHANGEMENT de condition
    # est géré par l'observer séparé ci-dessous (V3c) : le re-push des choix de
    # condition_col DANS cet observer réinitialisait la sélection UI à chaque
    # switch (snap-back < 400 ms mesuré par le driver, W01) — d'où la scission.
    .sync_cond_dependents(meta, def_cond, global_data$bulk_obj, reset_groups = TRUE)
    updateSelectizeInput(session, "heatmap_annot", choices = cat_cols, server = FALSE)
    eng <- shiny::isolate(available_engines())
    if (length(eng) > 0L) {
      updateSelectInput(session, "de_engine",
                        selected = .default_de_engine(eng, global_data$bulk_obj))
    }
  }, ignoreNULL = TRUE)

  # FIX V3c (vérification driver, W01) : purge des covariables AU CHANGEMENT de
  # condition_col — sans re-pusher les choix de condition_col (sinon cascade
  # snap-back). Corrige aussi le piège initial : au premier push bulk_obj,
  # input$condition_col n'est pas encore résolu (websocket) et setdiff(…, NULL)
  # laissait passer 'condition' ; dès sa résolution, cet observer re-purge.
  observeEvent(input$condition_col, {
    global_data$ts_drive_pending_condition_col <- NULL
    meta <- global_data$bulk_obj$metadata
    .sync_cond_dependents(meta, input$condition_col, global_data$bulk_obj, reset_groups = FALSE)
  }, ignoreNULL = TRUE)

  # BULK-6 : un remplacement de dataset (bulk_obj_epoch : imports, GEO,
  # fusion, activation d'un jeu enregistré) PÉRIME la déclaration du
  # contraste. Le sélecteur « Active contrast » est déjà réinitialisé par
  # l'observer shared_rv$contrasts ci-dessous (purge -> choices vides).
  observeEvent(global_data$bulk_obj_epoch, {
    if ((global_data$bulk_obj_epoch %||% 0L) > 1L) {
      shared_rv$de_decl_valid <- FALSE
    }
  }, ignoreInit = TRUE)

  # BULK-6 : canaux EXPLICITES de re-déclaration (les seuls qui re-valident) :
  #   1. injection drive des inputs session-dérivés de bulk_de — marqueur
  #      ts_drive_de_declared posé par drive_watcher.R après une injection
  #      réussie (le drive re-déclare toujours ses groupes : recette b1) ;
  #   2. le bouton « Re-déclarer ce contraste » du banner de sync
  #      (rendu par mod_bulk_de_viz.R, handler .de_viz_server).
  # Le re-pick automatique ci-dessus NE re-valide PAS (canal silencieux) ;
  # la garde au RUN refuse tant que la déclaration est périmée.
  observeEvent(global_data$ts_drive_de_declared, {
    shared_rv$de_decl_valid <- TRUE
  }, ignoreInit = TRUE)

  # ── Mirror report-relevant scalars to shared_rv ─────────────────────────
  observe({
    shared_rv$lfc_thresh           <- input$lfc_thresh
    shared_rv$padj_thresh          <- input$padj_thresh
    shared_rv$padj_method          <- input$padj_method %||% TS_PADJ_METHOD_DEFAULT
    shared_rv$heatmap_top_n        <- input$heatmap_top_n
    shared_rv$heatmap_annot        <- input$heatmap_annot
    shared_rv$active_condition_col <- input$condition_col  # Step-3.0: used by R script export
    shared_rv$declared_de_engine   <- input$de_engine       # M4 BIOSTAT (O27): déclaration lue par l'assistant biostat au clic (I1 : lecture seule, couture 1 ligne)
  })

  # ── Design formula preview ───────────────────────────────────────────────
  output$design_formula_preview <- renderText({
    req(input$condition_col)
    terms <- c(input$covariates, input$condition_col)
    paste0("Design: ~ ", paste(unique(terms), collapse = " + "))
  })

  # ── Proactive validation banner (didactic — shown BEFORE the user clicks
  #    "Lancer l'Analyse Différentielle", not after a cryptic crash) ───────
  output$de_readiness_check <- renderUI({
    global_data$language
    req(global_data$bulk_obj, input$condition_col)
    meta <- global_data$bulk_obj$metadata

    .trl <- function(key) { tr <- global_data$i18n; if (is.null(tr)) return(key)
                            tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key) }
    issues <- character(0)
    if (is.null(shared_rv$filtered_counts)) {
      issues <- c(issues, .trl("\u00c9tape 1 (Filtrage & VST) non lanc\u00e9e \u2014 obligatoire avant le calcul DE."))
    }
    if (input$condition_col %in% colnames(meta)) {
      issues <- c(issues, validate_bulk_design(meta, input$condition_col, input$covariates %||% character(0)))
    }

    if (length(issues) == 0) return(NULL)
    div(class = "alert alert-warning", style = "font-size:0.82em;",
        icon("triangle-exclamation"), tags$strong(paste0(" ", .trl("Avant de lancer :"))),
        tags$ul(lapply(issues, tags$li)))
  })

  # ── Bandeau permanent : résultats obtenus en mode sans réplicat ──────────
  # Tant qu'un contraste produit avec une dispersion imposée est affiché, le
  # rappel reste visible — une notification qui disparaît au bout de 18 s ne
  # suffit pas pour un résultat non inférentiel.
  output$no_rep_active_banner <- renderUI({
    # .trl() est redéfini localement (même motif que les autres renderUI du
    # fichier) : il n'existe pas dans la portée englobante.
    global_data$language
    .trl <- function(key) { tr <- global_data$i18n; if (is.null(tr)) return(key)
                            tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key) }
    bp <- shared_rv$de_bypass
    if (is.null(bp)) return(NULL)
    div(class = "alert alert-danger", style = "font-size:0.76em;padding:6px 10px;",
        tags$strong(.trl("Mode exploratoire sans r\u00e9plicat")),
        tags$div(.trl("R\u00e9sultats obtenus avec une dispersion impos\u00e9e (edgeR, BCV d\u00e9clar\u00e9) : les p-values ne sont PAS inf\u00e9rentielles.")),
        tags$div(sprintf(.trl("BCV = %.2f (dispersion = %.4f) \u2014 %d \u00e9chantillon(s) / %d coefficient(s)."),
                         bp$bcv %||% sqrt(bp$dispersion), bp$dispersion, bp$n, bp$p)))
  })

  # ── "Contraste actif" selector sync — keeps the dropdown in sync with
  #    shared_rv$contrasts regardless of WHO wrote it (run_de / pairwise /
  #    ad-hoc all live in other files now; the auto-pipeline in mod_bulk.R
  #    writes shared_rv$contrasts directly and has no way to reach into this
  #    module's own input namespace) ────────────────────────────────────────
  observeEvent(input$active_contrast_view, {
    req(input$active_contrast_view %in% names(shared_rv$contrasts))
    shared_rv$active_contrast <- input$active_contrast_view
  })

  observeEvent(shared_rv$contrasts, {
    nm  <- names(shared_rv$contrasts) %||% character(0)
    cur <- shared_rv$active_contrast
    sel <- if (!is.null(cur) && cur %in% nm) cur else if (length(nm) > 0) nm[1] else character(0)
    updateSelectInput(session, "active_contrast_view", choices = nm, selected = sel)
    updateSelectInput(session, "active_contrast_sticky", choices = nm, selected = sel)
  }, ignoreNULL = FALSE)

  output$de_status <- renderText({
    global_data$language
    .trl <- function(key) { tr <- global_data$i18n; if (is.null(tr)) return(key)
                            tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key) }
    if (length(shared_rv$contrasts) == 0) return(.trl("Aucun contraste calcul\u00e9."))

    ac   <- shared_rv$active_contrast %||% names(shared_rv$contrasts)[1]
    base <- paste(.trl("Contraste actif:"), ac %||% "-")
    res  <- if (is.null(ac)) NULL else shared_rv$contrasts[[ac]]

    # STAT-Q3 : note d'exclusion (Cook's distance / filtrage independant). Ces
    # deux mecanismes sont propres a DESeq2 — edgeR/limma ne les appliquent pas.
    # `lfcSE` est le marqueur fiable qui distingue une sortie DESeq2 (verifie en
    # STAT-Q2 : edgeR/limma n'en produisent jamais), donc la note ne s'affiche
    # que sur un contraste DESeq2, et seulement si quelque chose a ete exclu.
    note <- ""
    if (!is.null(res) && "lfcSE" %in% colnames(res)) {
      clauses <- .de_exclusion_clauses(de_exclusion_counts(res))
      if (length(clauses) > 0) {
        note <- paste0(" \u2014 ", paste(
          vapply(clauses, function(cl) .t_fmt(.trl(cl$key), n = cl$n), character(1)),
          collapse = " \u00b7 "))
      }
    }
    paste0(base, note)
  })
}

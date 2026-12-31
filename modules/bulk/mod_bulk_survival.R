# =============================================================================
# mod_bulk_survival.R — Bulk V2 M5 : survie & associations cliniques
# (Kaplan-Meier + Cox univariés) — UI + orchestration.
# =============================================================================
# Logique pure : tools/pkg_skeleton/R/bulk_survival.R (contrat gelé).
# GARDES mission §2.5 : onglets de survie RESTREINTS tant que les métadonnées
# ne contiennent pas un temps numérique valide et un statut binaire avec >= 10
# événements (alerte permanente + boutons désactivés) ; découpes médiane /
# quartiles UNIQUEMENT (pas de cutpoint optimal) ; BH sur les Cox en rafale.
# Sources de variables : gènes (VST), scores de voies (M2), signatures (M3).
# =============================================================================

mod_bulk_survival_ui <- function(id) {
  ns <- NS(id)
  tagList(
    uiOutput(ns("survival_gate_ui")),
    selectInput(ns("surv_time_col"), i18n$t("Colonne temps (survie)"), choices = NULL),
    selectInput(ns("surv_status_col"), i18n$t("Colonne statut (0 = censuré, 1 = événement)"),
                choices = NULL),
    radioButtons(ns("surv_status_coding"), i18n$t("Codage du statut"),
                 choices = stats::setNames(c("0/1", "1/2"),
                   c(.tr_plain("0/1 (standard)"), .tr_plain("1/2 (1 = censuré, 2 = événement)"))),
                 selected = "0/1", inline = TRUE),
    selectInput(ns("surv_source"), i18n$t("Source des variables"),
                choices = stats::setNames(c("gene", "scores", "signatures"),
                  c(.tr_plain("Gènes (VST)"), .tr_plain("Scores de voies"),
                    .tr_plain("Signatures cellulaires")))),
    selectizeInput(ns("surv_feature"), i18n$t("Variable (Kaplan-Meier)"),
                   choices = NULL, options = list(placeholder = .tr_placeholder())),
    selectizeInput(ns("surv_cox_features"), i18n$t("Variables (Cox univariés, multi)"),
                   choices = NULL, multiple = TRUE,
                   options = list(placeholder = .tr_placeholder())),
    radioButtons(ns("surv_split"), i18n$t("Découpe High/Low"),
                 choices = stats::setNames(c("median", "quartile"),
                   c(.tr_plain("Médiane"), .tr_plain("Quartiles (Q1 vs Q4, milieu exclu)"))),
                 selected = "median", inline = TRUE),
    actionButton(ns("run_surv_km"), i18n$t("Lancer Kaplan-Meier"),
                 class = "btn-warning w-100", icon = icon("chart-area")),
    actionButton(ns("run_surv_cox"), i18n$t("Lancer Cox univariés"),
                 class = "btn-danger w-100 mt-2", icon = icon("list-ol")),
    hr(class = "my-2"),
    selectInput(ns("surv_glmnet_alpha"), i18n$t("Signature Cox pénalisée (glmnet)"),
                choices = stats::setNames(c("1", "0.5", "0"),
                  c(.tr_plain("LASSO (alpha = 1)"), .tr_plain("Elastic-Net (alpha = 0.5)"),
                    .tr_plain("Ridge (alpha = 0)"))),
                selected = "1"),
    actionButton(ns("run_surv_glmnet"), i18n$t("Lancer Signature glmnet"),
                 class = "btn-primary w-100", icon = icon("sliders")),
    div(class = "small text-muted mt-1", textOutput(ns("survival_status")))
  )
}

mod_bulk_survival_output_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE, fill = FALSE,
    card_header(i18n$t("Survie & association clinique")),
    card_body(
      fillable = FALSE,
      navset_tab(
        id = ns("survival_tabs"),
        nav_panel("Kaplan-Meier", value = "surv_km_tab", uiOutput(ns("surv_km_ui"))),
        nav_panel("Cox", value = "surv_cox_tab", DTOutput(ns("surv_cox_table"))),
        nav_panel(i18n$t("Forest Plot (Cox)"), value = "surv_forest_tab", uiOutput(ns("surv_forest_ui"))),
        nav_panel(i18n$t("ROC Survie (AUC(t))"), value = "surv_roc_tab", uiOutput(ns("surv_roc_ui"))),
        nav_panel(i18n$t("PR vs ROC"), value = "surv_pr_roc_tab", uiOutput(ns("surv_pr_roc_ui"))),
        nav_panel(i18n$t("Diagnostics PH & RMST"), value = "surv_diag_tab", uiOutput(ns("surv_diag_ui"))),
        nav_panel(i18n$t("Utilité Clinique (DCA)"), value = "surv_dca_tab", uiOutput(ns("surv_dca_ui"))),
        nav_panel(i18n$t("Non-Linéarité (RCS)"), value = "surv_rcs_tab", uiOutput(ns("surv_rcs_ui"))),
        nav_panel(i18n$t("Cohorte Clinique"), value = "surv_cohort_tab", uiOutput(ns("surv_cohort_ui"))),
        nav_panel(i18n$t("Signature glmnet"), value = "surv_glmnet_tab", uiOutput(ns("surv_glmnet_ui"))),
        nav_panel(i18n$t("Notes"), value = "surv_notes_tab", uiOutput(ns("surv_notes_ui")))
      ),
      fluidRow(
        column(6, downloadButton(ns("dl_surv_cox"), i18n$t("Export CSV (Cox)"),
                                 class = "btn-sm btn-info w-100 mt-2")),
        column(6, downloadButton(ns("dl_surv_rds"), i18n$t("Export RDS (résultats complets)"),
                                 class = "btn-sm btn-secondary w-100 mt-2"))
      )
    )
  )
}

mod_bulk_survival_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # ── i18n push on language switch ─────────────────────────────────────
    observeEvent(global_data$language, {
      updateSelectInput(session, "surv_time_col", label = .tr("Colonne temps (survie)"))
      updateSelectInput(session, "surv_status_col",
                        label = .tr("Colonne statut (0 = censuré, 1 = événement)"))
      updateRadioButtons(session, "surv_status_coding", label = .tr("Codage du statut"),
        choices = stats::setNames(c("0/1", "1/2"),
          c(.tr("0/1 (standard)"), .tr("1/2 (1 = censuré, 2 = événement)"))))
      updateSelectInput(session, "surv_source", label = .tr("Source des variables"),
        choices = stats::setNames(c("gene", "scores", "signatures"),
          c(.tr("Gènes (VST)"), .tr("Scores de voies"), .tr("Signatures cellulaires"))))
      updateSelectizeInput(session, "surv_feature", label = .tr("Variable (Kaplan-Meier)"))
      updateSelectizeInput(session, "surv_cox_features",
                           label = .tr("Variables (Cox univariés, multi)"))
      updateRadioButtons(session, "surv_split", label = .tr("Découpe High/Low"),
        choices = stats::setNames(c("median", "quartile"),
          c(.tr("Médiane"), .tr("Quartiles (Q1 vs Q4, milieu exclu)"))))
      updateActionButton(session, "run_surv_km", label = .tr("Lancer Kaplan-Meier"))
      updateActionButton(session, "run_surv_cox", label = .tr("Lancer Cox univariés"))
      updateActionButton(session, "dl_surv_cox", label = .tr("Export CSV (Cox)"))
      updateActionButton(session, "dl_surv_rds", label = .tr("Export RDS (résultats complets)"))
    }, ignoreInit = TRUE)

    # ── GARDE §M5 : candidats temps/statut + verrouillage des onglets ────
    survival_candidates <- reactive({
      global_data$bulk_obj
      if (is.null(global_data$bulk_obj$metadata)) {
        return(list(time_cols = character(0), status_cols = character(0)))
      }
      bulk_survival_candidates(global_data$bulk_obj$metadata)
    })

    observeEvent(survival_candidates(), {
      cand <- survival_candidates()
      updateSelectInput(session, "surv_time_col",   choices = cand$time_cols)
      updateSelectInput(session, "surv_status_col", choices = cand$status_cols)
      # BULK-8 (diagnosis 2026-11-06) : trace console des colonnes numériques
      # présentes dans les métadonnées mais écartées des candidats
      # temps/statut (garde bulk_survival_candidates : temps > 0, statut 0/1/2).
      meta <- global_data$bulk_obj$metadata
      if (!is.null(meta) && is.data.frame(meta)) {
        num <- names(meta)[vapply(meta, is.numeric, logical(1))]
        rej <- setdiff(num, union(cand$time_cols, cand$status_cols))
        if (length(rej)) message(sprintf(
          "[bulk_survival] colonnes numériques écartées des candidats temps/statut : %s",
          paste(rej, collapse = ", ")))
      }
    }, ignoreNULL = FALSE)

    observeEvent(c(global_data$bulk_obj, input$surv_source,
                   shared_rv$pathway_scores, shared_rv$signature_scores), {
      feats <- .survival_feature_choices()
      sel_km <- if (length(feats) > 0L) feats[1L] else character(0)
      updateSelectizeInput(session, "surv_feature", choices = feats, selected = sel_km, server = TRUE)
      updateSelectizeInput(session, "surv_cox_features", choices = feats, selected = character(0), server = TRUE)
    })

    output$survival_gate_ui <- renderUI({
      global_data$language
      cand <- survival_candidates()
      if (length(cand$time_cols) == 0L || length(cand$status_cols) == 0L) {
        return(div(class = "alert alert-warning", style = "font-size:0.82em;",
                   icon("triangle-exclamation"), " ",
                   .tr("Aucune colonne temps/statut exploitable détectée dans les métadonnées (temps numérique > 0, statut 0/1 ou 1/2). Les analyses de survie restent verrouillées.")))
      }
      div(class = "alert alert-info", style = "font-size:0.78em;",
          icon("info-circle"), " ",
          .tr("Analyses activées si >= 10 événements observés (garde de la mission). Découpes médiane/quartiles uniquement — aucune recherche de cutpoint optimal."))
    })

    # ── Choix des variables selon la source ──────────────────────────────
    .survival_feature_choices <- function() {
      src <- input$surv_source %||% "gene"
      if (identical(src, "gene")) {
        rownames(shared_rv$vst_mat %||% shared_rv$filtered_counts %||% NULL)
      } else if (identical(src, "scores")) {
        rownames(shared_rv$pathway_scores$scores %||% NULL)
      } else {
        rownames(shared_rv$signature_scores$scores %||% NULL)
      }
    }
    .survival_feature_matrix <- function(feats) {
      src <- input$surv_source %||% "gene"
      if (identical(src, "gene")) {
        mat <- shared_rv$vst_mat %||% shared_rv$filtered_counts
        req(mat); mat[feats, , drop = FALSE]
      } else if (identical(src, "scores")) {
        sc <- shared_rv$pathway_scores$scores; req(sc)
        sc[feats, , drop = FALSE]
      } else {
        sc <- shared_rv$signature_scores$scores; req(sc)
        sc[feats, , drop = FALSE]
      }
    }

    observe({
      ready <- length(survival_candidates()$time_cols) > 0L &&
        length(survival_candidates()$status_cols) > 0L &&
        !is.null(global_data$bulk_obj)
      shinyjs::toggleState("run_surv_km",  condition = ready && !is.null(shared_rv$vst_mat))
      shinyjs::toggleState("run_surv_cox", condition = ready && !is.null(shared_rv$vst_mat))
      shinyjs::toggleState("run_surv_glmnet",
                           condition = ready && !is.null(shared_rv$vst_mat) &&
                             isTRUE(bulk_survival_glmnet_available()))
      shinyjs::toggleState("dl_surv_cox", condition = !is.null(shared_rv$survival_cox))
      shinyjs::toggleState("dl_surv_rds",
                           condition = !is.null(shared_rv$survival_cox) ||
                             !is.null(shared_rv$survival_km))
    })

    output$survival_status <- renderText({
      global_data$language
      if (is.null(shared_rv$survival_km) && is.null(shared_rv$survival_cox)) {
        .tr("En attente — lancez d'abord le Filtrage & VST (étape 1).")
      } else {
        parts <- c()
        if (!is.null(shared_rv$survival_km)) {
          parts <- c(parts, .t_fmt(.tr("KM {f} (p log-rank = {p})"),
                                   f = shared_rv$survival_km$feature_label,
                                   p = signif(shared_rv$survival_km$logrank_p, 3)))
        }
        if (!is.null(shared_rv$survival_cox)) {
          parts <- c(parts, .t_fmt(.tr("Cox : {n} variable(s)"), n = nrow(shared_rv$survival_cox)))
        }
        paste(parts, collapse = " — ")
      }
    })

    .survival_validated <- function() {
      bulk_survival_validate_metadata(
        global_data$bulk_obj$metadata,
        time_col   = input$surv_time_col,
        status_col = input$surv_status_col,
        status_coding = input$surv_status_coding %||% "0/1")
    }

    # ── Kaplan-Meier ─────────────────────────────────────────────────────
    observeEvent(input$run_surv_km, {
      # Chantier 5 (fix 2026-11-07) : zéro no-op silencieux (famille H15 —
      # clic Run KM sans sélection = 0 notification mesurée) — chaque état
      # non prêt NOMME (1) la donnée manquante, (2) l'endroit qui la fournit.
      if (is.null(global_data$bulk_obj)) {
        showNotification(.tr("⚠️ Aucun dataset chargé — importez-en un (onglet 📥 Import Données)."),
                         type = "warning", duration = 8)
        return()
      }
      if (!nzchar(input$surv_feature %||% "")) {
        showNotification(.tr("⚠️ Sélectionnez d'abord un gène/feature (panneau « Survie » de la barre latérale)."),
                         type = "warning", duration = 8)
        return()
      }
      val <- tryCatch(.survival_validated(), error = function(e) e)
      if (inherits(val, "error")) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(val)),
                         type = "error", duration = 10)
        return()
      }
      feat_vals <- tryCatch({
        mat <- .survival_feature_matrix(input$surv_feature)
        v <- as.numeric(mat[1, ])
        names(v) <- colnames(mat)
        v
      }, error = function(e) e)
      if (inherits(feat_vals, "error")) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(feat_vals)),
                         type = "error", duration = 8)
        return()
      }
      tryCatch({
        km <- bulk_survival_km(feat_vals[val$samples], val,
                               split = input$surv_split %||% "median",
                               feature_label = input$surv_feature)
        shared_rv$survival_km <- km
        bo <- global_data$bulk_obj
        if (!is.list(bo$survival)) bo$survival <- list()
        bo$survival$km <- list(feature = km$feature_label, split = km$split,
                               logrank_p = km$logrank_p, n_events = km$provenance$parameters$n_obs)
        global_data$bulk_obj <- bo
        showNotification(.t_fmt(.tr("\u2713 Kaplan-Meier calcul\u00e9 (p log-rank = {p})."),
                                 p = signif(km$logrank_p, 3)), type = "message")
        nav_select(id = "survival_tabs", selected = "surv_km_tab", session = session)
      }, error = function(e) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(e)),
                         type = "error", duration = 10)
        shared_rv$survival_km <- NULL
      })
    })

    output$surv_km_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_km)) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord Kaplan-Meier (panneau de gauche). Découpes médiane/quartiles uniquement — aucune recherche de cutpoint optimal.")))
      }
      plotOutput(ns("surv_km_plot"), height = "620px")
    })
    output$surv_km_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_km)
      print(plot_survival_km(shared_rv$survival_km, tr = .tr_fn(global_data)))
    })

    # ── Cox univariés ────────────────────────────────────────────────────
    observeEvent(input$run_surv_cox, {
      # Chantier 5 (fix 2026-11-07) : même règle que KM — pas de req() muet.
      if (is.null(global_data$bulk_obj)) {
        showNotification(.tr("⚠️ Aucun dataset chargé — importez-en un (onglet 📥 Import Données)."),
                         type = "warning", duration = 8)
        return()
      }
      feats <- input$surv_cox_features
      if (is.null(feats) || length(feats) == 0L) {
        showNotification(.tr("\u26a0\ufe0f Sélectionnez au moins une variable pour les Cox."),
                         type = "warning", duration = 5)
        return()
      }
      val <- tryCatch(.survival_validated(), error = function(e) e)
      if (inherits(val, "error")) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(val)),
                         type = "error", duration = 10)
        return()
      }
      fmat <- tryCatch(.survival_feature_matrix(feats), error = function(e) e)
      if (inherits(fmat, "error")) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(fmat)),
                         type = "error", duration = 8)
        return()
      }
      tryCatch({
        cox_df <- bulk_survival_cox(fmat, val)
        shared_rv$survival_cox <- cox_df
        bo <- global_data$bulk_obj
        if (!is.list(bo$survival)) bo$survival <- list()
        bo$survival$cox <- list(n_features = nrow(cox_df),
                                best = cox_df$feature[1], best_p = cox_df$p[1],
                                table = cox_df)
        global_data$bulk_obj <- bo
        w <- attr(cox_df, "warnings")
        if (length(w) > 0L) showNotification(paste("\u26a0\ufe0f", w), type = "warning", duration = 8)
        showNotification(.t_fmt(.tr("\u2713 {n} Cox univari\u00e9(s) calcul\u00e9(s) (tri\u00e9s par p)."),
                                 n = nrow(cox_df)), type = "message")
        nav_select(id = "survival_tabs", selected = "surv_cox_tab", session = session)
      }, error = function(e) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(e)),
                         type = "error", duration = 10)
        shared_rv$survival_cox <- NULL
      })
    })

    output$surv_cox_table <- renderDT({
      global_data$language
      req(shared_rv$survival_cox)
      df <- shared_rv$survival_cox
      df_disp <- data.frame(
        Variable = df$feature, N = df$n, Events = df$events,
        HR = round(df$hr, 3), IC95_lower = round(df$hr_lower, 3),
        IC95_upper = round(df$hr_upper, 3),
        p = format(df$p, scientific = TRUE, digits = 3),
        `p (BH)` = ifelse(is.na(df$p_adj_BH), "-", format(df$p_adj_BH, scientific = TRUE, digits = 3)),
        C = round(df$concordance, 3), stringsAsFactors = FALSE, check.names = FALSE)
      ts_datatable(df_disp, page_length = 15L,
                   filename_base = "bulk_survival_results", filter = "none")
    })

    output$surv_forest_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_cox) || nrow(shared_rv$survival_cox) == 0L) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord les modèles Cox (panneau de gauche) pour afficher le Forest Plot.")))
      }
      plotOutput(ns("surv_forest_plot"), height = "520px")
    })

    output$surv_forest_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_cox)
      df <- shared_rv$survival_cox
      df <- df[is.finite(df$hr) & is.finite(df$hr_lower) & is.finite(df$hr_upper) &
                 df$hr > 0 & df$hr_lower > 0 & df$hr_upper > 0, , drop = FALSE]
      req(nrow(df) > 0L)
      top_df <- utils::head(df, 25L)
      p_use <- ifelse(is.na(top_df$p_adj_BH), top_df$p, top_df$p_adj_BH)
      top_df$direction <- ifelse(
        !is.finite(p_use) | p_use >= 0.05,
        "NS",
        ifelse(top_df$hr > 1, "Risk (HR > 1)", "Protective (HR < 1)")
      )
      top_df$feature <- factor(top_df$feature, levels = rev(top_df$feature))
      pal_vals <- c("Risk (HR > 1)" = "#B2182B", "Protective (HR < 1)" = "#2166AC", "NS" = "#999999")
      ggplot2::ggplot(top_df, ggplot2::aes(x = hr, y = feature, color = direction)) +
        ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "#475569") +
        ggplot2::geom_errorbarh(ggplot2::aes(xmin = hr_lower, xmax = hr_upper), height = 0.25, linewidth = 0.7) +
        ggplot2::geom_point(size = 2.8) +
        ggplot2::scale_x_log10() +
        ggplot2::scale_color_manual(values = pal_vals, drop = FALSE) +
        ts_theme("minimal", 12) +
        ggplot2::labs(
          title = .tr("Forest Plot — Modèles Cox (Top 25)"),
          x = .tr("Hazard Ratio (échelle log, IC 95%)"),
          y = NULL,
          color = .tr("Statut (BH < 0.05)")
        )
    })

    output$surv_roc_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_cox) || nrow(shared_rv$survival_cox) == 0L) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord les modèles Cox pour évaluer la discrimination IPCW AUC(t), Brier (IBS) et la calibration GiViTI.")))
      }
      plotOutput(ns("surv_roc_plot"), height = "460px")
    })

    output$surv_roc_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_cox, global_data$bulk_obj)
      validate(need(exists("ts_compute_ipcw_metrics", mode = "function"),
                    "Engine ts_compute_ipcw_metrics() unavailable."))
      val <- tryCatch(.survival_validated(), error = function(e) NULL)
      req(!is.null(val))
      top_feats <- utils::head(shared_rv$survival_cox$feature, 5L)
      fmat <- tryCatch(.survival_feature_matrix(top_feats), error = function(e) NULL)
      req(!is.null(fmat), ncol(fmat) >= 1L)

      df_fit <- data.frame(time = val$time, status = val$status, t(fmat[, val$samples, drop = FALSE]), check.names = FALSE)
      df_fit <- df_fit[stats::complete.cases(df_fit), , drop = FALSE]
      req(nrow(df_fit) >= 12L, sum(df_fit$status == 1L) >= 4L)
      pred_cols <- setdiff(colnames(df_fit), c("time", "status"))
      fml <- stats::as.formula(paste("survival::Surv(time, status) ~", paste(sprintf("`%s`", pred_cols), collapse = " + ")))
      fit <- tryCatch(survival::coxph(fml, data = df_fit), error = function(e) NULL)
      req(!is.null(fit))
      lp <- as.numeric(stats::predict(fit, type = "lp"))
      risk_prob_fn <- function(t0) .lw4_cox_risk_at_t(fit, lp, t0)
      ipcw_res <- tryCatch(
        ts_compute_ipcw_metrics(df_fit$time, df_fit$status, lp, risk_prob_fn = risk_prob_fn),
        error = function(e) NULL
      )
      if (is.null(ipcw_res)) {
        return(.lw4_empty_plot(.tr("Nombre d'événements/contrôles insuffisant pour IPCW AUC(t).")))
      }
      ts_plot_ipcw_suite(ipcw_res)
    })

    # ── LIT-36 : PR vs ROC + Risk Deciles ───────────────────────────────
    output$surv_pr_roc_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_cox) || nrow(shared_rv$survival_cox) == 0L) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord les modèles Cox pour comparer les courbes Precision-Recall, ROC et les déciles de risque.")))
      }
      plotOutput(ns("surv_pr_roc_plot"), height = "420px")
    })

    output$surv_pr_roc_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_cox, global_data$bulk_obj)
      validate(need(exists("ts_compute_pr_roc", mode = "function"),
                    "Engine ts_compute_pr_roc() unavailable."))
      val <- tryCatch(.survival_validated(), error = function(e) NULL)
      req(!is.null(val))
      top_feats <- utils::head(shared_rv$survival_cox$feature, 5L)
      fmat <- tryCatch(.survival_feature_matrix(top_feats), error = function(e) NULL)
      req(!is.null(fmat), ncol(fmat) >= 1L)
      df_fit <- data.frame(time = val$time, status = val$status, t(fmat[, val$samples, drop = FALSE]), check.names = FALSE)
      df_fit <- df_fit[stats::complete.cases(df_fit), , drop = FALSE]
      req(nrow(df_fit) >= 10L, sum(df_fit$status == 1L) >= 2L, sum(df_fit$status == 0L) >= 2L)
      pred_cols <- setdiff(colnames(df_fit), c("time", "status"))
      fml <- stats::as.formula(paste("survival::Surv(time, status) ~", paste(sprintf("`%s`", pred_cols), collapse = " + ")))
      fit <- tryCatch(survival::coxph(fml, data = df_fit), error = function(e) NULL)
      req(!is.null(fit))
      lp <- as.numeric(stats::predict(fit, type = "lp"))
      pr_res <- tryCatch(ts_compute_pr_roc(df_fit$status, lp), error = function(e) NULL)
      if (is.null(pr_res)) return(.lw4_empty_plot(.tr("Données insuffisantes pour PR vs ROC.")))
      ts_plot_pr_roc(pr_res)
    })

    # ── LIT-33 : Decision Curve Analysis (DCA) ──────────────────────────
    output$surv_dca_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_cox) || nrow(shared_rv$survival_cox) == 0L) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord les modèles Cox pour calculer la courbe de décision clinique (DCA).")))
      }
      tagList(
        radioButtons(ns("surv_dca_mode"), NULL,
                     choices = stats::setNames(c("net_benefit", "interventions_avoided"),
                       c(.tr("Bénéfice net"), .tr("Interventions évitées / 100 pts"))),
                     selected = "net_benefit", inline = TRUE),
        plotOutput(ns("surv_dca_plot"), height = "420px")
      )
    })

    output$surv_dca_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_cox, global_data$bulk_obj)
      validate(need(exists("ts_compute_dca", mode = "function"),
                    "Engine ts_compute_dca() unavailable."))
      val <- tryCatch(.survival_validated(), error = function(e) NULL)
      req(!is.null(val))
      top_feats <- utils::head(shared_rv$survival_cox$feature, 5L)
      fmat <- tryCatch(.survival_feature_matrix(top_feats), error = function(e) NULL)
      req(!is.null(fmat), ncol(fmat) >= 1L)
      df_fit <- data.frame(time = val$time, status = val$status, t(fmat[, val$samples, drop = FALSE]), check.names = FALSE)
      df_fit <- df_fit[stats::complete.cases(df_fit), , drop = FALSE]
      req(nrow(df_fit) >= 10L)
      pred_cols <- setdiff(colnames(df_fit), c("time", "status"))
      fml_m <- stats::as.formula(paste("survival::Surv(time, status) ~", paste(sprintf("`%s`", pred_cols), collapse = " + ")))
      fit_m <- tryCatch(survival::coxph(fml_m, data = df_fit), error = function(e) NULL)
      req(!is.null(fit_m))
      t_med <- as.numeric(stats::median(df_fit$time, na.rm = TRUE))
      p_multi <- .lw4_cox_risk_at_t(fit_m, as.numeric(stats::predict(fit_m, type = "lp")), t_med)
      preds <- list()
      preds[[sprintf("Cox (%d feat.)", length(pred_cols))]] <- p_multi
      if (length(pred_cols) > 1L) {
        fml_1 <- stats::as.formula(sprintf("survival::Surv(time, status) ~ `%s`", pred_cols[1L]))
        fit_1 <- tryCatch(survival::coxph(fml_1, data = df_fit), error = function(e) NULL)
        if (!is.null(fit_1)) {
          preds[[pred_cols[1L]]] <- .lw4_cox_risk_at_t(fit_1, as.numeric(stats::predict(fit_1, type = "lp")), t_med)
        }
      }
      dca_res <- tryCatch(ts_compute_dca(df_fit$status, preds), error = function(e) NULL)
      if (is.null(dca_res)) return(.lw4_empty_plot(.tr("Données insuffisantes pour DCA.")))
      ts_plot_dca(dca_res, mode = input$surv_dca_mode %||% "net_benefit")
    })

    # ── LIT-34 : Restricted Cubic Splines (RCS) ─────────────────────────
    output$surv_rcs_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_cox) || nrow(shared_rv$survival_cox) == 0L) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord les modèles Cox pour tester la non-linéarité (Restricted Cubic Splines).")))
      }
      tagList(
        fluidRow(
          column(6, selectInput(ns("surv_rcs_feature"), .tr("Variable continue"),
                                choices = utils::head(shared_rv$survival_cox$feature, 25L),
                                selected = shared_rv$survival_cox$feature[1L])),
          column(6, sliderInput(ns("surv_rcs_knots"), .tr("Nombre de nœuds (Harrell)"),
                                min = 3L, max = 5L, value = 4L, step = 1L))
        ),
        plotOutput(ns("surv_rcs_plot"), height = "460px")
      )
    })

    output$surv_rcs_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_cox, global_data$bulk_obj)
      validate(need(exists("ts_compute_rcs_cox", mode = "function"),
                    "Engine ts_compute_rcs_cox() unavailable."))
      val <- tryCatch(.survival_validated(), error = function(e) NULL)
      req(!is.null(val))
      feat <- input$surv_rcs_feature %||% shared_rv$survival_cox$feature[1L]
      fmat <- tryCatch(.survival_feature_matrix(feat), error = function(e) NULL)
      req(!is.null(fmat), nrow(fmat) >= 1L)
      x_vals <- as.numeric(fmat[1L, val$samples])
      rcs_res <- tryCatch(
        ts_compute_rcs_cox(val$time, val$status, x_vals,
                           df_knots = input$surv_rcs_knots %||% 4L,
                           feature_name = feat),
        error = function(e) e
      )
      if (inherits(rcs_res, "error")) {
        return(.lw4_empty_plot(conditionMessage(rcs_res)))
      }
      ts_plot_rcs_cox(rcs_res)
    })

    # ── LIT-40 : Clinical Cohort Trio (Waterfall + Biomarker + Swimmer) ─
    output$surv_cohort_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_cox) || nrow(shared_rv$survival_cox) == 0L) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord les modèles Cox pour afficher le trio Cohorte Clinique (Waterfall + Biomarqueurs + Swimmer).")))
      }
      tagList(
        div(class = "small text-muted mb-1",
            .tr("En l'absence de colonne RECIST (% variation tumorale), la réponse affichée est dérivée du score Cox centré (proxy visuel).")),
        plotOutput(ns("surv_cohort_plot"), height = "540px")
      )
    })

    output$surv_cohort_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_cox, global_data$bulk_obj)
      validate(need(exists("ts_plot_clinical_cohort_trio", mode = "function"),
                    "Engine ts_plot_clinical_cohort_trio() unavailable."))
      val <- tryCatch(.survival_validated(), error = function(e) NULL)
      req(!is.null(val))
      top_feats <- utils::head(shared_rv$survival_cox$feature, 8L)
      fmat <- tryCatch(.survival_feature_matrix(top_feats), error = function(e) NULL)
      req(!is.null(fmat), ncol(fmat) >= 3L)
      bm <- as.matrix(fmat[, val$samples, drop = FALSE])
      z_score <- colMeans(t(scale(t(bm))), na.rm = TRUE)
      z_score[!is.finite(z_score)] <- 0
      resp_proxy <- pmin(pmax(z_score * 30, -80), 80)
      ts_plot_clinical_cohort_trio(
        patient_id = val$samples,
        response_pct = resp_proxy,
        duration = val$time,
        event_status = val$status,
        biomarker_mat = bm,
        title = .tr("Cohorte Clinique — Waterfall (proxy score), Biomarqueurs & Swimmer")
      )
    })

    output$surv_diag_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$survival_cox) || nrow(shared_rv$survival_cox) == 0L) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez d'abord les modèles Cox pour inspecter l'hypothèse PH (Schoenfeld), le RMST et la calibration.")))
      }
      val <- tryCatch(.survival_validated(), error = function(e) NULL)
      max_t <- if (!is.null(val) && length(val$time) > 0L) round(max(val$time, na.rm = TRUE), 2) else 100
      def_t <- if (!is.null(val) && length(val$time) > 0L) round(as.numeric(stats::quantile(val$time, 0.75, na.rm = TRUE)), 2) else 50
      tagList(
        fluidRow(
          column(6, selectInput(ns("surv_diag_feature"), .tr("Variable diagnostiquée"),
                                choices = utils::head(shared_rv$survival_cox$feature, 25L),
                                selected = shared_rv$survival_cox$feature[1L])),
          column(6, sliderInput(ns("surv_diag_tau"), .tr("Horizon RMST (tau)"),
                                min = max(0.1, round(max_t * 0.1, 2)),
                                max = max(1, max_t),
                                value = min(max(0.1, def_t), max(1, max_t))))
        ),
        plotOutput(ns("surv_diag_plot"), height = "430px")
      )
    })

    output$surv_diag_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_cox, global_data$bulk_obj)
      validate(need(exists("ts_plot_survival_ph_rmst", mode = "function"),
                    "Engine ts_plot_survival_ph_rmst() unavailable."))
      val <- tryCatch(.survival_validated(), error = function(e) NULL)
      req(!is.null(val))
      feat <- input$surv_diag_feature %||% shared_rv$survival_cox$feature[1L]
      fmat <- tryCatch(.survival_feature_matrix(feat), error = function(e) NULL)
      req(!is.null(fmat), nrow(fmat) >= 1L)
      df_d <- data.frame(
        time = val$time,
        status = val$status,
        val = as.numeric(fmat[1L, val$samples]),
        stringsAsFactors = FALSE
      )
      colnames(df_d)[3L] <- feat
      ts_plot_survival_ph_rmst(
        df = df_d,
        time_col = "time",
        status_col = "status",
        predictor_col = feat,
        tau = input$surv_diag_tau
      )
    })

    # ── Signature Cox pénalisée (glmnet — Pilot C) ───────────────────────
    observeEvent(input$run_surv_glmnet, {
      if (is.null(global_data$bulk_obj)) {
        showNotification(.tr("⚠️ Aucun dataset chargé — importez-en un (onglet 📥 Import Données)."),
                         type = "warning", duration = 8)
        return()
      }
      if (!isTRUE(bulk_survival_glmnet_available())) {
        showNotification(.tr("⚠️ Le package optionnel 'glmnet' n'est pas installé."),
                         type = "warning", duration = 8)
        return()
      }
      val <- tryCatch(.survival_validated(), error = function(e) e)
      if (inherits(val, "error")) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(val)),
                         type = "error", duration = 10)
        return()
      }
      feats <- input$surv_cox_features
      if (is.null(feats) || length(feats) < 2L) {
        feats <- .survival_feature_choices()
      }
      if (is.null(feats) || length(feats) < 2L) {
        showNotification(.tr("⚠️ Au moins 2 variables sont requises pour glmnet."),
                         type = "warning", duration = 6)
        return()
      }
      fmat <- tryCatch(.survival_feature_matrix(feats), error = function(e) e)
      if (inherits(fmat, "error")) {
        showNotification(paste(.tr("Erreur survie:"), conditionMessage(fmat)),
                         type = "error", duration = 8)
        return()
      }
      alpha_val <- suppressWarnings(as.numeric(input$surv_glmnet_alpha %||% "1"))
      if (!is.finite(alpha_val)) alpha_val <- 1
      tryCatch({
        res <- bulk_survival_glmnet_fit(fmat, val, alpha = alpha_val)
        shared_rv$survival_glmnet <- res
        c_shown <- if (isTRUE(all.equal(res$lambda_used, res$lambda_min))) res$c_index_min else res$c_index_1se
        showNotification(
          sprintf(.tr("✓ Signature glmnet calculée (%d variable(s), C-index = %.3f)."),
                  nrow(res$signature), c_shown),
          type = "message"
        )
        nav_select(id = "survival_tabs", selected = "surv_glmnet_tab", session = session)
      }, error = function(e) {
        showNotification(paste(.tr("Erreur glmnet:"), conditionMessage(e)),
                         type = "error", duration = 10)
        shared_rv$survival_glmnet <- NULL
      })
    })

    output$surv_glmnet_ui <- renderUI({
      global_data$language
      if (!isTRUE(bulk_survival_glmnet_available())) {
        return(div(class = "alert alert-warning", style = "font-size:0.85em;margin:15px;",
                   icon("triangle-exclamation"), " ",
                   .tr("Installez le package optionnel 'glmnet' pour activer les signatures Cox pénalisées (LASSO / Elastic-Net).")))
      }
      if (is.null(shared_rv$survival_glmnet)) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez « Signature glmnet » (panneau de gauche) pour sélectionner une signature multi-variables par validation croisée.")))
      }
      w_msgs <- shared_rv$survival_glmnet$warnings %||% character(0)
      disc <- shared_rv$survival_glmnet$disclosure
      tagList(
        if (!is.null(disc) && exists("ts_format_stat_disclosure", mode = "function") &&
            exists("ts_stat_disclosure_badge_class", mode = "function")) {
          div(class = paste("alert py-2 px-3 mb-2", ts_stat_disclosure_badge_class(disc)),
              style = "font-size:0.8em;",
              icon("shield-halved"), " ",
              ts_format_stat_disclosure(disc, format = "text"))
        },
        if (length(w_msgs) > 0L) {
          div(class = "alert alert-warning py-2 px-3 mb-2", style = "font-size:0.82em;",
              icon("triangle-exclamation"), " ", paste(w_msgs, collapse = " · "))
        },
        plotOutput(ns("surv_glmnet_plot"), height = "420px"),
        hr(class = "my-2"),
        h6(icon("chart-bar"), " ", .tr("LinearSHAP exact — Beeswarm & Waterfall patient")),
        numericInput(ns("surv_shap_sample_idx"), .tr("Index patient (Waterfall)"), value = 1L, min = 1L, step = 1L, width = "220px"),
        plotOutput(ns("surv_glmnet_shap_plot"), height = "400px"),
        DTOutput(ns("surv_glmnet_table"))
      )
    })

    output$surv_glmnet_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_glmnet)
      plot_survival_glmnet_signature(shared_rv$survival_glmnet, tr = .tr_fn(global_data))
    })

    output$surv_glmnet_shap_plot <- renderPlot({
      global_data$language
      req(shared_rv$survival_glmnet, global_data$bulk_obj)
      validate(need(exists("ts_compute_linear_shap", mode = "function"),
                    "Engine ts_compute_linear_shap() unavailable."))
      res <- shared_rv$survival_glmnet
      sig <- res$signature
      if (is.null(sig) || nrow(sig) == 0L) {
        return(.lw4_empty_plot(.tr("Signature vide — aucun coefficient non nul pour SHAP.")))
      }
      f_col <- intersect(c("feature", "gene"), colnames(sig))[1L]
      c_col <- intersect(c("coef", "coefficient", "beta"), colnames(sig))[1L]
      if (is.na(f_col) || is.na(c_col)) {
        return(.lw4_empty_plot(.tr("Colonnes feature/coef introuvables dans la signature glmnet.")))
      }
      feats <- as.character(sig[[f_col]])
      coefs <- as.numeric(sig[[c_col]])
      fmat <- tryCatch(.survival_feature_matrix(feats), error = function(e) NULL)
      if (is.null(fmat) || ncol(fmat) < 2L) {
        return(.lw4_empty_plot(.tr("Matrice d'expression indisponible pour LinearSHAP.")))
      }
      X <- t(as.matrix(fmat[feats, , drop = FALSE]))
      shap_res <- tryCatch(ts_compute_linear_shap(X, coefs, sample_ids = rownames(X)), error = function(e) NULL)
      if (is.null(shap_res)) return(.lw4_empty_plot(.tr("Impossible de calculer LinearSHAP.")))
      ts_plot_shap_suite(shap_res, sample_idx = input$surv_shap_sample_idx %||% 1L)
    })

    output$surv_glmnet_table <- renderDT({
      req(shared_rv$survival_glmnet)
      df <- shared_rv$survival_glmnet$signature
      if (nrow(df) == 0L) return(NULL)
      ts_datatable(df, options = list(pageLength = 15, scrollX = TRUE), rownames = FALSE)
    })

    output$surv_notes_ui <- renderUI({
      global_data$language
      tagList(
        div(class = "alert alert-light", style = "font-size:0.83em;",
            icon("info-circle"), " ",
            .tr("Cox univariés : chaque variable est testée SEULE (HR par unité de la variable). Aucun cutpoint optimal n'est recherché — les découpes KM utilisent la médiane ou les quartiles (Q4 vs Q1, milieu exclu), pratiques standard et non optimisées.")),
        div(class = "alert alert-warning", style = "font-size:0.83em;",
            icon("triangle-exclamation"), " ",
            .tr("Dès >= 2 variables testées en rafale, l'ajustement BH (colonne p (BH)) doit être préféré aux p brutes — le multi-testing gonfle le taux de faux positifs.")))
    })

    output$dl_surv_cox <- downloadHandler(
      filename = function() paste0("survival_cox_", Sys.Date(), ".csv"),
      content  = function(file) {
        req(shared_rv$survival_cox)
        write.csv(build_survival_export(shared_rv$survival_cox), file, row.names = FALSE)
      }
    )
    output$dl_surv_rds <- downloadHandler(
      filename = function() paste0("survival_results_", Sys.Date(), ".rds"),
      content  = function(file) {
        saveRDS(list(km = shared_rv$survival_km, cox = shared_rv$survival_cox,
                     timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
                file)
      }
    )

  }) # /moduleServer
}

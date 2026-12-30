# ==============================================================================
# modules/session/mod_preseq_clinic.R
# P1.2 (Pilier #3) — Pre-Sequencing Clinic UI & Server (0 new renv.lock dep)
# ==============================================================================

mod_preseq_clinic_ui <- function(id, i18n) {
  ns <- NS(id)
  div(
    class = "container-fluid py-3",
    div(
      class = "mb-3",
      h4(class = "mb-1", icon("clipboard-check"), " ", i18n$t("Pre-Sequencing Clinic")),
      p(
        class = "text-muted small mb-0",
        i18n$t("Planifiez la puissance statistique, auditez votre design CSV avant s\u00e9quen\u00e7age et g\u00e9n\u00e9rez une justification ANR/ERC/NIH.")
      )
    ),
    bslib::navset_card_tab(
      id = ns("preseq_tabs"),
      bslib::nav_panel(
        title = i18n$t("Simulateur de puissance"),
        value = "power",
        div(
          class = "row g-3 mt-1",
          div(
            class = "col-lg-4",
            selectInput(
              ns("modality"),
              label = i18n$t("Modalit\u00e9 omique"),
              choices = c(
                "Bulk RNA-seq (NB)" = "bulk_nb",
                "Single-Cell Pseudobulk" = "sc_pseudobulk",
                "Spatial FOV / Sections" = "spatial_fov"
              ),
              selected = "bulk_nb"
            ),
            sliderInput(ns("n_per_group"), i18n$t("R\u00e9plicats biologiques / groupe (n)"),
                        min = 2, max = 30, value = 4, step = 1),
            sliderInput(ns("lfc"), i18n$t("Effet minimal |log2FC|"),
                        min = 0.25, max = 3.0, value = 1.0, step = 0.05),
            numericInput(ns("alpha"), i18n$t("Seuil alpha (bilat\u00e9ral)"),
                         value = 0.05, min = 1e-6, max = 0.2, step = 0.001),
            checkboxInput(ns("fdr_mode"), i18n$t("Ajustement tests multiples (FDR / pang\u00e9nomique)"),
                          value = FALSE),
            conditionalPanel(
              condition = sprintf("input['%s']", ns("fdr_mode")),
              numericInput(ns("n_tests"), i18n$t("Nombre de g\u00e8nes test\u00e9s"),
                           value = 10000, min = 10, max = 100000, step = 1000)
            ),
            numericInput(ns("dispersion"), i18n$t("Dispersion biologique"),
                         value = 0.1, min = 0.01, max = 1.5, step = 0.02),
            numericInput(ns("mean_counts"), i18n$t("Comptes moyens par g\u00e8ne"),
                         value = 50, min = 5, max = 5000, step = 10),
            conditionalPanel(
              condition = sprintf("input['%s'] == 'sc_pseudobulk'", ns("modality")),
              numericInput(ns("cells_per_donor"), i18n$t("Cellules captur\u00e9es / donneur"),
                           value = 200, min = 20, max = 20000, step = 50),
              sliderInput(ns("celltype_prop"), i18n$t("Proportion du type cellulaire cible"),
                          min = 0.02, max = 1.0, value = 0.25, step = 0.01)
            ),
            conditionalPanel(
              condition = sprintf("input['%s'] == 'spatial_fov'", ns("modality")),
              numericInput(ns("fovs_per_section"), i18n$t("FOV / ROI par coupe"),
                           value = 4, min = 1, max = 50, step = 1),
              sliderInput(ns("icc"), i18n$t("Corr\u00e9lation intra-coupe (ICC)"),
                          min = 0, max = 0.95, value = 0.25, step = 0.05)
            ),
            downloadButton(ns("dl_power_csv"), i18n$t("Exporter courbe (CSV)"),
                           class = "btn-sm btn-outline-primary w-100 mt-2")
          ),
          div(
            class = "col-lg-8",
            div(
              class = "row g-2 mb-3",
              div(
                class = "col-sm-4",
                div(
                  class = "p-2 border rounded bg-body-tertiary text-center",
                  div(class = "small text-muted", i18n$t("Puissance estim\u00e9e")),
                  div(class = "fs-4 fw-bold", textOutput(ns("power_value"), inline = TRUE))
                )
              ),
              div(
                class = "col-sm-4",
                div(
                  class = "p-2 border rounded bg-body-tertiary text-center",
                  div(class = "small text-muted", i18n$t("n minimal (80 %)")),
                  div(class = "fs-4 fw-bold", textOutput(ns("min_n_value"), inline = TRUE))
                )
              ),
              div(
                class = "col-sm-4",
                div(
                  class = "p-2 border rounded bg-body-tertiary text-center",
                  div(class = "small text-muted", i18n$t("Verdict")),
                  div(class = "fs-5 fw-bold", uiOutput(ns("power_verdict"), inline = TRUE))
                )
              )
            ),
            plotOutput(ns("power_plot"), height = "340px"),
            div(class = "mt-3", plotOutput(ns("isopower_plot"), height = "300px")),
            uiOutput(ns("power_warnings_ui"))
          )
        )
      ),
      bslib::nav_panel(
        title = i18n$t("Audit Design CSV"),
        value = "audit",
        div(
          class = "row g-3 mt-1",
          div(
            class = "col-lg-4",
            fileInput(
              ns("design_csv"),
              label = i18n$t("Importer un plan exp\u00e9rimental (.csv / .tsv)"),
              accept = c(".csv", ".tsv"),
              buttonLabel = i18n$t("Parcourir..."),
              placeholder = "design.csv"
            ),
            div(
              class = "d-flex gap-2 mb-3",
              actionButton(ns("btn_demo_confounded"), i18n$t("Exemple confondu"),
                           class = "btn-sm btn-outline-danger flex-fill"),
              actionButton(ns("btn_demo_balanced"), i18n$t("Exemple \u00e9quilibr\u00e9"),
                           class = "btn-sm btn-outline-success flex-fill")
            ),
            uiOutput(ns("audit_col_selectors"))
          ),
          div(
            class = "col-lg-8",
            uiOutput(ns("audit_verdict_ui")),
            plotOutput(ns("audit_confounder_plot"), height = "300px"),
            DT::DTOutput(ns("audit_checks_dt")),
            uiOutput(ns("audit_contingency_ui")),
            uiOutput(ns("audit_recs_ui"))
          )
        )
      ),
      bslib::nav_panel(
        title = i18n$t("Justification Financement"),
        value = "grant",
        div(
          class = "row g-3 mt-1",
          div(
            class = "col-lg-4",
            radioButtons(
              ns("grant_lang"),
              label = i18n$t("Langue de la justification"),
              choices = c("Fran\u00e7ais" = "fr", "English" = "en"),
              selected = "fr",
              inline = TRUE
            ),
            selectInput(
              ns("grant_agency"),
              label = i18n$t("Format d'agence"),
              choices = c("ANR/ERC" = "ANR/ERC", "NIH R01" = "NIH R01"),
              selected = "ANR/ERC"
            ),
            downloadButton(ns("dl_grant_md"), i18n$t("T\u00e9l\u00e9charger (.md)"),
                           class = "btn-sm btn-outline-primary w-100 mt-2")
          ),
          div(
            class = "col-lg-8",
            verbatimTextOutput(ns("grant_text"))
          )
        )
      )
    )
  )
}

mod_preseq_clinic_server <- function(id, global_data) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    .tr <- function(k) {
      tr <- global_data$i18n
      if (is.null(tr)) return(as.character(k))
      tryCatch(.strip_i18n_html(tr$t(k)), error = function(e) as.character(k))
    }

    # --- Tab 1: Power Simulator ---
    power_res <- reactive({
      preseq_compute_power(
        modality = input$modality %||% "bulk_nb",
        n_per_group = input$n_per_group %||% 4L,
        lfc = input$lfc %||% 1.0,
        alpha = input$alpha %||% 0.05,
        dispersion = input$dispersion %||% 0.1,
        mean_counts = input$mean_counts %||% 50,
        cells_per_donor = input$cells_per_donor %||% 200L,
        celltype_prop = input$celltype_prop %||% 0.25,
        fovs_per_section = input$fovs_per_section %||% 4L,
        icc = input$icc %||% 0.25,
        fdr_mode = isTRUE(input$fdr_mode),
        n_tests = input$n_tests %||% 1L
      )
    })

    curve_df <- reactive({
      preseq_power_curve(
        modality = input$modality %||% "bulk_nb",
        n_range = 2L:30L,
        lfc = input$lfc %||% 1.0,
        alpha = input$alpha %||% 0.05,
        dispersion = input$dispersion %||% 0.1,
        mean_counts = input$mean_counts %||% 50,
        cells_per_donor = input$cells_per_donor %||% 200L,
        celltype_prop = input$celltype_prop %||% 0.25,
        fovs_per_section = input$fovs_per_section %||% 4L,
        icc = input$icc %||% 0.25,
        fdr_mode = isTRUE(input$fdr_mode),
        n_tests = input$n_tests %||% 1L
      )
    })

    output$power_value <- renderText({
      sprintf("%.1f%%", power_res()$power * 100)
    })

    output$min_n_value <- renderText({
      mn <- power_res()$min_n_target
      if (is.na(mn)) "> 50" else as.character(mn)
    })

    output$power_verdict <- renderUI({
      global_data$language
      st <- power_res()$status
      if (identical(st, "ok")) {
        span(class = "badge text-bg-success", .tr("Dimensionnement OK"))
      } else if (identical(st, "warn")) {
        span(class = "badge text-bg-warning", .tr("Vigilance"))
      } else {
        span(class = "badge text-bg-danger", .tr("Sous-dimensionn\u00e9"))
      }
    })

    output$power_plot <- renderPlot({
      global_data$language
      plot_preseq_power_curve(
        curve_df(),
        target_power = power_res()$target_power,
        current_n = power_res()$n_per_group,
        tr = .tr
      )
    })

    output$isopower_plot <- renderPlot({
      global_data$language
      validate(need(exists("ts_plot_preseq_isopower", mode = "function"),
                    "Engine ts_plot_preseq_isopower() unavailable."))
      ts_plot_preseq_isopower(
        modality = input$modality %||% "bulk_nb",
        lfc = input$lfc %||% 1.0,
        alpha = input$alpha %||% 0.05,
        dispersion = input$dispersion %||% 0.1,
        fdr_mode = isTRUE(input$fdr_mode),
        n_tests = input$n_tests %||% 1L
      )
    })

    output$audit_confounder_plot <- renderPlot({
      global_data$language
      df <- design_df_rv()
      req(df)
      validate(need(exists("ts_plot_preseq_confounder_heatmap", mode = "function"),
                    "Engine ts_plot_preseq_confounder_heatmap() unavailable."))
      ts_plot_preseq_confounder_heatmap(df)
    })

    output$power_warnings_ui <- renderUI({
      ws <- power_res()$warnings
      if (length(ws) == 0L) return(NULL)
      div(
        class = "alert alert-warning py-2 small mt-2 mb-0",
        tags$ul(class = "mb-0 ps-3", lapply(ws, tags$li))
      )
    })

    output$dl_power_csv <- downloadHandler(
      filename = function() paste0("preseq_power_curve_", input$modality %||% "bulk_nb", ".csv"),
      content = function(file) utils::write.csv(curve_df(), file, row.names = FALSE)
    )

    # --- Tab 2: Design CSV Audit ---
    design_df_rv <- reactiveVal(NULL)

    observeEvent(input$design_csv, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "PreSeq Audit"))) return()
      req(input$design_csv$datapath)
      sep <- if (grepl("\\.tsv$", tolower(input$design_csv$name %||% ""))) "\t" else ","
      df <- tryCatch(
        utils::read.csv(input$design_csv$datapath, sep = sep, stringsAsFactors = FALSE, check.names = FALSE),
        error = function(e) NULL
      )
      if (!is.null(df) && ncol(df) >= 1L && nrow(df) >= 1L) {
        design_df_rv(df)
      }
    })

    observeEvent(input$btn_demo_confounded, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "PreSeq Audit"))) return()
      design_df_rv(preseq_demo_design("confounded"))
    })

    observeEvent(input$btn_demo_balanced, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "PreSeq Audit"))) return()
      design_df_rv(preseq_demo_design("balanced"))
    })

    output$audit_col_selectors <- renderUI({
      df <- design_df_rv()
      if (is.null(df)) return(NULL)
      cols <- colnames(df)
      def_cond <- cols[grep("cond|group|treat", tolower(cols))[1L]] %||% cols[1L]
      def_batch <- cols[grep("batch|lane|plate|run", tolower(cols))[1L]] %||% ""
      def_subj <- cols[grep("donor|subj|patient|mouse|ind", tolower(cols))[1L]] %||% ""
      tagList(
        selectInput(ns("audit_cond_col"), .tr("Colonne Condition"), choices = cols, selected = def_cond),
        selectInput(ns("audit_batch_col"), .tr("Colonne Batch (optionnel)"), choices = c("(aucune)" = "", cols), selected = def_batch),
        selectInput(ns("audit_subj_col"), .tr("Colonne Donneur / Sujet (optionnel)"), choices = c("(aucune)" = "", cols), selected = def_subj)
      )
    })

    audit_res <- reactive({
      df <- design_df_rv()
      req(df, input$audit_cond_col)
      tryCatch(
        preseq_audit_design_csv(
          df = df,
          condition_col = input$audit_cond_col,
          batch_col = if (nzchar(input$audit_batch_col %||% "")) input$audit_batch_col else NULL,
          subject_col = if (nzchar(input$audit_subj_col %||% "")) input$audit_subj_col else NULL
        ),
        error = function(e) NULL
      )
    })

    output$audit_verdict_ui <- renderUI({
      global_data$language
      res <- audit_res()
      if (is.null(res)) {
        return(div(class = "alert alert-light border small", .tr("Chargez un fichier CSV ou cliquez sur un exemple pour auditer votre design.")))
      }
      cls <- switch(res$status, pass = "alert-success", warn = "alert-warning", "alert-danger")
      div(
        class = paste("alert py-2 fw-semibold", cls),
        sprintf("%s : %s (score %d/100)", .tr("Verdict"), toupper(res$status), res$score)
      )
    })

    output$audit_checks_dt <- DT::renderDT({
      res <- audit_res()
      req(res)
      ts_datatable(res$checks, page_length = 10L, buttons = FALSE,
                   extra_options = list(dom = "t"))
    })

    output$audit_contingency_ui <- renderUI({
      res <- audit_res()
      req(res, !is.null(res$contingency))
      tbl <- as.data.frame.matrix(res$contingency)
      tbl <- cbind(Batch = rownames(tbl), tbl)
      div(
        class = "mt-3",
        h6(class = "small fw-bold text-uppercase text-muted", "Batch x Condition"),
        tags$pre(class = "p-2 border rounded bg-body-tertiary small mb-0",
                 paste(utils::capture.output(print(tbl, row.names = FALSE)), collapse = "\n"))
      )
    })

    output$audit_recs_ui <- renderUI({
      res <- audit_res()
      req(res, length(res$recommendations) > 0L)
      div(
        class = "alert alert-info py-2 small mt-3 mb-0",
        tags$ul(class = "mb-0 ps-3", lapply(res$recommendations, tags$li))
      )
    })

    # --- Tab 3: Grant Justification ---
    grant_txt <- reactive({
      preseq_grant_justification(
        power_res = power_res(),
        audit_res = audit_res(),
        lang = input$grant_lang %||% "fr",
        agency = input$grant_agency %||% "ANR/ERC"
      )
    })

    output$grant_text <- renderText({ grant_txt() })

    output$dl_grant_md <- downloadHandler(
      filename = function() paste0("preseq_justification_", input$grant_lang %||% "fr", ".md"),
      content = function(file) writeLines(grant_txt(), file, useBytes = TRUE)
    )
  })
}

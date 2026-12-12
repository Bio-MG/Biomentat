# =============================================================================
# mod_sc_communication_nichenet.R — H-12 NicheNet (activite ligand -> cible)
# =============================================================================

mod_sc_communication_nichenet_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-light", style = "font-size:0.85em;border-left:3px solid #0D9488;",
        icon("project-diagram"), " ",
        i18n$t("NicheNet (H-12) : estime l'activite des ligands emetteurs sur les genes cibles d'une population receptrice. Mode local-first par defaut, ou matrice officielle Zenodo (.rds) optionnelle.")),
    fluidRow(
      column(3, selectInput(ns("nn_group_col"), i18n$t("Colonne de populations"),
                            choices = character(0), width = "100%")),
      column(3, selectizeInput(ns("nn_senders"), i18n$t("Populations emettrices (senders)"),
                               choices = character(0), multiple = TRUE, width = "100%")),
      column(3, selectInput(ns("nn_receiver"), i18n$t("Population receptrice (receiver)"),
                            choices = character(0), width = "100%")),
      column(3, numericInput(ns("nn_top_ligands"), i18n$t("Top ligands"),
                             value = 15L, min = 3L, max = 50L, step = 1L, width = "100%"))
    ),
    fluidRow(
      column(6, textAreaInput(ns("nn_geneset"), i18n$t("Genes cibles (optionnel, separes par virgule ; vide = marqueurs receiver)"),
                              value = "", rows = 2, width = "100%")),
      column(6, fileInput(ns("nn_prior_rds"), i18n$t("Matrice NicheNet Zenodo (.rds, optionnel)"),
                          accept = c(".rds", ".RDS"), width = "100%",
                          buttonLabel = i18n$t("Parcourir...")))
    ),
    actionButton(ns("nn_compute"), i18n$t("Calculer l'activite NicheNet"),
                 class = "btn-primary w-100", icon = icon("project-diagram")),
    div(class = "small text-muted mt-1", textOutput(ns("nn_status"))),
    hr(),
    fluidRow(
      column(6, plotOutput(ns("nn_activity_plot"), height = "380px")),
      column(6, plotOutput(ns("nn_heatmap_plot"), height = "380px"))
    ),
    div(class = "d-flex justify-content-end my-2",
        downloadButton(ns("dl_nn_csv"), i18n$t("Exporter NicheNet (CSV)"),
                       class = "btn-sm btn-outline-secondary")),
    DT::dataTableOutput(ns("nn_table"), height = "auto", fill = FALSE)
  )
}

mod_sc_communication_nichenet_server <- function(id, comm_state, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    .tr <- function(key) {
      tr <- isolate(global_data$i18n)
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    nn_res <- reactiveVal(NULL)
    nn_custom_prior <- reactiveVal(NULL)

    observeEvent(global_data$language, {
      updateSelectInput(session, "nn_group_col", label = .tr("Colonne de populations"),
                        selected = input$nn_group_col)
      updateSelectizeInput(session, "nn_senders", label = .tr("Populations emettrices (senders)"))
      updateSelectInput(session, "nn_receiver", label = .tr("Population receptrice (receiver)"),
                        selected = input$nn_receiver)
      updateNumericInput(session, "nn_top_ligands", label = .tr("Top ligands"))
    }, ignoreInit = TRUE)

    observe({
      obj <- global_data$sc_obj
      req(obj)
      meta <- obj@meta.data
      cat_cols <- colnames(meta)[vapply(meta, function(x) is.factor(x) || is.character(x), logical(1L))]
      if (length(cat_cols) == 0L) cat_cols <- colnames(meta)
      sel <- if (!is.null(input$nn_group_col) && input$nn_group_col %in% cat_cols) {
        input$nn_group_col
      } else if ("seurat_clusters" %in% cat_cols) {
        "seurat_clusters"
      } else {
        cat_cols[1L]
      }
      updateSelectInput(session, "nn_group_col", choices = cat_cols, selected = sel)
    })

    observeEvent(list(global_data$sc_obj, input$nn_group_col), {
      obj <- global_data$sc_obj
      col <- input$nn_group_col
      req(obj, nzchar(col), col %in% colnames(obj@meta.data))
      lvls <- sort(unique(as.character(obj@meta.data[[col]])))
      lvls <- lvls[!is.na(lvls) & nzchar(lvls)]
      req(length(lvls) >= 2L)
      updateSelectInput(session, "nn_receiver", choices = lvls, selected = lvls[1L])
      updateSelectizeInput(session, "nn_senders", choices = lvls, selected = lvls[-1L])
    })

    observeEvent(input$nn_prior_rds, {
      req(input$nn_prior_rds$datapath)
      mat <- tryCatch(readRDS(input$nn_prior_rds$datapath), error = function(e) NULL)
      if (is.matrix(mat) && is.numeric(mat)) {
        nn_custom_prior(mat)
        showNotification(.tr("Matrice NicheNet personnalisee chargee."), type = "message", duration = 4)
      } else {
        nn_custom_prior(NULL)
        showNotification(.tr("Fichier RDS NicheNet invalide (matrice numerique attendue)."), type = "error", duration = 6)
      }
    })

    observeEvent(input$nn_compute, {
      req(global_data$sc_obj, input$nn_group_col, input$nn_receiver, input$nn_senders)
      gs_txt <- trimws(input$nn_geneset %||% "")
      geneset <- if (nzchar(gs_txt)) {
        g <- trimws(unlist(strsplit(gs_txt, "[,;\n\r\t ]+")))
        g[nzchar(g)]
      } else {
        NULL
      }
      res <- tryCatch(
        compute_nichenet_ligand_activity(
          seurat_obj = global_data$sc_obj,
          group_col = input$nn_group_col,
          sender_groups = input$nn_senders,
          receiver_group = input$nn_receiver,
          geneset = geneset,
          ligand_target_matrix = nn_custom_prior(),
          top_ligands = as.integer(input$nn_top_ligands %||% 15L)
        ),
        error = function(e) e
      )
      if (inherits(res, "error")) {
        showNotification(conditionMessage(res), type = "error", duration = 8)
      } else {
        nn_res(res)
        showNotification(.tr("Analyse NicheNet terminee."), type = "message", duration = 4)
      }
    })

    .nn_tab_guard <- function() {
      req(state_get(shared_rv, "comm_tabs_current") %||% "" == "ccc_tab_nichenet")
    }

    output$nn_status <- renderText({
      res <- nn_res()
      if (is.null(res)) return(.tr("Selectionnez sender/receiver et lancez NicheNet."))
      sprintf("%s: %s | %s: %d | %s: %d | %s: %d",
              .tr("Prior"), res$prior_source,
              .tr("Geneset"), res$n_geneset,
              .tr("Background"), res$n_background,
              .tr("Ligands"), res$n_ligands)
    })

    output$nn_activity_plot <- renderPlot({
      .nn_tab_guard()
      req(nn_res())
      plot_nichenet_ligand_activity(nn_res(), top_n = as.integer(input$nn_top_ligands %||% 15L))
    })

    output$nn_heatmap_plot <- renderPlot({
      .nn_tab_guard()
      req(nn_res())
      plot_nichenet_ligand_target_heatmap(nn_res(), top_ligands = as.integer(input$nn_top_ligands %||% 12L))
    })

    output$nn_table <- DT::renderDataTable({
      .nn_tab_guard()
      req(nn_res())
      DT::datatable(nn_res()$ligand_activities, rownames = FALSE,
                    options = list(pageLength = 10, dom = "tip"))
    })

    output$dl_nn_csv <- downloadHandler(
      filename = function() sprintf("nichenet_ligands_%s.csv", format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        req(nn_res())
        utils::write.csv(nn_res()$ligand_activities, file, row.names = FALSE)
      }
    )
  })
}

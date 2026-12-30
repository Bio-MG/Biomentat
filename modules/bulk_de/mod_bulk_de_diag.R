# =============================================================================
# mod_bulk_de_diag.R — Bulk DE Diagnostics Tab (LIT-Wave-1A: LIT-01..04)
# Dedicated nav_panel("Diagnostics DE", value = "tab_de_diag") — keeps
# tab_volcano clean and uncluttered.
# =============================================================================

mod_bulk_de_diag_ui <- function(id) {
  ns <- NS(id)
  card(
    fill = FALSE,
    card_header(
      class = "d-flex justify-content-between align-items-center flex-wrap gap-2",
      tags$span(icon("stethoscope"), " ", i18n$t("Diagnostics DE (Calibration & QC)")),
      tags$span(class = "small text-muted",
                textOutput(ns("de_diag_summary"), inline = TRUE))
    ),
    card_body(
      navset_tab(
        id = ns("de_diag_subtabs"),
        nav_panel(
          i18n$t("Calibration p-values"),
          layout_columns(
            col_widths = c(4, 4, 4),
            fill = FALSE,
            plotOutput(ns("de_diag_pval_hist"), height = "340px"),
            plotOutput(ns("de_diag_pval_qq"), height = "340px"),
            plotOutput(ns("de_diag_z_density"), height = "340px")
          )
        ),
        nav_panel(
          i18n$t("Dispersion & LFC"),
          layout_columns(
            col_widths = c(6, 6),
            fill = FALSE,
            plotOutput(ns("de_diag_disp_plot"), height = "380px"),
            plotOutput(ns("de_diag_comet_plot"), height = "380px")
          )
        ),
        nav_panel(
          i18n$t("RLE (QC Normalisation)"),
          plotOutput(ns("de_diag_rle_plot"), height = "380px")
        ),
        nav_panel(
          i18n$t("Levier & Colinéarité"),
          layout_columns(
            col_widths = c(4, 4, 4),
            fill = FALSE,
            plotOutput(ns("de_diag_mahal_plot"), height = "360px"),
            plotOutput(ns("de_diag_cooks_plot"), height = "360px"),
            plotOutput(ns("de_diag_collin_plot"), height = "360px")
          )
        )
      )
    )
  )
}

.de_diag_server <- function(input, output, session, ns, global_data, shared_rv) {
  active_de_tbl <- reactive({
    ctr <- shared_rv$active_contrast
    if (is.null(ctr) || !nzchar(ctr) || is.null(shared_rv$contrasts)) return(NULL)
    obj <- shared_rv$contrasts[[ctr]]
    if (is.null(obj)) return(NULL)
    if (is.data.frame(obj)) return(obj)
    if (is.list(obj) && is.data.frame(obj$table)) return(obj$table)
    if (is.list(obj) && is.data.frame(obj$res)) return(obj$res)
    NULL
  })

  active_expr_mat <- reactive({
    if (!is.null(shared_rv$vst_mat)) return(shared_rv$vst_mat)
    if (!is.null(shared_rv$filtered_counts)) return(shared_rv$filtered_counts)
    NULL
  })

  active_meta <- reactive({
    if (!is.null(global_data$bulk_meta) && is.data.frame(global_data$bulk_meta)) {
      return(global_data$bulk_meta)
    }
    if (!is.null(shared_rv$meta) && is.data.frame(shared_rv$meta)) {
      return(shared_rv$meta)
    }
    NULL
  })

  pval_res <- reactive({
    df <- active_de_tbl()
    if (is.null(df)) return(NULL)
    ts_plot_de_pvalue_calibration(df)
  })

  disp_res <- reactive({
    df <- active_de_tbl()
    dds <- shared_rv$dds_full
    ts_plot_de_dispersion_comet(df, dds = dds)
  })

  rle_res <- reactive({
    mat <- active_expr_mat()
    if (is.null(mat)) return(NULL)
    ts_plot_rle_qc(mat, meta = active_meta(),
                   group_col = shared_rv$active_condition_col)
  })

  lev_res <- reactive({
    mat <- active_expr_mat()
    if (is.null(mat)) return(NULL)
    ts_plot_sample_leverage(mat, meta = active_meta(),
                            group_col = shared_rv$active_condition_col)
  })

  output$de_diag_summary <- renderText({
    parts <- character(0)
    pr <- pval_res()
    if (!is.null(pr)) parts <- c(parts, pr$summary)
    rr <- rle_res()
    if (!is.null(rr)) parts <- c(parts, rr$summary)
    if (length(parts) == 0L) return(i18n_plain("Chargez des données et lancez un contraste DE."))
    paste(parts, collapse = "  |  ")
  })

  output$de_diag_pval_hist <- renderPlot({
    pr <- pval_res()
    validate(need(!is.null(pr), i18n_plain("Aucun contraste DE actif.")))
    pr$hist_plot
  })
  output$de_diag_pval_qq <- renderPlot({
    pr <- pval_res()
    validate(need(!is.null(pr), i18n_plain("Aucun contraste DE actif.")))
    pr$qq_plot
  })
  output$de_diag_z_density <- renderPlot({
    pr <- pval_res()
    validate(need(!is.null(pr), i18n_plain("Aucun contraste DE actif.")))
    pr$z_plot
  })

  output$de_diag_disp_plot <- renderPlot({
    dr <- disp_res()
    validate(need(!is.null(dr), i18n_plain("Aucun contraste DE actif.")))
    dr$disp_plot
  })
  output$de_diag_comet_plot <- renderPlot({
    dr <- disp_res()
    validate(need(!is.null(dr), i18n_plain("Aucun contraste DE actif.")))
    dr$comet_plot
  })

  output$de_diag_rle_plot <- renderPlot({
    rr <- rle_res()
    validate(need(!is.null(rr), i18n_plain("Matrice d'expression indisponible.")))
    rr$plot
  })

  output$de_diag_mahal_plot <- renderPlot({
    lr <- lev_res()
    validate(need(!is.null(lr), i18n_plain("Matrice d'expression indisponible.")))
    lr$mahalanobis_plot
  })
  output$de_diag_cooks_plot <- renderPlot({
    lr <- lev_res()
    validate(need(!is.null(lr), i18n_plain("Matrice d'expression indisponible.")))
    lr$cooks_plot
  })
  output$de_diag_collin_plot <- renderPlot({
    lr <- lev_res()
    validate(need(!is.null(lr), i18n_plain("Matrice d'expression indisponible.")))
    lr$collinearity_plot
  })
}

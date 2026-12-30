# ==============================================================================
# modules/session/mod_drug_repurposing.R
# ==============================================================================
# P2.1 (Pilier #4): In-Silico Perturbation & Drug Repurposing UI/server module.
# Single top-level bslib::navset_card_tab (BULK-9 safe).
# ==============================================================================

mod_drug_repurposing_ui <- function(id, i18n) {
  ns <- shiny::NS(id)
  tr <- function(x) i18n$t(x)

  bslib::navset_card_tab(
    id = ns("drug_tabs"),
    full_screen = TRUE,
    bslib::nav_panel(
      title = tr("Connectivit\u00e9 BYO-Parquet"),
      value = "tab_drug_conn",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          width = 330,
          shiny::div(
            class = "d-grid gap-2 mb-2",
            shiny::actionButton(
              ns("btn_import_cart"),
              tr("Importer Study Cart / Bulk DE"),
              icon = shiny::icon("shopping-cart"),
              class = "btn btn-sm btn-outline-primary"
            ),
            shiny::actionButton(
              ns("btn_load_demo"),
              tr("Charger d\u00e9mo synth\u00e9tique"),
              icon = shiny::icon("flask"),
              class = "btn btn-sm btn-outline-secondary"
            )
          ),
          shiny::textAreaInput(
            ns("sig_up"),
            tr("G\u00e8nes surexprim\u00e9s (UP)"),
            value = "",
            rows = 3,
            placeholder = "IL6, TNF, CXCL8, STAT3..."
          ),
          shiny::textAreaInput(
            ns("sig_down"),
            tr("G\u00e8nes sous-exprim\u00e9s (DOWN)"),
            value = "",
            rows = 3,
            placeholder = "TP53, CDKN1A, BAX..."
          ),
          shiny::hr(),
          shiny::fileInput(
            ns("byo_library_file"),
            tr("Biblioth\u00e8que BYO (.parquet / .csv)"),
            accept = c(".parquet", ".csv", ".tsv")
          ),
          shiny::div(
            class = "d-grid gap-2",
            shiny::downloadButton(
              ns("dl_template_parquet"),
              tr("T\u00e9l\u00e9charger mod\u00e8le Parquet"),
              class = "btn btn-sm btn-outline-info"
            ),
            shiny::actionButton(
              ns("btn_run_conn"),
              tr("Lancer scoring"),
              icon = shiny::icon("play"),
              class = "btn btn-sm btn-primary"
            )
          ),
          shiny::hr(),
          shiny::helpText(tr("100 % hors ligne : aucune base propri\u00e9taire incluse. Fournissez votre propre fichier Parquet (drug_id, drug_name, gene, score)."))
        ),
        shiny::div(
          bslib::layout_columns(
            col_widths = c(4, 4, 4),
            bslib::value_box(
              title = tr("Compos\u00e9s scor\u00e9s"),
              value = shiny::textOutput(ns("kpi_n_scored")),
              theme = "primary"
            ),
            bslib::value_box(
              title = tr("Meilleure inversion"),
              value = shiny::textOutput(ns("kpi_top_rev")),
              theme = "success"
            ),
            bslib::value_box(
              title = tr("Meilleur score"),
              value = shiny::textOutput(ns("kpi_best_score")),
              theme = "info"
            )
          ),
          shiny::plotOutput(ns("conn_plot"), height = "340px"),
          shiny::plotOutput(ns("conn_barcode_plot"), height = "270px"),
          shiny::div(
            class = "d-flex justify-content-end my-2",
            shiny::downloadButton(
              ns("dl_conn_csv"),
              tr("Exporter r\u00e9sultats CSV"),
              class = "btn btn-sm btn-outline-success"
            )
          ),
          DT::DTOutput(ns("conn_dt"))
        )
      )
    ),
    bslib::nav_panel(
      title = tr("Perturbation TF (decoupleR)"),
      value = "tab_drug_tf",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          width = 300,
          shiny::selectInput(
            ns("tf_select"),
            tr("Facteur de transcription"),
            choices = c("NFKB1", "STAT3", "MYC", "TP53"),
            selected = "NFKB1"
          ),
          shiny::sliderInput(
            ns("tf_delta"),
            tr("Intensit\u00e9 de perturbation (delta)"),
            min = -3.0, max = 3.0, value = -2.0, step = 0.5
          ),
          shiny::div(
            class = "d-grid",
            shiny::actionButton(
              ns("btn_run_tf"),
              tr("Propager perturbation TF"),
              icon = shiny::icon("project-diagram"),
              class = "btn btn-sm btn-primary"
            )
          ),
          shiny::hr(),
          shiny::textOutput(ns("tf_source_label"))
        ),
        shiny::div(
          shiny::plotOutput(ns("tf_lollipop_plot"), height = "320px"),
          shiny::hr(),
          shiny::h6(tr("Activit\u00e9s TF inf\u00e9r\u00e9es (ULM)")),
          DT::DTOutput(ns("tf_activities_dt")),
          shiny::hr(),
          shiny::h6(tr("Cibles en aval pr\u00e9dites")),
          DT::DTOutput(ns("tf_targets_dt"))
        )
      )
    )
  )
}

mod_drug_repurposing_server <- function(id, global_data) {
  shiny::moduleServer(id, function(input, output, session) {
    .tr <- function(x) {
      i18n_obj <- tryCatch(global_data$i18n, error = function(e) NULL)
      if (!is.null(i18n_obj) && is.function(i18n_obj$t)) i18n_obj$t(x) else x
    }

    .parse_genes <- function(txt) {
      if (is.null(txt) || !nzchar(trimws(txt))) return(character(0))
      parts <- unlist(strsplit(as.character(txt), "[,;\n\r\t ]+"))
      parts <- unique(toupper(trimws(parts)))
      parts[nzchar(parts)]
    }

    sig_rv <- shiny::reactiveVal(drug_demo_signature())
    lib_rv <- shiny::reactiveVal(drug_demo_library())
    conn_rv <- shiny::reactiveVal(drug_score_connectivity(drug_demo_signature(), drug_demo_library()))
    tf_rv <- shiny::reactiveVal(drug_propagate_tf_perturbation(drug_demo_signature(), tf_name = "NFKB1", delta = -2.0))

    .build_sig_from_inputs <- function() {
      up_g <- .parse_genes(input$sig_up)
      dn_g <- .parse_genes(input$sig_down)
      if (length(up_g) == 0L && length(dn_g) == 0L) {
        return(sig_rv())
      }
      dn_g <- setdiff(dn_g, up_g)
      cur <- sig_rv()
      # SCI-01: preserve continuous log2FoldChange weights when the text areas
      # still match the imported/loaded signature gene sets.
      if (is.data.frame(cur) && nrow(cur) > 0L && all(c("gene", "score") %in% colnames(cur))) {
        cur_up <- unique(toupper(trimws(as.character(cur$gene[cur$score > 0]))))
        cur_dn <- unique(toupper(trimws(as.character(cur$gene[cur$score < 0]))))
        if (setequal(up_g, cur_up) && setequal(dn_g, cur_dn)) {
          return(cur)
        }
      }
      data.frame(
        gene = c(up_g, dn_g),
        score = c(rep(1.5, length(up_g)), rep(-1.5, length(dn_g))),
        stringsAsFactors = FALSE
      )
    }

    shiny::observeEvent(input$btn_load_demo, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Drug Demo"))) return()
      s <- drug_demo_signature()
      l <- drug_demo_library()
      sig_rv(s)
      lib_rv(l)
      shiny::updateTextAreaInput(session, "sig_up", value = paste(s$gene[s$score > 0], collapse = ", "))
      shiny::updateTextAreaInput(session, "sig_down", value = paste(s$gene[s$score < 0], collapse = ", "))
      conn_rv(drug_score_connectivity(s, l))
      tf_res <- drug_propagate_tf_perturbation(s, tf_name = input$tf_select, delta = input$tf_delta %||% -2.0)
      tf_rv(tf_res)
      if (nrow(tf_res$tf_activities) > 0L) {
        shiny::updateSelectInput(session, "tf_select", choices = tf_res$tf_activities$source, selected = tf_res$selected_tf)
      }
    })

    shiny::observeEvent(input$btn_import_cart, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Drug Import"))) return()
      cart_genes <- tryCatch(toupper(trimws(global_data$gene_scratchpad$genes %||% character(0))), error = function(e) character(0))
      cart_genes <- unique(cart_genes[nzchar(cart_genes)])
      de_df <- if (exists("ts_resolve_bulk_de_df", mode = "function")) {
        tryCatch(ts_resolve_bulk_de_df(global_data), error = function(e) NULL)
      } else {
        NULL
      }

      built <- NULL
      if (is.data.frame(de_df) && nrow(de_df) > 0L) {
        g_col <- intersect(c("gene", "symbol", "SYMBOL", "feature"), colnames(de_df))[1L]
        lfc_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC", "lfc"), colnames(de_df))[1L]
        if (!is.na(g_col) && !is.na(lfc_col)) {
          df_tmp <- data.frame(
            gene = toupper(trimws(as.character(de_df[[g_col]]))),
            score = suppressWarnings(as.numeric(de_df[[lfc_col]])),
            stringsAsFactors = FALSE
          )
          df_tmp <- df_tmp[!is.na(df_tmp$gene) & nzchar(df_tmp$gene) & is.finite(df_tmp$score), , drop = FALSE]
          if (length(cart_genes) > 0L) {
            sub_tmp <- df_tmp[df_tmp$gene %in% cart_genes, , drop = FALSE]
            if (nrow(sub_tmp) > 0L) df_tmp <- sub_tmp
          }
          if (nrow(df_tmp) > 0L) {
            df_tmp <- df_tmp[order(-abs(df_tmp$score)), , drop = FALSE]
            built <- utils::head(df_tmp, 100L)
          }
        }
      }
      if (is.null(built) && length(cart_genes) > 0L) {
        built <- data.frame(gene = cart_genes, score = rep(1.5, length(cart_genes)), stringsAsFactors = FALSE)
      }
      if (is.null(built) || nrow(built) == 0L) {
        shiny::showNotification(.tr("Study Cart et Bulk DE vides."), type = "warning", duration = 3)
        return()
      }
      sig_rv(built)
      shiny::updateTextAreaInput(session, "sig_up", value = paste(built$gene[built$score > 0], collapse = ", "))
      shiny::updateTextAreaInput(session, "sig_down", value = paste(built$gene[built$score < 0], collapse = ", "))
      shiny::showNotification(
        sprintf(.tr("%d g\u00e8ne(s) import\u00e9(s) dans la signature."), nrow(built)),
        type = "message", duration = 3
      )
    })

    shiny::observeEvent(input$byo_library_file, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Drug Library"))) return()
      fi <- input$byo_library_file
      if (is.null(fi) || is.null(fi$datapath)) return()
      sig_now <- .build_sig_from_inputs()
      parsed_lib <- tryCatch(
        drug_read_parquet_library(fi$datapath, genes_filter = sig_now$gene),
        error = function(e) {
          shiny::showNotification(conditionMessage(e), type = "error", duration = 5)
          NULL
        }
      )
      if (!is.null(parsed_lib)) {
        lib_rv(parsed_lib)
      }
    })

    shiny::observeEvent(input$btn_run_conn, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Drug Connectivity"))) return()
      s <- .build_sig_from_inputs()
      sig_rv(s)
      res <- tryCatch(
        drug_score_connectivity(s, lib_rv()),
        error = function(e) {
          shiny::showNotification(conditionMessage(e), type = "error", duration = 5)
          NULL
        }
      )
      if (!is.null(res)) conn_rv(res)
    })

    shiny::observeEvent(input$btn_run_tf, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Drug TF"))) return()
      s <- .build_sig_from_inputs()
      sig_rv(s)
      tf_res <- tryCatch(
        drug_propagate_tf_perturbation(s, tf_name = input$tf_select, delta = input$tf_delta %||% -2.0),
        error = function(e) {
          shiny::showNotification(conditionMessage(e), type = "error", duration = 5)
          NULL
        }
      )
      if (!is.null(tf_res)) {
        tf_rv(tf_res)
        if (nrow(tf_res$tf_activities) > 0L) {
          shiny::updateSelectInput(session, "tf_select", choices = tf_res$tf_activities$source, selected = tf_res$selected_tf)
        }
      }
    })

    output$kpi_n_scored <- shiny::renderText({
      df <- conn_rv()
      as.character(if (is.data.frame(df)) nrow(df) else 0L)
    })

    output$kpi_top_rev <- shiny::renderText({
      df <- conn_rv()
      if (!is.data.frame(df) || nrow(df) == 0L) return("\u2014")
      as.character(df$drug_name[1L])
    })

    output$kpi_best_score <- shiny::renderText({
      df <- conn_rv()
      if (!is.data.frame(df) || nrow(df) == 0L) return("\u2014")
      sprintf("%.3f", df$connectivity_score[1L])
    })

    output$conn_plot <- shiny::renderPlot({
      plot_drug_connectivity(conn_rv(), top_n = 15L, tr = .tr)
    })

    output$conn_barcode_plot <- shiny::renderPlot({
      df <- conn_rv()
      req(is.data.frame(df), nrow(df) > 0L)
      validate(need(exists("ts_plot_drug_reversal_barcode", mode = "function"),
                    "Engine ts_plot_drug_reversal_barcode() unavailable."))
      sel_row <- input$conn_dt_rows_selected
      idx <- if (length(sel_row) >= 1L && sel_row[1L] >= 1L && sel_row[1L] <= nrow(df)) sel_row[1L] else 1L
      drug_nm <- as.character(df$drug_name[idx])
      ts_plot_drug_reversal_barcode(sig_rv(), lib_rv(), drug_name = drug_nm)
    })

    output$tf_lollipop_plot <- shiny::renderPlot({
      tr_res <- tf_rv()
      req(tr_res)
      validate(need(exists("ts_plot_tf_lollipop", mode = "function"),
                    "Engine ts_plot_tf_lollipop() unavailable."))
      ts_plot_tf_lollipop(
        tf_activities = tr_res$tf_activities,
        tf_targets = tr_res$predicted_targets,
        selected_tf = tr_res$selected_tf
      )
    })

    output$conn_dt <- DT::renderDT({
      df <- conn_rv()
      ts_datatable(df, page_length = 10L, filename_base = "drug_connectivity",
                   extra_options = list(scrollX = TRUE))
    })

    output$dl_template_parquet <- shiny::downloadHandler(
      filename = function() "biomentat_byo_perturbation_template.parquet",
      content = function(file) {
        drug_write_demo_parquet(file)
      }
    )

    output$dl_conn_csv <- shiny::downloadHandler(
      filename = function() "biomentat_drug_connectivity.csv",
      content = function(file) {
        utils::write.csv(conn_rv(), file, row.names = FALSE)
      }
    )

    output$tf_source_label <- shiny::renderText({
      tr_res <- tf_rv()
      sprintf("%s: %s", .tr("Source r\u00e9gulon"), tr_res$regulon_source %||% "")
    })

    output$tf_activities_dt <- DT::renderDT({
      ts_datatable(tf_rv()$tf_activities, page_length = 8L, filename_base = "drug_tf_activities",
                   extra_options = list(scrollX = TRUE))
    })

    output$tf_targets_dt <- DT::renderDT({
      ts_datatable(tf_rv()$predicted_targets, page_length = 10L, filename_base = "drug_tf_targets",
                   extra_options = list(scrollX = TRUE))
    })

    invisible(list(sig_rv = sig_rv, conn_rv = conn_rv, tf_rv = tf_rv))
  })
}

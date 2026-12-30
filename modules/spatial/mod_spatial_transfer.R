# =============================================================================
# mod_spatial_transfer.R — F-04 SpacePhenotyper & spaTransfer NMF
# =============================================================================

mod_spatial_transfer_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
    p(class = "small text-muted mb-2",
      i18n$t("Transférez des signatures Bulk (DE/Cox) ou des facteurs latents NMF (Single-Cell/Bulk) sur les spots spatiaux.")),
    radioButtons(
      ns("transfer_mode"),
      i18n$t("Mode de transfert"),
      choices = c(
        "SpacePhenotyper (Bulk -> Spatial)" = "phenotype",
        "spaTransfer (NMF Latent Factors)" = "nmf",
        "RankMap (SC -> Spatial)" = "rankmap"
      ),
      selected = "phenotype"
    ),
    conditionalPanel(
      condition = "input.transfer_mode == 'phenotype'",
      ns = ns,
      selectInput(
        ns("pheno_source"),
        i18n$t("Source de la signature"),
        choices = c(
          "Bulk DE (contraste actif)" = "bulk_de",
          "Bulk Survie Cox" = "bulk_cox",
          "Study Cart (Panier)" = "study_cart",
          "Signature personnalisée" = "custom"
        ),
        selected = "bulk_de"
      ),
      selectInput(
        ns("pheno_method"),
        i18n$t("Méthode de score"),
        choices = c(
          "Weighted Z-Score" = "weighted_z",
          "Ridge Correlation" = "ridge_corr"
        ),
        selected = "weighted_z"
      ),
      sliderInput(
        ns("pheno_top_n"),
        i18n$t("Nombre max de gènes"),
        min = 10, max = 200, value = 100, step = 10
      ),
      conditionalPanel(
        condition = "input.pheno_source == 'custom'",
        ns = ns,
        textAreaInput(
          ns("pheno_custom_sig"),
          i18n$t("Gènes : poids (ex. TP53:1.8, MYC:-1.2)"),
          rows = 3,
          placeholder = "GENE1:1.5, GENE2:-1.2, GENE3:0.9"
        )
      ),
      actionButton(
        ns("btn_run_pheno"),
        i18n$t("Transférer le phénotype"),
        icon = icon("arrow-right-arrow-left"),
        class = "btn-primary w-100 mt-2"
      )
    ),
    conditionalPanel(
      condition = "input.transfer_mode == 'nmf'",
      ns = ns,
      selectInput(
        ns("nmf_source"),
        i18n$t("Matrice de référence"),
        choices = c(
          "Single-Cell actif" = "sc_obj",
          "Bulk RNA (VST)" = "bulk_vst",
          "Spatial (auto-NMF)" = "spatial_self"
        ),
        selected = "sc_obj"
      ),
      numericInput(ns("nmf_k"), i18n$t("Facteurs NMF (k)"), value = 6, min = 2, max = 15, step = 1),
      numericInput(ns("nmf_max_features"), i18n$t("Gènes variables max"), value = 500, min = 100, max = 2000, step = 100),
      actionButton(
        ns("btn_run_nmf"),
        i18n$t("Projeter les facteurs NMF"),
        icon = icon("cubes"),
        class = "btn-primary w-100 mt-2"
      )
    ),
    conditionalPanel(
      condition = "input.transfer_mode == 'rankmap'",
      ns = ns,
      uiOutput(ns("rankmap_label_col_ui")),
      numericInput(ns("rankmap_max_features"), i18n$t("Gènes marqueurs max (RankMap)"),
                   value = 500, min = 50, max = 2000, step = 50),
      numericInput(ns("rankmap_min_margin"), i18n$t("Marge minimale de confiance"),
                   value = 0.03, min = 0, max = 0.5, step = 0.01),
      actionButton(
        ns("btn_run_rankmap"),
        i18n$t("Annoter par RankMap"),
        icon = icon("tags"),
        class = "btn-primary w-100 mt-2"
      )
    )
  )
}

mod_spatial_transfer_ui <- function(id) {
  ns <- NS(id)
  navset_card_underline(
    id = ns("transfer_out_tabs"),
    nav_panel(
      i18n$t("SpacePhenotyper (Bulk -> Spatial)"),
      value = "pheno_tab",
      uiOutput(ns("pheno_summary_badges")),
      layout_columns(
        col_widths = c(7, 5),
        card(
          full_screen = TRUE,
          fill = FALSE,
          card_header(i18n$t("Carte spatiale du score phénotypique")),
          card_body(fillable = FALSE, plotOutput(ns("plot_pheno_map"), height = "440px"))
        ),
        card(
          full_screen = TRUE,
          fill = FALSE,
          card_header(i18n$t("Distribution par niche / risque")),
          card_body(fillable = FALSE, plotOutput(ns("plot_pheno_niche"), height = "440px"))
        )
      ),
      div(
        class = "d-flex justify-content-between align-items-center mt-2 mb-2",
        tags$span(class = "small fw-semibold text-muted", i18n$t("Contribution des gènes de la signature")),
        actionButton(ns("btn_pin_pheno_genes"), i18n$t("Épingler Top 10 au Panier"),
                     icon = icon("thumbtack"), class = "btn-sm btn-outline-primary")
      ),
      DT::DTOutput(ns("tbl_pheno_genes"))
    ),
    nav_panel(
      i18n$t("spaTransfer (NMF Latent Factors)"),
      value = "nmf_tab",
      uiOutput(ns("nmf_summary_badges")),
      div(class = "mb-2", uiOutput(ns("nmf_factor_selector"))),
      card(
        full_screen = TRUE,
        fill = FALSE,
        card_header(i18n$t("Projection spatiale des facteurs NMF")),
        card_body(fillable = FALSE, plotOutput(ns("plot_nmf_map"), height = "460px"))
      ),
      div(
        class = "d-flex justify-content-between align-items-center mt-2 mb-2",
        tags$span(class = "small fw-semibold text-muted", i18n$t("Résumé des facteurs NMF")),
        actionButton(ns("btn_pin_nmf_genes"), i18n$t("Épingler Top gènes NMF"),
                     icon = icon("thumbtack"), class = "btn-sm btn-outline-primary")
      ),
      DT::DTOutput(ns("tbl_nmf_factors"))
    ),
    nav_panel(
      i18n$t("RankMap (SC -> Spatial)"),
      value = "rankmap_tab",
      uiOutput(ns("rankmap_summary_badges")),
      div(class = "mb-2",
          selectInput(ns("rankmap_color_by"), i18n$t("Colorer la carte par"),
                      choices = stats::setNames(
                        c("assigned_label", "confidence", "margin"),
                        c(.strip_i18n_html(i18n$t("Type cellulaire")),
                          .strip_i18n_html(i18n$t("Confiance (softmax)")),
                          .strip_i18n_html(i18n$t("Marge (top1 - top2)")))
                      ),
                      selected = "assigned_label")),
      layout_columns(
        col_widths = c(7, 5),
        card(
          full_screen = TRUE,
          fill = FALSE,
          card_header(i18n$t("Carte spatiale RankMap")),
          card_body(fillable = FALSE, plotOutput(ns("plot_rankmap_map"), height = "440px"))
        ),
        card(
          full_screen = TRUE,
          fill = FALSE,
          card_header(i18n$t("Distribution & confiance par type")),
          card_body(fillable = FALSE, plotOutput(ns("plot_rankmap_conf"), height = "440px"))
        )
      ),
      div(
        class = "d-flex justify-content-between align-items-center mt-2 mb-2",
        tags$span(class = "small fw-semibold text-muted", i18n$t("Résumé par type cellulaire (RankMap)")),
        div(
          class = "d-flex gap-2",
          actionButton(ns("btn_pin_rankmap_genes"), i18n$t("Épingler Top marqueurs RankMap"),
                       icon = icon("thumbtack"), class = "btn-sm btn-outline-primary"),
          downloadButton(ns("dl_rankmap_csv"), i18n$t("Export RankMap CSV"),
                         class = "btn-sm btn-info")
        )
      ),
      DT::DTOutput(ns("tbl_rankmap_summary"))
    )
  )
}

mod_spatial_transfer_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    pheno_rv   <- reactiveVal(NULL)
    nmf_rv     <- reactiveVal(NULL)
    rankmap_rv <- reactiveVal(NULL)

    .extract_spatial_mat <- function() {
      sk <- global_data$spatial_obj$sketch %||% global_data$spatial_obj$full
      if (is.null(sk)) return(NULL)
      mat <- tryCatch(SeuratObject::GetAssayData(sk, layer = "data"), error = function(e) NULL)
      if (is.null(mat) || nrow(mat) == 0L) {
        mat <- tryCatch(SeuratObject::GetAssayData(sk, layer = "counts"), error = function(e) NULL)
      }
      mat
    }

    .extract_bulk_weights <- function(source_kind) {
      if (identical(source_kind, "bulk_de")) {
        bsv <- global_data$bulk_shared_rv
        if (is.null(bsv)) return(NULL)
        ac <- bsv$active_contrast
        ct <- if (!is.null(ac) && !is.null(bsv$contrasts[[ac]])) {
          bsv$contrasts[[ac]]
        } else if (length(bsv$contrasts) > 0L) {
          bsv$contrasts[[1L]]
        } else {
          NULL
        }
        if (is.null(ct) || nrow(ct) == 0L) return(NULL)
        genes <- if ("gene" %in% colnames(ct)) as.character(ct$gene) else rownames(ct)
        lfc_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC"), colnames(ct))[1L]
        if (is.na(lfc_col) || is.null(genes)) return(NULL)
        return(data.frame(gene = genes, weight = as.numeric(ct[[lfc_col]]), stringsAsFactors = FALSE))
      }

      if (identical(source_kind, "bulk_cox")) {
        cox <- tryCatch(global_data$bulk_shared_rv$survival_cox, error = function(e) NULL)
        if (is.null(cox) || !is.data.frame(cox) || nrow(cox) == 0L) return(NULL)
        g_col <- intersect(c("gene", "feature", "symbol"), colnames(cox))[1L]
        genes <- if (!is.na(g_col)) as.character(cox[[g_col]]) else rownames(cox)
        if ("coef" %in% colnames(cox)) {
          w <- as.numeric(cox$coef)
        } else if ("HR" %in% colnames(cox)) {
          w <- log(pmax(as.numeric(cox$HR), 1e-6))
        } else {
          return(NULL)
        }
        return(data.frame(gene = genes, weight = w, stringsAsFactors = FALSE))
      }

      if (identical(source_kind, "study_cart")) {
        pad <- global_data$gene_scratchpad
        if (is.null(pad) || length(pad$genes) == 0L) return(NULL)
        bsig <- pad$bulk_signature
        if (!is.null(bsig) && is.data.frame(bsig$weights) && all(c("gene", "weight") %in% colnames(bsig$weights))) {
          return(bsig$weights[, c("gene", "weight"), drop = FALSE])
        }
        return(data.frame(gene = as.character(pad$genes), weight = rep(1, length(pad$genes)), stringsAsFactors = FALSE))
      }

      raw_txt <- trimws(input$pheno_custom_sig %||% "")
      if (!nzchar(raw_txt)) return(NULL)
      tokens <- unlist(strsplit(raw_txt, "[,;\n]+"))
      tokens <- trimws(tokens[nzchar(trimws(tokens))])
      if (!length(tokens)) return(NULL)
      parsed <- lapply(tokens, function(tok) {
        parts <- trimws(unlist(strsplit(tok, "[:=\\s]+")))
        if (!length(parts) || !nzchar(parts[1L])) return(NULL)
        w <- if (length(parts) >= 2L) suppressWarnings(as.numeric(parts[2L])) else 1
        if (!is.finite(w)) w <- 1
        data.frame(gene = parts[1L], weight = w, stringsAsFactors = FALSE)
      })
      df <- do.call(rbind, Filter(Negate(is.null), parsed))
      df
    }

    observeEvent(input$transfer_mode, {
      target <- if (identical(input$transfer_mode, "nmf")) {
        "nmf_tab"
      } else if (identical(input$transfer_mode, "rankmap")) {
        "rankmap_tab"
      } else {
        "pheno_tab"
      }
      try(bslib::nav_select("transfer_out_tabs", selected = target, session = session), silent = TRUE)
    }, ignoreInit = TRUE)

    observeEvent(input$btn_run_pheno, {
      req(global_data$spatial_obj$coords)
      sp_mat <- .extract_spatial_mat()
      req(sp_mat)
      weights_df <- .extract_bulk_weights(input$pheno_source %||% "bulk_de")
      if (is.null(weights_df) || nrow(weights_df) == 0L) {
        showNotification(.tr("Aucune signature disponible pour cette source. Lancez d'abord Bulk DE/Cox ou saisissez une signature personnalisée."),
                         type = "warning", duration = 6)
        return()
      }

      cl_labels <- tryCatch({
        lbl <- shared_rv$cluster_labels
        if (is.null(lbl)) {
          sk <- global_data$spatial_obj$sketch %||% global_data$spatial_obj$full
          if (!is.null(sk) && "seurat_clusters" %in% colnames(sk@meta.data)) {
            stats::setNames(as.character(sk@meta.data$seurat_clusters), rownames(sk@meta.data))
          } else NULL
        } else lbl
      }, error = function(e) NULL)

      res <- tryCatch(
        spatial_transfer_bulk_phenotype(
          expr_mat = sp_mat,
          coords = global_data$spatial_obj$coords,
          weights_df = weights_df,
          method = input$pheno_method %||% "weighted_z",
          top_n = input$pheno_top_n %||% 100L,
          min_overlap = 5L,
          cluster_labels = cl_labels
        ),
        error = function(e) {
          showNotification(conditionMessage(e), type = "error", duration = 7)
          NULL
        }
      )
      if (!is.null(res)) {
        pheno_rv(res)
        try(bslib::nav_select("transfer_out_tabs", selected = "pheno_tab", session = session), silent = TRUE)
        showNotification(
          sprintf("%s (%d %s)", .tr("Transfert SpacePhenotyper terminé"),
                  res$meta$n_overlap, .tr("gènes utilisés")),
          type = "message", duration = 4
        )
      }
    })

    observeEvent(input$btn_run_nmf, {
      req(global_data$spatial_obj$coords)
      sp_mat <- .extract_spatial_mat()
      req(sp_mat)
      src <- input$nmf_source %||% "sc_obj"
      ref_mat <- if (identical(src, "sc_obj")) {
        sc <- global_data$sc_obj
        if (is.null(sc)) NULL else {
          m <- tryCatch(SeuratObject::GetAssayData(sc, layer = "data"), error = function(e) NULL)
          if (is.null(m) || nrow(m) == 0L) tryCatch(SeuratObject::GetAssayData(sc, layer = "counts"), error = function(e) NULL) else m
        }
      } else if (identical(src, "bulk_vst")) {
        tryCatch(global_data$bulk_shared_rv$vst_mat, error = function(e) NULL)
      } else {
        sp_mat
      }

      if (is.null(ref_mat) || nrow(ref_mat) == 0L) {
        showNotification(.tr("Matrice de référence indisponible pour cette source."), type = "warning", duration = 6)
        return()
      }

      res <- tryCatch(
        spatial_transfer_nmf(
          ref_mat = ref_mat,
          spatial_mat = sp_mat,
          coords = global_data$spatial_obj$coords,
          k = input$nmf_k %||% 6L,
          max_features = input$nmf_max_features %||% 500L
        ),
        error = function(e) {
          showNotification(conditionMessage(e), type = "error", duration = 7)
          NULL
        }
      )
      if (!is.null(res)) {
        nmf_rv(res)
        try(bslib::nav_select("transfer_out_tabs", selected = "nmf_tab", session = session), silent = TRUE)
        showNotification(
          sprintf("%s (k=%d, %d %s)", .tr("Projection spaTransfer NMF terminée"),
                  res$meta$k, res$meta$n_shared_genes, .tr("gènes")),
          type = "message", duration = 4
        )
      }
    })

    output$pheno_summary_badges <- renderUI({
      global_data$language
      res <- pheno_rv()
      if (is.null(res)) {
        return(div(class = "alert alert-light small mb-2",
                   .tr("Sélectionnez une source de signature et cliquez sur « Transférer le phénotype ».")))
      }
      div(
        class = "d-flex flex-wrap gap-2 mb-2",
        tags$span(class = "badge text-bg-primary", sprintf("%s: %s", .tr("Méthode"), res$meta$method)),
        tags$span(class = "badge text-bg-success", sprintf("%d %s", res$meta$n_overlap, .tr("gènes utilisés"))),
        if (isTRUE(res$meta$case_matched)) tags$span(class = "badge text-bg-info", .tr("Appariement insensible à la casse")),
        if (is.finite(res$meta$kruskal_p)) {
          tags$span(class = "badge text-bg-secondary",
                    sprintf("Kruskal p = %s", formatC(res$meta$kruskal_p, format = "e", digits = 2)))
        }
      )
    })

    output$plot_pheno_map <- renderPlot({
      res <- pheno_rv()
      req(res)
      plot_spatial_phenotype_map(
        res$spot_scores,
        title = .tr("SpacePhenotyper — Score phénotypique spatial"),
        palette = global_data$plot_palette,
        theme_choice = global_data$plot_theme %||% TS_THEME_DEFAULT,
        base_size = global_data$plot_font_size %||% TS_BASE_SIZE_DEFAULT
      )
    })

    output$plot_pheno_niche <- renderPlot({
      res <- pheno_rv()
      req(res)
      plot_spatial_niche_risk_boxplot(
        res$spot_scores,
        kruskal_p = res$meta$kruskal_p,
        title = .tr("Distribution par niche / risque"),
        palette = global_data$plot_palette,
        theme_choice = global_data$plot_theme %||% TS_THEME_DEFAULT,
        base_size = global_data$plot_font_size %||% TS_BASE_SIZE_DEFAULT
      )
    })

    output$tbl_pheno_genes <- DT::renderDT({
      res <- pheno_rv()
      req(res)
      ts_datatable(
        res$gene_contributions,
        page_length = 10L,
        rownames = FALSE,
        scroll_x = TRUE,
        filter = "none"
      )
    })

    observeEvent(input$btn_pin_pheno_genes, {
      res <- pheno_rv()
      req(res, nrow(res$gene_contributions) > 0L)
      top_g <- utils::head(res$gene_contributions$gene, 10L)
      global_data$gene_scratchpad <- ts_scratchpad_add(
        global_data$gene_scratchpad,
        top_g,
        source = "spatial_phenotyper",
        label = paste0("SpacePhenotyper (", res$meta$method, ")")
      )
      showNotification(
        sprintf("%s %d %s -> %s (%d)", "\U0001f4cc", length(top_g), .tr("gènes"), .tr("Panier"),
                length(global_data$gene_scratchpad$genes)),
        type = "message", duration = 4
      )
    })

    output$nmf_summary_badges <- renderUI({
      global_data$language
      res <- nmf_rv()
      if (is.null(res)) {
        return(div(class = "alert alert-light small mb-2",
                   .tr("Choisissez une matrice de référence et cliquez sur « Projeter les facteurs NMF ».")))
      }
      div(
        class = "d-flex flex-wrap gap-2 mb-2",
        tags$span(class = "badge text-bg-primary", sprintf("k = %d", res$meta$k)),
        tags$span(class = "badge text-bg-success", sprintf("%d %s", res$meta$n_shared_genes, .tr("gènes partagés"))),
        if (isTRUE(res$meta$case_matched)) tags$span(class = "badge text-bg-info", .tr("Appariement insensible à la casse")),
        tags$span(class = "badge text-bg-secondary", "RcppML")
      )
    })

    output$nmf_factor_selector <- renderUI({
      global_data$language
      res <- nmf_rv()
      req(res)
      f_cols <- c("dominant_factor", colnames(res$W))
      selectInput(
        ns("nmf_display_factor"),
        .tr("Facteur affiché"),
        choices = f_cols,
        selected = "dominant_factor"
      )
    })

    output$plot_nmf_map <- renderPlot({
      res <- nmf_rv()
      req(res)
      plot_spatial_nmf_map(
        res$factor_scores,
        factor_col = input$nmf_display_factor %||% "dominant_factor",
        title = .tr("spaTransfer NMF — Carte spatiale des facteurs"),
        palette = global_data$plot_palette,
        theme_choice = global_data$plot_theme %||% TS_THEME_DEFAULT,
        base_size = global_data$plot_font_size %||% TS_BASE_SIZE_DEFAULT
      )
    })

    output$tbl_nmf_factors <- DT::renderDT({
      res <- nmf_rv()
      req(res)
      ts_datatable(
        res$factor_summary,
        page_length = 10L,
        rownames = FALSE,
        scroll_x = TRUE,
        filter = "none"
      )
    })

    observeEvent(input$btn_pin_nmf_genes, {
      res <- nmf_rv()
      req(res, nrow(res$factor_summary) > 0L)
      top_g <- unique(unlist(strsplit(res$factor_summary$top_genes, ",\\s*")))
      top_g <- utils::head(top_g[nzchar(top_g)], 15L)
      req(length(top_g) > 0L)
      global_data$gene_scratchpad <- ts_scratchpad_add(
        global_data$gene_scratchpad,
        top_g,
        source = "spatial_nmf",
        label = paste0("spaTransfer (k=", res$meta$k, ")")
      )
      showNotification(
        sprintf("%s %d %s -> %s (%d)", "\U0001f4cc", length(top_g), .tr("gènes"), .tr("Panier"),
                length(global_data$gene_scratchpad$genes)),
        type = "message", duration = 4
      )
    })

    # ── H-20: RankMap SC -> Spatial Annotation ──────────────────────────────
    output$rankmap_label_col_ui <- renderUI({
      global_data$language
      sc <- global_data$sc_obj
      if (is.null(sc)) {
        return(div(class = "small text-muted",
                   .tr("Chargez d'abord un objet Single-Cell pour utiliser RankMap.")))
      }
      meta <- sc@meta.data
      is_cat <- vapply(meta, function(col) {
        if (is.numeric(col)) return(FALSE)
        n_u <- length(unique(stats::na.omit(as.character(col))))
        n_u >= 2L && n_u <= 100L
      }, logical(1L))
      cols <- names(meta)[is_cat]
      if (!length(cols)) {
        return(div(class = "small text-muted",
                   .tr("Aucune colonne de type cellulaire (2–100 niveaux) dans l'objet SC.")))
      }
      pref <- c("SingleR_label", "singler_label", "cell_type", "celltype", "seurat_clusters", "cluster")
      hit <- intersect(pref, cols)
      sel <- if (length(hit)) hit[1L] else cols[1L]
      selectInput(ns("rankmap_label_col"), .tr("Colonne d'annotation SC (référence)"),
                  choices = stats::setNames(cols, cols), selected = sel)
    })
    outputOptions(output, "rankmap_label_col_ui", suspendWhenHidden = FALSE)

    observeEvent(input$btn_run_rankmap, {
      sc <- global_data$sc_obj
      if (is.null(sc)) {
        showNotification(.tr("Chargez d'abord un objet Single-Cell pour utiliser RankMap."),
                         type = "warning", duration = 6)
        return()
      }
      req(global_data$spatial_obj$coords)
      sp_mat <- .extract_spatial_mat()
      req(sp_mat)
      lbl_col <- input$rankmap_label_col
      if (is.null(lbl_col) || !lbl_col %in% colnames(sc@meta.data)) {
        showNotification(.tr("Sélectionnez une colonne d'annotation SC valide."),
                         type = "warning", duration = 6)
        return()
      }
      ref_mat <- tryCatch(SeuratObject::GetAssayData(sc, layer = "data"), error = function(e) NULL)
      if (is.null(ref_mat) || nrow(ref_mat) == 0L) {
        ref_mat <- tryCatch(SeuratObject::GetAssayData(sc, layer = "counts"), error = function(e) NULL)
      }
      req(ref_mat)
      withProgress(message = .tr("Annotation RankMap SC -> Spatial..."), value = 0.25, {
        res <- tryCatch(
          spatial_rankmap_annotate(
            ref_mat = ref_mat,
            ref_labels = sc@meta.data[[lbl_col]],
            query_mat = sp_mat,
            coords = global_data$spatial_obj$coords,
            max_features = input$rankmap_max_features %||% 500L,
            min_margin = input$rankmap_min_margin %||% 0.03
          ),
          error = function(e) {
            showNotification(paste(.tr("Erreur RankMap :"), conditionMessage(e)),
                             type = "error", duration = 8)
            NULL
          }
        )
        incProgress(0.75)
        if (!is.null(res)) {
          rankmap_rv(res)
          if (exists("state_set", mode = "function")) {
            state_set(shared_rv, "rankmap_result", res)
          } else {
            shared_rv$rankmap_result <- res
          }
          try(bslib::nav_select("transfer_out_tabs", selected = "rankmap_tab", session = session), silent = TRUE)
          showNotification(
            sprintf("%s : %d spots · %d types · %.1f%% ambigus",
                    res$meta$engine, res$meta$n_spots, res$meta$n_types, res$meta$pct_ambiguous),
            type = "message", duration = 5
          )
        }
      })
    })

    output$rankmap_summary_badges <- renderUI({
      global_data$language
      res <- rankmap_rv()
      if (is.null(res)) {
        return(div(class = "alert alert-light small mb-2",
                   .tr("Sélectionnez une colonne d'annotation SC et cliquez sur « Annoter par RankMap ».")))
      }
      div(
        class = "d-flex flex-wrap gap-2 mb-2",
        tags$span(class = "badge text-bg-primary", sprintf("%d spots", res$meta$n_spots)),
        tags$span(class = "badge text-bg-success", sprintf("%d types", res$meta$n_types)),
        tags$span(class = "badge text-bg-info", sprintf("%d %s", res$meta$n_shared_genes, .tr("gènes partagés"))),
        tags$span(class = "badge text-bg-warning", sprintf("%.1f%% %s", res$meta$pct_ambiguous, .tr("ambigus"))),
        tags$span(class = "badge text-bg-secondary", res$meta$engine)
      )
    })

    output$plot_rankmap_map <- renderPlot({
      res <- rankmap_rv()
      req(res)
      plot_spatial_rankmap_map(
        res$spot_predictions,
        color_by = input$rankmap_color_by %||% "assigned_label",
        title = .tr("RankMap — Annotation spatiale (SC -> Spatial)"),
        palette = global_data$plot_palette,
        theme_choice = global_data$plot_theme %||% TS_THEME_DEFAULT,
        base_size = global_data$plot_font_size %||% TS_BASE_SIZE_DEFAULT
      )
    })

    output$plot_rankmap_conf <- renderPlot({
      res <- rankmap_rv()
      req(res)
      plot_spatial_rankmap_confidence(
        res$type_summary,
        title = .tr("RankMap — Distribution & confiance par type cellulaire"),
        theme_choice = global_data$plot_theme %||% TS_THEME_DEFAULT,
        base_size = global_data$plot_font_size %||% TS_BASE_SIZE_DEFAULT
      )
    })

    output$tbl_rankmap_summary <- DT::renderDT({
      res <- rankmap_rv()
      req(res, nrow(res$type_summary) > 0L)
      df <- res$type_summary
      num_cols <- intersect(c("pct_spots", "mean_score", "mean_margin", "mean_confidence"), colnames(df))
      dt <- ts_datatable(df, page_length = 10L, rownames = FALSE, scroll_x = TRUE, filter = "none")
      if (length(num_cols)) {
        dt <- DT::formatSignif(dt, columns = num_cols, digits = 3)
      }
      dt
    })

    observeEvent(input$btn_pin_rankmap_genes, {
      res <- rankmap_rv()
      req(res, nrow(res$type_summary) > 0L)
      top_g <- unique(unlist(strsplit(res$type_summary$top_markers, ",\\s*")))
      top_g <- utils::head(top_g[nzchar(top_g)], 15L)
      req(length(top_g) > 0L)
      global_data$gene_scratchpad <- ts_scratchpad_add(
        global_data$gene_scratchpad,
        top_g,
        source = "spatial_rankmap",
        label = sprintf("RankMap (%d types)", res$meta$n_types)
      )
      showNotification(
        sprintf("%s %d %s -> %s (%d)", "\U0001f4cc", length(top_g), .tr("gènes"), .tr("Panier"),
                length(global_data$gene_scratchpad$genes)),
        type = "message", duration = 4
      )
    })

    output$dl_rankmap_csv <- downloadHandler(
      filename = function() paste0("spatial_rankmap_", Sys.Date(), ".csv"),
      content = function(file) {
        res <- rankmap_rv()
        req(res, is.data.frame(res$spot_predictions))
        utils::write.csv(res$spot_predictions, file, row.names = FALSE)
      }
    )
  })
}

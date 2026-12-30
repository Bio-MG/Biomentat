# =============================================================================
# mod_bulk_multi.R — MD-2 : comparaison multi-jeux bulk (côte à côte +
# recouvrement DEGs + concordance de direction) — UI + orchestration.
# =============================================================================
# Logique pure : tools/pkg_skeleton/R/bulk_multi_compare.R (contrat gelé
# BULK_MULTI_CONTRACT.md §10). Ce module ne fait que LIRE
# global_data$bulk_datasets : aucune écriture sur le jeu actif ni sur le
# conteneur. Résultat écrit en plat dans
# global_data$bulk_multi_comparison (pattern spatial_multi_integration).
#
# Réutilisation stricte (garde §10.2.4) : build_contrast_gene_sets(),
# build_contrast_intersection_dt(), plot_upset_contrasts(),
# plot_volcano_bulk(), ts_datatable() — jamais ré-implémentés ici.
# =============================================================================

mod_bulk_multi_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-light", style = "font-size:0.8rem;",
        bsicons::bs_icon("info-circle"),
        " ", i18n$t("Comparez des jeux enregistrés (import nommé ou bouton « Enregistrer l'état courant ») partageant un même nom de contraste. Les seuils choisis s'appliquent à TOUS les jeux comparés.")),
    selectInput(ns("datasets"), i18n$t("Datasets à comparer (>= 2)"),
                choices = NULL, multiple = TRUE),
    # BULK-3 / P1-23 (fix 2026-11-06) : le registre se peuple via un SAVE
    # EXPLICITE (H35) — sans hint, le sélecteur vide + le no-op du run
    # ressemblaient à un module mort. Guide visible tant que < 2 jeux.
    uiOutput(ns("datasets_hint")),
    uiOutput(ns("contrast_ui")),
    numericInput(ns("lfc_thresh"), i18n$t("Seuil |Log2FC|"), 1,
                 min = 0, step = 0.25),
    numericInput(ns("padj_thresh"), i18n$t("Seuil p-adj"), 0.05,
                 min = 1e-04, max = 1, step = 0.01),
    selectInput(ns("meta_method"), i18n$t("Méthode méta-analyse"),
                choices = stats::setNames(
                  c("stouffer", "fisher", "maxP", "minP"),
                  c("Stouffer (Z-score)", "Fisher (chi2)", "maxP (Wilkinson)", "minP (Tippett)")
                ),
                selected = "stouffer"),
    actionButton(ns("run"), i18n$t("Lancer la comparaison"),
                 icon = icon("layer-group"), class = "btn-primary w-100 mb-2"),
    verbatimTextOutput(ns("status"), placeholder = TRUE)
  )
}

mod_bulk_multi_output_ui <- function(id) {
  ns <- NS(id)
  navset_card_underline(
    id = ns("multi_tabs"), title = i18n$t("Résultats de la comparaison"),
    nav_panel(i18n$t("Volcanos côte à côte"), value = "tab_volcanos",
              plotOutput(ns("volcano_grid"), height = "640px")),
    nav_panel(i18n$t("Recouvrement des DEGs"), value = "tab_overlap",
              plotOutput(ns("upset"), height = "480px"),
              h6(i18n$t("Gènes par intersection"), style = "font-weight:bold; margin-top:12px;"),
              DTOutput(ns("intersection_table"))),
    nav_panel(i18n$t("Concordance de direction"), value = "tab_concordance",
              div(class = "alert alert-light", style = "font-size:0.8rem;",
                  i18n$t("Jaccard = recouvrement des ensembles Up (resp. Down) entre deux jeux. « % même direction » = proportion des gènes significatifs communs qui varient dans le même sens.")),
              plotOutput(ns("rrho2_plot"), height = "420px"),
              DTOutput(ns("concordance_table"))),
    nav_panel(i18n$t("Détail des datasets"), value = "tab_detail",
              DTOutput(ns("per_dataset_table"))),
    nav_panel(i18n$t("Méta-analyse"), value = "tab_meta",
              div(class = "alert alert-light", style = "font-size:0.8rem;",
                  i18n$t("Combinaison horizontale inter-études sans fusion des matrices brutes (Stouffer / Fisher / maxP / minP).")),
              verbatimTextOutput(ns("meta_summary"), placeholder = TRUE),
              fluidRow(
                column(4, selectInput(ns("meta_plot_gene"),
                                      i18n$t("Gène (Forest / Funnel)"),
                                      choices = NULL))
              ),
              fluidRow(
                column(6, plotOutput(ns("meta_forest_plot"), height = "320px")),
                column(6, plotOutput(ns("meta_funnel_plot"), height = "320px"))
              ),
              DTOutput(ns("meta_table"))),
    nav_panel(i18n$t("Intégration multi-blocs"), value = "tab_multiblock",
              div(class = "alert alert-light", style = "font-size:0.8rem;",
                  i18n$t("Intégration verticale multi-blocs sur les datasets sélectionnés : NEMO (non-supervisé, tolère les blocs partiels) ou DIABLO (supervisé sur échantillons communs).")),
              fluidRow(
                column(6, radioButtons(
                  ns("multiblock_mode"), i18n$t("Méthode multi-blocs"),
                  choices = stats::setNames(
                    c("nemo", "diablo"),
                    c(.tr_plain("NEMO (non-supervisé, blocs partiels)"),
                      .tr_plain("DIABLO (supervisé, échantillons communs)"))
                  ),
                  selected = "nemo", inline = TRUE)),
                column(4, selectInput(ns("multiblock_y_col"),
                                      i18n$t("Variable cible (DIABLO)"),
                                      choices = NULL)),
                column(2, div(style = "margin-top:24px;",
                              actionButton(ns("run_multiblock"), i18n$t("Intégrer"),
                                           icon = icon("diagram-project"),
                                           class = "btn-secondary w-100")))
              ),
              verbatimTextOutput(ns("multiblock_summary"), placeholder = TRUE),
              plotOutput(ns("multiblock_diag_plot"), height = "380px"),
              DTOutput(ns("multiblock_table"))),
    nav_panel(i18n$t("Protéomique subcellulaire"), value = "tab_subcellular",
              div(class = "alert alert-light", style = "font-size:0.8rem;",
                  i18n$t("Assignation d'organites par similarité cosinus sur profils de fractionnement (protéomique subcellulaire).")),
              fluidRow(
                column(6, fileInput(ns("subcell_markers_file"),
                                    i18n$t("Marqueurs d'organites (CSV/TSV : protein, organelle)"),
                                    accept = c(".csv", ".tsv", ".txt"))),
                column(3, numericInput(ns("subcell_min_score"),
                                       i18n$t("Score cosinus min."),
                                       value = 0.5, min = 0, max = 1, step = 0.05)),
                column(3, div(style = "margin-top:24px;",
                              actionButton(ns("run_subcell"), i18n$t("Assigner les organites"),
                                           icon = icon("microscope"),
                                           class = "btn-secondary w-100")))
              ),
              verbatimTextOutput(ns("subcell_summary"), placeholder = TRUE),
              plotOutput(ns("subcell_pca_plot"), height = "380px"),
              DTOutput(ns("subcell_table")))
  )
}

mod_bulk_multi_ui <- function(id) {
  layout_sidebar(
    sidebar = sidebar(
      title = i18n$t("Comparaison multi-jeux"), width = 360,
      mod_bulk_multi_controls_ui(id)
    ),
    mod_bulk_multi_output_ui(id)
  )
}

mod_bulk_multi_server <- function(id, global_data) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    last_result <- reactiveVal(NULL)

    # ── Eligible datasets: entries with a captured, non-empty pipeline ──
    eligible <- reactive({
      ds <- global_data$bulk_datasets
      keep <- names(ds)[vapply(ds, function(e) {
        length(bulk_multi_entry_contrasts(e)) > 0L
      }, logical(1))]
      sort(keep)
    })

    observeEvent(eligible(), {
      prev <- intersect(input$datasets %||% character(0), eligible())
      updateSelectInput(session, "datasets", choices = eligible(),
                        selected = prev)
    })

    # BULK-3 / P1-23 (fix 2026-11-06) : empty-state GUIDANT sous le sélecteur —
    # nomme l'action qui peuple la liste (« Enregistrer l'état courant »,
    # panneau « Multi-jeux — Datasets enregistrés ») tant que < 2 jeux
    # éligibles (jeux SAUVÉS avec un pipeline DE capturé).
    output$datasets_hint <- renderUI({
      global_data$language
      n <- length(eligible())
      if (n >= 2L) return(NULL)
      div(class = "alert alert-warning", style = "font-size:0.8rem;padding:6px 10px;",
          icon("triangle-exclamation"), " ",
          if (n == 0) .tr("Aucun jeu éligible : la liste se peuple avec le bouton « Enregistrer l'état courant » du panneau « Multi-jeux — Datasets enregistrés » (la sidebar Étape 2) — sauvegardez au moins deux jeux partageant un même nom de contraste.")
          else .tr("Un seul jeu éligible : sauvegardez un second état (« Enregistrer l'état courant », panneau « Multi-jeux — Datasets enregistrés ») pour lancer une comparaison."))
    })

    # Default thresholds from the FIRST selected dataset's stored pipeline
    # (predictable: re-applied on every selection change, adjustable after).
    observeEvent(input$datasets, {
      ds <- global_data$bulk_datasets
      sel <- intersect(input$datasets %||% character(0), names(ds))
      if (length(sel) == 0L) {
        updateSelectInput(session, "multiblock_y_col", choices = character(0))
        return()
      }
      first <- sel[1L]
      meta <- ds[[first]]$obj$metadata
      cols <- if (is.data.frame(meta)) colnames(meta) else character(0)
      pipe <- ds[[first]]$pipeline
      pref <- if (!is.null(pipe)) pipe$active_condition_col else NULL
      sel_col <- if (!is.null(pref) && pref %in% cols) pref else if (length(cols) > 0L) cols[1L] else character(0)
      updateSelectInput(session, "multiblock_y_col", choices = cols, selected = sel_col)
      if (is.null(pipe)) return()
      if (is.numeric(pipe$lfc_thresh) && length(pipe$lfc_thresh) == 1L) {
        updateNumericInput(session, "lfc_thresh", value = pipe$lfc_thresh)
      }
      if (is.numeric(pipe$padj_thresh) && length(pipe$padj_thresh) == 1L &&
          pipe$padj_thresh > 0 && pipe$padj_thresh <= 1) {
        updateNumericInput(session, "padj_thresh", value = pipe$padj_thresh)
      }
    })

    # ── Common contrasts across selected datasets ────────────────────────
    common <- reactive({
      req(length(input$datasets) >= 1L)
      bulk_multi_common_contrasts(
        global_data$bulk_datasets[input$datasets])
    })

    output$contrast_ui <- renderUI({
      global_data$language  # i18n
      if (length(input$datasets) < 2L) {
        return(tags$div(class = "alert alert-warning", style = "font-size:0.8rem;",
                        .tr("Sélectionnez au moins 2 datasets traités (via « Multi-jeux — Datasets enregistrés » ou l'import nommé).")))
      }
      cm <- common()
      if (length(cm) == 0L) {
        return(tags$div(class = "alert alert-warning", style = "font-size:0.8rem;",
                        .tr("Aucun nom de contraste commun aux datasets sélectionnés.")))
      }
      selectInput(ns("contrast"), .tr("Contraste commun"), choices = cm)
    })

    # ── Run (synchronous — bulk V1.0 convention; light computation) ─────
    observeEvent(input$run, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bulk Multi Run"))) return()
      global_data$language  # i18n
      # BULK-3 / P1-23 (fix 2026-11-06) : le req() nu était le no-op
      # silencieux mesuré (0 notification, 0 erreur) — refus explicite.
      if (length(input$datasets %||% character(0)) < 2L) {
        showNotification(.tr("❌ Sélectionnez au moins 2 datasets à comparer — la liste se peuple via « Enregistrer l'état courant » (panneau « Multi-jeux — Datasets enregistrés »)."), type = "error", duration = 12)
        return()
      }
      if (is.null(input$contrast) || !nzchar(input$contrast %||% "")) {
        showNotification(.tr("❌ Sélectionnez d'abord un contraste commun aux jeux comparés (menu « Contraste »)."), type = "error", duration = 12)
        return()
      }
      ds <- global_data$bulk_datasets
      entries <- ds[input$datasets]
      entries <- entries[!vapply(entries, is.null, logical(1))]
      res <- tryCatch(
        bulk_multi_run_comparison(entries, input$contrast,
                                  input$lfc_thresh, input$padj_thresh),
        bulk_multi_error = function(e) e)
      if (inherits(res, "bulk_multi_error")) {
        showNotification(sprintf(.tr("Comparaison impossible : %s"),
                                 res$message),
                         type = "error", duration = 8)
        return()
      }
      global_data$bulk_multi_comparison <- res
      if (exists("ts_extract_bulk_signature", mode = "function")) {
        sig <- tryCatch(
          ts_extract_bulk_signature(list(genes = res$shared_genes %||% res$union_genes %||% character(0)),
                                    source_label = paste0("BulkMulti_", res$contrast %||% "DE")),
          error = function(e) NULL
        )
        if (!is.null(sig) && length(sig$genes) > 0L) {
          global_data$cross_omics_signature <- sig
        }
      }
      last_result(res)
      showNotification(
        sprintf(.tr("✓ Comparaison calculée (contraste « %s », %d datasets)."),
                res$contrast, length(res$datasets)),
        type = "message", duration = 5)
    })

    # ── Volcano grid: re-reads contrasts from bulk_datasets at render time
    # (no duplication in the stored result — contrat §10.2.5). If a dataset
    # was deleted since the run, fail softly with a message.
    output$volcano_grid <- renderPlot({
      global_data$language  # i18n
      res <- req(last_result())
      ds <- global_data$bulk_datasets
      missing <- setdiff(res$datasets, names(ds))
      validate(need(length(missing) == 0L,
                    .tr("Un dataset comparé a été supprimé depuis le calcul — relancez la comparaison.")))
      plots <- lapply(res$datasets, function(nm) {
        df <- ds[[nm]]$pipeline$contrasts[[res$contrast]]
        bulk_multi_volcano_panel(df, nm, res$lfc_thresh, res$padj_thresh,
                                 res$volcano_scales, tr = .tr)
      })
      patchwork::wrap_plots(plots, ncol = min(length(plots), 2L))
    }, height = function() {
      res <- last_result()
      if (is.null(res)) return(400)
      380 * ceiling(length(res$datasets) /
                      max(min(length(res$datasets), 2L), 1L))
    })

    output$upset <- renderPlot({
      global_data$language  # i18n
      res <- req(last_result())
      sets <- Filter(function(s) length(s) > 0L, res$deg_sets)
      validate(need(length(sets) >= 2L,
                    .tr("Moins de 2 datasets avec des gènes significatifs — pas d'UpSet.")))
      tryCatch(plot_upset_contrasts(sets),
               error = function(e) {
                 validate(need(FALSE, conditionMessage(e)))
               })
    })

    output$intersection_table <- renderDT({
      global_data$language  # i18n
      res <- req(last_result())
      validate(need(nrow(res$intersection_dt) > 0,
                    .tr("Aucun gène dans les intersections avec ces seuils.")))
      ts_datatable(res$intersection_dt, page_length = 15L,
                   filename_base = "bulk_multi_intersections")
    })

    output$concordance_table <- renderDT({
      global_data$language  # i18n
      res <- req(last_result())
      ts_datatable(res$concordance, page_length = 15L,
                   filename_base = "bulk_multi_concordance")
    })

    output$per_dataset_table <- renderDT({
      global_data$language  # i18n
      res <- req(last_result())
      ts_datatable(res$per_dataset, page_length = 15L,
                   filename_base = "bulk_multi_per_dataset")
    })

    # ── BK-07 Horizontal Multi-Study DE Meta-Analysis ────────────────────
    meta_result <- reactive({
      res <- req(last_result())
      ds <- global_data$bulk_datasets
      missing <- setdiff(res$datasets, names(ds))
      validate(need(length(missing) == 0L,
                    .tr("Un dataset comparé a été supprimé depuis le calcul — relancez la comparaison.")))
      study_tables <- stats::setNames(
        lapply(res$datasets, function(nm) ds[[nm]]$pipeline$contrasts[[res$contrast]]),
        res$datasets
      )
      tryCatch(
        run_horizontal_meta_de(
          study_tables = study_tables,
          method = input$meta_method %||% "stouffer",
          min_studies = min(2L, length(study_tables))
        ),
        bulk_meta_analysis_error = function(e) {
          validate(need(FALSE, conditionMessage(e)))
        }
      )
    })

    output$meta_summary <- renderText({
      global_data$language
      res <- req(last_result())
      m <- req(meta_result())
      n_sig <- sum(m$table$FDR < res$padj_thresh, na.rm = TRUE)
      sprintf(.tr("Méta-analyse : méthode=%s | %d études | %d gènes harmonisés | %d gènes FDR < %s"),
              m$method, m$n_studies, m$n_genes, n_sig, format(res$padj_thresh, digits = 3))
    })

    output$meta_table <- renderDT({
      global_data$language
      m <- req(meta_result())
      ts_datatable(m$table, page_length = 15L,
                   filename_base = "bulk_multi_meta_analysis")
    })

    observeEvent(meta_result(), {
      m <- meta_result()
      if (is.list(m) && is.data.frame(m$table) && nrow(m$table) > 0L) {
        g_col <- intersect(c("gene", "symbol", "Gene"), names(m$table))[1L]
        if (!is.na(g_col)) {
          gs <- utils::head(as.character(m$table[[g_col]]), 100L)
          updateSelectInput(session, "meta_plot_gene", choices = gs, selected = gs[1L])
        }
      }
    })

    .meta_gene_fit <- reactive({
      m <- req(meta_result())
      res <- req(last_result())
      gene <- req(input$meta_plot_gene)
      ds <- global_data$bulk_datasets
      rows <- list()
      for (nm in res$datasets) {
        tab <- ds[[nm]]$pipeline$contrasts[[res$contrast]]
        if (!is.data.frame(tab) || nrow(tab) == 0L) next
        lfc_col <- intersect(c("log2FoldChange", "log2FC", "logFC"), names(tab))[1L]
        se_col  <- intersect(c("lfcSE", "se", "SE"), names(tab))[1L]
        g_col   <- intersect(c("gene", "symbol", "Gene"), names(tab))[1L]
        if (is.na(lfc_col) || is.na(se_col)) next
        r_genes <- if (!is.na(g_col)) as.character(tab[[g_col]]) else rownames(tab)
        idx <- which(r_genes == gene)[1L]
        if (!is.na(idx)) {
          rows[[length(rows) + 1L]] <- data.frame(
            study = nm,
            log2FC = as.numeric(tab[[lfc_col]][idx]),
            se = as.numeric(tab[[se_col]][idx]),
            stringsAsFactors = FALSE
          )
        }
      }
      if (length(rows) < 2L) return(NULL)
      tryCatch(ts_meta_fit_gene(do.call(rbind, rows)), error = function(e) NULL)
    })

    output$meta_forest_plot <- renderPlot({
      fit <- .meta_gene_fit()
      validate(need(!is.null(fit), "Forest plot: >= 2 studies with log2FC and lfcSE required."))
      ts_meta_forest_plot(fit, gene_label = input$meta_plot_gene %||% "Gene")
    }, res = 100)

    output$meta_funnel_plot <- renderPlot({
      fit <- .meta_gene_fit()
      validate(need(!is.null(fit), "Funnel plot: >= 2 studies with log2FC and lfcSE required."))
      ts_meta_funnel_plot(fit, gene_label = input$meta_plot_gene %||% "Gene")
    }, res = 100)

    # ── BK-06 Multi-Block Integration (DIABLO / NEMO) ─────────────────────
    multiblock_result <- reactiveVal(NULL)

    observeEvent(input$run_multiblock, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bulk MultiBlock"))) return()
      global_data$language
      sel <- input$datasets %||% character(0)
      if (length(sel) < 2L) {
        showNotification(.tr("Sélectionnez au moins 2 datasets (blocs) pour l'intégration multi-blocs."), type = "error", duration = 8)
        return()
      }
      ds <- global_data$bulk_datasets
      entries <- ds[sel]
      entries <- entries[!vapply(entries, is.null, logical(1))]
      if (length(entries) < 2L) {
        showNotification(.tr("Au moins 2 datasets valides sont requis."), type = "error", duration = 8)
        return()
      }
      blocks <- stats::setNames(lapply(entries, function(e) {
        mat <- e$pipeline$vst_mat %||% e$pipeline$filtered_counts %||% e$obj$counts
        as.matrix(mat)
      }), names(entries))

      mode <- input$multiblock_mode %||% "nemo"
      res_mb <- tryCatch({
        if (identical(mode, "diablo")) {
          y_col <- input$multiblock_y_col
          meta1 <- entries[[1L]]$obj$metadata
          if (is.null(meta1) || is.null(y_col) || !y_col %in% colnames(meta1)) {
            stop(errorCondition("Variable cible (DIABLO) absente des métadonnées.", class = "bulk_multiblock_error"))
          }
          y_vec <- stats::setNames(as.character(meta1[[y_col]]), rownames(meta1))
          run_multiblock_diablo(blocks = blocks, y = y_vec, ncomp = 2L)
        } else {
          run_multiblock_nemo(blocks = blocks)
        }
      }, error = function(e) e)

      if (inherits(res_mb, "error")) {
        showNotification(sprintf(.tr("Intégration multi-blocs impossible : %s"), conditionMessage(res_mb)),
                         type = "error", duration = 10)
        return()
      }
      multiblock_result(list(mode = mode, res = res_mb))
      showNotification(.tr("✓ Intégration multi-blocs terminée."), type = "message", duration = 5)
    })

    output$multiblock_summary <- renderText({
      global_data$language
      mb <- multiblock_result()
      if (is.null(mb)) {
        return(.tr("Sélectionnez >= 2 datasets puis cliquez sur « Intégrer » (NEMO ou DIABLO)."))
      }
      r <- mb$res
      if (identical(mb$mode, "diablo")) {
        sprintf(.tr("DIABLO (%s) : %d échantillons communs | %d composante(s) | Exactitude CV = %s | Exactitude équilibrée = %s"),
                r$method_used, length(r$common_samples), r$ncomp,
                format(round(r$cv_accuracy, 3), nsmall = 3),
                format(round(r$cv_balanced_accuracy, 3), nsmall = 3))
      } else {
        sprintf(.tr("NEMO (%s) : %d échantillons (union) | %d clusters | Silhouette moyenne = %s"),
                r$method_used, length(r$union_samples), r$n_clusters,
                format(round(r$silhouette_mean, 3), nsmall = 3))
      }
    })

    output$multiblock_diag_plot <- renderPlot({
      global_data$language
      mb <- req(multiblock_result())
      validate(need(exists("ts_plot_multiblock_diagnostics", mode = "function"),
                    "Engine ts_plot_multiblock_diagnostics() unavailable."))
      ts_plot_multiblock_diagnostics(mb_mode = mb$mode, mb_res = mb$res)
    })

    output$multiblock_table <- renderDT({
      global_data$language
      mb <- req(multiblock_result())
      r <- mb$res
      tbl <- if (identical(mb$mode, "diablo")) {
        rows <- lapply(names(r$selected_features), function(bn) {
          feats <- r$selected_features[[bn]]
          if (length(feats) == 0L) return(NULL)
          ld <- r$loadings[[bn]][feats, 1L]
          data.frame(
            block = bn,
            feature = feats,
            loading_comp1 = round(as.numeric(ld), 4),
            stringsAsFactors = FALSE
          )
        })
        out <- do.call(rbind, Filter(Negate(is.null), rows))
        if (is.null(out)) data.frame(block = character(0), feature = character(0), loading_comp1 = numeric(0)) else out
      } else {
        cov_df <- as.data.frame(r$block_coverage, stringsAsFactors = FALSE)
        data.frame(
          sample = names(r$clusters),
          cluster = as.integer(r$clusters),
          n_blocks = rowSums(r$block_coverage),
          cov_df,
          row.names = NULL,
          stringsAsFactors = FALSE
        )
      }
      ts_datatable(tbl, page_length = 15L,
                   filename_base = paste0("bulk_multiblock_", mb$mode))
    })

    output$status <- renderText({
      res <- last_result()
      if (is.null(res)) return(.tr("En attente — sélectionnez >= 2 datasets puis lancez la comparaison."))
      sprintf(.tr("✓ %s — %d datasets : %s"),
              res$contrast, length(res$datasets),
              paste(res$datasets, collapse = ", "))
    })

    # ── BK-14 : Protéomique subcellulaire ──────────────────────────────────
    subcell_result <- reactiveVal(NULL)

    observeEvent(input$run_subcell, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bulk Subcell"))) return()
      global_data$language
      f_info <- input$subcell_markers_file
      if (is.null(f_info) || is.null(f_info$datapath) || !file.exists(f_info$datapath)) {
        showNotification(.tr("Chargez un fichier de marqueurs d'organites (CSV/TSV : protein, organelle)."),
                         type = "error", duration = 8)
        return()
      }
      ds_map <- global_data$bulk_datasets %||% list()
      picked <- input$datasets %||% names(ds_map)
      prof_mat <- NULL
      if (length(picked) >= 1L && !is.null(ds_map[[picked[1L]]]$counts)) {
        prof_mat <- ds_map[[picked[1L]]]$counts
      } else if (!is.null(global_data$bulk_obj$counts)) {
        prof_mat <- global_data$bulk_obj$counts
      }
      if (is.null(prof_mat)) {
        showNotification(.tr("Aucune matrice de profils protéiques disponible."), type = "error", duration = 8)
        return()
      }
      sep <- if (grepl("\\.(tsv|txt)$", f_info$name %||% "", ignore.case = TRUE)) "\t" else ","
      markers_df <- tryCatch(
        utils::read.delim(f_info$datapath, sep = sep, stringsAsFactors = FALSE, check.names = FALSE),
        error = function(e) NULL
      )
      res <- tryCatch(
        assign_subcellular_localization(
          profile_mat = prof_mat,
          markers = markers_df,
          min_score = as.numeric(input$subcell_min_score %||% 0.5)
        ),
        error = function(e) e
      )
      if (inherits(res, "error")) {
        showNotification(sprintf(.tr("Assignation subcellulaire impossible : %s"), conditionMessage(res)),
                         type = "error", duration = 10)
        return()
      }
      subcell_result(res)
      showNotification(
        sprintf(.tr("✓ %d / %d protéines assignées (%d organites)."),
                res$n_assigned, res$n_proteins, res$n_organelles),
        type = "message", duration = 5
      )
    })

    output$subcell_summary <- renderText({
      global_data$language
      r <- subcell_result()
      if (is.null(r)) return(.tr("En attente — importez les marqueurs d'organites et cliquez sur « Assigner les organites »."))
      sprintf(.tr("Subcellulaire : %d / %d protéines assignées sur %d organites"),
              r$n_assigned, r$n_proteins, r$n_organelles)
    })

    output$subcell_table <- renderDT({
      r <- req(subcell_result())
      ts_datatable(r$assignments, page_length = 15L, filename_base = "bulk_subcellular_localization")
    })

    # ── LIT-06 : RRHO2 threshold-free 4-quadrant concordance ──────────────
    output$rrho2_plot <- renderPlot({
      global_data$language
      res <- req(last_result())
      ds <- global_data$bulk_datasets %||% list()
      validate(need(length(res$datasets) >= 2L,
                    .tr("Sélectionnez au moins 2 datasets pour RRHO2.")))
      d1_name <- res$datasets[1L]; d2_name <- res$datasets[2L]
      df1 <- ds[[d1_name]]$pipeline$contrasts[[res$contrast]]
      df2 <- ds[[d2_name]]$pipeline$contrasts[[res$contrast]]
      validate(need(!is.null(df1) && !is.null(df2),
                    .tr("Tables DE indisponibles pour RRHO2.")))
      validate(need(exists("ts_compute_rrho2", mode = "function"),
                    "Engine ts_compute_rrho2() unavailable."))
      rr <- ts_compute_rrho2(df1, df2)
      ts_plot_rrho2(rr, label1 = d1_name, label2 = d2_name)
    })

    # ── LIT-15 : pRoloc-style organelle fractionation PCA map ───────────────
    output$subcell_pca_plot <- renderPlot({
      global_data$language
      r <- req(subcell_result())
      ds_map <- global_data$bulk_datasets %||% list()
      picked <- input$datasets %||% names(ds_map)
      prof_mat <- if (length(picked) >= 1L && !is.null(ds_map[[picked[1L]]]$counts)) {
        ds_map[[picked[1L]]]$counts
      } else {
        global_data$bulk_obj$counts
      }
      validate(need(!is.null(prof_mat) && exists("ts_plot_subcellular_pca", mode = "function"),
                    .tr("Matrice de fractionnement indisponible.")))
      ts_plot_subcellular_pca(prof_mat, r$assignments)
    })
  })
}

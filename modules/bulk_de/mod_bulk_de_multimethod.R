# =============================================================================
# mod_bulk_de_multimethod.R — Bulk Child 2: multi-method comparison
# (Step-3.6 refactor — extracted from the monolithic mod_bulk_de.R)
# =============================================================================
# Runs the SAME contrast (Cible/Référence from the Step 2 sidebar) through
# DESeq2 + edgeR + limma-voom via getAllDE(), then computes a rank consensus
# via rankConsensus() — both in helpers_bulk.R. Also owns the Venn/UpSet
# comparison ACROSS METHODS (distinct from mod_bulk_de_venn.R, which compares
# ACROSS CONTRASTS for a single method).
#
# Step-3.6 BUG FIX: the pre-refactor version stored results in local
# `reactiveVal()`s (multi_de_rv/consensus_rv) that were NEVER copied to
# shared_rv, so mod_bulk_report.R always received multimethod_de=NULL —
# the report's "Multi-methodes" section could never show real data even
# after a successful comparison. A later, incomplete patch then wrote BOTH
# the local reactiveVal()s AND shared_rv (redundant, with a confusing
# dead-code branch in the rankConsensus error handler). This version keeps
# state in EXACTLY ONE place — shared_rv$multimethod_de /
# shared_rv$multimethod_consensus — read directly by every output below AND
# by mod_bulk_report.R across the module boundary. multimethod_status_rv
# stays as a local reactiveVal since it is pure UI text, not report state.
#
# Depends on helpers_bulk.R: check_design_confounding(), build_dds(),
#   getAllDE(), rankConsensus(), build_contrast_gene_sets(),
#   plot_upset_contrasts(), plot_venn_contrasts().
# Depends on: helpers$design_str() — see mod_bulk_de_engine.R::.de_make_helpers().
#
# State contract (shared_rv):
#   WRITE : shared_rv$multimethod_de         — named list (deseq2/edger/limma)
#           shared_rv$multimethod_consensus  — rankConsensus() data.frame or NULL
#           shared_rv$dds_full               — reused/refit as needed
# =============================================================================

# =============================================================================
# Wave 4 (Mission 2 Backlog #8): ggalluvial DE Multi-Method Concordance
# =============================================================================

#' Plot a multi-method DE concordance alluvial diagram (DESeq2 / edgeR / limma).
#'
#' @param de_list Named list of >= 2 DE result data.frames.
#' @param lfc_thresh Numeric absolute log2 fold-change threshold.
#' @param padj_thresh Numeric adjusted p-value threshold.
#' @return A `ggplot2` object.
plot_multimethod_alluvial <- function(de_list, lfc_thresh = 1, padj_thresh = 0.05) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 package is required for plot_multimethod_alluvial()", call. = FALSE)
  }
  empty_plot <- function(msg) {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = msg, size = 4.2, color = "grey35") +
      ggplot2::theme_void()
  }
  if (!is.list(de_list) || length(de_list) < 2L) {
    return(empty_plot("At least 2 DE method tables are required."))
  }
  de_list <- de_list[vapply(de_list, function(df) is.data.frame(df) && nrow(df) > 0L, logical(1))]
  if (length(de_list) < 2L) {
    return(empty_plot("At least 2 non-empty DE method tables are required."))
  }
  if (!requireNamespace("ggalluvial", quietly = TRUE)) {
    return(empty_plot("Package 'ggalluvial' is not installed."))
  }

  lfc_thr <- suppressWarnings(as.numeric(lfc_thresh)[1L])
  padj_thr <- suppressWarnings(as.numeric(padj_thresh)[1L])
  if (is.na(lfc_thr) || lfc_thr < 0) lfc_thr <- 1
  if (is.na(padj_thr) || padj_thr <= 0) padj_thr <- 0.05

  methods <- names(de_list)
  if (is.null(methods) || any(!nzchar(methods))) {
    methods <- paste0("Method_", seq_along(de_list))
    names(de_list) <- methods
  }

  classify_df <- function(df) {
    gcol <- intersect(c("gene", "symbol", "Gene", "gene_id"), colnames(df))[1L]
    genes <- if (!is.na(gcol)) as.character(df[[gcol]]) else rownames(df)
    if (is.null(genes) || !length(genes)) return(NULL)
    lcol <- intersect(c("log2FoldChange", "logFC", "avg_log2FC"), colnames(df))[1L]
    pcol <- intersect(c("padj", "adj.P.Val", "FDR", "p_val_adj"), colnames(df))[1L]
    if (is.na(lcol) || is.na(pcol)) return(NULL)
    lfc <- suppressWarnings(as.numeric(df[[lcol]]))
    pv <- suppressWarnings(as.numeric(df[[pcol]]))
    st <- ifelse(!is.na(pv) & !is.na(lfc) & pv < padj_thr & lfc >= lfc_thr, "Up",
                 ifelse(!is.na(pv) & !is.na(lfc) & pv < padj_thr & lfc <= -lfc_thr, "Down", "NS"))
    ok <- !is.na(genes) & nzchar(genes)
    res <- stats::setNames(st[ok], genes[ok])
    res[!duplicated(names(res))]
  }

  cls_list <- lapply(de_list, classify_df)
  cls_list <- cls_list[!vapply(cls_list, is.null, logical(1))]
  if (length(cls_list) < 2L) {
    return(empty_plot("Could not find gene / logFC / padj columns in >= 2 tables."))
  }
  methods <- names(cls_list)
  all_genes <- unique(unlist(lapply(cls_list, names), use.names = FALSE))
  mat <- as.data.frame(lapply(cls_list, function(v) {
    out <- unname(v[all_genes])
    out[is.na(out)] <- "NS"
    out
  }), stringsAsFactors = FALSE)
  keep <- apply(mat, 1L, function(row) any(row != "NS"))
  mat <- mat[keep, , drop = FALSE]
  if (nrow(mat) == 0L) {
    return(empty_plot("No significant DE genes across methods at current thresholds."))
  }

  key <- do.call(paste, c(mat, sep = "||"))
  freq_tbl <- as.data.frame(table(key), stringsAsFactors = FALSE)
  parts <- strsplit(freq_tbl$key, "||", fixed = TRUE)
  agg <- as.data.frame(do.call(rbind, parts), stringsAsFactors = FALSE)
  colnames(agg) <- methods
  agg$Freq <- as.integer(freq_tbl$Freq)
  agg$Direction <- agg[[methods[1L]]]
  for (m in methods) {
    agg[[m]] <- factor(agg[[m]], levels = c("Up", "Down", "NS"))
  }
  agg$Direction <- factor(agg$Direction, levels = c("Up", "Down", "NS"))

  aes_args <- stats::setNames(lapply(seq_along(methods), function(i) as.name(paste0("axis", i))),
                              paste0("axis", seq_along(methods)))
  df_plot <- agg
  for (i in seq_along(methods)) {
    df_plot[[paste0("axis", i)]] <- agg[[methods[i]]]
  }
  mapping <- do.call(ggplot2::aes, c(list(y = quote(Freq)), aes_args))

  dir_cols <- c(Up = "#D55E00", Down = "#0072B2", NS = "#BDBDBD")
  ggplot2::ggplot(df_plot, mapping) +
    ggalluvial::geom_alluvium(ggplot2::aes(fill = Direction), width = 1 / 12, alpha = 0.78) +
    ggalluvial::geom_stratum(width = 1 / 6, fill = "white", color = "grey30", linewidth = 0.4) +
    ggplot2::geom_text(stat = ggalluvial::StatStratum, ggplot2::aes(label = ggplot2::after_stat(stratum)), size = 3.2) +
    ggplot2::scale_x_discrete(limits = methods, expand = c(0.08, 0.08)) +
    ggplot2::scale_fill_manual(values = dir_cols, drop = FALSE) +
    ggplot2::labs(
      title = "Multi-method DE concordance",
      subtitle = sprintf("lfc >= %.2f | padj < %.3g | n = %d DE genes", lfc_thr, padj_thr, sum(agg$Freq)),
      x = "Method", y = "Genes", fill = methods[1L]
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

.de_multimethod_server <- function(input, output, session, ns, global_data, shared_rv, helpers) {

  .tr <- function(key) {
    tr <- global_data$i18n
    if (is.null(tr)) return(key)
    tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
  }


  multimethod_status_rv <- reactiveVal(NULL)

  observeEvent(input$run_multimethod, {
    req(shared_rv$filtered_counts, input$condition_col, input$group_ref, input$group_target)

    if (input$group_ref == input$group_target) {
      showNotification(.tr("⚠️ Le groupe Référence et le groupe Cible doivent être différents."),
                       type = "warning"); return()
    }
    meta <- global_data$bulk_obj$metadata

    # Same hard blocks as the single-engine run (confounding / single-level
    # covariate) — duplicated check, not factored out, to avoid touching the
    # already-tested single-engine path while adding this new one.
    covariates_in_use <- input$covariates %||% character(0)
    confounded <- Filter(function(cov) check_design_confounding(meta, input$condition_col, cov),
                         covariates_in_use)
    if (length(confounded) > 0) {
      showNotification(.t_fmt(.tr("\u274c Covariable(s) confondue(s) avec '{col}' : {covs}. Retirez-la(les) du design ou revoyez votre plan d'exp\u00e9rience."),
                              col = input$condition_col, covs = paste(confounded, collapse = ", ")),
                       type = "error", duration = 10); return()
    }

    # HARD BLOCK : plan saturé (n = p). Le consensus multi-méthodes exige les
    # trois moteurs, et AUCUN ne peut estimer une dispersion ici. Le mode
    # exploratoire reste réservé au contraste unique (onglet DE / pipeline auto).
    sat <- design_saturation(meta, input$condition_col, covariates_in_use)
    if (sat$saturated) {
      showNotification(
        .t_fmt(.tr("\u274c Plan sans r\u00e9plicat : {n} \u00e9chantillon(s) pour {p} coefficient(s). La comparaison multi-m\u00e9thodes exige une dispersion estimable \u2014 elle est impossible ici (utilisez un contraste unique en mode exploratoire)."),
               n = sat$n, p = sat$p),
        type = "error", duration = 12); return()
    }

    p <- shiny::Progress$new(); on.exit(p$close())
    p$set(message = .tr("Comparaison multi-méthodes..."), value = 0.15)

    tryCatch({
      design_str <- helpers$design_str()

      # Reuse the existing dds_full ONLY if it already matches this exact
      # design (cheap heuristic: same design formula string) — otherwise
      # refit. Avoids re-running DESeq() needlessly when the user just
      # clicked "Comparer" right after "Lancer l'Analyse Différentielle"
      # with the deseq2 engine already selected (the common case).
      dds_full <- shared_rv$dds_full
      needs_fit <- is.null(dds_full) ||
        !isTRUE(identical(attr(dds_full, "design_str_cache"), design_str))
      if (needs_fit) {
        p$set(0.3, .tr("Ajustement DESeq2 (requis pour le consensus)..."))
        dds_full <- build_dds(shared_rv$filtered_counts, meta, design_formula = design_str, run_deseq = TRUE)
        attr(dds_full, "design_str_cache") <- design_str
        shared_rv$dds_full <- dds_full
      }

      p$set(0.5, .tr("DESeq2 + edgeR + limma-voom..."))
      de_list <- getAllDE(shared_rv$filtered_counts, meta, input$condition_col,
                          input$group_target, input$group_ref,
                          dds_full = dds_full, shrink = input$shrink_lfc,
                          covariates = input$covariates %||% character(0),
                          # STAT-Q1 : la MÊME méthode est appliquée aux 3 moteurs,
                          # sinon le consensus de rang comparerait des padj
                          # corrigés différemment selon la méthode.
                          p_adjust_method = input$padj_method %||% TS_PADJ_METHOD_DEFAULT)

      if (length(de_list) < 2) {
        stop(errorCondition(.t_fmt(.tr("Au moins 2 m\u00e9thodes doivent r\u00e9ussir pour comparer ({n} r\u00e9ussies). V\u00e9rifiez que edgeR/limma sont install\u00e9s."),
                    n = length(de_list)), class = "bulk_de_multimethod_error"))
      }

      p$set(0.85, .tr("Consensus de rang..."))
      cons <- tryCatch(
        rankConsensus(de_list, input$lfc_thresh, input$padj_thresh),
        error = function(e) { warning(conditionMessage(e)); NULL }
      )

      # Single source of truth — read directly by this module's own outputs
      # below AND by mod_bulk_report.R (across the module boundary).
      shared_rv$multimethod_de        <- de_list
      shared_rv$multimethod_consensus <- cons

      # i18n-safe STATE: language-neutral data only — the display sentence is
      # rebuilt at render time in the CURRENT language (see
      # output$multimethod_status_ui below), mirroring the mapping module's
      # mapping_summary_data pattern.
      multimethod_status_rv(list(
        n_methods = length(de_list),
        methods   = paste(names(de_list), collapse = ", "),
        target    = input$group_target,
        ref       = input$group_ref
      ))
      showNotification(.t_fmt(.tr("Comparaison multi-méthodes terminée ({methods})"),
                               methods = paste(names(de_list), collapse = ", ")),
                       type = "message", duration = 6)
      shared_rv$active_tab <- "tab_multimethod"

    }, error = function(e) {
      multimethod_status_rv(NULL)
      shared_rv$multimethod_de        <- NULL
      shared_rv$multimethod_consensus <- NULL
      showNotification(paste(.tr("Erreur comparaison multi-méthodes:"), e$message),
                       type = "error", duration = 10)
    })
  })

  output$multimethod_status_ui <- renderUI({
    global_data$language
    .trl <- function(key) { tr <- global_data$i18n; if (is.null(tr)) return(key)
                            tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key) }

    st <- multimethod_status_rv()
    if (is.null(st)) {
      div(class = "alert alert-info", style = "font-size:0.85em;",
          .trl("Cliquez \"🔬 Comparer DESeq2 / edgeR / limma-voom\" dans le panneau Étape 2."))
    } else {
      # Rebuild the sentence in the CURRENT language from language-neutral data
      div(class = "alert alert-success", style = "font-size:0.85em;",
          .t_fmt(.trl("✓ {n} méthode(s) comparée(s) : {m} ({a} vs {b})."),
                 n = st$n_methods, m = st$methods, a = st$target, b = st$ref))
    }
  })

  # LIVE recompute on threshold change, same pattern as venn_gene_sets in
  # mod_bulk_de_venn.R.
  mm_gene_sets <- reactive({
    de_list <- shared_rv$multimethod_de
    req(length(de_list) >= 2)
    build_contrast_gene_sets(de_list, lfc_thresh = input$lfc_thresh, padj_thresh = input$padj_thresh)
  })

  output$mm_venn_plot <- renderPlot({
    global_data$language                     # i18n trigger (diagrams are language-neutral)
    w <- session$clientData[[paste0("output_", "mm_venn_plot", "_width")]]
    h <- session$clientData[[paste0("output_", "mm_venn_plot", "_height")]]
    if (isTRUE(w < 30) || isTRUE(h < 30)) {
      grid::grid.newpage()
      grid::grid.text(.tr("Conteneur trop petit pour afficher le diagramme."),
                      gp = grid::gpar(col = "grey40", fontsize = 12))
      return(invisible(NULL))
    }
    sets <- tryCatch(mm_gene_sets(), error = function(e) NULL)
    validate(need(!is.null(sets), .tr("Lancez d'abord la comparaison multi-m\u00e9thodes.")))
    tryCatch({
      if (input$mm_venn_type == "venn") plot_venn_contrasts(sets, palette = shared_rv$bulk_palette %||% "default") else plot_upset_contrasts(sets)
    }, error = function(e) {
      grid::grid.newpage()
      grid::grid.text(paste0(.tr("Erreur:"), " ", conditionMessage(e), "\n",
                             .tr("(ou conteneur trop petit — agrandissez la fenêtre/onglet)")),
                      gp = grid::gpar(col = "firebrick", fontsize = 11))
    })
  })

  output$dl_mm_venn_png <- downloadHandler(
    filename = function() paste0("venn_methodes_", Sys.Date(), ".png"),
    content  = function(file) {
      sets <- mm_gene_sets()
      png(file, width = 9, height = 7, units = "in", res = 300)
      if (input$mm_venn_type == "venn") plot_venn_contrasts(sets, palette = shared_rv$bulk_palette %||% "default") else plot_upset_contrasts(sets)
      dev.off()
    }
  )

  output$mm_alluvial_plot <- renderPlot({
    global_data$language
    de_list <- shared_rv$multimethod_de
    validate(need(is.list(de_list) && length(de_list) >= 2L,
                  .tr("Lancez d'abord la comparaison multi-m\u00e9thodes.")))
    plot_multimethod_alluvial(
      de_list,
      lfc_thresh = input$lfc_thresh %||% 1,
      padj_thresh = input$padj_thresh %||% 0.05
    )
  }, res = 110)

  output$dl_mm_alluvial_png <- downloadHandler(
    filename = function() paste0("alluvial_methodes_", Sys.Date(), ".png"),
    content = function(file) {
      de_list <- isolate(shared_rv$multimethod_de)
      req(is.list(de_list) && length(de_list) >= 2L)
      p <- plot_multimethod_alluvial(
        de_list,
        lfc_thresh = isolate(input$lfc_thresh) %||% 1,
        padj_thresh = isolate(input$padj_thresh) %||% 0.05
      )
      grDevices::png(file, width = 9, height = 6, units = "in", res = 300)
      on.exit(grDevices::dev.off(), add = TRUE)
      print(p)
    }
  )

  output$mm_consensus_table <- renderDT({
    df <- shared_rv$multimethod_consensus
    req(df)
    df_display <- df
    num_cols <- setdiff(colnames(df_display), c("gene", "consistent_sign"))
    for (cl in num_cols) df_display[[cl]] <- round(df_display[[cl]], 4)
    ts_datatable(df_display, page_length = 15L,
                 filename_base = "bulk_de_multimethod_consensus") %>%
      formatStyle("n_methods_sig",
                  background = styleColorBar(range(df_display$n_methods_sig), "#F39C12"),
                  backgroundSize = "98% 88%", backgroundRepeat = "no-repeat",
                  backgroundPosition = "center")
  })

  output$dl_mm_consensus_csv <- downloadHandler(
    filename = function() paste0("consensus_rang_", Sys.Date(), ".csv"),
    content  = function(file) { req(shared_rv$multimethod_consensus); write.csv(shared_rv$multimethod_consensus, file, row.names = FALSE) }
  )

  # ── A-BE-02 (OmicNavigator): Dynamic multi-model threshold UpSet filter ───
  mm_upset_models <- reactive({
    mm <- shared_rv$multimethod_de
    if (is.list(mm) && length(mm) >= 2L) return(mm)
    cts <- shared_rv$contrasts
    if (is.list(cts) && length(cts) >= 2L) return(utils::head(cts, 6L))
    NULL
  })

  output$mm_upset_rules_ui <- renderUI({
    global_data$language
    mods <- mm_upset_models()
    if (is.null(mods) || length(mods) < 2L) {
      return(div(
        class = "alert alert-info small mb-2",
        .tr("Lancez la comparaison multi-méthodes ou ≥ 2 contrastes pour activer le filtre UpSet dynamique.")
      ))
    }
    def_lfc <- suppressWarnings(as.numeric(input$lfc_thresh %||% 1)[1L])
    if (!is.finite(def_lfc)) def_lfc <- 1
    def_padj <- suppressWarnings(as.numeric(input$padj_thresh %||% 0.05)[1L])
    if (!is.finite(def_padj)) def_padj <- 0.05

    rows <- lapply(seq_along(mods), function(i) {
      nm <- names(mods)[i]
      div(
        class = "d-flex flex-wrap gap-2 align-items-end border rounded p-2 mb-1 bg-white",
        tags$strong(style = "min-width:120px;font-size:0.85em;", nm),
        checkboxInput(ns(paste0("mm_upset_act_", i)), .tr("Actif"), value = TRUE, width = "75px"),
        numericInput(ns(paste0("mm_upset_lfc_", i)), "|Log2FC|", value = def_lfc, min = 0, max = 10, step = 0.25, width = "105px"),
        numericInput(ns(paste0("mm_upset_padj_", i)), "p-adj", value = def_padj, min = 1e-6, max = 1, step = 0.01, width = "105px"),
        selectInput(
          ns(paste0("mm_upset_dir_", i)),
          .tr("Direction"),
          choices = stats::setNames(
            c("any", "up", "down"),
            c(.tr("Tous (Up + Down)"), .tr("Up uniquement"), .tr("Down uniquement"))
          ),
          selected = "any",
          width = "165px"
        )
      )
    })
    do.call(tagList, rows)
  })

  mm_upset_filtered <- reactive({
    mods <- mm_upset_models()
    req(is.list(mods), length(mods) >= 2L)
    req(exists("ts_multimodel_upset_filter", mode = "function"))
    rules <- stats::setNames(vector("list", length(mods)), names(mods))
    for (i in seq_along(mods)) {
      nm <- names(mods)[i]
      act_v <- input[[paste0("mm_upset_act_", i)]]
      lfc_v <- input[[paste0("mm_upset_lfc_", i)]]
      padj_v <- input[[paste0("mm_upset_padj_", i)]]
      dir_v <- input[[paste0("mm_upset_dir_", i)]]
      rules[[nm]] <- list(
        active    = if (is.null(act_v)) TRUE else isTRUE(act_v),
        lfc_min   = if (is.null(lfc_v)) (input$lfc_thresh %||% 1) else lfc_v,
        padj_max  = if (is.null(padj_v)) (input$padj_thresh %||% 0.05) else padj_v,
        direction = if (is.null(dir_v)) "any" else as.character(dir_v)[1L]
      )
    }
    min_sz <- suppressWarnings(as.integer(input$mm_upset_min_size %||% 1L)[1L])
    if (is.na(min_sz) || min_sz < 1L) min_sz <- 1L
    tryCatch(
      ts_multimodel_upset_filter(
        models = mods,
        rules = rules,
        default_lfc = input$lfc_thresh %||% 1,
        default_padj = input$padj_thresh %||% 0.05,
        min_intersection_size = min_sz
      ),
      error = function(e) NULL
    )
  })

  observe({
    res <- mm_upset_filtered()
    ch <- stats::setNames("", .tr("Aucune"))
    if (!is.null(res) && is.data.frame(res$intersections) && nrow(res$intersections) > 0L) {
      cids <- res$intersections$combo_id
      ch <- c(ch, stats::setNames(cids, sprintf("%s (%d)", cids, res$intersections$n_genes)))
    }
    cur <- shiny::isolate(input$mm_upset_combo_sel) %||% ""
    sel <- if (cur %in% unname(ch)) cur else ""
    updateSelectInput(session, "mm_upset_combo_sel", choices = ch, selected = sel)
  })

  output$mm_upset_filter_plot <- renderPlot({
    global_data$language
    res <- mm_upset_filtered()
    validate(need(!is.null(res),
                  .tr("Lancez la comparaison multi-méthodes ou ≥ 2 contrastes pour activer le filtre UpSet dynamique.")))
    req(exists("ts_plot_multimodel_upset", mode = "function"))
    ts_plot_multimodel_upset(
      res,
      highlight_combo = input$mm_upset_combo_sel %||% "",
      tr = .tr
    )
  }, res = 105)

  output$mm_upset_filter_table <- renderDT({
    global_data$language
    res <- mm_upset_filtered()
    validate(need(!is.null(res) && nrow(res$intersections) > 0L,
                  .tr("Aucun gène dans les intersections avec les seuils actuels.")))
    ts_datatable(res$intersections, page_length = 12L,
                 filename_base = "bulk_multimodel_upset_intersections")
  })

  observeEvent(input$mm_upset_pin_btn, {
    res <- mm_upset_filtered()
    cid <- as.character(input$mm_upset_combo_sel %||% "")[1L]
    if (is.null(res) || !nzchar(cid) || !(cid %in% names(res$genes_by_combo))) return()
    g_add <- res$genes_by_combo[[cid]]
    if (length(g_add) == 0L) return()
    pad <- global_data$gene_scratchpad %||% list(genes = character(0))
    pad$genes <- unique(c(as.character(pad$genes %||% character(0)), g_add))
    global_data$gene_scratchpad <- pad
    showNotification(
      sprintf("%s: %d (%s)", .tr("Épinglé dans le Panier"), length(g_add), cid),
      type = "message", duration = 4
    )
  })

  output$dl_mm_upset_png <- downloadHandler(
    filename = function() sprintf("bulk_multimodel_upset_%s.png", format(Sys.Date(), "%Y%m%d")),
    content = function(file) {
      res <- mm_upset_filtered()
      p <- if (!is.null(res) && exists("ts_plot_multimodel_upset", mode = "function")) {
        ts_plot_multimodel_upset(res, highlight_combo = input$mm_upset_combo_sel %||% "", tr = .tr)
      } else {
        ggplot2::ggplot() + ggplot2::theme_void()
      }
      if (exists("ts_export_plot", mode = "function")) {
        ts_export_plot(file, p, width = 10, height = 7, dpi = 300, bg = "white")
      } else {
        ggplot2::ggsave(file, plot = p, width = 10, height = 7, dpi = 300, bg = "white")
      }
    }
  )

  output$dl_mm_upset_csv <- downloadHandler(
    filename = function() sprintf("bulk_multimodel_upset_%s.csv", format(Sys.Date(), "%Y%m%d")),
    content = function(file) {
      res <- mm_upset_filtered()
      df_out <- if (!is.null(res) && is.data.frame(res$intersections)) {
        res$intersections
      } else {
        data.frame(combo_id = character(0), degree = integer(0), n_genes = integer(0), genes_preview = character(0))
      }
      utils::write.csv(df_out, file, row.names = FALSE)
    }
  )
}

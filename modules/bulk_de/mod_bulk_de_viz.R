# =============================================================================
# mod_bulk_de_viz.R — Bulk Child 2: Volcano / MA-Plot / Heatmap / Table DE
# (Step-3.6 refactor — extracted from the monolithic mod_bulk_de.R)
# =============================================================================
# Owns the 4 tabs that visualise the CURRENTLY ACTIVE contrast:
#   - active_de_results(): reactive accessor for shared_rv$contrasts[[active]]
#   - sync_warning: desync banner shown on BOTH Volcano and Heatmap tabs,
#     detecting when the active contrast's gene set no longer matches the
#     CURRENT filtered_counts (e.g. Step 1 was re-run after this DE pass)
#   - Volcano (static ggplot + optional interactive plotly)
#   - MA-Plot (static ggplot + optional interactive plotly)
#   - Heatmap (ComplexHeatmap, dedicated PNG/PDF export — not ggsave-able)
#   - Table DE (DT + CSV/Excel export)
#
# Also mirrors shared_rv$volcano_role_colors (Step-3.0), read by
# mod_bulk_report.R / the exported R script, since it owns volcano_role_colors().
#
# Depends on helpers_bulk.R: plot_volcano_bulk(), plot_ma_bulk(),
#   plot_heatmap_bulk(), build_de_results_dt(), bulk_role_colors(),
#   manual_color_picker_ui(), .default_manual_colors().
# =============================================================================

#' Texte de survol du volcano (STAT-Q2)
#'
#' Construit la colonne `hover` consommée par plotly. Isolé du serveur pour
#' deux raisons : (1) la logique de dégradation — `lfcSE` n'existe que pour
#' DESeq2 — mérite d'être testée explicitement, hors session Shiny ; (2) une
#' référence à une colonne absente DANS la formule plotly ferait échouer le
#' rendu, alors qu'ici le texte est construit en R avant l'appel.
#'
#' @param res data.frame de résultats DE (colonnes gene, log2FoldChange, padj,
#'   status ; `lfcSE` optionnel).
#' @return `res` avec une colonne `hover` (character) ajoutée.
.de_volcano_hover <- function(res) {
  se_txt <- if ("lfcSE" %in% names(res)) {
    se_val <- round(res$lfcSE, 3)
    ifelse(is.na(se_val), "", paste0("<br>SE: ", se_val))
  } else rep("", nrow(res))
  res$hover <- paste0("<b>", res$gene, "</b><br>Log2FC: ", round(res$log2FoldChange, 3),
                      se_txt,
                      "<br>-log10(padj): ", round(-log10(res$padj + 1e-300), 2),
                      "<br>Statut: ", res$status)
  res
}

.resolve_generic_omics_groups <- function(bo, shared_rv, mat = NULL) {
  if (is.null(bo) || !is.data.frame(bo$metadata) || nrow(bo$metadata) == 0L) {
    return(list(groups = NULL, lvls = character(0), cond_col = NULL))
  }
  meta <- bo$metadata
  if (!is.null(mat) && !is.null(colnames(mat)) && !is.null(rownames(meta)) &&
      all(colnames(mat) %in% rownames(meta))) {
    meta <- meta[colnames(mat), , drop = FALSE]
  }
  cond_col <- shared_rv$active_condition_col
  if (is.null(cond_col) || !nzchar(cond_col) || !(cond_col %in% names(meta))) {
    cond_col <- NULL
    for (cn in names(meta)) {
      col_v <- meta[[cn]]
      if (is.numeric(col_v)) next
      u <- unique(stats::na.omit(trimws(as.character(col_v))))
      u <- u[nzchar(u)]
      if (length(u) >= 2L && length(u) <= 6L) {
        cond_col <- cn
        break
      }
    }
    if (is.null(cond_col) && ncol(meta) >= 1L) {
      cond_col <- names(meta)[1L]
    }
  }
  if (is.null(cond_col) || !(cond_col %in% names(meta))) {
    return(list(groups = NULL, lvls = character(0), cond_col = NULL))
  }
  grp_all <- as.character(meta[[cond_col]])
  lvls <- unique(stats::na.omit(trimws(grp_all)))
  lvls <- lvls[nzchar(lvls)]
  if (length(lvls) < 2L) {
    return(list(groups = NULL, lvls = lvls, cond_col = cond_col))
  }
  list(groups = grp_all, lvls = lvls, cond_col = cond_col)
}

.resolve_pm04_contrast_selection <- function(choices,
                                             cur_q = NULL,
                                             cur_r = NULL,
                                             active_contrast = NULL) {
  nm <- choices %||% character(0)
  is_valid <- function(x) {
    is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x) && x %in% nm
  }
  q_sel <- if (is_valid(cur_q)) {
    cur_q
  } else if (is_valid(active_contrast)) {
    active_contrast
  } else if (length(nm) >= 1L) {
    nm[1L]
  } else {
    character(0)
  }
  r_sel <- if (is_valid(cur_r) && (length(nm) < 2L || !identical(cur_r, q_sel))) {
    cur_r
  } else if (length(nm) >= 2L) {
    setdiff(nm, q_sel)[1L]
  } else if (length(nm) == 1L) {
    nm[1L]
  } else {
    character(0)
  }
  list(choices = nm, query = q_sel, ref = r_sel)
}

.sanitize_pm04_top_n <- function(top_n) {
  if (!is.numeric(top_n) || length(top_n) != 1L || is.na(top_n) || !is.finite(top_n)) {
    return(30L)
  }
  as.integer(max(5, min(100, trunc(top_n))))
}

.prepare_pm04_signature_df <- function(df, top_n = 30L) {
  if (!is.data.frame(df) || nrow(df) == 0L) return(NULL)
  feat_col <- intersect(c("feature", "gene", "feature_id"), names(df))[1L]
  raw_feat <- if (!is.na(feat_col)) {
    as.character(df[[feat_col]])
  } else if (!is.null(rownames(df))) {
    as.character(rownames(df))
  } else {
    return(NULL)
  }
  score_col <- intersect(c("log2FoldChange", "log2FC", "logFC", "score", "value"), names(df))[1L]
  if (is.na(score_col)) return(NULL)
  raw_sc_col <- df[[score_col]]
  if (is.factor(raw_sc_col)) raw_sc_col <- as.character(raw_sc_col)
  raw_sc <- suppressWarnings(as.numeric(raw_sc_col))

  feat <- trimws(raw_feat)
  ok <- !is.na(feat) & nzchar(feat) & is.finite(raw_sc)
  if (!any(ok)) return(NULL)
  feat <- feat[ok]
  sc <- raw_sc[ok]

  ord <- order(abs(sc), decreasing = TRUE)
  feat <- feat[ord]
  sc <- sc[ord]
  keep_first <- !duplicated(feat)
  feat <- feat[keep_first]
  sc <- sc[keep_first]

  n_top <- .sanitize_pm04_top_n(top_n)

  k <- min(length(feat), n_top)
  data.frame(
    feature = feat[seq_len(k)],
    score = sc[seq_len(k)],
    stringsAsFactors = FALSE
  )
}

.build_pm04_mirror_plot <- function(contrasts,
                                    query_name,
                                    ref_name,
                                    top_n = 30L,
                                    title = NULL) {
  if (!is.list(contrasts) ||
      !is.character(query_name) || length(query_name) != 1L || !nzchar(query_name) ||
      !is.character(ref_name) || length(ref_name) != 1L || !nzchar(ref_name) ||
      !(query_name %in% names(contrasts)) || !(ref_name %in% names(contrasts)) ||
      !is.data.frame(contrasts[[query_name]]) || !is.data.frame(contrasts[[ref_name]])) {
    stop(errorCondition("Invalid contrasts or contrast names for PM-04 mirror plot.",
                        class = "bulk_de_error"))
  }

  q_df <- .prepare_pm04_signature_df(contrasts[[query_name]], top_n = top_n)
  r_df <- .prepare_pm04_signature_df(contrasts[[ref_name]], top_n = top_n)
  if (is.null(q_df) || nrow(q_df) == 0L || is.null(r_df) || nrow(r_df) == 0L) {
    stop(errorCondition("Aucune entité numérique valide pour le tracé miroir GNPS2.",
                        class = "bulk_de_error"))
  }

  if (identical(query_name, ref_name)) {
    q_lbl <- paste0(query_name, " (Query)")
    r_lbl <- paste0(ref_name, " (Ref)")
  } else {
    q_lbl <- query_name
    r_lbl <- ref_name
  }

  mirror_res <- ts_gnps_mirror_cosine(q_df, r_df, key_col = "feature", int_col = "score")
  p <- ts_plot_gnps_mirror(mirror_res, title = title, query_label = q_lbl, ref_label = r_lbl)
  list(mirror = mirror_res, plot = p)
}

.parse_curtain_highlight_genes <- function(raw_txt) {
  if (is.null(raw_txt) || length(raw_txt) == 0L) return(character(0))
  vals <- as.character(unlist(raw_txt))
  vals <- unlist(strsplit(vals, "[,;\\n\\r\\t]+"))
  vals <- unique(trimws(vals))
  vals[!is.na(vals) & nzchar(vals)]
}

.is_dark_hex_color <- function(hex_col) {
  if (!is.character(hex_col) || length(hex_col) != 1L ||
      !grepl("^#[0-9A-Fa-f]{6}$", trimws(hex_col))) {
    return(FALSE)
  }
  rgb_v <- grDevices::col2rgb(trimws(hex_col))[, 1L]
  lum <- (0.299 * rgb_v[["red"]] + 0.587 * rgb_v[["green"]] + 0.114 * rgb_v[["blue"]]) / 255
  is.finite(lum) && lum < 0.45
}

.sanitize_ph_top_n <- function(top_n) {
  val <- suppressWarnings(as.numeric(top_n)[1L])
  if (length(val) != 1L || is.na(val) || !is.finite(val)) return(25L)
  as.integer(max(5, min(100, trunc(val))))
}

.apply_curtain_theme_to_ggplot <- function(p, res_df, th, hi_genes = character(0)) {
  if (is.null(p) || is.null(th) || !is.list(th)) return(p)
  if (length(p$layers) >= 1L && inherits(p$layers[[1L]]$geom, "GeomPoint")) {
    if (is.finite(th$point_size %||% NA_real_)) p$layers[[1L]]$aes_params$size <- th$point_size
    if (is.finite(th$alpha %||% NA_real_))      p$layers[[1L]]$aes_params$alpha <- th$alpha
  }
  is_dark <- .is_dark_hex_color(th$bg_col %||% "#FFFFFF")
  if (length(hi_genes) > 0L && is.data.frame(res_df) &&
      all(c("gene", "log2FoldChange", "padj") %in% colnames(res_df))) {
    hi_df <- res_df[as.character(res_df$gene) %in% hi_genes &
                      !is.na(res_df$padj) & !is.na(res_df$log2FoldChange), , drop = FALSE]
    if (nrow(hi_df) > 0L) {
      hi_df$neg_log10_padj <- -log10(pmax(hi_df$padj, 1e-300))
      p <- p + ggplot2::geom_point(
        data = hi_df,
        ggplot2::aes(x = .data$log2FoldChange, y = .data$neg_log10_padj),
        shape = 21,
        fill = th$highlight_col %||% "#F59E0B",
        color = if (is_dark) "#F8FAFC" else "#111827",
        stroke = 1.0,
        size = max(3.4, (th$point_size %||% 1.6) * 2.1),
        inherit.aes = FALSE
      )
    }
  }
  bg <- th$bg_col %||% "#FFFFFF"
  if (is_dark) {
    bs <- th$base_size %||% 11
    p <- p + ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = bg, color = NA),
      panel.background = ggplot2::element_rect(fill = bg, color = NA),
      legend.background = ggplot2::element_rect(fill = bg, color = NA),
      legend.key = ggplot2::element_rect(fill = bg, color = NA),
      text = ggplot2::element_text(color = "#F8FAFC"),
      axis.text = ggplot2::element_text(color = "#CBD5E1"),
      plot.title = ggplot2::element_text(face = "bold", size = bs + 3, color = "#F8FAFC"),
      plot.subtitle = ggplot2::element_text(size = max(8, bs - 1), color = "#CBD5E1"),
      panel.grid.major = ggplot2::element_line(color = "#334155"),
      panel.grid.minor = ggplot2::element_line(color = "#1E293B")
    )
  } else if (!identical(toupper(bg), "#FFFFFF")) {
    p <- p + ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = bg, color = NA),
      panel.background = ggplot2::element_rect(fill = bg, color = NA)
    )
  }
  p
}

.de_viz_server <- function(input, output, session, ns, global_data, shared_rv) {

  .tr <- function(key) {
    tr <- global_data$i18n
    if (is.null(tr)) return(key)
    tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
  }
  .trl <- .tr


  # Reactive accessor for the currently displayed DE result (local to this
  # function — sibling functions read shared_rv$contrasts[[shared_rv$active_contrast]]
  # directly since they don't need req()-based reactive semantics here)
  #
  # STAT-Q1 — recalcul « live » de padj. Le résultat stocké a été calculé avec
  # une méthode de correction donnée ; si l'utilisateur en choisit une autre
  # dans le panneau Step 2, on rappelle simplement DESeq2::results() sur le dds
  # DÉJÀ ajusté (contexte mémorisé par helpers$remember_padj_ctx()) : aucun
  # DESeq() relancé, donc c'est immédiat. Seuls les contrastes DESeq2 possèdent
  # un tel contexte — pour edgeR/limma la méthode est appliquée au moment du run
  # (pas de modèle en cache à ré-interroger), on renvoie donc le résultat tel quel.
  active_de_results <- reactive({
    ac <- shared_rv$active_contrast
    req(ac, shared_rv$contrasts[[ac]])
    base_res <- shared_rv$contrasts[[ac]]

    # M13 : le moteur estampillé sur le résultat stocké. Le recalcul ci-dessous
    # RECONSTRUIT le data.frame (extract_deseq2_contrast) — et un data.frame
    # neuf ne transporte pas les attributs personnalisés : sans re-stampille,
    # le sous-titre deviendrait muet précisément quand l'utilisateur change la
    # méthode de correction.
    base_engine <- bulk_de_engine_of(base_res)

    method <- input$padj_method %||% TS_PADJ_METHOD_DEFAULT
    ctx    <- (shared_rv$de_padj_ctx %||% list())[[ac]]
    if (is.null(ctx) || identical(ctx$method, method)) return(base_res)

    tryCatch(
      bulk_de_stamp_engine(
        extract_deseq2_contrast(ctx$dds, ctx$condition_col, ctx$group_target, ctx$group_ref,
                                shrink = ctx$shrink, p_adjust_method = method),
        base_engine),
      # Repli silencieux : un échec de recalcul ne doit JAMAIS effacer un
      # résultat déjà affiché (l'utilisateur garde la version précédente).
      error = function(e) base_res
    )
  })

  # =========================================================================
  # SYNC WARNING — shared by Volcano + Heatmap tabs. Detects when the active
  # contrast's genes no longer match the CURRENT filtered_counts (Step 1 was
  # re-run after this DE pass). Defense-in-depth: mod_bulk_filter already
  # wipes shared_rv$contrasts on re-filter, but this catches any remaining
  # edge case (e.g. that safety being bypassed by a future code change)
  # instead of failing silently downstream.
  # =========================================================================
  sync_warning <- reactive({
    global_data$language  # i18n: re-evaluate the banner on language switch
    # BULK-6 (fix 2026-11-06) : déclaration PÉRIMÉE (jeu remplacé sans
    # re-déclaration) — prioritaire sur le contrôle de fraîcheur des gènes :
    # le contraste affiché/sélectionné n'a jamais été déclaré pour CE jeu.
    if (identical(shared_rv$de_decl_valid %||% TRUE, FALSE)) {
      return(.tr("Jeu de données remplacé depuis la dernière déclaration du contraste — vérifiez la variable, la référence et la cible (panneau 2), puis re-déclarez avant de lancer l'Étape 2."))
    }
    res <- tryCatch(active_de_results(), error = function(e) NULL)
    if (is.null(res) || is.null(shared_rv$filtered_counts)) return(NULL)
    total   <- nrow(res)
    present <- sum(res$gene %in% rownames(shared_rv$filtered_counts))
    pct_missing <- if (total > 0) 100 * (total - present) / total else 0
    if (pct_missing > 1) {
      .t_fmt(.tr("\u26a0\ufe0f {pct}% des g\u00e8nes du contraste '{c}' ne sont plus pr\u00e9sents dans les donn\u00e9es filtr\u00e9es actuelles. Le filtrage (\u00c9tape 1) a probablement \u00e9t\u00e9 relanc\u00e9 apr\u00e8s ce calcul \u2014 relancez l'\u00c9tape 2 pour resynchroniser."),
             pct = sprintf("%.0f", pct_missing), c = shared_rv$active_contrast)
    } else NULL
  })

  .sync_banner <- function() {
    msg <- sync_warning()
    if (is.null(msg)) return(NULL)
    # BULK-6 : le cas « déclaration périmée » embarque l'ACTION de
    # re-déclaration (règle chantier 5 : tout refus nomme la donnée manquante
    # ET le bouton qui la fournit). Le handler vit ci-dessous.
    div(class = "alert alert-danger", style = "font-size:0.82em;",
        icon("triangle-exclamation"), " ", msg,
        if (identical(shared_rv$de_decl_valid %||% TRUE, FALSE))
          tagList(
            tags$span(style = "display:inline-block;width:8px;"),
            actionButton(ns("de_redeclare"),
                         .tr("\u2713 Re-déclarer ce contraste"),
                         class = "btn-danger btn-sm")))
  }
  output$sync_warning_banner         <- renderUI({ .sync_banner() })
  output$sync_warning_banner_heatmap <- renderUI({ .sync_banner() })

  # BULK-6 : handler du bouton « Re-déclarer ce contraste » — canal EXPLICITE
  # (avec l'injection drive, le seul qui re-valide shared_rv$de_decl_valid ;
  # voir mod_bulk_de_engine.R pour la liste complète des canaux).
  observeEvent(input$de_redeclare, {
    shared_rv$de_decl_valid <- TRUE
    showNotification(
      .tr("\u2713 Contraste re-déclaré — le run utilisera la sélection affichée (variable / référence / cible du panneau 2)."),
      type = "message", duration = 6)
  }, ignoreInit = TRUE)

  # =========================================================================
  # VOLCANO — static (export) + optional interactive (plotly, native tooltip)
  # + A-PM-06 Curtain named themes, highlight callouts & JSON session I/O
  # =========================================================================
  # Up/Down/NS are FIXED semantic roles (not an arbitrary N-level grouping),
  # so this reuses bulk_role_colors() with manual overrides controlled by the
  # floating PiP Palette (`shared_rv$manual_role_colors`) or active Curtain theme.
  volcano_curtain_theme <- reactive({
    th_id <- trimws(as.character(input$volcano_named_theme %||% "")[1L])
    if (!nzchar(th_id) || !exists("ts_volcano_theme_get", mode = "function")) return(NULL)
    ts_volcano_theme_get(th_id)
  })

  curtain_highlight_genes <- reactive({
    .parse_curtain_highlight_genes(input$volcano_highlight_genes)
  })

  volcano_role_colors <- reactive({
    pal <- shared_rv$bulk_palette %||% "default"
    ov <- shared_rv$manual_role_colors
    manual_vec <- if (identical(pal, "manual")) {
      c(Up = ov[["Up"]] %||% "#E74C3C",
        Down = ov[["Down"]] %||% "#2980B9",
        NS = ov[["NS"]] %||% "#BDC3C7")
    } else NULL
    cols <- bulk_role_colors(pal, manual_vec)
    th_id <- trimws(as.character(input$volcano_named_theme %||% "")[1L])
    if (!identical(pal, "manual") && nzchar(th_id) &&
        exists("ts_volcano_theme_get", mode = "function") &&
        (identical(pal, "default") || !identical(th_id, "curtain_default"))) {
      th <- ts_volcano_theme_get(th_id)
      cols[["Up"]]   <- th$up_col
      cols[["Down"]] <- th$down_col
      cols[["NS"]]   <- th$ns_col
    }
    if (!is.null(ov) && length(ov) > 0L) {
      for (k in intersect(names(ov), names(cols))) {
        if (nzchar(ov[[k]]) && grepl("^#[0-9A-Fa-f]{6}$", ov[[k]])) cols[[k]] <- ov[[k]]
      }
    }
    cols
  })

  # Step-3.0: mirror resolved role colors → used by report Rmd and R script
  observe({
    shared_rv$volcano_role_colors <- tryCatch(volcano_role_colors(), error = function(e) NULL)
  })

  # Human-readable DE engine label for the statistical subtitles (PLOT-Q3).
  # M13 (2026-10-17) : lit le moteur ESTAMPILLÉ SUR LE RÉSULTAT affiché, jamais
  # `input$de_engine` — celui-ci n'est que la sélection courante du panneau, et
  # elle ne décrit le contraste que par coïncidence : le panneau pairwise
  # dispatche sur `input$ap_engine`, et le mode exploratoire sans réplicat
  # impose "edger". Lire la sélection revenait à réécrire le passé dès qu'on
  # changeait le select après le run. Moteur inconnu (contraste restauré d'une
  # session antérieure) ⇒ "" ⇒ le sous-titre OMET le moteur au lieu de deviner.
  .engine_label <- function() {
    bulk_de_active_engine_label(shared_rv$contrasts, shared_rv$active_contrast)
  }

  volcano_plot <- reactive({
    global_data$language                     # i18n trigger
    res_df <- active_de_results()
    req(res_df)
    rc <- volcano_role_colors()
    th <- volcano_curtain_theme()
    cur_hi <- curtain_highlight_genes()
    hi_g <- unique(c(table_de_selected_genes(), drilldown_gene() %||% character(0), cur_hi))
    eff_theme <- if (!is.null(th) && nzchar(th$plot_theme %||% "")) th$plot_theme else (input$plot_theme %||% TS_THEME_DEFAULT)
    eff_base  <- if (!is.null(th) && is.finite(th$base_size %||% NA_real_)) th$base_size else (input$base_size %||% TS_BASE_SIZE_DEFAULT)
    p <- plot_volcano_bulk(
      res_df,
      lfc_thresh = input$lfc_thresh,
      padj_thresh = input$padj_thresh,
      up_color = rc[["Up"]],
      down_color = rc[["Down"]],
      ns_color = rc[["NS"]],
      engine = .engine_label(),
      theme_choice = eff_theme,
      base_size = eff_base,
      tr = .tr_fn(global_data),
      highlight_genes = if (length(hi_g) > 0L) hi_g else NULL
    )
    .apply_curtain_theme_to_ggplot(p, res_df, th, cur_hi)
  })
  output$plot_volcano <- renderPlot({ volcano_plot() })

  output$volcano_container <- renderUI({
    if (isTRUE(input$volcano_gpu_canvas) &&
        exists("ts_webgl_volcano_plotly", mode = "function") &&
        requireNamespace("plotly", quietly = TRUE)) {
      plotly::plotlyOutput(ns("plot_volcano_gpu_gl"), height = "650px")
    } else if (isTRUE(input$volcano_gpu_canvas) &&
               exists("ts_plotomics_available", mode = "function") &&
               ts_plotomics_available()) {
      plotomics::volcanoOutput(ns("plot_volcano_gpu"), height = "650px")
    } else if (isTRUE(input$volcano_interactive)) {
      plotly::plotlyOutput(ns("plot_volcano_ly"), height = "650px")
    } else {
      plotOutput(ns("plot_volcano"), height = "650px", click = ns("volcano_click"))
    }
  })

  if (requireNamespace("plotly", quietly = TRUE)) {
    output$plot_volcano_gpu_gl <- plotly::renderPlotly({
      req(isTRUE(input$volcano_gpu_canvas), active_de_results())
      rc <- volcano_role_colors()
      th <- volcano_curtain_theme()
      res_df <- active_de_results()
      p_gl <- ts_webgl_volcano_plotly(
        res_df,
        lfc_thresh = input$lfc_thresh %||% 1,
        padj_thresh = input$padj_thresh %||% 0.05,
        colors = rc,
        label_top_n = 12L,
        height = 650L
      )
      hi_g <- unique(c(table_de_selected_genes(), drilldown_gene() %||% character(0), curtain_highlight_genes()))
      if (length(hi_g) > 0L && is.data.frame(res_df) &&
          all(c("gene", "log2FoldChange", "padj") %in% colnames(res_df))) {
        hi_df <- res_df[as.character(res_df$gene) %in% hi_g &
                          !is.na(res_df$padj) & !is.na(res_df$log2FoldChange), , drop = FALSE]
        if (nrow(hi_df) > 0L) {
          hi_df$neg_log10_padj <- -log10(pmax(hi_df$padj, 1e-300))
          hi_col <- if (!is.null(th)) (th$highlight_col %||% "#F59E0B") else "#F59E0B"
          fg_hi  <- if (!is.null(th) && .is_dark_hex_color(th$bg_col %||% "#FFFFFF")) "#F8FAFC" else "#1E293B"
          p_gl <- plotly::add_trace(
            p_gl,
            data = hi_df,
            x = ~log2FoldChange,
            y = ~neg_log10_padj,
            type = "scattergl",
            mode = "markers+text",
            name = .tr("Gènes surlignés"),
            text = ~gene,
            textposition = "top center",
            textfont = list(size = 10, color = fg_hi),
            marker = list(symbol = "circle-open", color = hi_col, size = 11,
                          line = list(color = hi_col, width = 2)),
            hovertext = ~paste0("<b>", gene, "</b><br>log2FC: ", round(log2FoldChange, 3)),
            hoverinfo = "text",
            inherit = FALSE
          )
        }
      }
      if (!is.null(th)) {
        bg_col <- th$bg_col %||% "#FFFFFF"
        fg_col <- if (.is_dark_hex_color(bg_col)) "#F8FAFC" else "#1E293B"
        p_gl <- plotly::layout(
          p_gl,
          paper_bgcolor = bg_col,
          plot_bgcolor = bg_col,
          font = list(size = th$base_size %||% 11, color = fg_col)
        )
      }
      p_gl
    })
  }

  if (requireNamespace("plotomics", quietly = TRUE)) {
    output$plot_volcano_gpu <- plotomics::renderVolcano({
      req(isTRUE(input$volcano_gpu_canvas), active_de_results())
      ts_plotomics_volcano(
        active_de_results(),
        lfc_thresh = input$lfc_thresh %||% 1,
        padj_thresh = input$padj_thresh %||% 0.05,
        label_top_n = 12L,
        height = 650L
      )
    })
  }

  volcano_data <- reactive({
    req(active_de_results())
    res <- active_de_results()
    res <- res[!is.na(res$padj), , drop = FALSE]
    lfc <- input$lfc_thresh
    pval <- input$padj_thresh
    res$status <- dplyr::case_when(
      res$padj < pval & res$log2FoldChange >  lfc ~ "Up",
      res$padj < pval & res$log2FoldChange < -lfc ~ "Down",
      TRUE ~ "NS"
    )
    res
  })

  if (requireNamespace("plotly", quietly = TRUE)) {
    output$plot_volcano_ly <- plotly::renderPlotly({
      req(volcano_data())
      res <- volcano_data()
      lfc <- input$lfc_thresh; pval <- input$padj_thresh
      color_map <- volcano_role_colors()
      th <- volcano_curtain_theme()
      pt_sz <- if (!is.null(th) && is.finite(th$point_size %||% NA_real_)) round(th$point_size * 4, 1) else 6
      pt_al <- if (!is.null(th) && is.finite(th$alpha %||% NA_real_)) th$alpha else 0.75
      bg_col <- if (!is.null(th)) (th$bg_col %||% "#FFFFFF") else "#FFFFFF"
      fg_col <- if (.is_dark_hex_color(bg_col)) "#F8FAFC" else "#1E293B"
      hi_col <- if (!is.null(th)) (th$highlight_col %||% "#F59E0B") else "#F59E0B"

      # STAT-Q2 : texte de survol (ajoute SE: <lfcSE> quand DESeq2 l'a fourni —
      # jamais pour edgeR/limma). Voir .de_volcano_hover() en tête de fichier.
      res <- .de_volcano_hover(res)

      p_ly <- plotly::plot_ly(
        data = res, x = ~log2FoldChange, y = ~-log10(padj + 1e-300),
        source = ns("volcano_ly"), customdata = ~gene,
        type = "scatter", mode = "markers",
        marker = list(color = ~color_map[status], size = pt_sz, opacity = pt_al, line = list(width = 0)),
        hovertext = ~hover,
        hoverinfo = "text"
      )
      hi_g <- unique(c(table_de_selected_genes(), drilldown_gene() %||% character(0), curtain_highlight_genes()))
      if (length(hi_g) > 0L) {
        hi_df <- res[as.character(res$gene) %in% hi_g, , drop = FALSE]
        if (nrow(hi_df) > 0L) {
          p_ly <- plotly::add_trace(
            p_ly,
            data = hi_df,
            x = ~log2FoldChange,
            y = ~-log10(padj + 1e-300),
            type = "scatter",
            mode = "markers+text",
            text = ~gene,
            textposition = "top center",
            textfont = list(size = 10, color = fg_col),
            marker = list(symbol = "circle-open", color = hi_col, size = 11,
                          line = list(color = hi_col, width = 2)),
            hovertext = ~hover,
            hoverinfo = "text",
            showlegend = FALSE,
            inherit = FALSE
          )
        }
      }
      p_ly |>
        plotly::layout(
          title  = paste("Volcano —", shared_rv$active_contrast %||% ""),
          paper_bgcolor = bg_col,
          plot_bgcolor = bg_col,
          font = list(size = if (!is.null(th)) (th$base_size %||% 11) else 11, color = fg_col),
          xaxis  = list(title = "Log2 Fold Change", zeroline = TRUE),
          yaxis  = list(title = "-log10(P-adj)"),
          shapes = list(
            list(type = "line", x0 = lfc, x1 = lfc, y0 = 0, y1 = 1, yref = "paper",
                line = list(dash = "dot", color = unname(color_map[["Up"]]), width = 1)),
            list(type = "line", x0 = -lfc, x1 = -lfc, y0 = 0, y1 = 1, yref = "paper",
                line = list(dash = "dot", color = unname(color_map[["Down"]]), width = 1)),
            list(type = "line", x0 = min(res$log2FoldChange, na.rm = TRUE),
                x1 = max(res$log2FoldChange, na.rm = TRUE),
                y0 = -log10(pval), y1 = -log10(pval),
                line = list(dash = "dot", color = "#7F8C8D", width = 1))
          ),
          showlegend = FALSE
        )
    })
  }

  output$dl_volcano_png <- downloadHandler(
    # PLOT-S5 — `volcano_export_fmt` etait un controle MORT : declare dans l'UI
    # mais jamais lu, et l'extension `.png` codee en dur ici faisait qu'un choix
    # "PDF" produisait quand meme un PNG. Le format pilote desormais le fichier
    # ET le device, comme MA-Plot juste en dessous.
    filename = function() paste0("volcano_", shared_rv$active_contrast, "_", Sys.Date(),
                                 ".", input$volcano_export_fmt %||% "png"),
    content  = function(file) ts_export_plot(file, volcano_plot(), width = 8, height = 6,
                                             dpi = 300,
                                             format = input$volcano_export_fmt %||% "png")
  )

  volcano_session_status_rv <- reactiveVal(NULL)

  output$volcano_session_status_ui <- renderUI({
    global_data$language
    st <- volcano_session_status_rv()
    if (is.null(st)) return(NULL)
    if (isTRUE(st$is_error)) {
      return(div(class = "alert alert-danger py-1 px-2 small mb-2", st$message))
    }
    app_txt <- if (length(st$applied) > 0L) paste(st$applied, collapse = ", ") else "-"
    skp_txt <- if (length(st$skipped) > 0L) paste(st$skipped, collapse = " ; ") else .tr("Aucun")
    div(
      class = "alert alert-info py-1 px-2 small mb-2",
      tags$strong(.tr("Session Volcano JSON restaurée : ")),
      sprintf("%s [%s] | %s [%s]",
              .tr("Appliqué :"), app_txt,
              .tr("Ignoré :"), skp_txt)
    )
  })

  output$dl_volcano_session_json <- downloadHandler(
    filename = function() {
      c_nm <- gsub("[^A-Za-z0-9_.-]+", "_", shared_rv$active_contrast %||% "volcano")
      paste0("curtain_volcano_", c_nm, "_", Sys.Date(), ".json")
    },
    content = function(file) {
      req(exists("ts_volcano_session_serialize", mode = "function"),
          exists("ts_volcano_session_save_json", mode = "function"))
      de_df <- tryCatch(active_de_results(), error = function(e) NULL)
      sess_obj <- ts_volcano_session_serialize(
        contrast_name = shared_rv$active_contrast %||% "",
        lfc_thresh = input$lfc_thresh %||% 1,
        padj_thresh = input$padj_thresh %||% 0.05,
        theme_id = input$volcano_named_theme %||% "curtain_default",
        highlight_genes = curtain_highlight_genes(),
        selected_gene = drilldown_gene() %||% "",
        plot_title = paste("Volcano —", shared_rv$active_contrast %||% ""),
        interactive = isTRUE(input$volcano_interactive),
        de_df = de_df
      )
      ts_volcano_session_save_json(sess_obj, file, allowed_roots = dirname(file))
    }
  )

  observeEvent(input$volcano_session_json_upload, {
    fi <- input$volcano_session_json_upload
    req(fi, fi$datapath, file.exists(fi$datapath))
    req(exists("ts_volcano_session_load_json", mode = "function"),
        exists("ts_volcano_session_apply", mode = "function"))
    sess_obj <- tryCatch(
      ts_volcano_session_load_json(fi$datapath, allowed_roots = dirname(fi$datapath)),
      error = function(e) e
    )
    if (inherits(sess_obj, "error")) {
      msg <- conditionMessage(sess_obj)
      volcano_session_status_rv(list(is_error = TRUE, message = msg))
      showNotification(msg, type = "error", duration = 6)
      return()
    }
    de_df <- tryCatch(active_de_results(), error = function(e) NULL)
    avail_g <- if (is.data.frame(de_df) && "gene" %in% colnames(de_df)) {
      as.character(de_df$gene)
    } else if (!is.null(shared_rv$filtered_counts) && !is.null(rownames(shared_rv$filtered_counts))) {
      rownames(shared_rv$filtered_counts)
    } else {
      character(0)
    }
    avail_c <- names(shared_rv$contrasts) %||% character(0)
    plan <- ts_volcano_session_apply(sess_obj, available_genes = avail_g, available_contrasts = avail_c)
    vals <- plan$values

    updateNumericInput(session, "lfc_thresh", value = vals$lfc_thresh)
    updateNumericInput(session, "padj_thresh", value = vals$padj_thresh)
    updateSelectInput(session, "volcano_named_theme", selected = vals$theme_id)
    updateCheckboxInput(session, "volcano_interactive", value = isTRUE(vals$interactive))
    hi_str <- paste(vals$highlight_genes %||% character(0), collapse = ", ")
    updateTextInput(session, "volcano_highlight_genes", value = hi_str)

    if ("contrast_name" %in% plan$applied && nzchar(vals$contrast_name %||% "")) {
      shared_rv$active_contrast <- vals$contrast_name
      updateSelectInput(session, "active_contrast_view", selected = vals$contrast_name)
      updateSelectInput(session, "active_contrast_sticky", selected = vals$contrast_name)
    }
    if ("selected_gene" %in% plan$applied && nzchar(vals$selected_gene %||% "")) {
      drilldown_gene(vals$selected_gene)
      updateSelectizeInput(session, "volcano_drilldown_gene", selected = vals$selected_gene)
    }

    volcano_session_status_rv(list(
      is_error = FALSE,
      applied = plan$applied,
      skipped = plan$skipped
    ))
    note_msg <- sprintf(
      "%s (%d) | %s (%d)",
      .tr("Session Volcano JSON restaurée — appliqués :"), length(plan$applied),
      .tr("ignorés :"), length(plan$skipped)
    )
    showNotification(note_msg, type = if (length(plan$skipped) > 0L) "warning" else "message", duration = 5)
  })

  observeEvent(global_data$language, {
    cur_th <- isolate(input$volcano_named_theme) %||% "curtain_default"
    updateSelectInput(
      session, "volcano_named_theme",
      label = .tr("Thème Curtain"),
      choices = stats::setNames(
        c("curtain_default", "nature_clean", "dark_slate", "high_contrast_cb", "pastel_minimal"),
        c(.tr("Curtain par défaut"),
          .tr("Nature épuré"),
          .tr("Ardoise sombre"),
          .tr("Contraste élevé (daltonisme)"),
          .tr("Pastel minimal"))
      ),
      selected = cur_th
    )
    updateTextInput(session, "volcano_highlight_genes", label = .tr("Gènes surlignés (Curtain)"))
  }, ignoreInit = TRUE)

  # ── F-02 : Curtain-Style Volcano -> Replicate Distribution Drilldown ─────
  drilldown_gene <- reactiveVal(NULL)

  observeEvent(active_de_results(), {
    df <- active_de_results()
    if (is.null(df) || nrow(df) == 0L || !"gene" %in% names(df)) return()
    ord <- if ("padj" %in% names(df)) order(df$padj, na.last = TRUE) else seq_len(nrow(df))
    genes <- unique(as.character(df$gene[ord]))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    cur <- isolate(drilldown_gene())
    sel <- if (!is.null(cur) && cur %in% genes) cur else ""
    updateSelectizeInput(session, "volcano_drilldown_gene",
                         choices = c("", genes), selected = sel, server = TRUE)
  }, ignoreNULL = FALSE)

  observeEvent(input$volcano_click, {
    req(active_de_results(), input$volcano_click)
    df <- active_de_results()
    df <- df[!is.na(df$padj) & !is.na(df$log2FoldChange), , drop = FALSE]
    if (nrow(df) == 0L) return()
    df$neg_log10_padj <- -log10(pmax(df$padj, 1e-300))
    hit <- shiny::nearPoints(df, input$volcano_click,
                             xvar = "log2FoldChange", yvar = "neg_log10_padj",
                             threshold = 15, maxpoints = 1L)
    if (nrow(hit) >= 1L && nzchar(hit$gene[1L] %||% "")) {
      g <- as.character(hit$gene[1L])
      drilldown_gene(g)
      updateSelectizeInput(session, "volcano_drilldown_gene", selected = g)
    }
  })

  observe({
    req(isTRUE(input$volcano_interactive))
    ev <- tryCatch(plotly::event_data("plotly_click", source = ns("volcano_ly")),
                   error = function(e) NULL)
    if (!is.null(ev) && nrow(ev) >= 1L && "customdata" %in% names(ev)) {
      g <- as.character(ev$customdata[1L])
      if (!is.na(g) && nzchar(g)) {
        drilldown_gene(g)
        updateSelectizeInput(session, "volcano_drilldown_gene", selected = g)
      }
    }
  })

  observeEvent(input$volcano_drilldown_gene, {
    g <- trimws(as.character(input$volcano_drilldown_gene %||% ""))
    if (nzchar(g)) drilldown_gene(g)
  }, ignoreInit = TRUE)

  observeEvent(input$volcano_drilldown_close, {
    drilldown_gene(NULL)
    updateSelectizeInput(session, "volcano_drilldown_gene", selected = "")
  })

  observeEvent(input$volcano_drilldown_pin, {
    g <- drilldown_gene()
    req(g, nzchar(g))
    global_data$gene_scratchpad <- ts_scratchpad_add(
      global_data$gene_scratchpad, g,
      source = "bulk_volcano_drilldown", label = shared_rv$active_contrast %||% "DE"
    )
    showNotification(
      sprintf("%s %s -> %s (%d)", "\U0001f4cc", g, .tr("Panier"),
              length(global_data$gene_scratchpad$genes)),
      type = "message", duration = 3
    )
  })

  .drilldown_matrix_for <- function(g) {
    if (!is.null(shared_rv$vst_mat) && !is.null(rownames(shared_rv$vst_mat)) &&
        g %in% rownames(shared_rv$vst_mat)) {
      return(list(mat = shared_rv$vst_mat, is_vst = TRUE))
    }
    if (!is.null(shared_rv$filtered_counts) && !is.null(rownames(shared_rv$filtered_counts)) &&
        g %in% rownames(shared_rv$filtered_counts)) {
      return(list(mat = shared_rv$filtered_counts, is_vst = FALSE))
    }
    list(mat = shared_rv$vst_mat, is_vst = TRUE)
  }

  .drilldown_plot_obj <- reactive({
    global_data$language
    g <- drilldown_gene()
    req(g, nzchar(g))
    df <- active_de_results()
    de_row <- if (!is.null(df) && "gene" %in% names(df)) {
      df[df$gene == g, , drop = FALSE][1L, , drop = FALSE]
    } else NULL
    src <- .drilldown_matrix_for(g)
    meta <- if (!is.null(global_data$bulk_obj)) global_data$bulk_obj$metadata else NULL
    grp_col <- shared_rv$active_condition_col
    style_val <- input$volcano_drilldown_style %||% "violin"
    if (!(style_val %in% c("violin", "box", "bar", "beeswarm"))) style_val <- "violin"
    y_lbl <- if (isTRUE(src$is_vst)) NULL else .tr("Intensité / Comptages filtrés")
    plot_volcano_replicate_drilldown(
      vst_mat      = src$mat,
      metadata     = meta,
      gene         = g,
      group_col    = grp_col,
      de_row       = de_row,
      theme_choice = input$plot_theme %||% TS_THEME_DEFAULT,
      base_size    = input$base_size %||% TS_BASE_SIZE_DEFAULT,
      tr           = .tr_fn(global_data),
      style        = style_val,
      y_label      = y_lbl
    )
  })

  output$plot_volcano_drilldown <- renderPlot({
    .drilldown_plot_obj()
  })

  output$dl_volcano_drilldown_png <- downloadHandler(
    filename = function() {
      g <- gsub("[^A-Za-z0-9_.-]+", "_", drilldown_gene() %||% "feature")
      paste0("volcano_drilldown_", g, "_", Sys.Date(), ".png")
    },
    content = function(file) {
      p <- .drilldown_plot_obj()
      ts_export_plot(file, p, width = 7, height = 4.5, dpi = 300, format = "png")
    }
  )

  output$dl_volcano_drilldown_csv <- downloadHandler(
    filename = function() {
      g <- gsub("[^A-Za-z0-9_.-]+", "_", drilldown_gene() %||% "feature")
      paste0("volcano_drilldown_", g, "_", Sys.Date(), ".csv")
    },
    content = function(file) {
      g <- drilldown_gene()
      if (is.null(g) || !nzchar(g)) {
        utils::write.csv(data.frame(), file, row.names = FALSE)
        return(invisible(NULL))
      }
      src <- .drilldown_matrix_for(g)
      meta <- if (!is.null(global_data$bulk_obj)) global_data$bulk_obj$metadata else NULL
      stats <- summarize_volcano_replicate_stats(
        src$mat, meta, g, group_col = shared_rv$active_condition_col
      )
      if (!is.null(stats) && is.data.frame(stats$samples_df)) {
        out_df <- stats$samples_df
        out_df$feature <- g
        out_df <- out_df[, c("feature", "sample", "group", "expr"), drop = FALSE]
        utils::write.csv(out_df, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  output$volcano_drilldown_card <- renderUI({
    global_data$language
    g <- drilldown_gene()
    if (is.null(g) || !nzchar(g)) return(NULL)
    df <- active_de_results()
    de_row <- if (!is.null(df) && "gene" %in% names(df)) df[df$gene == g, , drop = FALSE] else NULL
    lfc <- if (!is.null(de_row) && nrow(de_row) >= 1L) de_row$log2FoldChange[1L] else NA_real_
    padj_v <- if (!is.null(de_row) && nrow(de_row) >= 1L) de_row$padj[1L] else NA_real_
    lfc_th <- input$lfc_thresh %||% 1
    p_th   <- input$padj_thresh %||% 0.05
    status_lbl <- if (!is.na(padj_v) && !is.na(lfc) && padj_v < p_th && lfc > lfc_th) {
      "Up"
    } else if (!is.na(padj_v) && !is.na(lfc) && padj_v < p_th && lfc < -lfc_th) {
      "Down"
    } else "NS"
    badge_cls <- switch(status_lbl, Up = "bg-danger", Down = "bg-primary", "bg-secondary")

    src <- .drilldown_matrix_for(g)
    stats <- summarize_volcano_replicate_stats(
      src$mat,
      if (!is.null(global_data$bulk_obj)) global_data$bulk_obj$metadata else NULL,
      g,
      group_col = shared_rv$active_condition_col
    )
    summary_badges <- if (!is.null(stats) && nrow(stats$summary_df) > 0L) {
      div(
        class = "d-flex flex-wrap gap-2 mt-2",
        lapply(seq_len(nrow(stats$summary_df)), function(i) {
          r <- stats$summary_df[i, ]
          na_sfx <- if ("n_missing" %in% names(r) && !is.na(r$n_missing) && r$n_missing > 0L) {
            sprintf(" (%d NA)", r$n_missing)
          } else ""
          val_txt <- if (r$n == 0L) {
            "NA"
          } else if (is.finite(r$sd)) {
            sprintf("%.2f \u00b1 %.2f", r$mean, r$sd)
          } else {
            sprintf("%.2f", r$mean)
          }
          tags$span(
            class = "badge bg-light text-dark border",
            sprintf("%s: n=%d%s | %s", r$group, r$n, na_sfx, val_txt)
          )
        })
      )
    } else NULL

    cur_style <- isolate(input$volcano_drilldown_style) %||% "violin"
    style_choices <- stats::setNames(
      c("violin", "box", "bar", "beeswarm"),
      c(.tr("Violon"), .tr("Boîte"), .tr("Barres"), .tr("Essaim"))
    )

    div(
      id = ns("volcano_drilldown_card_box"),
      class = "card border-info mt-3 mb-2 shadow-sm",
      div(
        class = "card-header d-flex justify-content-between align-items-center py-2 bg-light flex-wrap gap-1",
        div(
          class = "d-flex align-items-center gap-2 flex-wrap",
          tags$strong(g),
          tags$span(class = paste("badge", badge_cls), status_lbl),
          if (!is.na(lfc)) tags$span(class = "small text-muted", sprintf("log2FC: %.2f", lfc)),
          if (!is.na(padj_v)) tags$span(class = "small text-muted", sprintf("padj: %.2e", padj_v))
        ),
        div(
          class = "d-flex align-items-center gap-1 flex-wrap",
          tags$div(
            style = "width: 105px; margin-bottom: -14px;",
            selectInput(ns("volcano_drilldown_style"), NULL,
                        choices = style_choices, selected = cur_style, width = "105px")
          ),
          downloadButton(ns("dl_volcano_drilldown_png"), "PNG",
                         class = "btn-xs btn-outline-secondary"),
          downloadButton(ns("dl_volcano_drilldown_csv"), "CSV",
                         class = "btn-xs btn-outline-secondary"),
          actionButton(ns("volcano_drilldown_pin"), paste0("\U0001f4cc ", .tr("Panier")),
                       class = "btn-xs btn-outline-primary"),
          actionButton(ns("volcano_drilldown_close"), "\u2715",
                       class = "btn-xs btn-outline-secondary")
        )
      ),
      div(
        class = "card-body p-2",
        plotOutput(ns("plot_volcano_drilldown"), height = "300px"),
        summary_badges
      )
    )
  })

  # =========================================================================
  # MA-PLOT — static (export) + optional interactive (plotly, native tooltip)
  # =========================================================================
  # Reuses the SAME role-color picker as Volcano (Up = "significant" here,
  # NS unchanged) — one fewer control to keep in sync, see helpText on the
  # MA-Plot tab pointing back to Volcano.
  ma_plot <- reactive({
    global_data$language                     # i18n trigger
    req(active_de_results())
    rc <- volcano_role_colors()
    hi_g <- unique(c(table_de_selected_genes(), drilldown_gene() %||% character(0)))
    plot_ma_bulk(active_de_results(), lfc_thresh = input$lfc_thresh, padj_thresh = input$padj_thresh,
                sig_color = rc[["Up"]], ns_color = rc[["NS"]],
                engine = .engine_label(),
                theme_choice = input$plot_theme %||% TS_THEME_DEFAULT,
                base_size    = input$base_size %||% TS_BASE_SIZE_DEFAULT,
                tr = .tr_fn(global_data),
                highlight_genes = if (length(hi_g) > 0L) hi_g else NULL)
  })
  output$plot_ma <- renderPlot({ ma_plot() })

  output$ma_container <- renderUI({
    if (isTRUE(input$ma_interactive)) plotly::plotlyOutput(ns("plot_ma_ly"), height = "650px")
    else plotOutput(ns("plot_ma"), height = "650px")
  })

  ma_data <- reactive({
    req(active_de_results())
    res <- active_de_results()
    res <- res[!is.na(res$padj) & !is.na(res$baseMean), , drop = FALSE]
    lfc <- input$lfc_thresh
    pval <- input$padj_thresh
    res$sig <- res$padj < pval & abs(res$log2FoldChange) > lfc
    res
  })

  if (requireNamespace("plotly", quietly = TRUE)) {
    output$plot_ma_ly <- plotly::renderPlotly({
      global_data$language                     # i18n trigger
      req(ma_data())
      tr <- .tr_fn(global_data)
      res <- ma_data()
      rc <- volcano_role_colors()

      plotly::plot_ly(
        data = res, x = ~log10(baseMean + 1), y = ~log2FoldChange,
        type = "scatter", mode = "markers",
        marker = list(color = ~ifelse(sig, rc[["Up"]], rc[["NS"]]), size = 6, opacity = 0.7, line = list(width = 0)),
        hovertext = ~paste0("<b>", gene, "</b><br>BaseMean: ", round(baseMean, 1),
                            "<br>Log2FC: ", round(log2FoldChange, 3),
                            "<br>padj: ", format(padj, scientific = TRUE, digits = 2)),
        hoverinfo = "text"
      ) |>
        plotly::layout(
          title = paste("MA-Plot —", shared_rv$active_contrast %||% ""),
          xaxis = list(title = tr("Log10(Expression Moyenne + 1)")),
          yaxis = list(title = tr("Log2 Fold Change")),
          shapes = list(list(type = "line", x0 = 0, x1 = max(log10(res$baseMean + 1)), y0 = 0, y1 = 0,
                             line = list(color = "grey30", width = 1))),
          showlegend = FALSE
        )
    })
  }

  output$dl_ma_png <- downloadHandler(
    filename = function() paste0("ma_plot_", shared_rv$active_contrast, "_", Sys.Date(),
                                 ".", input$ma_export_fmt %||% "png"),
    # PLOT-S5 — le format pilote directement `device` : la branche if/else
    # historique (pdf vs reste) ne connaissait que png/pdf, elle ignorait "svg".
    # `dpi` est sans effet sur un device vectoriel (ggsave l'accepte et
    # l'ignore) : le passer inconditionnellement ne change rien au PDF.
    content  = function(file) ts_export_plot(file, ma_plot(), width = 8, height = 6,
                                             dpi = 300,
                                             format = input$ma_export_fmt %||% "png")
  )

  # =========================================================================
  # HEATMAP — defensive rewrite
  # =========================================================================
  # Hardened against the "objet 'res' introuvable" class of crash during the
  # pairwise auto-pipeline's tab flip: active_de_results() is resolved inside
  # tryCatch() so an absent/mismatched contrast short-circuits via req(NULL)
  # instead of propagating a raw error, every threshold input is null-safe,
  # and no bare symbol is ever referenced outside its local scope.
  heatmap_genes <- reactive({
    req(shared_rv$vst_mat)
    res <- tryCatch(active_de_results(), error = function(e) NULL)
    req(res)                                   # short-circuit if no DE result yet
    if (!"padj" %in% colnames(res)) return(character(0))
    res <- res[!is.na(res$padj), , drop = FALSE]
    req(nrow(res) > 0)

    # ── Directional subset (BingleSeq-style: Tous/Sig/Up/Down/Non-sig) ────
    # Applied BEFORE ranking by p-adj, on the CURRENT lfc/padj thresholds —
    # consistent with Volcano/MA-plot which already read the same inputs.
    dir_choice <- input$heatmap_direction %||% "all"
    lfc  <- input$lfc_thresh  %||% 1
    pval <- input$padj_thresh %||% 0.05
    is_sig <- !is.na(res$padj) & res$padj < pval & abs(res$log2FoldChange) > lfc
    res <- switch(dir_choice,
      sig  = res[is_sig, , drop = FALSE],
      up   = res[is_sig & res$log2FoldChange > 0, , drop = FALSE],
      down = res[is_sig & res$log2FoldChange < 0, , drop = FALSE],
      ns   = res[!is_sig, , drop = FALSE],
      res  # "all" — unchanged, original behaviour
    )
    validate(need(nrow(res) > 0,
                  .tr("Aucun g\u00e8ne dans ce sous-ensemble (Up/Down/Sig/Non-sig) avec les seuils actuels.")))

    ranked_genes <- res$gene[order(res$padj)]
    valid_genes  <- intersect(ranked_genes, rownames(shared_rv$vst_mat))
    genes        <- head(valid_genes, input$heatmap_top_n %||% 30)
    validate(need(
      length(genes) >= 2,
      .t_fmt(.tr("Pas assez de g\u00e8nes communs entre le contraste actif et la matrice VST actuelle ({n} trouv\u00e9s). Relancez l'\u00e9tape 2 (DE) apr\u00e8s tout changement de filtrage."),
             n = length(valid_genes))
    ))
    genes
  })

  # ── Manual palette: own picker, keyed to heatmap_annot's levels — kept
  #    SEPARATE from PCA/QC pickers since heatmap_annot may point to yet
  #    another metadata column. Same shared_rv$bulk_palette MODE (Step 1
  #    sidebar) decides whether "Manuel" is active app-wide.
  manual_heatmap_levels <- reactive({
    req(global_data$bulk_obj$metadata, input$heatmap_annot)
    req(nzchar(input$heatmap_annot))
    lvls <- sort(unique(stats::na.omit(as.character(global_data$bulk_obj$metadata[[input$heatmap_annot]]))))
    req(length(lvls) > 0)
    lvls
  })

  heatmap_manual_colors <- reactive({
    if (!identical(shared_rv$bulk_palette, "manual")) return(NULL)
    lvls <- tryCatch(manual_heatmap_levels(), error = function(e) character(0))
    if (length(lvls) == 0) return(NULL)
    mc <- global_data$global_manual_colors
    if (is.null(mc) || !length(mc)) return(NULL)
    stats::setNames(rep_len(unname(as.character(mc)), length(lvls)), lvls)
  })

  # Statistical subtitle for the heatmap (PLOT-Q3) — same Up/Down/tested +
  # thresholds contract as Volcano/MA, computed from the SAME active contrast
  # and the SAME live input thresholds, so all three panels of a contrast
  # always agree.
  .heatmap_stat_subtitle <- function() {
    res <- tryCatch(active_de_results(), error = function(e) NULL)
    if (is.null(res) || !all(c("padj", "log2FoldChange") %in% names(res))) return(NULL)
    lfc <- input$lfc_thresh %||% 1
    pv  <- input$padj_thresh %||% 0.05
    ok  <- !is.na(res$padj)
    n_up   <- sum(ok & res$padj < pv & res$log2FoldChange >  lfc)
    n_down <- sum(ok & res$padj < pv & res$log2FoldChange < -lfc)
    # M13 : le moteur est OMIS quand il est inconnu — sinon on obtiendrait un
    # séparateur orphelin (« … —  (padj<… ) »), la même classe de piège que le
    # préfixe orphelin de `paste0("x", character(0))`.
    eng <- .engine_label()
    tail <- if (nzchar(eng)) sprintf(" — %s (padj<%.2g, |log2FC|>%.2g)", eng, pv, lfc)
            else sprintf(" (padj<%.2g, |log2FC|>%.2g)", pv, lfc)
    sprintf(.tr("%d Up · %d Down · %d testés%s"), n_up, n_down, sum(ok), tail)
  }

  .heatmap_obj <- function() {
    global_data$language                     # i18n trigger
    genes <- heatmap_genes()
    vst_mat <- shared_rv$vst_mat
    if (exists("ts_capability_badge_info", mode = "function") &&
        !is.null(vst_mat) && length(genes) > 0L) {
      info <- ts_capability_badge_info(
        "bulk_heatmap_de",
        n_rows = length(genes),
        n_cols = ncol(vst_mat),
        storage = "in_memory",
        ram_storage = "dense_double"
      )
      shiny::validate(shiny::need(isTRUE(info$allowed), info$reason))
    }
    annot <- if (nzchar(input$heatmap_annot %||% "")) input$heatmap_annot else NULL
    pal   <- shared_rv$bulk_palette %||% "default"
    # PLOT-S4 — reglages de clustering. k < 2 (ou vide) = pas de decoupage,
    # ce qui reproduit exactement le rendu anterieur au jalon.
    k_row <- suppressWarnings(as.integer(input$heatmap_k_row %||% 0))
    if (length(k_row) != 1L || is.na(k_row) || k_row < 2L) k_row <- NULL
    plot_heatmap_bulk(vst_mat, genes, global_data$bulk_obj$metadata,
                      annotation_col = annot, palette = pal,
                      manual_colors = if (identical(pal, "manual")) heatmap_manual_colors() else NULL,
                      subtitle = .heatmap_stat_subtitle(),
                      theme_choice = input$plot_theme %||% TS_THEME_DEFAULT,
                      base_size    = input$base_size %||% TS_BASE_SIZE_DEFAULT,
                      clustering_distance = input$heatmap_clust_distance %||% "euclidean",
                      clustering_method   = input$heatmap_clust_method %||% "complete",
                      k_row               = k_row,
                      clip_quantiles      = isTRUE(input$heatmap_clip_quantiles),
                      tr = .tr_fn(global_data))
  }

  output$heatmap_capability_badge <- renderUI({
    vst_mat <- shared_rv$vst_mat
    genes <- tryCatch(heatmap_genes(), error = function(e) character(0))
    if (!exists("ts_capability_badge_info", mode = "function") ||
        is.null(vst_mat) || length(genes) == 0L) {
      return(NULL)
    }
    info <- ts_capability_badge_info(
      "bulk_heatmap_de",
      n_rows = length(genes),
      n_cols = ncol(vst_mat),
      storage = "in_memory",
      ram_storage = "dense_double",
      lang = global_data$language %||% "fr"
    )
    tags$div(
      class = "mb-2 d-flex justify-content-end",
      tags$span(
        class = paste0("badge text-bg-", info$badge_tone),
        title = info$reason,
        info$badge_label
      )
    )
  })

  output$plot_heatmap <- renderPlot({
    .safe_plot_render(session, "plot_heatmap", function() .heatmap_obj())
  })

  output$dl_heatmap <- downloadHandler(
    filename = function() paste0("heatmap_", shared_rv$active_contrast, "_", Sys.Date(), ".",
                                 input$heatmap_export_fmt %||% "png"),
    # PLOT-S5 — ComplexHeatmap n'est pas un ggplot : ts_export_plot() (ggsave)
    # ne s'applique pas ici, on ouvre donc le device nous-memes. Branche `svg`
    # ajoutee (svglite), meme taille physique 9x8 in que pdf/png. Les branches
    # png/pdf sont inchangees.
    content  = function(file) {
      fmt <- input$heatmap_export_fmt %||% "png"
      if (identical(fmt, "svg")) {
        svglite::svglite(file, width = 9, height = 8)
      } else if (identical(fmt, "pdf")) {
        pdf(file, width = 9, height = 8)
      } else {
        png(file, width = 9, height = 8, units = "in", res = 300)
      }
      .heatmap_obj()  # draws as a side effect on the device just opened above
      dev.off()
    }
  )

  # ── DE Table + A-BE-01 / A-BE-06 Cross-Linked Table <-> Plots ─────────────
  table_de_link_res <- reactive({
    df <- tryCatch(active_de_results(), error = function(e) NULL)
    if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L ||
        !exists("ts_bulk_de_link_selection", mode = "function")) {
      return(list(selected_genes = character(0), primary_gene = NULL, n_selected = 0L))
    }
    ts_bulk_de_link_selection(df, selected_rows = input$table_de_rows_selected)
  })

  table_de_selected_genes <- reactive({
    table_de_link_res()$selected_genes %||% character(0)
  })

  observeEvent(input$table_de_rows_selected, {
    pg <- table_de_link_res()$primary_gene
    if (!is.null(pg) && nzchar(pg)) {
      drilldown_gene(pg)
      updateSelectizeInput(session, "volcano_drilldown_gene", selected = pg)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$table_de_clear_sel, {
    if (requireNamespace("DT", quietly = TRUE)) {
      try(DT::selectRows(DT::dataTableProxy("table_de", session = session), NULL), silent = TRUE)
    }
    drilldown_gene(NULL)
    updateSelectizeInput(session, "volcano_drilldown_gene", selected = "")
  })

  observeEvent(input$table_de_pin_selected, {
    gs <- table_de_selected_genes()
    req(length(gs) > 0L)
    if (exists("ts_scratchpad_add", mode = "function")) {
      global_data$gene_scratchpad <- ts_scratchpad_add(
        global_data$gene_scratchpad, gs,
        source = "bulk_de_table_link", label = shared_rv$active_contrast %||% "DE"
      )
      showNotification(
        sprintf("\U0001f4cc %d -> %s (%d)", length(gs), .tr("Panier"),
                length(global_data$gene_scratchpad$genes)),
        type = "message", duration = 3
      )
    }
  })

  if (requireNamespace("DT", quietly = TRUE)) {
    output$table_de <- DT::renderDT({
      req(active_de_results())
      build_de_results_dt(active_de_results())
    })
  }

  .table_de_drill_plot_obj <- reactive({
    global_data$language
    g <- table_de_link_res()$primary_gene %||% drilldown_gene()
    req(g, nzchar(g))
    df <- active_de_results()
    de_row <- if (!is.null(df) && "gene" %in% names(df)) {
      df[df$gene == g, , drop = FALSE][1L, , drop = FALSE]
    } else NULL
    src <- .drilldown_matrix_for(g)
    meta <- if (!is.null(global_data$bulk_obj)) global_data$bulk_obj$metadata else NULL
    st <- input$table_de_drill_style %||% "box"
    if (!(st %in% c("violin", "box", "bar", "beeswarm"))) st <- "box"
    y_lbl <- if (isTRUE(src$is_vst)) NULL else .tr("Intensité / Comptages filtrés")
    plot_volcano_replicate_drilldown(
      vst_mat      = src$mat,
      metadata     = meta,
      gene         = g,
      group_col    = shared_rv$active_condition_col,
      de_row       = de_row,
      theme_choice = input$plot_theme %||% TS_THEME_DEFAULT,
      base_size    = input$base_size %||% TS_BASE_SIZE_DEFAULT,
      tr           = .tr_fn(global_data),
      style        = st,
      y_label      = y_lbl
    )
  })

  output$table_de_linked_volcano <- renderPlot({
    volcano_plot()
  })

  output$table_de_linked_drilldown <- renderPlot({
    .table_de_drill_plot_obj()
  })

  output$dl_table_de_drill_png <- downloadHandler(
    filename = function() {
      g <- gsub("[^A-Za-z0-9_.-]+", "_", table_de_link_res()$primary_gene %||% drilldown_gene() %||% "feature")
      paste0("bulk_feature_drilldown_", g, "_", Sys.Date(), ".png")
    },
    content = function(file) {
      ts_export_plot(file, .table_de_drill_plot_obj(), width = 7, height = 4.5, dpi = 300, format = "png")
    }
  )

  output$dl_table_de_drill_csv <- downloadHandler(
    filename = function() {
      g <- gsub("[^A-Za-z0-9_.-]+", "_", table_de_link_res()$primary_gene %||% drilldown_gene() %||% "feature")
      paste0("bulk_feature_drilldown_", g, "_", Sys.Date(), ".csv")
    },
    content = function(file) {
      g <- table_de_link_res()$primary_gene %||% drilldown_gene()
      if (is.null(g) || !nzchar(g)) {
        utils::write.csv(data.frame(), file, row.names = FALSE)
        return(invisible(NULL))
      }
      src <- .drilldown_matrix_for(g)
      meta <- if (!is.null(global_data$bulk_obj)) global_data$bulk_obj$metadata else NULL
      st <- summarize_volcano_replicate_stats(src$mat, meta, g, group_col = shared_rv$active_condition_col)
      if (!is.null(st) && is.data.frame(st$samples_df)) {
        out_df <- st$samples_df
        out_df$feature <- g
        utils::write.csv(out_df[, c("feature", "sample", "group", "expr"), drop = FALSE], file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  output$table_de_linked_panel <- renderUI({
    global_data$language
    sel <- table_de_selected_genes()
    if (length(sel) == 0L) {
      return(div(
        class = "small text-muted border-top mt-2 pt-2",
        bsicons::bs_icon("link-45deg"), " ",
        .tr("Sélectionnez une ou plusieurs lignes dans la table pour les surligner sur les graphiques et inspecter les réplicats.")
      ))
    }
    cur_st <- isolate(input$table_de_drill_style) %||% "box"
    st_ch <- stats::setNames(
      c("box", "bar", "beeswarm", "violin"),
      c(.tr("Boîte"), .tr("Barres"), .tr("Essaim"), .tr("Violon"))
    )
    div(
      class = "card border-primary mt-2 shadow-sm",
      div(
        class = "card-header py-1 px-2 bg-light d-flex flex-wrap justify-content-between align-items-center gap-1",
        div(
          class = "d-flex align-items-center gap-1 flex-wrap small",
          tags$strong(.tr("Liaison Table ↔ Graphiques (OmicNavigator)")),
          lapply(utils::head(sel, 8L), function(g) tags$span(class = "badge text-bg-warning text-dark", g)),
          if (length(sel) > 8L) tags$span(class = "badge bg-secondary", sprintf("+%d", length(sel) - 8L))
        ),
        div(
          class = "d-flex align-items-center gap-1 flex-wrap",
          tags$div(
            style = "width:105px;margin-bottom:-14px;",
            selectInput(ns("table_de_drill_style"), NULL, choices = st_ch, selected = cur_st, width = "105px")
          ),
          downloadButton(ns("dl_table_de_drill_png"), "PNG", class = "btn-xs btn-outline-secondary"),
          downloadButton(ns("dl_table_de_drill_csv"), "CSV", class = "btn-xs btn-outline-secondary"),
          actionButton(ns("table_de_pin_selected"), .tr("Épingler sélection -> Panier"),
                       class = "btn-xs btn-outline-primary"),
          actionButton(ns("table_de_clear_sel"), .tr("Effacer sélection"),
                       class = "btn-xs btn-outline-secondary")
        )
      ),
      div(
        class = "card-body p-2",
        fluidRow(
          column(6, plotOutput(ns("table_de_linked_volcano"), height = "270px")),
          column(6, plotOutput(ns("table_de_linked_drilldown"), height = "270px"))
        )
      )
    )
  })

  output$dl_de_csv <- downloadHandler(
    filename = function() paste0("DE_", shared_rv$active_contrast, "_", Sys.Date(), ".csv"),
    content  = function(file) { req(active_de_results()); write.csv(active_de_results(), file, row.names = FALSE) }
  )
  output$dl_de_excel <- downloadHandler(
    # STAT-Q4 : l'extension suit le format REELLEMENT ecrit par le helper
    # partage (openxlsx si dispo, sinon CSV) — avant, un CSV pouvait se
    # retrouver nomme .xlsx quand openxlsx manquait.
    filename = function() paste0("DE_", shared_rv$active_contrast, "_", Sys.Date(),
                                 if (requireNamespace("openxlsx", quietly = TRUE)) ".xlsx" else ".csv"),
    content  = function(file) {
      req(active_de_results())
      write_table_excel_or_csv(active_de_results(), file)
    }
  )
  output$dl_de_parquet <- downloadHandler(
    filename = function() paste0("DE_", shared_rv$active_contrast, "_", Sys.Date(), ".parquet"),
    content  = function(file) {
      df <- active_de_results()
      req(df, is.data.frame(df))
      if (requireNamespace("nanoparquet", quietly = TRUE)) {
        nanoparquet::write_parquet(df, file)
      } else if (requireNamespace("arrow", quietly = TRUE)) {
        arrow::write_parquet(df, file)
      } else {
        showNotification(.trl("Export Parquet indisponible : installez nanoparquet ou arrow."),
                         type = "error", duration = 6)
        req(FALSE)
      }
    }
  )
  output$dl_de_rnk <- downloadHandler(
    filename = function() paste0("DE_", shared_rv$active_contrast, "_", Sys.Date(), ".rnk"),
    content  = function(file) {
      df <- active_de_results()
      req(df, is.data.frame(df), nrow(df) > 0L)
      ts_write_rnk(df, file)
    }
  )

  # ── BH-28 : Send top DE genes to Global Gene Scratchpad ───────────────────
  observeEvent(input$send_de_to_scratchpad, {
    df <- active_de_results()
    if (is.null(df) || nrow(df) == 0L) {
      showNotification("Aucun résultat DE actif à envoyer.", type = "warning", duration = 3)
      return()
    }
    gene_col <- intersect(c("gene", "Gene", "gene_symbol", "SYMBOL", "feature"), colnames(df))[1L]
    genes_all <- if (!is.na(gene_col)) as.character(df[[gene_col]]) else rownames(df)
    padj_col <- intersect(c("padj", "FDR", "adj.P.Val"), colnames(df))[1L]
    lfc_col  <- intersect(c("log2FoldChange", "logFC", "avg_log2FC"), colnames(df))[1L]
    idx <- seq_len(nrow(df))
    if (!is.na(padj_col)) {
      ord <- order(df[[padj_col]], na.last = TRUE)
      idx <- ord
      p_th <- shared_rv$padj_thresh %||% 0.05
      l_th <- shared_rv$lfc_thresh %||% 1
      sig <- idx[!is.na(df[[padj_col]][idx]) & df[[padj_col]][idx] < p_th]
      if (!is.na(lfc_col) && length(sig) > 0L) {
        sig_lfc <- sig[!is.na(df[[lfc_col]][sig]) & abs(df[[lfc_col]][sig]) >= l_th]
        if (length(sig_lfc) > 0L) sig <- sig_lfc
      }
      if (length(sig) > 0L) idx <- sig
    }
    top_genes <- utils::head(ts_scratchpad_normalize_genes(genes_all[idx]), 100L)
    if (length(top_genes) == 0L) {
      showNotification("Aucun gène valide trouvé dans la table DE.", type = "warning", duration = 3)
      return()
    }
    global_data$gene_scratchpad <- ts_scratchpad_add(
      global_data$gene_scratchpad, top_genes,
      source = "bulk_de", label = shared_rv$active_contrast %||% "DE"
    )
    if (exists("ts_extract_bulk_signature", mode = "function")) {
      sig <- tryCatch(
        ts_extract_bulk_signature(
          df,
          top_n = min(50L, length(top_genes)),
          source_label = paste0("BulkDE_", shared_rv$active_contrast %||% "DE")
        ),
        error = function(e) NULL
      )
      if (!is.null(sig) && length(sig$genes) > 0L) {
        global_data$cross_omics_signature <- sig
      }
    }
    showNotification(
      sprintf("🧬 %d gène(s) DE envoyés vers le Panier (total : %d).",
              length(top_genes), length(global_data$gene_scratchpad$genes)),
      type = "message", duration = 3
    )
  })

  # =========================================================================
  # F-16 / F-19 / F-21 / F-22 / F-23 / T9 — Conditional Generic-Omics Visuals
  # (invisible for RNA-seq)
  # =========================================================================
  .prepare_t9_de_df <- function(res) {
    if (is.null(res) || !is.data.frame(res) || !nrow(res)) return(NULL)
    df <- res
    if (!"feature_id" %in% names(df)) {
      if ("gene" %in% names(df)) {
        df$feature_id <- as.character(df$gene)
      } else {
        df$feature_id <- rownames(df)
      }
    }
    df
  }

  output$generic_omics_viz_ui <- renderUI({
    global_data$language                     # i18n trigger
    bo <- global_data$bulk_obj
    is_generic <- !is.null(bo) && identical(bo$data_type, "generic_omics")
    has_bulk_matrix <- !is.null(shared_rv$filtered_counts) &&
      nrow(shared_rv$filtered_counts) >= 10L &&
      ncol(shared_rv$filtered_counts) >= 4L
    if (!is_generic && !has_bulk_matrix) return(NULL)
    res <- tryCatch(active_de_results(), error = function(e) NULL)
    has_res <- !is.null(res) && nrow(res) > 0L
    res_ids <- if (has_res) {
      if ("feature_id" %in% names(res)) as.character(res$feature_id)
      else if ("gene" %in% names(res)) as.character(res$gene)
      else rownames(res)
    } else character(0)

    has_lipid <- is_generic && has_res && (
      identical(bo$modality, "lipidomics") ||
        (exists("ts_parse_lipid_species", mode = "function") &&
           sum(!is.na(ts_parse_lipid_species(res_ids)$total_carbons)) >= 3L)
    )
    has_ptm <- is_generic && has_res && (
      !is.null(bo$ptm_data) ||
      tolower(bo$modality %||% "") %in% c("ptm", "phosphoproteomics", "phospho") ||
        (exists("ts_ptm_parse_sites", mode = "function") &&
           sum(!is.na(ts_ptm_parse_sites(res_ids)$position)) >= 3L)
    )
    has_metab <- is_generic && has_res && (
      tolower(bo$modality %||% "") %in% c("metabolomics", "metabo") ||
        (exists("ts_metabolomics_curated_pathways", mode = "function") &&
           exists("ts_normalize_metabolite_id", mode = "function") &&
           length(intersect(
             ts_normalize_metabolite_id(res_ids),
             unique(unlist(lapply(ts_metabolomics_curated_pathways(), `[[`, "metabolites"), use.names = FALSE))
           )) >= 3L)
    )
    has_na <- is_generic && !is.null(shared_rv$filtered_counts) && anyNA(shared_rv$filtered_counts)
    has_generic_panel <- has_lipid || has_na || has_ptm || has_metab
    if (!has_generic_panel && !has_bulk_matrix) return(NULL)

    has_2grp <- FALSE
    if (has_na) {
      grp_info <- .resolve_generic_omics_groups(bo, shared_rv, shared_rv$filtered_counts)
      mnar_lvls <- grp_info$lvls
      ac <- shared_rv$active_contrast %||% ""
      if (grepl("_vs_", ac, fixed = TRUE)) {
        parts <- strsplit(ac, "_vs_", fixed = TRUE)[[1L]]
        if (length(parts) == 2L && all(parts %in% mnar_lvls)) mnar_lvls <- parts
      }
      has_2grp <- length(mnar_lvls) == 2L
    }

    div(
      class = "mt-3 border rounded p-2 bg-light",
      if (has_generic_panel) tags$h6(
        class = "fw-bold mb-2",
        paste(.trl("Diagnostics Omiques Génériques"), "—", bo$modality %||% "generic")
      ),
      if (has_lipid) tagList(
        div(class = "d-flex justify-content-end gap-1 mb-1",
            downloadButton(ns("dl_lipid_chain_plot"), "Chain PNG", class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_lipid_lion_plot"), "LION PNG", class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_lipid_lion_csv"), "LION CSV", class = "btn-sm btn-outline-secondary")),
        plotOutput(ns("lipid_chain_heatmap"), height = "420px"),
        plotOutput(ns("lipid_lion_enrichment_plot"), height = "420px"),
        DT::DTOutput(ns("lipid_lion_table"))
      ),
      if (has_lipid || has_metab) {
        refmet_pol_val <- isolate(input$refmet_collision_policy) %||% "keep_first"
        if (!(refmet_pol_val %in% c("keep_first", "suffix", "aggregate_mean"))) refmet_pol_val <- "keep_first"
        bslib::navset_tab(
          id = ns("lipid_wave1_tabs"),
          if (has_lipid) bslib::nav_panel(.trl("LSEA structurelle"), plotOutput(ns("lipid_lsea_plot"), height = "380px")),
          if (has_lipid) bslib::nav_panel(.trl("Tendance chaîne / insaturation"), plotOutput(ns("lipid_chain_trend_plot"), height = "360px")),
          if (has_lipid) bslib::nav_panel(.trl("Corrélation traits"), plotOutput(ns("lipid_trait_heatmap"), height = "380px")),
          if (has_lipid) bslib::nav_panel(.trl("LION-PCA"), plotOutput(ns("lipid_pca_heatmap"), height = "380px")),
          if (has_lipid) bslib::nav_panel(.trl("Ratios biophysiques"), plotOutput(ns("lipid_ratio_forest_plot"), height = "340px")),
          bslib::nav_panel(
            .trl("Harmonisation RefMet / Lipides"),
            div(
              class = "d-flex flex-wrap gap-2 align-items-end my-1",
              selectInput(
                ns("refmet_collision_policy"),
                .trl("Politique de collision"),
                choices = stats::setNames(
                  c("keep_first", "suffix", "aggregate_mean"),
                  c(.trl("Conserver le premier"),
                    .trl("Ajouter suffixe"),
                    .trl("Moyenne agrégée"))
                ),
                selected = refmet_pol_val,
                width = "220px"
              ),
              actionButton(
                ns("btn_run_refmet"),
                .trl("Analyser RefMet"),
                icon = icon("tags"),
                class = "btn-sm btn-primary mb-3"
              ),
              downloadButton(
                ns("dl_refmet_csv"),
                "RefMet CSV",
                class = "btn-sm btn-outline-secondary mb-3"
              )
            ),
            uiOutput(ns("refmet_kpi_pills")),
            plotOutput(ns("refmet_coverage_plot"), height = "380px"),
            DT::DTOutput(ns("refmet_mapping_table"))
          )
        )
      },
      if (has_ptm) tagList(
        div(class = "d-flex justify-content-end gap-1 mb-1",
            downloadButton(ns("dl_ptm_volcano_plot"), "Volcano PNG", class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_ptm_de_csv"), "PTM DE CSV", class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_ptm_ksea_plot"), "KSEA PNG", class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_ptm_ksea_csv"), "KSEA CSV", class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_ptm_motif_plot"), "Motif PNG", class = "btn-sm btn-outline-secondary")),
        plotOutput(ns("ptm_volcano_plot"), height = "420px"),
        plotOutput(ns("ptm_ksea_plot"), height = "380px"),
        DT::DTOutput(ns("ptm_ksea_table")),
        plotOutput(ns("ptm_motif_logo_plot"), height = "320px")
      ),
      if (has_metab) tagList(
        tags$div(class = "fw-semibold mt-2 mb-1",
                 .trl("Enrichissement métabolomique MSEA (Reactome / WikiPathways)")),
        fluidRow(
          column(
            8,
            fileInput(
              ns("metab_byo_gmt"),
              .trl("Importer voies personnalisées (.gmt / .tsv — optionnel)"),
              accept = c(".gmt", ".tsv", ".csv", ".txt")
            )
          ),
          column(
            4,
            class = "d-flex align-items-center justify-content-end gap-1",
            downloadButton(
              ns("dl_metab_msea_plot"),
              "MSEA PNG",
              class = "btn-sm btn-outline-secondary"
            ),
            downloadButton(
              ns("dl_metab_msea_csv"),
              .trl("Exporter MSEA (.csv)"),
              class = "btn-sm btn-outline-secondary"
            )
          )
        ),
        bslib::navset_tab(
          id = ns("metab_wave2_tabs"),
          bslib::nav_panel(
            .trl("MSEA"),
            div(
              class = "d-flex align-items-center gap-2 my-1",
              tags$span(class = "small text-muted fw-semibold", .trl("Axe Y :")),
              radioButtons(
                ns("metab_msea_ymetric"),
                label = NULL,
                choices = c("-log10(p)" = "pval", "-log10(FDR)" = "padj"),
                selected = isolate(input$metab_msea_ymetric) %||% "pval",
                inline = TRUE
              )
            ),
            plotOutput(ns("metab_msea_bubble_plot"), height = "420px"),
            DT::DTOutput(ns("metab_msea_table"))
          ),
          bslib::nav_panel(
            .trl("OPLS-DA (4 panneaux)"),
            plotOutput(ns("metab_oplsda_plot"), height = "520px")
          ),
          bslib::nav_panel(
            .trl("Biplot CLR (Aitchison)"),
            plotOutput(ns("metab_clr_biplot"), height = "400px")
          )
        )
      ),
      if (has_na) tagList(
        div(class = "d-flex justify-content-end gap-1 mb-1 flex-wrap",
            downloadButton(ns("dl_proteo_missingness_csv"), "Missingness CSV", class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("dl_proteo_split_export"), .trl("Export Brut / Imputé (.zip)"), class = "btn-sm btn-outline-secondary")),
        plotOutput(ns("proteo_missingness_heatmap"), height = "420px"),
        plotOutput(ns("proteo_imputation_diag"), height = "360px"),
        if (has_2grp) plotOutput(ns("mnar_missingness_plot"), height = "380px"),
        bslib::navset_tab(
          id = ns("proteo_wave1_tabs"),
          bslib::nav_panel(.trl("CV médian"), plotOutput(ns("proteo_median_cv_plot"), height = "340px")),
          bslib::nav_panel(
            .trl("Distribution CV"),
            div(class = "d-flex justify-content-end gap-1 my-1",
                downloadButton(ns("dl_proteo_cv_dist_png"), "CV PNG", class = "btn-sm btn-outline-secondary"),
                downloadButton(ns("dl_proteo_cv_dist_csv"), "CV CSV", class = "btn-sm btn-outline-secondary")),
            plotOutput(ns("proteo_cv_dist_plot"), height = "340px")
          ),
          bslib::nav_panel(.trl("Détection"), plotOutput(ns("proteo_detect_plot"), height = "340px")),
          bslib::nav_panel(.trl("Résidus Q-Q"), plotOutput(ns("proteo_residuals_qq_plot"), height = "340px")),
          bslib::nav_panel(.trl("Puissance / n"), plotOutput(ns("proteo_sample_size_plot"), height = "340px")),
          bslib::nav_panel(
            .trl("Rang quantitatif"),
            div(
              class = "d-flex flex-wrap align-items-end gap-2 my-1",
              textInput(
                ns("proteo_rank_query"),
                .trl("Groupes de recherche (ex: Kinase: A, B; C)"),
                value = isolate(input$proteo_rank_query) %||% "",
                width = "260px"
              ),
              selectInput(
                ns("proteo_rank_stat"),
                .trl("Statistique"),
                choices = stats::setNames(c("mean", "median"), c(.trl("Moyenne"), .trl("Médiane"))),
                selected = isolate(input$proteo_rank_stat) %||% "mean",
                width = "125px"
              ),
              checkboxInput(
                ns("proteo_rank_log"),
                "log10",
                value = isTRUE(isolate(input$proteo_rank_log))
              ),
              downloadButton(ns("dl_proteo_rank_png"), "Rank PNG", class = "btn-sm btn-outline-secondary mb-3"),
              downloadButton(ns("dl_proteo_rank_csv"), "Rank CSV", class = "btn-sm btn-outline-secondary mb-3")
            ),
            plotOutput(ns("proteo_rank_plot"), height = "360px")
          ),
          bslib::nav_panel(
            .trl("Profils réplicats"),
            div(
              class = "d-flex flex-wrap align-items-end gap-2 my-1",
              textInput(
                ns("proteo_profile_features"),
                .trl("Entités (séparées par virgule)"),
                value = isolate(input$proteo_profile_features) %||% "",
                width = "280px"
              ),
              checkboxInput(
                ns("proteo_profile_zscore"),
                "Z-score",
                value = isTRUE(isolate(input$proteo_profile_zscore))
              ),
              downloadButton(ns("dl_proteo_profile_png"), "Profile PNG", class = "btn-sm btn-outline-secondary mb-3"),
              downloadButton(ns("dl_proteo_profile_csv"), "Profile CSV", class = "btn-sm btn-outline-secondary mb-3")
            ),
            plotOutput(ns("proteo_profile_plot"), height = "360px")
          ),
          bslib::nav_panel(
            .trl("Couverture & PCA TMT"),
            div(
              class = "d-flex flex-wrap align-items-end justify-content-between gap-2 my-1",
              {
                meta_cols <- if (!is.null(global_data$bulk_obj) && is.data.frame(global_data$bulk_obj$metadata)) {
                  colnames(global_data$bulk_obj$metadata)
                } else character(0)
                plex_ch <- c("Auto" = "", stats::setNames(meta_cols, meta_cols))
                cur_px <- isolate(input$proteo_plex_col) %||% ""
                if (!(cur_px %in% unname(plex_ch))) cur_px <- ""
                selectInput(
                  ns("proteo_plex_col"),
                  .trl("Colonne Plex / Batch"),
                  choices = plex_ch,
                  selected = cur_px,
                  width = "200px"
                )
              },
              div(
                class = "d-flex gap-1 mb-3",
                downloadButton(ns("dl_proteo_cov_png"), "Cov PNG", class = "btn-sm btn-outline-secondary"),
                downloadButton(ns("dl_proteo_pca_png"), "PCA PNG", class = "btn-sm btn-outline-secondary"),
                downloadButton(ns("dl_proteo_cov_csv"), "Cov CSV", class = "btn-sm btn-outline-secondary")
              )
            ),
            fluidRow(
              column(6, plotOutput(ns("proteo_coverage_plot"), height = "340px")),
              column(6, plotOutput(ns("proteo_plex_pca_plot"), height = "340px"))
            )
          )
        )
      ),
      if (!is.null(shared_rv$filtered_counts) && nrow(shared_rv$filtered_counts) >= 10L &&
          ncol(shared_rv$filtered_counts) >= 4L) {
        pm04_sel <- .resolve_pm04_contrast_selection(
          choices = isolate(names(shared_rv$contrasts)),
          cur_q = isolate(input$pm04_query_contrast),
          cur_r = isolate(input$pm04_ref_contrast),
          active_contrast = isolate(shared_rv$active_contrast)
        )
        pm04_top_n_val <- .sanitize_pm04_top_n(isolate(input$pm04_top_n) %||% 30L)
        ph_mode_val <- isolate(input$ph_mode) %||% "template"
        if (!(ph_mode_val %in% c("template", "feature"))) ph_mode_val <- "template"
        ph_preset_val <- isolate(input$ph_preset) %||% "linear_up"
        ph_preset_ids <- c("linear_up", "linear_down", "peak_mid", "valley_mid", "late_surge", "early_drop")
        if (!(ph_preset_val %in% ph_preset_ids)) ph_preset_val <- "linear_up"
        ph_custom_val <- isolate(input$ph_custom_pattern) %||% ""
        ph_feat_choices <- if (!is.null(rownames(shared_rv$filtered_counts))) {
          utils::head(rownames(shared_rv$filtered_counts), 2000L)
        } else {
          character(0)
        }
        ph_feat_cur <- isolate(input$ph_target_feature) %||% ""
        ph_feat_val <- if (nzchar(ph_feat_cur) && ph_feat_cur %in% ph_feat_choices) {
          ph_feat_cur
        } else if (length(ph_feat_choices) > 0L) {
          ph_feat_choices[1L]
        } else {
          character(0)
        }
        ph_method_val <- isolate(input$ph_method) %||% "pearson"
        if (!(ph_method_val %in% c("pearson", "spearman", "kendall"))) ph_method_val <- "pearson"
        ph_top_n_val <- .sanitize_ph_top_n(isolate(input$ph_top_n) %||% 25L)
        tagList(
          tags$hr(class = "my-2"),
          tags$h6(class = "fw-bold mb-1", .trl("Diagnostics PCA / MDS (Bulk Glimma / pcaExplorer)")),
          bslib::navset_tab(
            id = ns("bulk_pca_wave1_tabs"),
            bslib::nav_panel(.trl("MDS + Scree"), plotOutput(ns("bulk_mds_scree_plot"), height = "380px")),
            bslib::nav_panel(.trl("Loadings PC1"), plotOutput(ns("bulk_hi_loadings_plot"), height = "360px")),
            bslib::nav_panel(.trl("PC × Covariables"), plotOutput(ns("bulk_correlate_pcs_plot"), height = "360px")),
            bslib::nav_panel(
              .trl("pca2go (Pôles PC)"),
              div(
                class = "d-flex flex-wrap gap-2 align-items-end my-1",
                selectInput(
                  ns("bulk_pca2go_pack"),
                  .trl("Banque de voies"),
                  choices = stats::setNames(
                    c("msigdb_hallmark", "msigdb_gobp", "dorothea"),
                    c("Hallmark (MSigDB)", "GO Biological Process", "TF Regulons (DoRothEA)")
                  ),
                  selected = "msigdb_hallmark",
                  width = "210px"
                ),
                selectInput(
                  ns("bulk_pca2go_org"),
                  .trl("Organisme"),
                  choices = stats::setNames(c("human", "mouse"), c(.trl("Humain"), .trl("Souris"))),
                  selected = "human",
                  width = "120px"
                ),
                numericInput(ns("bulk_pca2go_pc"), "PC", value = 1L, min = 1L, max = 10L, step = 1L, width = "80px"),
                numericInput(ns("bulk_pca2go_topn"), .trl("Top N gènes / pôle"), value = 50L, min = 5L, max = 500L, step = 5L, width = "140px"),
                numericInput(ns("bulk_pca2go_min_ov"), .trl("Recouvrement min."), value = 2L, min = 1L, max = 20L, step = 1L, width = "140px"),
                actionButton(ns("btn_pca2go_run"), .trl("Analyser pôles PC"), class = "btn-sm btn-outline-primary mb-3")
              ),
              plotOutput(ns("bulk_pca2go_plot"), height = "380px"),
              verbatimTextOutput(ns("bulk_pca2go_summary"), placeholder = TRUE)
            ),
            bslib::nav_panel(
              .trl("Échange d'échantillons (SNP QC)"),
              div(
                class = "d-flex flex-wrap gap-2 align-items-end my-1",
                fileInput(
                  ns("bulk_snp_file"),
                  .trl("Matrice SNP / Beta (CSV/TSV, optionnel)"),
                  accept = c(".csv", ".tsv", ".txt"),
                  width = "260px"
                ),
                checkboxInput(
                  ns("bulk_snp_use_expr"),
                  .trl("Repli sur expression filtrée si aucun fichier SNP"),
                  value = TRUE
                ),
                numericInput(
                  ns("bulk_snp_thresh"),
                  .trl("Seuil corrélation r"),
                  value = 0.85, min = 0.0, max = 1.0, step = 0.05,
                  width = "140px"
                ),
                textInput(
                  ns("bulk_snp_pairs"),
                  .trl("Paires attendues (ex: S1:S2, S3:S4)"),
                  value = "",
                  placeholder = "S1:S2, S3:S4",
                  width = "220px"
                )
              ),
              plotOutput(ns("bulk_snp_swap_plot"), height = "400px"),
              verbatimTextOutput(ns("bulk_snp_swap_summary"), placeholder = TRUE)
            ),
            bslib::nav_panel(
              .trl("Volcano Perseus (s0)"),
              div(class = "d-flex flex-wrap gap-2 align-items-end my-1",
                  numericInput(ns("perseus_fdr"), "FDR", value = 0.05, min = 0.001, max = 0.5, step = 0.01, width = "110px"),
                  numericInput(ns("perseus_s0"), "s0", value = 0.1, min = 0, max = 5, step = 0.05, width = "110px")),
              plotOutput(ns("perseus_volcano_plot"), height = "380px")
            ),
            bslib::nav_panel(.trl("Imputation (queue MNAR)"), plotOutput(ns("perseus_impute_overlay_plot"), height = "360px")),
            bslib::nav_panel(.trl("Reproductibilité (Multi-Scatter)"), plotOutput(ns("perseus_multiscatter_plot"), height = "380px")),
            bslib::nav_panel(
              .trl("Miroir GNPS2 (cosinus)"),
              div(
                class = "d-flex flex-wrap gap-2 align-items-end my-1",
                selectInput(
                  ns("pm04_query_contrast"),
                  .trl("Signature Requête (Query)"),
                  choices = pm04_sel$choices,
                  selected = if (length(pm04_sel$query)) pm04_sel$query else NULL,
                  width = "220px"
                ),
                selectInput(
                  ns("pm04_ref_contrast"),
                  .trl("Signature Référence"),
                  choices = pm04_sel$choices,
                  selected = if (length(pm04_sel$ref)) pm04_sel$ref else NULL,
                  width = "220px"
                ),
                numericInput(
                  ns("pm04_top_n"),
                  .trl("Top N entités (par |log2FC|)"),
                  value = pm04_top_n_val,
                  min = 5L, max = 100L, step = 5L,
                  width = "170px"
                )
              ),
              plotOutput(ns("perseus_gnps_mirror_plot"), height = "400px")
            ),
            bslib::nav_panel(
              .trl("Pattern Hunter (Corrélation)"),
              div(
                class = "d-flex flex-wrap gap-2 align-items-end my-1",
                radioButtons(
                  ns("ph_mode"),
                  .trl("Mode Pattern Hunter"),
                  choices = stats::setNames(
                    c("template", "feature"),
                    c(.trl("Modèle prédéfini / personnalisé"), .trl("Par entité cible"))
                  ),
                  selected = ph_mode_val,
                  inline = TRUE
                ),
                selectInput(
                  ns("ph_preset"),
                  .trl("Modèle prédéfini"),
                  choices = stats::setNames(
                    ph_preset_ids,
                    c(.trl("Croissance linéaire (1 -> K)"),
                      .trl("Décroissance linéaire (K -> 1)"),
                      .trl("Pic médian"),
                      .trl("Creux médian"),
                      .trl("Poussée tardive"),
                      .trl("Chute précoce"))
                  ),
                  selected = ph_preset_val,
                  width = "210px"
                ),
                textInput(
                  ns("ph_custom_pattern"),
                  .trl("Séquence personnalisée (ex: 1-2-3-4)"),
                  value = ph_custom_val,
                  placeholder = "Ex: 1-2-3-4",
                  width = "210px"
                ),
                selectizeInput(
                  ns("ph_target_feature"),
                  .trl("Entité cible (mode Feature)"),
                  choices = ph_feat_choices,
                  selected = ph_feat_val,
                  options = list(placeholder = .trl("Choisir une entité...")),
                  width = "200px"
                ),
                selectInput(
                  ns("ph_method"),
                  .trl("Méthode"),
                  choices = stats::setNames(
                    c("pearson", "spearman", "kendall"),
                    c("Pearson", "Spearman", "Kendall")
                  ),
                  selected = ph_method_val,
                  width = "130px"
                ),
                numericInput(
                  ns("ph_top_n"),
                  .trl("Top N"),
                  value = ph_top_n_val,
                  min = 5L, max = 100L, step = 5L,
                  width = "95px"
                ),
                downloadButton(ns("dl_pattern_hunter_png"), "Pattern Hunter PNG",
                               class = "btn-sm btn-outline-secondary mb-3"),
                downloadButton(ns("dl_pattern_hunter_csv"), "Pattern Hunter CSV",
                               class = "btn-sm btn-outline-secondary mb-3")
              ),
              plotOutput(ns("metab_pattern_hunter_plot"), height = "460px"),
              DT::DTOutput(ns("metab_pattern_hunter_table"))
            ),
            bslib::nav_panel(
              .trl("Vues avancées Bulk"),
              bslib::navset_tab(
                id = ns("bulk_stier_ext_tabs"),
                bslib::nav_panel(
                  .trl("Coordonnées parallèles"),
                  div(
                    class = "d-flex flex-wrap gap-3 align-items-end my-1",
                    checkboxInput(ns("be01_z_scale"), .trl("Normalisation z-score"), value = TRUE),
                    numericInput(
                      ns("be01_top_n"),
                      .trl("Top N gènes"),
                      value = 25L, min = 5L, max = 100L, step = 5L,
                      width = "120px"
                    )
                  ),
                  plotOutput(ns("be01_parallel_coords_plot"), height = "380px")
                ),
                bslib::nav_panel(
                  .trl("Espace des features (PCA)"),
                  div(
                    class = "d-flex flex-wrap gap-3 align-items-end my-1",
                    checkboxInput(ns("be02_scale"), .trl("Mise à l'échelle (scale)"), value = TRUE),
                    numericInput(
                      ns("be02_highlight_n"),
                      .trl("Gènes mis en évidence"),
                      value = 8L, min = 0L, max = 30L, step = 1L,
                      width = "150px"
                    )
                  ),
                  plotOutput(ns("be02_feature_space_plot"), height = "380px")
                ),
                bslib::nav_panel(
                  .trl("Nuage de mots enrichissement"),
                  div(
                    class = "d-flex flex-wrap gap-3 align-items-end my-1",
                    numericInput(
                      ns("be03_max_terms"),
                      .trl("Max termes"),
                      value = 25L, min = 5L, max = 60L, step = 5L,
                      width = "150px"
                    )
                  ),
                  plotOutput(ns("be03_enrichment_wordcloud_plot"), height = "380px")
                ),
                bslib::nav_panel(
                  .trl("Réordonnancement heatmap"),
                  div(
                    class = "d-flex flex-wrap gap-2 align-items-end my-1",
                    selectInput(
                      ns("be04_row_method"),
                      .trl("Ordre des lignes"),
                      choices = stats::setNames(
                        c("hclust", "variance", "mean", "none"),
                        c(.trl("Clustering (hclust)"), .trl("Variance"), .trl("Moyenne"), .trl("Aucun"))
                      ),
                      selected = "hclust",
                      width = "180px"
                    ),
                    selectInput(
                      ns("be04_col_method"),
                      .trl("Ordre des colonnes"),
                      choices = stats::setNames(
                        c("none", "hclust", "mean"),
                        c(.trl("Aucun"), .trl("Clustering (hclust)"), .trl("Moyenne"))
                      ),
                      selected = "none",
                      width = "180px"
                    ),
                    numericInput(
                      ns("be04_top_n"),
                      .trl("Top N lignes affichées"),
                      value = 25L, min = 5L, max = 60L, step = 5L,
                      width = "150px"
                    )
                  ),
                  verbatimTextOutput(ns("be04_reorder_summary")),
                  plotOutput(ns("be04_reorder_heatmap_plot"), height = "400px")
                )
              )
            )
          )
        )
      }
    )
  })

  output$lipid_chain_heatmap <- renderPlot({
    res <- active_de_results()
    req(res, exists("ts_plot_lipid_chain_heatmap", mode = "function"))
    bo <- global_data$bulk_obj
    ts_plot_lipid_chain_heatmap(
      res,
      feature_meta = bo$feature_meta,
      padj_thresh = shared_rv$padj_thresh %||% 0.05
    )
  })

  output$dl_lipid_chain_plot <- downloadHandler(
    filename = function() paste0("lipid_chain_heatmap_", Sys.Date(), ".png"),
    content = function(file) {
      res <- active_de_results()
      req(res, exists("ts_plot_lipid_chain_heatmap", mode = "function"))
      p <- ts_plot_lipid_chain_heatmap(res, feature_meta = global_data$bulk_obj$feature_meta,
                                       padj_thresh = shared_rv$padj_thresh %||% 0.05)
      ts_export_plot(file, p, width = 8, height = 5.5, dpi = 300, format = "png")
    }
  )

  lipid_lion_res <- reactive({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_lipid_lion_enrichment", mode = "function"))
    bo <- global_data$bulk_obj
    tryCatch(
      ts_lipid_lion_enrichment(res, feature_meta = bo$feature_meta),
      error = function(e) e
    )
  })

  output$lipid_lion_enrichment_plot <- renderPlot({
    df <- lipid_lion_res()
    validate(need(!inherits(df, "error"),
                  if (inherits(df, "error")) conditionMessage(df) else ""))
    validate(need(is.data.frame(df) && nrow(df) > 0L,
                  .trl("Aucun terme lipidique LION enrichi.")))
    req(exists("ts_plot_lipid_lion_enrichment", mode = "function"))
    ts_plot_lipid_lion_enrichment(df)
  })

  output$dl_lipid_lion_plot <- downloadHandler(
    filename = function() paste0("lipid_lion_enrichment_", Sys.Date(), ".png"),
    content = function(file) {
      df <- lipid_lion_res()
      req(!inherits(df, "error"), is.data.frame(df), nrow(df) > 0L,
          exists("ts_plot_lipid_lion_enrichment", mode = "function"))
      ts_export_plot(file, ts_plot_lipid_lion_enrichment(df), width = 8, height = 5.5, dpi = 300, format = "png")
    }
  )

  output$dl_lipid_lion_csv <- downloadHandler(
    filename = function() paste0("lipid_lion_enrichment_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      df <- tryCatch(lipid_lion_res(), error = function(e) NULL)
      if (!is.null(df) && !inherits(df, "error") && is.data.frame(df)) {
        utils::write.csv(df, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  output$lipid_lion_table <- DT::renderDT({
    df <- lipid_lion_res()
    validate(need(!inherits(df, "error") && is.data.frame(df) && nrow(df) > 0L,
                  .trl("Aucun terme lipidique LION enrichi.")))
    ts_datatable(df, page_length = 10L, filename_base = "lipid_lion_enrichment",
                 filter = "none")
  })

  ptm_ksea_res <- reactive({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_ptm_ksea", mode = "function"))
    tryCatch(ts_ptm_ksea(res), error = function(e) e)
  })

  output$ptm_volcano_plot <- renderPlot({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_plot_ptm_volcano", mode = "function"))
    bo <- global_data$bulk_obj
    ts_plot_ptm_volcano(
      res,
      ptm_meta = bo$feature_meta,
      padj_cutoff = shared_rv$padj_thresh %||% 0.05,
      lfc_cutoff = shared_rv$lfc_thresh %||% 1
    )
  })

  output$dl_ptm_volcano_plot <- downloadHandler(
    filename = function() paste0("ptm_volcano_", Sys.Date(), ".png"),
    content = function(file) {
      res <- .prepare_t9_de_df(active_de_results())
      req(res, exists("ts_plot_ptm_volcano", mode = "function"))
      p <- ts_plot_ptm_volcano(res, ptm_meta = global_data$bulk_obj$feature_meta,
                               padj_cutoff = shared_rv$padj_thresh %||% 0.05,
                               lfc_cutoff = shared_rv$lfc_thresh %||% 1)
      ts_export_plot(file, p, width = 8, height = 5.5, dpi = 300, format = "png")
    }
  )

  output$dl_ptm_de_csv <- downloadHandler(
    filename = function() paste0("ptm_de_results_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      df <- tryCatch(.prepare_t9_de_df(active_de_results()), error = function(e) NULL)
      if (is.data.frame(df)) {
        utils::write.csv(df, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  output$ptm_ksea_plot <- renderPlot({
    df <- ptm_ksea_res()
    validate(need(!inherits(df, "error"),
                  if (inherits(df, "error")) conditionMessage(df) else ""))
    validate(need(is.data.frame(df) && nrow(df) > 0L,
                  .trl("Aucune kinase KSEA évaluable (substrats insuffisants).")))
    req(exists("ts_plot_ptm_ksea", mode = "function"))
    ts_plot_ptm_ksea(df)
  })

  output$dl_ptm_ksea_plot <- downloadHandler(
    filename = function() paste0("ptm_ksea_", Sys.Date(), ".png"),
    content = function(file) {
      df <- ptm_ksea_res()
      req(!inherits(df, "error"), is.data.frame(df), nrow(df) > 0L,
          exists("ts_plot_ptm_ksea", mode = "function"))
      ts_export_plot(file, ts_plot_ptm_ksea(df), width = 8, height = 5.5, dpi = 300, format = "png")
    }
  )

  output$dl_ptm_ksea_csv <- downloadHandler(
    filename = function() paste0("ptm_ksea_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      df <- tryCatch(ptm_ksea_res(), error = function(e) NULL)
      if (!is.null(df) && !inherits(df, "error") && is.data.frame(df)) {
        utils::write.csv(df, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  output$ptm_ksea_table <- DT::renderDT({
    df <- ptm_ksea_res()
    validate(need(!inherits(df, "error") && is.data.frame(df) && nrow(df) > 0L,
                  .trl("Aucune kinase KSEA évaluable (substrats insuffisants).")))
    ts_datatable(df, page_length = 10L, filename_base = "ptm_ksea",
                 filter = "none")
  })

  output$ptm_motif_logo_plot <- renderPlot({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_plot_ptm_motif_logo", mode = "function"))
    bo <- global_data$bulk_obj
    seq_candidates <- c("sequence", "peptide_window", "window", "motif",
                        "seq_window", "Sequence.window")
    seqs <- character(0)
    col_res <- intersect(seq_candidates, names(res))
    if (length(col_res) > 0L) {
      seqs <- as.character(res[[col_res[1L]]])
    } else if (is.data.frame(bo$feature_meta)) {
      col_fm <- intersect(seq_candidates, names(bo$feature_meta))
      if (length(col_fm) > 0L) {
        seqs <- as.character(bo$feature_meta[[col_fm[1L]]])
      }
    }
    seqs <- trimws(seqs[!is.na(seqs) & nzchar(trimws(seqs))])
    if (length(seqs) >= 2L) {
      lens <- nchar(seqs)
      top_len <- as.integer(names(sort(table(lens), decreasing = TRUE))[1L])
      seqs <- seqs[lens == top_len]
    }
    validate(need(length(seqs) >= 2L,
                  .trl("Aucune fenêtre peptidique alignée disponible pour le logo de motif PTM.")))
    ts_plot_ptm_motif_logo(seqs)
  })

  output$dl_ptm_motif_plot <- downloadHandler(
    filename = function() paste0("ptm_motif_logo_", Sys.Date(), ".png"),
    content = function(file) {
      res <- .prepare_t9_de_df(active_de_results())
      req(res, exists("ts_plot_ptm_motif_logo", mode = "function"))
      bo <- global_data$bulk_obj
      seq_candidates <- c("sequence", "peptide_window", "window", "motif",
                          "seq_window", "Sequence.window")
      seqs <- character(0)
      col_res <- intersect(seq_candidates, names(res))
      if (length(col_res) > 0L) {
        seqs <- as.character(res[[col_res[1L]]])
      } else if (is.data.frame(bo$feature_meta)) {
        col_fm <- intersect(seq_candidates, names(bo$feature_meta))
        if (length(col_fm) > 0L) seqs <- as.character(bo$feature_meta[[col_fm[1L]]])
      }
      seqs <- trimws(seqs[!is.na(seqs) & nzchar(trimws(seqs))])
      if (length(seqs) >= 2L) {
        lens <- nchar(seqs)
        top_len <- as.integer(names(sort(table(lens), decreasing = TRUE))[1L])
        seqs <- seqs[lens == top_len]
      }
      req(length(seqs) >= 2L)
      ts_export_plot(file, ts_plot_ptm_motif_logo(seqs), width = 8, height = 4.5, dpi = 300, format = "png")
    }
  )

  metab_msea_res <- reactive({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_metabolomics_msea", mode = "function"))
    gmt_path <- if (!is.null(input$metab_byo_gmt) && nzchar(input$metab_byo_gmt$datapath %||% "")) {
      input$metab_byo_gmt$datapath
    } else {
      NULL
    }
    tryCatch(
      ts_metabolomics_msea(res, custom_gmt = gmt_path),
      error = function(e) e
    )
  })

  output$metab_msea_bubble_plot <- renderPlot({
    out <- metab_msea_res()
    validate(need(!inherits(out, "error"),
                  if (inherits(out, "error")) conditionMessage(out) else ""))
    validate(need(is.list(out) && is.data.frame(out$table) && nrow(out$table) > 0L,
                  .trl("Aucune voie métabolique enrichie (correspondances insuffisantes).")))
    req(exists("ts_plot_metabolomics_msea_bubble", mode = "function"))
    ym <- input$metab_msea_ymetric %||% "pval"
    if (!(ym %in% c("pval", "padj"))) ym <- "pval"
    ts_plot_metabolomics_msea_bubble(out, y_metric = ym)
  })

  output$dl_metab_msea_plot <- downloadHandler(
    filename = function() paste0("metabolomics_msea_", Sys.Date(), ".png"),
    content = function(file) {
      out <- metab_msea_res()
      req(!inherits(out, "error"), is.list(out), is.data.frame(out$table), nrow(out$table) > 0L,
          exists("ts_plot_metabolomics_msea_bubble", mode = "function"))
      ym <- input$metab_msea_ymetric %||% "pval"
      if (!(ym %in% c("pval", "padj"))) ym <- "pval"
      ts_export_plot(file, ts_plot_metabolomics_msea_bubble(out, y_metric = ym),
                     width = 8, height = 5.5, dpi = 300, format = "png")
    }
  )

  output$metab_msea_table <- DT::renderDT({
    out <- metab_msea_res()
    validate(need(!inherits(out, "error") && is.list(out) && is.data.frame(out$table) && nrow(out$table) > 0L,
                  .trl("Aucune voie métabolique enrichie (correspondances insuffisantes).")))
    ts_datatable(out$table, page_length = 10L, filename_base = "metabolomics_msea",
                 filter = "none")
  })

  output$dl_metab_msea_csv <- downloadHandler(
    filename = function() {
      paste0("metabolomics_msea_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      out <- tryCatch(metab_msea_res(), error = function(e) NULL)
      if (!is.null(out) && !inherits(out, "error") && is.data.frame(out$table)) {
        utils::write.csv(out$table, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  output$dl_proteo_missingness_csv <- downloadHandler(
    filename = function() paste0("proteo_missingness_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      mat_raw <- shared_rv$filtered_counts
      if (is.null(mat_raw) || length(dim(mat_raw)) != 2L || nrow(mat_raw) == 0L) {
        utils::write.csv(data.frame(), file, row.names = FALSE)
        return(invisible(NULL))
      }
      na_mat <- is.na(mat_raw)
      n_miss <- rowSums(na_mat)
      n_tot <- ncol(mat_raw)
      out_df <- data.frame(
        feature = rownames(mat_raw) %||% as.character(seq_len(nrow(mat_raw))),
        n_missing = as.integer(n_miss),
        n_samples = as.integer(n_tot),
        pct_missing = if (n_tot > 0L) round(100 * n_miss / n_tot, 2) else NA_real_,
        stringsAsFactors = FALSE
      )
      utils::write.csv(out_df, file, row.names = FALSE)
    }
  )

  output$dl_proteo_split_export <- downloadHandler(
    filename = function() paste0("proteo_split_imputation_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"),
    content = function(file) {
      mat_raw <- shared_rv$filtered_counts
      req(!is.null(mat_raw), is.matrix(mat_raw), nrow(mat_raw) > 0L, ncol(mat_raw) > 0L,
          exists("ts_proteo_split_imputation_export", mode = "function"))
      mat_imp <- if (!is.null(shared_rv$vst_mat) &&
                     is.matrix(shared_rv$vst_mat) &&
                     identical(dim(shared_rv$vst_mat), dim(mat_raw)) &&
                     identical(rownames(shared_rv$vst_mat), rownames(mat_raw)) &&
                     identical(colnames(shared_rv$vst_mat), colnames(mat_raw)) &&
                     all(is.finite(shared_rv$vst_mat))) {
        shared_rv$vst_mat
      } else {
        NULL
      }
      stage_dir <- tempfile("proteo_split_")
      on.exit(unlink(stage_dir, recursive = TRUE, force = TRUE), add = TRUE)
      res <- ts_proteo_split_imputation_export(
        raw_mat = mat_raw,
        imputed_mat = mat_imp,
        out_dir = stage_dir,
        format = "csv",
        allowed_roots = tempdir()
      )
      files_to_zip <- unname(unlist(res$files))
      if (requireNamespace("zip", quietly = TRUE)) {
        zip::zipr(zipfile = file, files = files_to_zip, mode = "cherry-pick")
      } else {
        utils::zip(zipfile = file, files = files_to_zip, flags = "-j")
      }
    }
  )

  output$proteo_missingness_heatmap <- renderPlot({
    req(shared_rv$filtered_counts, anyNA(shared_rv$filtered_counts),
        exists("ts_plot_missingness_heatmap", mode = "function"))
    mat_raw <- shared_rv$filtered_counts
    bo <- global_data$bulk_obj
    grp_info <- .resolve_generic_omics_groups(bo, shared_rv, mat_raw)
    grp_opt <- if (!is.null(grp_info$groups) &&
                   length(grp_info$groups) == ncol(mat_raw) &&
                   length(grp_info$lvls) >= 2L) grp_info$groups else NULL
    draw_fn <- function() ts_plot_missingness_heatmap(mat_raw, groups = grp_opt, draw = TRUE)
    if (exists(".safe_plot_render", mode = "function")) {
      .safe_plot_render(session, "proteo_missingness_heatmap", draw_fn)
    } else {
      draw_fn()
    }
  })

  output$proteo_imputation_diag <- renderPlot({
    req(shared_rv$filtered_counts, anyNA(shared_rv$filtered_counts),
        exists("ts_plot_imputation_diagnostic", mode = "function"))
    mat_raw <- shared_rv$filtered_counts
    bo <- global_data$bulk_obj
    grp_info <- .resolve_generic_omics_groups(bo, shared_rv, mat_raw)
    grp_opt <- if (!is.null(grp_info$groups) &&
                   length(grp_info$groups) == ncol(mat_raw) &&
                   length(grp_info$lvls) >= 2L) grp_info$groups else NULL
    mat_imp <- if (!is.null(shared_rv$vst_mat) &&
                   identical(dim(shared_rv$vst_mat), dim(mat_raw)) &&
                   all(is.finite(shared_rv$vst_mat))) {
      shared_rv$vst_mat
    } else {
      NULL
    }
    ts_plot_imputation_diagnostic(mat_raw, mat_imputed = mat_imp, groups = grp_opt)
  })

  output$mnar_missingness_plot <- renderPlot({
    req(shared_rv$filtered_counts, anyNA(shared_rv$filtered_counts),
        exists("ts_plot_mnar_missingness", mode = "function"))
    mat_raw <- shared_rv$filtered_counts
    bo <- global_data$bulk_obj
    grp_info <- .resolve_generic_omics_groups(bo, shared_rv, mat_raw)
    req(grp_info$groups, length(grp_info$groups) == ncol(mat_raw))
    grp_all <- grp_info$groups
    ac <- shared_rv$active_contrast %||% ""
    lvls <- grp_info$lvls
    if (grepl("_vs_", ac, fixed = TRUE)) {
      parts <- strsplit(ac, "_vs_", fixed = TRUE)[[1L]]
      if (length(parts) == 2L && all(parts %in% lvls)) lvls <- parts
    }
    lvls <- utils::head(lvls, 2L)
    req(length(lvls) == 2L)
    keep <- grp_all %in% lvls
    mat_sub <- mat_raw[, keep, drop = FALSE]
    ts_plot_mnar_missingness(mat_sub, grp_all[keep])
  })

  # OUT-4 Lot C (#7/#17): Lollipop / Dumbbell / Raincloud / Ridgeline
  output$plot_bulk_lotc <- renderPlot({
    res <- active_de_results()
    req(is.data.frame(res), nrow(res) > 0L)
    mode_sel <- input$lotc_viz_mode %||% "lollipop"
    rc <- tryCatch(volcano_role_colors(), error = function(e) c(Up = "#D62728", Down = "#1F77B4"))
    up_c <- rc[["Up"]] %||% "#D62728"
    dn_c <- rc[["Down"]] %||% "#1F77B4"

    if (identical(mode_sel, "lollipop")) {
      return(ts_diverging_lollipop_plot(
        res,
        top_n = 20L,
        title = paste("Effect-Size Lollipop —", shared_rv$active_contrast %||% ""),
        up_col = up_c,
        down_col = dn_c
      ))
    }

    # Build group-level matrix if filtered_counts & metadata are available
    mat_raw <- shared_rv$filtered_counts
    bo <- global_data$bulk_obj
    grp_info <- tryCatch(.resolve_generic_omics_groups(bo, shared_rv, mat_raw), error = function(e) NULL)
    has_mat_grp <- !is.null(mat_raw) && is.matrix(mat_raw) &&
      !is.null(grp_info) && !is.null(grp_info$groups) &&
      length(grp_info$groups) == ncol(mat_raw) && length(grp_info$lvls) >= 2L

    if (identical(mode_sel, "dumbbell")) {
      lbl_c <- intersect(c("gene", "feature", "label"), names(res))[1L]
      lfc_c <- intersect(c("log2FoldChange", "log2FC", "logFC"), names(res))[1L]
      req(!is.na(lbl_c), !is.na(lfc_c))
      if (has_mat_grp) {
        g1 <- grp_info$lvls[1L]; g2 <- grp_info$lvls[2L]
        genes <- intersect(as.character(res[[lbl_c]]), rownames(mat_raw))
        if (length(genes) >= 2L) {
          df_db <- data.frame(
            feature = genes,
            group_a = rowMeans(mat_raw[genes, grp_info$groups == g1, drop = FALSE], na.rm = TRUE),
            group_b = rowMeans(mat_raw[genes, grp_info$groups == g2, drop = FALSE], na.rm = TRUE),
            stringsAsFactors = FALSE
          )
          return(ts_effect_dumbbell_plot(
            df_db, start_label = g1, end_label = g2,
            start_col_hex = dn_c, end_col_hex = up_c,
            top_n = 20L
          ))
        }
      }
      # Fallback from DE table when raw counts/metadata are unavailable
      eff <- suppressWarnings(as.numeric(res[[lfc_c]]))
      df_fb <- data.frame(
        feature = as.character(res[[lbl_c]]),
        group_a = rep(0, nrow(res)),
        group_b = eff,
        stringsAsFactors = FALSE
      )
      return(ts_effect_dumbbell_plot(
        df_fb, start_label = "Baseline (0)", end_label = lfc_c,
        start_col_hex = dn_c, end_col_hex = up_c,
        top_n = 20L
      ))
    }

    # Raincloud / Ridgeline
    lfc_c <- intersect(c("log2FoldChange", "log2FC", "logFC"), names(res))[1L]
    req(!is.na(lfc_c))
    eff <- suppressWarnings(as.numeric(res[[lfc_c]]))
    dir_lbl <- ifelse(eff >= 0, "Up", "Down")
    df_dist <- data.frame(value = eff, group = dir_lbl, stringsAsFactors = FALSE)
    df_dist <- df_dist[is.finite(df_dist$value), , drop = FALSE]
    req(nrow(df_dist) >= 2L)
    if (identical(mode_sel, "raincloud")) {
      ts_raincloud_plot(df_dist, value_col = "value", group_col = "group",
                        title = paste("Raincloud —", shared_rv$active_contrast %||% ""),
                        x_label = "Log2 Fold Change",
                        palette = c(dn_c, up_c))
    } else {
      ts_ridgeline_plot(df_dist, value_col = "value", group_col = "group",
                        title = paste("Ridgeline —", shared_rv$active_contrast %||% ""),
                        x_label = "Log2 Fold Change",
                        palette = c(dn_c, up_c))
    }
  })

  # ── Wave 1 Wired Visuals: Lipidomics, Proteomics QC & Bulk PCA/MDS ────────
  output$lipid_lsea_plot <- renderPlot({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_lipid_lsea", mode = "function"),
        exists("ts_plot_lipid_lsea", mode = "function"))
    lsea <- tryCatch(ts_lipid_lsea(res), error = function(e) e)
    validate(need(!inherits(lsea, "error") && is.data.frame(lsea) && nrow(lsea) > 0L,
                  .trl("Aucun terme LSEA significatif.")))
    ts_plot_lipid_lsea(lsea)
  })

  output$lipid_chain_trend_plot <- renderPlot({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_plot_lipid_chain_trend", mode = "function"))
    ts_plot_lipid_chain_trend(res, padj_thresh = shared_rv$padj_thresh %||% 0.05)
  })

  output$lipid_trait_heatmap <- renderPlot({
    mat <- shared_rv$filtered_counts
    bo <- global_data$bulk_obj
    req(mat, bo$metadata, exists("ts_lipid_trait_correlation", mode = "function"),
        exists("ts_plot_lipid_trait_heatmap", mode = "function"))
    traits <- bo$metadata[, vapply(bo$metadata, is.numeric, logical(1)), drop = FALSE]
    validate(need(ncol(traits) >= 1L, .trl("Aucune covariable numérique pour corrélation lipidique.")))
    cor_res <- tryCatch(ts_lipid_trait_correlation(mat, traits), error = function(e) e)
    validate(need(!inherits(cor_res, "error"), if (inherits(cor_res, "error")) conditionMessage(cor_res) else ""))
    ts_plot_lipid_trait_heatmap(cor_res)
  })

  output$lipid_pca_heatmap <- renderPlot({
    mat <- shared_rv$filtered_counts
    bo <- global_data$bulk_obj
    req(mat, exists("ts_lipid_pca_enrichment", mode = "function"),
        exists("ts_plot_lipid_pca_heatmap", mode = "function"))
    pca_res <- tryCatch(ts_lipid_pca_enrichment(mat, sample_meta = bo$metadata), error = function(e) e)
    validate(need(!inherits(pca_res, "error"), if (inherits(pca_res, "error")) conditionMessage(pca_res) else ""))
    ts_plot_lipid_pca_heatmap(pca_res)
  })

  # ── LIT-22 : Lipid biophysical ratio forest ──────────────────────────────
  output$lipid_ratio_forest_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_compute_lipid_ratios", mode = "function"),
        exists("ts_plot_lipid_ratio_forest", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    validate(need(length(grp_info$lvls) >= 2L, .trl("Au moins 2 groupes requis pour les ratios.")))
    keep <- grp_info$groups %in% grp_info$lvls[1:2]
    rdf <- ts_compute_lipid_ratios(mat[, keep, drop = FALSE], grp_info$groups[keep])
    ts_plot_lipid_ratio_forest(rdf)
  })

  # ── LIT-14 : Metabolomics OPLS-DA 4-panel cockpit ────────────────────────
  output$metab_oplsda_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_compute_oplsda", mode = "function"),
        exists("ts_plot_oplsda_cockpit", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    validate(need(length(grp_info$lvls) >= 2L, .trl("Au moins 2 groupes requis pour OPLS-DA.")))
    keep <- grp_info$groups %in% grp_info$lvls[1:2]
    ores <- ts_compute_oplsda(mat[, keep, drop = FALSE], grp_info$groups[keep])
    ts_plot_oplsda_cockpit(ores)
  })

  # ── LIT-22 : Metabolomics Aitchison CLR biplot ───────────────────────────
  output$metab_clr_biplot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_compute_clr", mode = "function"),
        exists("ts_plot_clr_biplot", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    clr_m <- ts_compute_clr(t(mat))
    ts_plot_clr_biplot(clr_m, groups = grp_info$groups)
  })

  output$proteo_median_cv_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_proteo_median_cv", mode = "function"),
        exists("ts_plot_proteo_median_cv", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    cv_df <- tryCatch(ts_proteo_median_cv(mat, sample_type = grp_info$groups), error = function(e) e)
    validate(need(!inherits(cv_df, "error") && is.data.frame(cv_df) && nrow(cv_df) > 0L,
                  .trl("CV médian indisponible.")))
    ts_plot_proteo_median_cv(cv_df)
  })

  .proteo_cv_dist_res <- reactive({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_proteo_cv_distribution", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    tryCatch(ts_proteo_cv_distribution(mat, groups = grp_info$groups), error = function(e) e)
  })

  output$proteo_cv_dist_plot <- renderPlot({
    cv_dist <- .proteo_cv_dist_res()
    req(exists("ts_plot_proteo_cv_distribution", mode = "function"))
    validate(need(!inherits(cv_dist, "error") && is.list(cv_dist) && nrow(cv_dist$cv_long) > 0L,
                  .trl("Distribution CV indisponible.")))
    ts_plot_proteo_cv_distribution(cv_dist)
  })

  output$dl_proteo_cv_dist_png <- downloadHandler(
    filename = function() paste0("proteo_cv_distribution_", Sys.Date(), ".png"),
    content = function(file) {
      cv_dist <- .proteo_cv_dist_res()
      req(!inherits(cv_dist, "error"), is.list(cv_dist), nrow(cv_dist$cv_long) > 0L,
          exists("ts_plot_proteo_cv_distribution", mode = "function"))
      ts_export_plot(file, ts_plot_proteo_cv_distribution(cv_dist),
                     width = 8, height = 5, dpi = 300, format = "png")
    }
  )

  output$dl_proteo_cv_dist_csv <- downloadHandler(
    filename = function() paste0("proteo_cv_distribution_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      cv_dist <- tryCatch(.proteo_cv_dist_res(), error = function(e) NULL)
      if (!is.null(cv_dist) && !inherits(cv_dist, "error") && is.data.frame(cv_dist$group_summary)) {
        utils::write.csv(cv_dist$group_summary, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  output$proteo_detect_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_plot_proteo_detect", mode = "function"))
    ts_plot_proteo_detect(mat)
  })

  output$proteo_residuals_qq_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_plot_proteo_residuals_qq", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    ts_plot_proteo_residuals_qq(expr_mat = mat, groups = grp_info$groups)
  })

  output$proteo_sample_size_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_proteo_sample_size", mode = "function"),
        exists("ts_plot_proteo_sample_size", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    ss_res <- tryCatch(ts_proteo_sample_size(expr_mat = mat, groups = grp_info$groups), error = function(e) e)
    validate(need(!inherits(ss_res, "error"), if (inherits(ss_res, "error")) conditionMessage(ss_res) else ""))
    ts_plot_proteo_sample_size(ss_res)
  })

  # ── A-PM-02 (Curtain/CurtainPTM): Quantitative Rank Plot w/ search groups ──
  .proteo_rank_res <- reactive({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_proteo_rank_data", mode = "function"))
    st <- input$proteo_rank_stat %||% "mean"
    if (!(st %in% c("mean", "median"))) st <- "mean"
    q_txt <- trimws(as.character(input$proteo_rank_query %||% ""))
    sg <- if (nzchar(q_txt)) q_txt else NULL
    tryCatch(
      ts_proteo_rank_data(mat, stat = st, search_groups = sg,
                          log_transform = isTRUE(input$proteo_rank_log)),
      error = function(e) e
    )
  })

  output$proteo_rank_plot <- renderPlot({
    rk <- .proteo_rank_res()
    req(exists("ts_plot_proteo_rank", mode = "function"))
    validate(need(!inherits(rk, "error") && is.list(rk) && nrow(rk$table) > 0L,
                  if (inherits(rk, "error")) conditionMessage(rk) else .trl("Rang quantitatif indisponible.")))
    ts_plot_proteo_rank(rk)
  })

  output$dl_proteo_rank_png <- downloadHandler(
    filename = function() paste0("proteo_rank_", Sys.Date(), ".png"),
    content = function(file) {
      rk <- .proteo_rank_res()
      req(!inherits(rk, "error"), is.list(rk), nrow(rk$table) > 0L,
          exists("ts_plot_proteo_rank", mode = "function"))
      ts_export_plot(file, ts_plot_proteo_rank(rk), width = 8, height = 5, dpi = 300, format = "png")
    }
  )

  output$dl_proteo_rank_csv <- downloadHandler(
    filename = function() paste0("proteo_rank_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      rk <- tryCatch(.proteo_rank_res(), error = function(e) NULL)
      if (!is.null(rk) && !inherits(rk, "error") && is.data.frame(rk$table)) {
        utils::write.csv(rk$table, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  # ── A-PM-03 (Curtain/CurtainPTM): Sample Profile trend across replicates ───
  .proteo_profile_res <- reactive({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_proteo_sample_profile_data", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    f_txt <- trimws(as.character(input$proteo_profile_features %||% ""))
    feats <- if (nzchar(f_txt)) f_txt else NULL
    tryCatch(
      ts_proteo_sample_profile_data(
        mat, features = feats, groups = grp_info$groups,
        z_score = isTRUE(input$proteo_profile_zscore)
      ),
      error = function(e) e
    )
  })

  output$proteo_profile_plot <- renderPlot({
    pr <- .proteo_profile_res()
    req(exists("ts_plot_proteo_sample_profile", mode = "function"))
    validate(need(!inherits(pr, "error") && is.list(pr) && nrow(pr$long_df) > 0L,
                  if (inherits(pr, "error")) conditionMessage(pr) else .trl("Profils réplicats indisponibles.")))
    ts_plot_proteo_sample_profile(pr)
  })

  output$dl_proteo_profile_png <- downloadHandler(
    filename = function() paste0("proteo_sample_profile_", Sys.Date(), ".png"),
    content = function(file) {
      pr <- .proteo_profile_res()
      req(!inherits(pr, "error"), is.list(pr), nrow(pr$long_df) > 0L,
          exists("ts_plot_proteo_sample_profile", mode = "function"))
      ts_export_plot(file, ts_plot_proteo_sample_profile(pr), width = 8.5, height = 5, dpi = 300, format = "png")
    }
  )

  output$dl_proteo_profile_csv <- downloadHandler(
    filename = function() paste0("proteo_sample_profile_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      pr <- tryCatch(.proteo_profile_res(), error = function(e) NULL)
      if (!is.null(pr) && !inherits(pr, "error") && is.data.frame(pr$long_df)) {
        utils::write.csv(pr$long_df, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  # ── A-PM-10 (FragPipe-Analyst): Feature count coverage + TMT plex PCA ──────
  .proteo_cov_res <- reactive({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_proteo_feature_coverage", mode = "function"))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    tryCatch(ts_proteo_feature_coverage(mat, groups = grp_info$groups), error = function(e) e)
  })

  .proteo_plex_pca_res <- reactive({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_proteo_plex_pca", mode = "function"))
    meta <- if (!is.null(global_data$bulk_obj) && is.data.frame(global_data$bulk_obj$metadata)) {
      global_data$bulk_obj$metadata
    } else NULL
    p_col <- trimws(as.character(input$proteo_plex_col %||% ""))
    if (!nzchar(p_col)) p_col <- NULL
    tryCatch(
      ts_proteo_plex_pca(
        mat, sample_meta = meta, plex_col = p_col,
        condition_col = shared_rv$active_condition_col
      ),
      error = function(e) e
    )
  })

  output$proteo_coverage_plot <- renderPlot({
    cov <- .proteo_cov_res()
    req(exists("ts_plot_proteo_feature_coverage", mode = "function"))
    validate(need(!inherits(cov, "error") && is.list(cov) && nrow(cov$per_sample) > 0L,
                  if (inherits(cov, "error")) conditionMessage(cov) else .trl("Couverture indisponible.")))
    ts_plot_proteo_feature_coverage(cov)
  })

  output$proteo_plex_pca_plot <- renderPlot({
    pca_r <- .proteo_plex_pca_res()
    req(exists("ts_plot_proteo_plex_pca", mode = "function"))
    validate(need(!inherits(pca_r, "error") && is.list(pca_r) && nrow(pca_r$scores) >= 3L,
                  if (inherits(pca_r, "error")) conditionMessage(pca_r) else .trl("PCA TMT indisponible (≥ 3 échantillons requis).")))
    ts_plot_proteo_plex_pca(pca_r)
  })

  output$dl_proteo_cov_png <- downloadHandler(
    filename = function() paste0("proteo_coverage_", Sys.Date(), ".png"),
    content = function(file) {
      cov <- .proteo_cov_res()
      req(!inherits(cov, "error"), is.list(cov), nrow(cov$per_sample) > 0L,
          exists("ts_plot_proteo_feature_coverage", mode = "function"))
      ts_export_plot(file, ts_plot_proteo_feature_coverage(cov), width = 8, height = 5, dpi = 300, format = "png")
    }
  )

  output$dl_proteo_pca_png <- downloadHandler(
    filename = function() paste0("proteo_tmt_plex_pca_", Sys.Date(), ".png"),
    content = function(file) {
      pca_r <- .proteo_plex_pca_res()
      req(!inherits(pca_r, "error"), is.list(pca_r), nrow(pca_r$scores) >= 3L,
          exists("ts_plot_proteo_plex_pca", mode = "function"))
      ts_export_plot(file, ts_plot_proteo_plex_pca(pca_r), width = 8, height = 5, dpi = 300, format = "png")
    }
  )

  output$dl_proteo_cov_csv <- downloadHandler(
    filename = function() paste0("proteo_coverage_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      cov <- tryCatch(.proteo_cov_res(), error = function(e) NULL)
      if (!is.null(cov) && !inherits(cov, "error") && is.data.frame(cov$per_sample)) {
        utils::write.csv(cov$per_sample, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  .bulk_wave1_pca <- reactive({
    mat <- shared_rv$filtered_counts
    req(mat, nrow(mat) >= 5L, ncol(mat) >= 4L)
    mat_c <- mat[apply(mat, 1L, function(r) all(is.finite(r)) && stats::var(r) > 0), , drop = FALSE]
    req(nrow(mat_c) >= 3L)
    stats::prcomp(t(mat_c), center = TRUE, scale. = TRUE)
  })

  output$bulk_mds_scree_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    bo <- global_data$bulk_obj
    req(mat, exists("ts_bulk_mds_scree", mode = "function"),
        exists("ts_plot_bulk_mds_scree", mode = "function"))
    mds_res <- tryCatch(ts_bulk_mds_scree(mat, meta = bo$metadata, top = min(500L, nrow(mat))),
                        error = function(e) e)
    validate(need(!inherits(mds_res, "error"), if (inherits(mds_res, "error")) conditionMessage(mds_res) else ""))
    ts_plot_bulk_mds_scree(mds_res)
  })

  output$bulk_hi_loadings_plot <- renderPlot({
    pca_obj <- .bulk_wave1_pca()
    req(exists("ts_plot_bulk_hi_loadings", mode = "function"))
    ts_plot_bulk_hi_loadings(pca_obj, pc = 1L, top_n = 10L)
  })

  output$bulk_correlate_pcs_plot <- renderPlot({
    pca_obj <- .bulk_wave1_pca()
    bo <- global_data$bulk_obj
    req(bo$metadata, exists("ts_bulk_correlate_pcs", mode = "function"),
        exists("ts_plot_bulk_correlate_pcs", mode = "function"))
    cor_df <- tryCatch(ts_bulk_correlate_pcs(pca_obj, meta = bo$metadata), error = function(e) e)
    validate(need(!inherits(cor_df, "error") && is.data.frame(cor_df) && nrow(cor_df) > 0L,
                  .trl("Aucune corrélation PC × covariable calculée.")))
    ts_plot_bulk_correlate_pcs(cor_df)
  })

  # ── Wave 1 A-Minus Bulk Extensions (AM-BE-08 pca2go, AM-BE-14 SNP swap) ──
  bulk_pca2go_rv <- reactiveVal(NULL)

  observeEvent(input$btn_pca2go_run, {
    req(exists("ts_bulk_pca2go", mode = "function"),
        exists("bulk_load_gene_sets", mode = "function"))
    pca_obj <- tryCatch(.bulk_wave1_pca(), error = function(e) e)
    if (inherits(pca_obj, "error") || !inherits(pca_obj, "prcomp")) {
      bulk_pca2go_rv(list(error = .trl("Filtrez et normalisez d'abord les comptes Bulk (>= 5 gènes, >= 4 échantillons).")))
      return()
    }
    pc_i <- suppressWarnings(as.integer(input$bulk_pca2go_pc %||% 1L)[1L])
    if (!is.finite(pc_i) || pc_i < 1L || pc_i > ncol(pca_obj$rotation)) {
      bulk_pca2go_rv(list(error = sprintf(.trl("Indice PC invalide (1 à %d)."), ncol(pca_obj$rotation))))
      return()
    }
    top_n <- suppressWarnings(as.integer(input$bulk_pca2go_topn %||% 50L)[1L])
    if (!is.finite(top_n) || top_n < 5L) top_n <- 50L
    min_ov <- suppressWarnings(as.integer(input$bulk_pca2go_min_ov %||% 2L)[1L])
    if (!is.finite(min_ov) || min_ov < 1L) min_ov <- 2L
    pack <- input$bulk_pca2go_pack %||% "msigdb_hallmark"
    org <- input$bulk_pca2go_org %||% "human"
    gs <- tryCatch(bulk_load_gene_sets(source = pack, organism = org), error = function(e) e)
    if (inherits(gs, "error") || !is.list(gs) || length(gs) == 0L) {
      msg <- if (inherits(gs, "error")) conditionMessage(gs) else .trl("Banque de voies vide ou indisponible.")
      bulk_pca2go_rv(list(error = msg))
      return()
    }
    res <- tryCatch(
      ts_bulk_pca2go(pca_obj, gene_sets = gs, pc = pc_i, top_n = top_n, min_overlap = min_ov),
      error = function(e) e
    )
    if (inherits(res, "error")) {
      bulk_pca2go_rv(list(error = conditionMessage(res)))
    } else {
      bulk_pca2go_rv(list(result = res, error = NULL))
    }
  })

  output$bulk_pca2go_plot <- renderPlot({
    global_data$language
    req(exists("ts_plot_bulk_pca2go", mode = "function"))
    st <- bulk_pca2go_rv()
    validate(need(!is.null(st), .trl("Cliquez sur 'Analyser pôles PC' pour enrichir les pôles positif et négatif.")))
    validate(need(is.null(st$error) && !is.null(st$result), st$error %||% .trl("Erreur pca2go.")))
    ts_plot_bulk_pca2go(st$result, top_terms = 10L)
  })

  output$bulk_pca2go_summary <- renderText({
    global_data$language
    st <- bulk_pca2go_rv()
    if (is.null(st)) return(.trl("En attente d'analyse pca2go."))
    if (!is.null(st$error)) return(paste0(.trl("Erreur : "), st$error))
    r <- st$result
    sprintf(
      .trl("PC%d | Univers : %d gènes | Pôle (+) : %d terme(s) enrichi(s) | Pôle (-) : %d terme(s) enrichi(s)"),
      r$pc, r$background_size, nrow(r$pos_enrichment), nrow(r$neg_enrichment)
    )
  })

  .bulk_snp_res <- reactive({
    req(exists("ts_bulk_snp_swap_matrix", mode = "function"))
    f_in <- input$bulk_snp_file
    src_label <- NULL
    mat <- NULL
    if (!is.null(f_in) && !is.null(f_in$datapath) && nzchar(f_in$datapath) && file.exists(f_in$datapath)) {
      ext <- tolower(tools::file_ext(f_in$name %||% f_in$datapath))
      sep <- if (ext %in% c("tsv", "txt")) "\t" else ","
      df <- tryCatch(
        utils::read.delim(f_in$datapath, sep = sep, check.names = FALSE, stringsAsFactors = FALSE),
        error = function(e) e
      )
      if (inherits(df, "error")) return(list(error = conditionMessage(df)))
      if (ncol(df) < 3L) return(list(error = .trl("Le fichier SNP doit contenir une colonne d'identifiants et au moins 2 échantillons.")))
      rn <- as.character(df[[1L]])
      num_df <- df[, -1L, drop = FALSE]
      num_mat <- suppressWarnings(apply(num_df, 2L, as.numeric))
      if (!is.matrix(num_mat)) num_mat <- matrix(num_mat, ncol = ncol(num_df))
      rownames(num_mat) <- make.unique(ifelse(is.na(rn) | !nzchar(rn), paste0("SNP_", seq_along(rn)), rn))
      colnames(num_mat) <- colnames(num_df)
      mat <- num_mat
      src_label <- paste0(.trl("Source : fichier SNP "), basename(f_in$name %||% "upload"))
    } else if (isTRUE(input$bulk_snp_use_expr %||% TRUE)) {
      raw_m <- shared_rv$filtered_counts
      if (is.null(raw_m)) return(list(error = .trl("Importez un fichier SNP ou lancez d'abord Filtrage & VST.")))
      m <- tryCatch(as.matrix(raw_m), error = function(e) NULL)
      if (is.null(m) || !is.numeric(m) || ncol(m) < 2L || nrow(m) < 2L) {
        return(list(error = .trl("Matrice d'expression invalide (< 2x2).")))
      }
      mat <- m
      src_label <- .trl("Source : expression filtrée (vérification d'identité inter-échantillons)")
    } else {
      return(list(error = .trl("Importez une matrice SNP/Beta CSV/TSV ou activez le repli sur l'expression.")))
    }

    thr <- suppressWarnings(as.numeric(input$bulk_snp_thresh %||% 0.85)[1L])
    if (!is.finite(thr) || thr < 0 || thr > 1) thr <- 0.85

    pairs_raw <- trimws(as.character(input$bulk_snp_pairs %||% "")[1L])
    exp_pairs <- NULL
    if (nzchar(pairs_raw)) {
      tokens <- trimws(unlist(strsplit(pairs_raw, ",", fixed = TRUE), use.names = FALSE))
      tokens <- tokens[nzchar(tokens)]
      parsed <- lapply(tokens, function(tk) {
        p <- trimws(unlist(strsplit(tk, ":", fixed = TRUE), use.names = FALSE))
        if (length(p) >= 2L && nzchar(p[1L]) && nzchar(p[2L])) c(p[1L], p[2L]) else NULL
      })
      parsed <- Filter(Negate(is.null), parsed)
      if (length(parsed) > 0L) exp_pairs <- parsed
    }

    res <- tryCatch(
      ts_bulk_snp_swap_matrix(mat, pair_thresh = thr, expected_pairs = exp_pairs),
      error = function(e) e
    )
    if (inherits(res, "error")) return(list(error = conditionMessage(res)))
    list(result = res, source = src_label, error = NULL)
  })

  output$bulk_snp_swap_plot <- renderPlot({
    global_data$language
    req(exists("ts_plot_bulk_snp_heatmap", mode = "function"))
    st <- .bulk_snp_res()
    validate(need(is.null(st$error) && !is.null(st$result), st$error %||% .trl("Erreur SNP swap QC.")))
    ts_plot_bulk_snp_heatmap(st$result, title = .trl("QC Échange d'échantillons (Corrélation)"))
  })

  output$bulk_snp_swap_summary <- renderText({
    global_data$language
    st <- .bulk_snp_res()
    if (!is.null(st$error)) return(st$error)
    r <- st$result
    head_line <- sprintf(
      "%s | %d %s | r >= %.2f | %d %s",
      st$source, nrow(r$cor_mat), .trl("échantillons"),
      r$pair_thresh, r$n_flagged, .trl("paire(s) signalée(s)")
    )
    if (r$n_flagged == 0L) return(paste(head_line, .trl("Aucune anomalie détectée."), sep = "\n"))
    fp <- utils::head(r$flagged_pairs, 10L)
    lines <- sprintf("  %s <-> %s : r = %.3f [%s]", fp$sample_a, fp$sample_b, fp$cor, fp$reason)
    paste(c(head_line, lines), collapse = "\n")
  })

  # ── Wave 1 Perseus / GNPS2 (PM-02, PM-03, PM-14) ──────────────────────────
  output$perseus_volcano_plot <- renderPlot({
    res <- .prepare_t9_de_df(active_de_results())
    req(res, exists("ts_plot_perseus_volcano", mode = "function"))
    fdr_v <- suppressWarnings(as.numeric(input$perseus_fdr %||% 0.05))
    if (!is.finite(fdr_v) || fdr_v <= 0 || fdr_v >= 1) fdr_v <- 0.05
    s0_v <- suppressWarnings(as.numeric(input$perseus_s0 %||% 0.1))
    if (!is.finite(s0_v) || s0_v < 0) s0_v <- 0.1
    ts_plot_perseus_volcano(res, fdr = fdr_v, s0 = s0_v, label_top = 10L)
  })

  output$perseus_impute_overlay_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, exists("ts_plot_perseus_impute_overlay", mode = "function"))
    ts_plot_perseus_impute_overlay(mat, width = 0.3, downshift = 1.8)
  })

  output$perseus_multiscatter_plot <- renderPlot({
    mat <- shared_rv$filtered_counts
    req(mat, ncol(mat) >= 2L, nrow(mat) >= 3L,
        exists("ts_plot_perseus_multiscatter", mode = "function"))
    ts_plot_perseus_multiscatter(mat, method = "pearson", max_samples = 8L)
  })

  # ── Wave 1 Perseus / GNPS2 (PM-04: Mirror Cosine) ────────────────────────
  observeEvent(shared_rv$contrasts, {
    sel <- .resolve_pm04_contrast_selection(
      choices = names(shared_rv$contrasts),
      cur_q = isolate(input$pm04_query_contrast),
      cur_r = isolate(input$pm04_ref_contrast),
      active_contrast = isolate(shared_rv$active_contrast)
    )
    updateSelectInput(session, "pm04_query_contrast", choices = sel$choices, selected = sel$query)
    updateSelectInput(session, "pm04_ref_contrast", choices = sel$choices, selected = sel$ref)
  }, ignoreNULL = FALSE)

  output$perseus_gnps_mirror_plot <- renderPlot({
    global_data$language
    req(exists("ts_gnps_mirror_cosine", mode = "function"),
        exists("ts_plot_gnps_mirror", mode = "function"))
    contrasts <- shared_rv$contrasts
    validate(need(
      is.list(contrasts) && length(contrasts) >= 2L,
      .trl("Calculez au moins 2 contrastes (ou utilisez Pairwise auto) pour comparer deux signatures en miroir.")
    ))
    q_name <- input$pm04_query_contrast
    r_name <- input$pm04_ref_contrast
    validate(need(
      !is.null(q_name) && nzchar(q_name) && q_name %in% names(contrasts) &&
        !is.null(r_name) && nzchar(r_name) && r_name %in% names(contrasts),
      .trl("Sélectionnez deux contrastes valides pour la comparaison miroir.")
    ))
    built <- tryCatch(
      .build_pm04_mirror_plot(
        contrasts = contrasts,
        query_name = q_name,
        ref_name = r_name,
        top_n = input$pm04_top_n %||% 30L
      ),
      error = function(e) e
    )
    validate(need(
      !inherits(built, "error") && is.list(built) && !is.null(built$plot),
      .trl("Aucune entité numérique valide pour le tracé miroir GNPS2.")
    ))
    built$plot
  })

  # ── Wave 1 Bulk S-Tier Extensions (BE-01..04) ─────────────────────────────
  .be_expr_mat <- function() {
    mat <- if (!is.null(shared_rv$vst_mat) && is.matrix(shared_rv$vst_mat) &&
               is.numeric(shared_rv$vst_mat) && nrow(shared_rv$vst_mat) > 0L) {
      shared_rv$vst_mat
    } else if (!is.null(shared_rv$filtered_counts)) {
      m <- tryCatch(as.matrix(shared_rv$filtered_counts), error = function(e) NULL)
      if (!is.null(m) && is.numeric(m)) m else NULL
    } else {
      NULL
    }
    mat
  }

  .be_top_genes <- function(mat, top_n = 25L) {
    if (is.null(mat) || nrow(mat) == 0L) return(character(0))
    n_k <- max(1L, min(as.integer(top_n %||% 25L), nrow(mat)))
    rn <- rownames(mat)
    if (is.null(rn)) return(seq_len(n_k))
    res <- tryCatch(active_de_results(), error = function(e) NULL)
    if (is.data.frame(res) && nrow(res) > 0L && "gene" %in% names(res)) {
      ord <- if ("padj" %in% names(res)) order(res$padj, na.last = TRUE) else seq_len(nrow(res))
      cand <- intersect(as.character(res$gene[ord]), rn)
      if (length(cand) >= min(3L, n_k)) return(utils::head(cand, n_k))
    }
    rv <- apply(mat, 1L, stats::var, na.rm = TRUE)
    rv[!is.finite(rv)] <- -Inf
    rn[utils::head(order(rv, decreasing = TRUE), n_k)]
  }

  output$be01_parallel_coords_plot <- renderPlot({
    global_data$language
    req(exists("ts_plot_bulk_parallel_coords", mode = "function"))
    mat <- .be_expr_mat()
    validate(need(
      is.matrix(mat) && is.numeric(mat) && nrow(mat) >= 1L && ncol(mat) >= 2L,
      .trl("Matrice insuffisante pour les coordonnées parallèles (min 2 échantillons).")
    ))
    grp_info <- .resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat)
    cond_vec <- grp_info$groups
    if (!is.null(cond_vec)) {
      keep <- !is.na(cond_vec) & nzchar(trimws(as.character(cond_vec)))
      if (sum(keep) >= 2L) {
        mat <- mat[, keep, drop = FALSE]
        cond_vec <- as.character(cond_vec[keep])
      } else {
        cond_vec <- NULL
      }
    }
    validate(need(
      !is.null(cond_vec) && length(unique(cond_vec)) >= 2L,
      .trl("Au moins 2 conditions distinctes sans NA sont requises pour les coordonnées parallèles.")
    ))
    top_n <- suppressWarnings(as.integer(input$be01_top_n %||% 25L))
    if (is.na(top_n) || top_n < 1L) top_n <- 25L
    sel <- .be_top_genes(mat, top_n = top_n)
    sub_mat <- mat[sel, , drop = FALSE]
    res <- tryCatch(active_de_results(), error = function(e) NULL)
    hl_genes <- NULL
    if (is.data.frame(res) && nrow(res) > 0L && "gene" %in% names(res) && !is.null(rownames(sub_mat))) {
      ord <- if ("padj" %in% names(res)) order(res$padj, na.last = TRUE) else seq_len(nrow(res))
      hl_genes <- utils::head(intersect(as.character(res$gene[ord]), rownames(sub_mat)), 5L)
      if (length(hl_genes) == 0L) hl_genes <- NULL
    }
    p <- tryCatch(
      ts_plot_bulk_parallel_coords(
        sub_mat,
        conditions = cond_vec,
        highlight_genes = hl_genes,
        z_scale = isTRUE(input$be01_z_scale)
      ),
      error = function(e) e
    )
    validate(need(!inherits(p, "error"), if (inherits(p, "error")) conditionMessage(p) else ""))
    p
  })

  output$be02_feature_space_plot <- renderPlot({
    global_data$language
    req(exists("ts_bulk_feature_pca", mode = "function"),
        exists("ts_plot_bulk_feature_space", mode = "function"))
    mat <- .be_expr_mat()
    validate(need(
      is.matrix(mat) && is.numeric(mat) && nrow(mat) >= 3L && ncol(mat) >= 2L,
      .trl("Matrice insuffisante pour la PCA des features (min 3 gènes × 2 échantillons).")
    ))
    pca_res <- tryCatch(
      ts_bulk_feature_pca(mat, n_pcs = 2L, scale = isTRUE(input$be02_scale)),
      error = function(e) e
    )
    validate(need(!inherits(pca_res, "error"), if (inherits(pca_res, "error")) conditionMessage(pca_res) else ""))
    hl_n <- suppressWarnings(as.integer(input$be02_highlight_n %||% 8L))
    if (is.na(hl_n) || hl_n < 0L) hl_n <- 8L
    hl_genes <- NULL
    if (hl_n > 0L) {
      res <- tryCatch(active_de_results(), error = function(e) NULL)
      if (is.data.frame(res) && nrow(res) > 0L && "gene" %in% names(res)) {
        ord <- if ("padj" %in% names(res)) order(res$padj, na.last = TRUE) else seq_len(nrow(res))
        hl_genes <- utils::head(intersect(as.character(res$gene[ord]), pca_res$coords$gene), hl_n)
        if (length(hl_genes) == 0L) hl_genes <- NULL
      }
    }
    p <- tryCatch(ts_plot_bulk_feature_space(pca_res, highlight_genes = hl_genes), error = function(e) e)
    validate(need(!inherits(p, "error"), if (inherits(p, "error")) conditionMessage(p) else ""))
    p
  })

  output$be03_enrichment_wordcloud_plot <- renderPlot({
    global_data$language
    req(exists("ts_plot_enrichment_word_cloud", mode = "function"))
    terms <- character(0)
    scores <- numeric(0)

    # 1. Try metabolomics MSEA
    msea <- tryCatch(metab_msea_res(), error = function(e) NULL)
    if (is.list(msea) && is.data.frame(msea$table) && nrow(msea$table) > 0L) {
      t_col <- intersect(c("pathway", "term", "name", "description"), names(msea$table))[1L]
      s_col <- intersect(c("NES", "nes", "score", "padj", "pval"), names(msea$table))[1L]
      if (!is.na(t_col) && !is.na(s_col)) {
        terms <- as.character(msea$table[[t_col]])
        raw_s <- suppressWarnings(as.numeric(msea$table[[s_col]]))
        scores <- if (s_col %in% c("padj", "pval")) -log10(pmax(raw_s, 1e-300)) else raw_s
      }
    }

    # 2. Try lipidomics LION enrichment
    if (length(terms) == 0L) {
      lion <- tryCatch(lipid_lion_res(), error = function(e) NULL)
      if (is.data.frame(lion) && nrow(lion) > 0L) {
        t_col <- intersect(c("term", "description", "pathway", "name"), names(lion))[1L]
        s_col <- intersect(c("score", "NES", "es", "padj", "pval"), names(lion))[1L]
        if (!is.na(t_col) && !is.na(s_col)) {
          terms <- as.character(lion[[t_col]])
          raw_s <- suppressWarnings(as.numeric(lion[[s_col]]))
          scores <- if (s_col %in% c("padj", "pval")) -log10(pmax(raw_s, 1e-300)) else raw_s
        }
      }
    }

    # 3. Try PTM KSEA
    if (length(terms) == 0L) {
      ksea <- tryCatch(ptm_ksea_res(), error = function(e) NULL)
      if (is.data.frame(ksea) && nrow(ksea) > 0L) {
        t_col <- intersect(c("kinase", "term", "pathway"), names(ksea))[1L]
        s_col <- intersect(c("z_score", "zscore", "score", "padj", "pval"), names(ksea))[1L]
        if (!is.na(t_col) && !is.na(s_col)) {
          terms <- as.character(ksea[[t_col]])
          raw_s <- suppressWarnings(as.numeric(ksea[[s_col]]))
          scores <- if (s_col %in% c("padj", "pval")) -log10(pmax(raw_s, 1e-300)) else raw_s
        }
      }
    }

    # 4. Fallback to top DE features
    if (length(terms) == 0L) {
      res <- tryCatch(active_de_results(), error = function(e) NULL)
      if (is.data.frame(res) && nrow(res) > 0L && "gene" %in% names(res)) {
        if ("padj" %in% names(res)) {
          ord <- order(res$padj, na.last = TRUE)
          sub <- utils::head(res[ord, , drop = FALSE], 60L)
          terms <- as.character(sub$gene)
          scores <- -log10(pmax(suppressWarnings(as.numeric(sub$padj)), 1e-300))
        } else if ("log2FoldChange" %in% names(res)) {
          ord <- order(-abs(suppressWarnings(as.numeric(res$log2FoldChange))), na.last = TRUE)
          sub <- utils::head(res[ord, , drop = FALSE], 60L)
          terms <- as.character(sub$gene)
          scores <- suppressWarnings(as.numeric(sub$log2FoldChange))
        }
      }
    }

    ok <- !is.na(terms) & nzchar(trimws(terms)) & is.finite(scores)
    terms <- terms[ok]
    scores <- scores[ok]
    validate(need(
      length(terms) >= 1L,
      .trl("Aucun terme d'enrichissement ou résultat DE disponible pour le nuage de mots.")
    ))
    max_t <- suppressWarnings(as.integer(input$be03_max_terms %||% 25L))
    if (is.na(max_t) || max_t < 1L) max_t <- 25L
    p <- tryCatch(
      ts_plot_enrichment_word_cloud(terms, scores, max_terms = max_t),
      error = function(e) e
    )
    validate(need(!inherits(p, "error"), if (inherits(p, "error")) conditionMessage(p) else ""))
    p
  })

  be04_reorder_res <- reactive({
    global_data$language
    req(exists("ts_heatmap_reorder_matrix", mode = "function"))
    mat <- .be_expr_mat()
    validate(need(
      is.matrix(mat) && is.numeric(mat) && nrow(mat) >= 2L && ncol(mat) >= 2L,
      .trl("Matrice insuffisante pour le réordonnancement heatmap.")
    ))
    top_n <- suppressWarnings(as.integer(input$be04_top_n %||% 25L))
    if (is.na(top_n) || top_n < 2L) top_n <- 25L
    sel <- .be_top_genes(mat, top_n = top_n)
    sub_mat <- mat[sel, , drop = FALSE]
    if (is.null(rownames(sub_mat))) rownames(sub_mat) <- paste0("Gene_", seq_len(nrow(sub_mat)))
    if (is.null(colnames(sub_mat))) colnames(sub_mat) <- paste0("Sample_", seq_len(ncol(sub_mat)))
    rm_val <- input$be04_row_method %||% "hclust"
    if (!rm_val %in% c("hclust", "variance", "mean", "none")) rm_val <- "hclust"
    cm_val <- input$be04_col_method %||% "none"
    if (!cm_val %in% c("none", "hclust", "mean")) cm_val <- "none"
    reord <- tryCatch(
      ts_heatmap_reorder_matrix(sub_mat, row_method = rm_val, col_method = cm_val),
      error = function(e) e
    )
    validate(need(!inherits(reord, "error"), if (inherits(reord, "error")) conditionMessage(reord) else ""))
    list(reord = reord, row_method = rm_val, col_method = cm_val)
  })

  output$be04_reorder_summary <- renderText({
    global_data$language
    out <- tryCatch(be04_reorder_res(), error = function(e) NULL)
    if (is.null(out)) return("")
    r_idx <- paste(utils::head(out$reord$row_idx, 10L), collapse = ", ")
    if (length(out$reord$row_idx) > 10L) r_idx <- paste0(r_idx, ", ...")
    c_idx <- paste(utils::head(out$reord$col_idx, 10L), collapse = ", ")
    if (length(out$reord$col_idx) > 10L) c_idx <- paste0(c_idx, ", ...")
    sprintf(
      "%s [%s] (%s) | %s [%s] (%s)",
      .trl("Ordre appliqué — lignes :"), out$row_method, r_idx,
      .trl("colonnes :"), out$col_method, c_idx
    )
  })

  output$be04_reorder_heatmap_plot <- renderPlot({
    global_data$language
    out <- be04_reorder_res()
    m <- out$reord$mat
    # Row-wise z-score for display clarity
    m_z <- t(apply(m, 1L, function(v) {
      mu <- mean(v, na.rm = TRUE)
      sdv <- stats::sd(v, na.rm = TRUE)
      if (!is.finite(sdv) || sdv == 0) rep(0, length(v)) else (v - mu) / sdv
    }))
    if (!is.matrix(m_z)) m_z <- matrix(m_z, nrow = nrow(m), ncol = ncol(m))
    rn <- rownames(m)
    cn <- colnames(m)
    df <- data.frame(
      row = factor(rep(rn, times = ncol(m_z)), levels = rev(rn)),
      col = factor(rep(cn, each = nrow(m_z)), levels = cn),
      val = as.numeric(m_z),
      stringsAsFactors = FALSE
    )
    ggplot2::ggplot(df, ggplot2::aes(x = .data[["col"]], y = .data[["row"]], fill = .data[["val"]])) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(low = "#2563EB", mid = "#F8FAFC", high = "#DC2626", midpoint = 0, name = "z-score") +
      ggplot2::labs(
        title = sprintf("Heatmap (%s / %s)", out$row_method, out$col_method),
        x = NULL,
        y = NULL
      ) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  })

  # ── A-BE-12 (maftools): Protein-domain mutation hotspot lollipop ──────────
  maf_lollipop_raw_rv <- reactiveVal(NULL)

  observeEvent(input$maf_lollipop_demo, {
    req(exists("ts_mutation_lollipop_demo_data", mode = "function"))
    df_demo <- ts_mutation_lollipop_demo_data()
    maf_lollipop_raw_rv(df_demo)
    updateSelectInput(session, "maf_lollipop_gene", choices = "TP53", selected = "TP53")
  })

  observeEvent(input$maf_lollipop_file, {
    fi <- input$maf_lollipop_file
    req(fi, fi$datapath, file.exists(fi$datapath))
    finfo <- file.info(fi$datapath)
    if (!is.na(finfo$size) && finfo$size > 10 * 1024 * 1024) {
      showNotification(.trl("Erreur:"), type = "error", duration = 6)
      return()
    }
    df_in <- tryCatch({
      first_l <- readLines(fi$datapath, n = 5L, warn = FALSE)
      first_data <- first_l[!grepl("^#", first_l)][1L] %||% ""
      sep_use <- if (grepl("\t", first_data, fixed = TRUE)) "\t" else ","
      utils::read.delim(fi$datapath, sep = sep_use, header = TRUE, comment.char = "#",
                        stringsAsFactors = FALSE, check.names = FALSE)
    }, error = function(e) NULL)
    if (!is.data.frame(df_in) || nrow(df_in) < 1L) return()
    maf_lollipop_raw_rv(df_in)
    g_col <- intersect(c("Hugo_Symbol", "gene", "Gene", "symbol", "SYMBOL"), colnames(df_in))[1L]
    if (!is.na(g_col)) {
      g_tab <- sort(table(trimws(as.character(df_in[[g_col]]))), decreasing = TRUE)
      g_ch <- names(g_tab)[nzchar(names(g_tab))]
      if (length(g_ch) > 0L) {
        updateSelectInput(session, "maf_lollipop_gene", choices = utils::head(g_ch, 100L), selected = g_ch[1L])
      }
    }
  })

  maf_lollipop_obj <- reactive({
    df_raw <- maf_lollipop_raw_rv()
    req(is.data.frame(df_raw), nrow(df_raw) > 0L)
    req(exists("ts_mutation_lollipop_data", mode = "function"))
    g_sel <- input$maf_lollipop_gene
    if (is.null(g_sel) || !nzchar(as.character(g_sel)[1L])) g_sel <- NULL
    tryCatch(ts_mutation_lollipop_data(df_raw, gene = g_sel), error = function(e) NULL)
  })

  output$maf_lollipop_plot <- renderPlot({
    global_data$language
    obj <- maf_lollipop_obj()
    validate(need(
      !is.null(obj),
      .trl("Importez un fichier MAF/TSV/CSV ou cliquez sur « Charger exemple TP53 » pour afficher le lollipop de domaines protéiques.")
    ))
    req(exists("ts_plot_mutation_lollipop", mode = "function"))
    top_k <- suppressWarnings(as.integer(input$maf_lollipop_top_lbl %||% 8L)[1L])
    if (is.na(top_k) || top_k < 0L) top_k <- 8L
    ts_plot_mutation_lollipop(obj, label_top = top_k, tr = .trl)
  }, res = 105)

  output$dl_maf_lollipop_png <- downloadHandler(
    filename = function() {
      obj <- maf_lollipop_obj()
      g <- if (!is.null(obj)) gsub("[^A-Za-z0-9_-]+", "_", obj$gene) else "protein"
      sprintf("lollipop_%s_%s.png", g, format(Sys.Date(), "%Y%m%d"))
    },
    content = function(file) {
      obj <- maf_lollipop_obj()
      p <- if (!is.null(obj) && exists("ts_plot_mutation_lollipop", mode = "function")) {
        ts_plot_mutation_lollipop(obj, label_top = as.integer(input$maf_lollipop_top_lbl %||% 8L), tr = .trl)
      } else {
        ggplot2::ggplot() + ggplot2::theme_void()
      }
      if (exists("ts_export_plot", mode = "function")) {
        ts_export_plot(file, p, width = 10, height = 5, dpi = 300, bg = "white")
      } else {
        ggplot2::ggsave(file, plot = p, width = 10, height = 5, dpi = 300, bg = "white")
      }
    }
  )

  output$dl_maf_lollipop_csv <- downloadHandler(
    filename = function() {
      obj <- maf_lollipop_obj()
      g <- if (!is.null(obj)) gsub("[^A-Za-z0-9_-]+", "_", obj$gene) else "protein"
      sprintf("lollipop_hotspots_%s_%s.csv", g, format(Sys.Date(), "%Y%m%d"))
    },
    content = function(file) {
      obj <- maf_lollipop_obj()
      df_out <- if (!is.null(obj) && is.data.frame(obj$hotspots)) {
        obj$hotspots
      } else {
        data.frame(aa_pos = integer(0), count = integer(0), variant_class = character(0), label = character(0))
      }
      utils::write.csv(df_out, file, row.names = FALSE)
    }
  )

  # ── A-PM-14 (MetaboAnalyst 6.0): Pattern Hunter Profile Correlation ───────
  .pattern_hunter_res <- reactive({
    global_data$language
    req(exists("ts_pattern_hunter_correlate", mode = "function"))
    mat <- .be_expr_mat()
    validate(need(
      is.matrix(mat) && is.numeric(mat) && nrow(mat) >= 2L && ncol(mat) >= 3L,
      .trl("Matrice insuffisante pour Pattern Hunter (min 2 variables × 3 échantillons).")
    ))
    mode_val <- input$ph_mode %||% "template"
    if (!(mode_val %in% c("template", "feature"))) mode_val <- "template"
    method_val <- input$ph_method %||% "pearson"
    if (!(method_val %in% c("pearson", "spearman", "kendall"))) method_val <- "pearson"
    top_n_val <- .sanitize_ph_top_n(input$ph_top_n %||% 25L)
    preset_val <- input$ph_preset %||% "linear_up"
    cust_txt <- trimws(as.character(input$ph_custom_pattern %||% "")[1L])
    pat_vec <- if (identical(mode_val, "template") && nzchar(cust_txt)) cust_txt else NULL

    grp_info <- tryCatch(.resolve_generic_omics_groups(global_data$bulk_obj, shared_rv, mat), error = function(e) NULL)
    grp_use <- NULL
    if (!is.null(grp_info) && !is.null(grp_info$groups) && length(grp_info$groups) == ncol(mat)) {
      g_raw <- trimws(as.character(grp_info$groups))
      if (!anyNA(g_raw) && all(nzchar(g_raw)) && length(unique(g_raw)) >= 2L) {
        grp_use <- g_raw
      }
    }

    tf_val <- trimws(as.character(input$ph_target_feature %||% "")[1L])
    if (identical(mode_val, "feature") && (!nzchar(tf_val) || !(tf_val %in% rownames(mat)))) {
      tf_val <- if (!is.null(rownames(mat)) && length(rownames(mat)) > 0L) rownames(mat)[1L] else NULL
    }

    tryCatch(
      ts_pattern_hunter_correlate(
        expr_mat = mat,
        groups = grp_use,
        mode = mode_val,
        target_feature = if (identical(mode_val, "feature")) tf_val else NULL,
        pattern_vec = pat_vec,
        preset = preset_val,
        method = method_val,
        top_n = top_n_val
      ),
      error = function(e) e
    )
  })

  output$metab_pattern_hunter_plot <- renderPlot({
    global_data$language
    res <- .pattern_hunter_res()
    validate(need(!inherits(res, "error"),
                  if (inherits(res, "error")) conditionMessage(res) else ""))
    req(exists("ts_plot_pattern_hunter", mode = "function"))
    top_n_val <- .sanitize_ph_top_n(input$ph_top_n %||% 25L)
    ts_plot_pattern_hunter(res, top_n = top_n_val)
  })

  if (requireNamespace("DT", quietly = TRUE)) {
    output$metab_pattern_hunter_table <- DT::renderDT({
      global_data$language
      res <- .pattern_hunter_res()
      validate(need(!inherits(res, "error") && is.list(res) &&
                      is.data.frame(res$table) && nrow(res$table) > 0L,
                    if (inherits(res, "error")) conditionMessage(res) else .trl("Aucun résultat Pattern Hunter disponible.")))
      ts_datatable(res$table, page_length = 10L, filename_base = "pattern_hunter", filter = "none")
    })
  }

  output$dl_pattern_hunter_png <- downloadHandler(
    filename = function() paste0("pattern_hunter_", Sys.Date(), ".png"),
    content = function(file) {
      res <- .pattern_hunter_res()
      req(!inherits(res, "error"), is.list(res), exists("ts_plot_pattern_hunter", mode = "function"))
      p <- ts_plot_pattern_hunter(res, top_n = .sanitize_ph_top_n(input$ph_top_n %||% 25L))
      ts_export_plot(file, p, width = 8.5, height = 5.5, dpi = 300, format = "png")
    }
  )

  output$dl_pattern_hunter_csv <- downloadHandler(
    filename = function() paste0("pattern_hunter_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      res <- tryCatch(.pattern_hunter_res(), error = function(e) NULL)
      if (!is.null(res) && !inherits(res, "error") && is.data.frame(res$table)) {
        utils::write.csv(res$table, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )

  # ── A-PM-17 (MetaboAnalyst 6.0): RefMet / Lipid Shorthand ID Harmonizer ──
  refmet_state_rv <- reactiveVal(NULL)

  observeEvent(global_data$bulk_obj, {
    refmet_state_rv(NULL)
  }, ignoreNULL = FALSE)

  .refmet_source_data <- function() {
    mat <- shared_rv$filtered_counts
    if (!is.null(mat) && is.matrix(mat) && nrow(mat) >= 1L && !is.null(rownames(mat))) {
      return(list(obj = mat, ids = rownames(mat)))
    }
    de_df <- tryCatch(.prepare_t9_de_df(active_de_results()), error = function(e) NULL)
    if (is.data.frame(de_df) && nrow(de_df) >= 1L) {
      ids <- if ("feature_id" %in% colnames(de_df)) {
        as.character(de_df$feature_id)
      } else if ("gene" %in% colnames(de_df)) {
        as.character(de_df$gene)
      } else {
        rownames(de_df)
      }
      return(list(obj = de_df, ids = ids))
    }
    NULL
  }

  observeEvent(input$btn_run_refmet, {
    req(exists("ts_refmet_harmonize_ids", mode = "function"),
        exists("ts_refmet_apply_harmonization", mode = "function"))
    src <- .refmet_source_data()
    if (is.null(src) || length(src$ids) == 0L) {
      showNotification(.trl("Aucune entité disponible pour l'harmonisation RefMet."),
                       type = "warning", duration = 4)
      return()
    }
    pol <- input$refmet_collision_policy %||% "keep_first"
    if (!(pol %in% c("keep_first", "suffix", "aggregate_mean"))) pol <- "keep_first"
    harm <- tryCatch(ts_refmet_harmonize_ids(src$ids), error = function(e) e)
    if (inherits(harm, "error")) {
      showNotification(conditionMessage(harm), type = "error", duration = 5)
      return()
    }
    applied_obj <- tryCatch(
      ts_refmet_apply_harmonization(src$obj, harm, collision_policy = pol),
      error = function(e) NULL
    )
    app_sum <- if (!is.null(applied_obj)) attr(applied_obj, "refmet_apply_summary") else NULL
    refmet_state_rv(list(harm = harm, apply_summary = app_sum, policy = pol))
    showNotification(
      sprintf("%s %d/%d (%.1f%%) | %s: %d",
              .tr("RefMet harmonisé :"),
              harm$summary$n_mapped, harm$summary$n_total, harm$summary$pct_mapped,
              .tr("Collisions"), harm$summary$n_collisions),
      type = "message", duration = 4
    )
  })

  .refmet_active_state <- reactive({
    global_data$language
    st <- refmet_state_rv()
    if (!is.null(st)) return(st)
    req(exists("ts_refmet_harmonize_ids", mode = "function"))
    src <- .refmet_source_data()
    validate(need(!is.null(src) && length(src$ids) > 0L,
                  .trl("Aucune entité disponible pour l'harmonisation RefMet.")))
    harm <- tryCatch(ts_refmet_harmonize_ids(src$ids), error = function(e) e)
    validate(need(!inherits(harm, "error"),
                  if (inherits(harm, "error")) conditionMessage(harm) else ""))
    list(harm = harm, apply_summary = NULL, policy = input$refmet_collision_policy %||% "keep_first")
  })

  output$refmet_kpi_pills <- renderUI({
    global_data$language
    st <- tryCatch(.refmet_active_state(), error = function(e) NULL)
    if (is.null(st) || !is.list(st$harm)) return(NULL)
    sm <- st$harm$summary
    app_sum <- st$apply_summary
    div(
      class = "d-flex flex-wrap gap-2 my-2",
      tags$span(
        class = "badge text-bg-primary",
        sprintf("%s %d / %d (%.1f%%)", .tr("Mappés RefMet :"), sm$n_mapped, sm$n_total, sm$pct_mapped)
      ),
      tags$span(
        class = if ((sm$n_collisions %||% 0L) > 0L) "badge text-bg-warning text-dark" else "badge text-bg-secondary",
        sprintf("%s: %d", .tr("Collisions"), sm$n_collisions %||% 0L)
      ),
      if (!is.null(app_sum)) tags$span(
        class = "badge text-bg-success",
        sprintf("%s (%s): %d -> %d",
                .tr("Lignes après résolution"), app_sum$collision_policy,
                app_sum$n_before, app_sum$n_after)
      )
    )
  })

  output$refmet_coverage_plot <- renderPlot({
    global_data$language
    st <- .refmet_active_state()
    req(exists("ts_plot_refmet_coverage", mode = "function"))
    ts_plot_refmet_coverage(st$harm)
  })

  if (requireNamespace("DT", quietly = TRUE)) {
    output$refmet_mapping_table <- DT::renderDT({
      global_data$language
      st <- .refmet_active_state()
      req(is.data.frame(st$harm$table), nrow(st$harm$table) > 0L)
      ts_datatable(st$harm$table, page_length = 10L, filename_base = "refmet_harmonization", filter = "none")
    })
  }

  output$dl_refmet_csv <- downloadHandler(
    filename = function() paste0("refmet_harmonization_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) {
      st <- tryCatch(.refmet_active_state(), error = function(e) NULL)
      if (!is.null(st) && is.list(st$harm) && is.data.frame(st$harm$table)) {
        utils::write.csv(st$harm$table, file, row.names = FALSE)
      } else {
        utils::write.csv(data.frame(), file, row.names = FALSE)
      }
    }
  )
}

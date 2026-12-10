# =============================================================================
# modules/spatial/mod_spatial_lr.R — Ligand-Receptor paires (B5 core)
# =============================================================================
# Spatial co-occurrence scoring of Ligand-Receptor (L-R) pairs across k-NN
# neighborhoods using spatial_lr_score(). Supports a curated built-in panel
# (human/mouse canonical pairs) or a user-supplied CSV (ligand, receptor).
# =============================================================================

.spatial_lr_builtin_pairs <- function() {
  data.frame(
    ligand = c(
      "CD274", "CCL5", "CXCL12", "VEGFA", "TGFB1", "TNF", "IL6", "CCL2",
      "SPP1", "COL1A1", "FN1", "LGALS9", "CD47", "APOE", "CSF1", "CXCL9",
      "CXCL10", "IFNG", "EGF", "PDGFB", "HGF", "IGF1", "BMP4", "WNT5A",
      "DLL4", "JAG1", "ICAM1", "VCAM1", "SEMA3A", "NAMPT",
      "Cd274", "Ccl5", "Cxcl12", "Vegfa", "Tgfb1", "Tnf", "Il6", "Ccl2",
      "Spp1", "Col1a1", "Fn1", "Lgals9", "Cd47", "Apoe", "Csf1"
    ),
    receptor = c(
      "PDCD1", "CCR5", "CXCR4", "KDR", "TGFBR1", "TNFRSF1A", "IL6R", "CCR2",
      "CD44", "ITGB1", "ITGA5", "HAVCR2", "SIRPA", "LRP1", "CSF1R", "CXCR3",
      "CXCR3", "IFNGR1", "EGFR", "PDGFRB", "MET", "IGF1R", "BMPR1A", "FZD5",
      "NOTCH1", "NOTCH1", "ITGAL", "ITGA4", "NRP1", "INSR",
      "Pdcd1", "Ccr5", "Cxcr4", "Kdr", "Tgfbr1", "Tnfrsf1a", "Il6r", "Ccr2",
      "Cd44", "Itgb1", "Itga5", "Havcr2", "Sirpa", "Lrp1", "Csf1r"
    ),
    stringsAsFactors = FALSE
  )
}

mod_spatial_lr_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-light", style = "font-size:0.8rem;",
        bsicons::bs_icon("info-circle"), " ",
        i18n$t("Évalue la co-occurrence spatiale de paires ligand-récepteur dans les voisinages k-NN.")),
    fileInput(
      ns("lr_csv"),
      i18n$t("Paires L-R personnalisées (CSV : ligand, receptor)"),
      accept = c(".csv", ".tsv", ".txt")
    ),
    numericInput(ns("k_neighbors"), i18n$t("Voisins spatiaux (neighbors.k)"), 30, min = 5, max = 200, step = 5),
    numericInput(ns("n_perm"), i18n$t("Permutations (enveloppe nulle)"), 100, min = 0, max = 500, step = 10),
    bslib::input_task_button(ns("btn_lr"), i18n$t("Calculer les scores LR"), icon = icon("dna")),
    verbatimTextOutput(ns("lr_progress_text"), placeholder = TRUE)
  )
}

mod_spatial_lr_ui <- function(id) {
  ns <- NS(id)
  navset_card_underline(
    id = ns("lr_tabs"),
    nav_panel(
      i18n$t("Tableau des paires L-R"),
      value = "lr_table_tab",
      div(class = "alert alert-light small mb-2", style = "font-size:0.8rem;",
          i18n$t("Les paires sont triées par |z_score| (Hotspot : z > 0 & p < 0.05 ; Coldspot : z < 0 & p < 0.05).")),
      DT::DTOutput(ns("lr_pairs_table"))
    ),
    nav_panel(
      i18n$t("Carte spatiale L-R"),
      value = "lr_map_tab",
      div(class = "mb-2", uiOutput(ns("slot_pair_selector"))),
      card(full_screen = TRUE, fill = FALSE,
           card_body(fillable = FALSE, plotOutput(ns("lr_spot_map"), height = "520px")))
    ),
    nav_panel(
      i18n$t("Distribution z-score"),
      value = "lr_hist_tab",
      div(class = "alert alert-light small mb-2", style = "font-size:0.8rem;",
          i18n$t("Top 20 paires ligand-récepteur colorées selon le verdict Hotspot / Coldspot / NS.")),
      card(full_screen = TRUE, fill = FALSE,
           card_body(fillable = FALSE, plotOutput(ns("lr_signif_hist"), height = "460px")))
    )
  )
}

mod_spatial_lr_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    observeEvent(global_data$language, {
      updateNumericInput(session, "k_neighbors", label = .tr("Voisins spatiaux (neighbors.k)"))
      updateNumericInput(session, "n_perm", label = .tr("Permutations (enveloppe nulle)"))
    }, ignoreInit = TRUE)

    log_file <- spatial_log_path(session, "lr")
    tracker  <- create_reactive_tracker(session, log_file)

    output$slot_pair_selector <- renderUI({
      global_data$language
      req(shared_rv$lr_result)
      sp <- shared_rv$lr_result$spot_scores
      ps <- shared_rv$lr_result$pair_scores
      if (is.null(ps) || nrow(ps) == 0L) return(NULL)
      avail_pairs <- intersect(ps$pair_name, setdiff(colnames(sp), "id"))
      if (!length(avail_pairs)) avail_pairs <- ps$pair_name
      selectInput(
        ns("slot_lr_pair"),
        .tr("Paire ligand-récepteur"),
        choices = avail_pairs,
        selected = avail_pairs[1L]
      )
    })

    lr_task <- ExtendedTask$new(function(coords, expr_mat, lr_pairs, k_neighbors, n_perm, log_file) {
      mirai::mirai(
        {
          spatial_lr_score(
            coords = coords,
            expr_mat = expr_mat,
            lr_pairs = lr_pairs,
            k_neighbors = k_neighbors,
            n_perm = n_perm,
            log_file = log_file
          )
        },
        coords = coords, expr_mat = expr_mat, lr_pairs = lr_pairs,
        k_neighbors = k_neighbors, n_perm = n_perm, log_file = log_file,
        .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(lr_task, "btn_lr")

    observeEvent(input$btn_lr, {
      req(global_data$spatial_obj$coords)
      sk <- global_data$spatial_obj$sketch %||% global_data$spatial_obj$full
      req(sk)

      lr_pairs <- NULL
      if (!is.null(input$lr_csv) && nzchar(input$lr_csv$datapath %||% "")) {
        lr_pairs <- tryCatch({
          df_up <- utils::read.csv(input$lr_csv$datapath, stringsAsFactors = FALSE)
          cn <- tolower(colnames(df_up))
          l_idx <- which(cn %in% c("ligand", "l", "from", "source"))[1L]
          r_idx <- which(cn %in% c("receptor", "r", "to", "target"))[1L]
          if (is.na(l_idx) || is.na(r_idx)) NULL
          else data.frame(ligand = trimws(as.character(df_up[[l_idx]])),
                          receptor = trimws(as.character(df_up[[r_idx]])),
                          stringsAsFactors = FALSE)
        }, error = function(e) NULL)
        if (is.null(lr_pairs) || nrow(lr_pairs) == 0L) {
          showNotification(.tr("CSV invalide : colonnes 'ligand' et 'receptor' requises."), type = "error", duration = 6)
          return()
        }
      } else {
        lr_pairs <- .spatial_lr_builtin_pairs()
      }

      avail_genes <- rownames(sk)
      matched <- lr_pairs[lr_pairs$ligand %in% avail_genes & lr_pairs$receptor %in% avail_genes, , drop = FALSE]
      used_demo_fallback <- FALSE
      if (nrow(matched) == 0L && is.null(input$lr_csv)) {
        # Fallback for synthetic/demo datasets whose gene names are Gene_1..Gene_N
        if (length(avail_genes) >= 12L) {
          used_demo_fallback <- TRUE
          k_demo <- min(20L, floor(length(avail_genes) / 2L))
          matched <- data.frame(
            ligand = avail_genes[seq_len(k_demo)],
            receptor = avail_genes[k_demo + seq_len(k_demo)],
            stringsAsFactors = FALSE
          )
        }
      }

      if (nrow(matched) == 0L) {
        shared_rv$lr_result <- NULL
        showNotification(.tr("Aucune paire ligand/récepteur trouvée dans l'échantillon."), type = "warning", duration = 6)
        return()
      }

      keep <- unique(c(matched$ligand, matched$receptor))
      expr_mat <- tryCatch(
        as.matrix(SeuratObject::LayerData(sk, layer = "data")[keep, , drop = FALSE]),
        error = function(e) as.matrix(SeuratObject::LayerData(sk, layer = "counts")[keep, , drop = FALSE])
      )

      reset_log(log_file)
      shared_rv$lr_params <- list(
        expr_source = if (used_demo_fallback) "demo_synthetic_pairs" else "sketch_data",
        genes_used = keep,
        k_neighbors = input$k_neighbors,
        n_perm = input$n_perm
      )
      if (used_demo_fallback) {
        showNotification(.tr("Mode démo : aucune paire canonique trouvée, test sur 20 paires synthétiques de l'échantillon."),
                         type = "message", duration = 5)
      }

      lr_task$invoke(
        coords = global_data$spatial_obj$coords,
        expr_mat = expr_mat,
        lr_pairs = matched,
        k_neighbors = input$k_neighbors,
        n_perm = input$n_perm,
        log_file = log_file
      )
    })

    observeEvent(lr_task$status(), {
      if (lr_task$status() == "success") {
        res <- lr_task$result()
        ps <- res$pair_scores
        if (!is.null(ps) && nrow(ps) > 0L) {
          ps$pair_name <- paste0(ps$ligand, "-", ps$receptor)
          ps$signif <- ifelse(
            is.na(ps$p_value) | ps$p_value >= 0.05,
            "NS",
            ifelse(ps$z_score > 0, "Hotspot", "Coldspot")
          )
          res$pair_scores <- ps[order(-abs(ifelse(is.na(ps$z_score), 0, ps$z_score))), , drop = FALSE]
        }
        shared_rv$lr_result <- res
        showNotification(
          .t_fmt(.tr("Scores LR calculés : {pairs} paire(s) évaluée(s), {spots} spot(s)."),
                 pairs = nrow(res$pair_scores), spots = nrow(res$spot_scores)),
          type = "message", duration = 5
        )
      } else if (lr_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(lr_task)
        showNotification(
          .tr("Erreur pendant le calcul des scores LR — voir le log."),
          type = "error", duration = 10
        )
      }
    })

    output$lr_progress_text <- renderText({
      global_data$language
      lines <- tracker()
      if (length(lines) == 0L) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })

    output$lr_pairs_table <- DT::renderDT({
      global_data$language
      req(shared_rv$lr_result)
      df <- shared_rv$lr_result$pair_scores
      if (is.null(df) || nrow(df) == 0L) {
        return(ts_datatable(data.frame(
          pair_name = character(), ligand = character(), receptor = character(),
          mean_score = numeric(), z_score = numeric(), p_value = numeric(), signif = character()
        ), page_length = 15L, filename_base = "spatial_lr_table", filter = "none", scroll_x = FALSE))
      }
      tbl <- df[, c("pair_name", "ligand", "receptor", "mean_score", "z_score", "p_value", "signif"), drop = FALSE]
      dt <- ts_datatable(tbl, page_length = 15L, filename_base = "spatial_lr_table", filter = "none")
      dt <- DT::formatRound(dt, columns = c("mean_score", "z_score"), digits = 3)
      DT::formatSignif(dt, columns = "p_value", digits = 3)
    })

    output$lr_spot_map <- renderPlot({
      global_data$language
      req(shared_rv$lr_result, input$slot_lr_pair, global_data$spatial_obj$coords)
      sp <- shared_rv$lr_result$spot_scores
      coords <- global_data$spatial_obj$coords
      pair <- input$slot_lr_pair
      if (is.null(sp) || !(pair %in% colnames(sp))) {
        return(ggplot2::ggplot() +
                 ggplot2::labs(title = .tr("Carte disponible pour les top 20 paires uniquement")) +
                 ts_theme("minimal"))
      }
      df_plot <- merge(coords[, c("id", "x", "y"), drop = FALSE],
                       sp[, c("id", pair), drop = FALSE], by = "id")
      colnames(df_plot)[4] <- "lr_score"
      p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = x, y = y, color = lr_score)) +
        ggplot2::geom_point(size = 1.8, alpha = 0.9) +
        ggplot2::coord_fixed() +
        ts_theme("minimal", 12) +
        ggplot2::labs(title = paste0(.tr("Score spatial L-R"), " : ", pair),
                      color = .tr("Score L-R"), x = "X", y = "Y")
      if (exists("sc_continuous_colors", mode = "function")) {
        cols <- sc_continuous_colors(
          palette = shared_rv$color_palette %||% "default",
          manual_grad = shared_rv$manual_grad
        )
        p <- p + ggplot2::scale_color_gradientn(colours = cols)
      }
      p
    })

    output$lr_signif_hist <- renderPlot({
      global_data$language
      req(shared_rv$lr_result)
      df <- shared_rv$lr_result$pair_scores
      req(!is.null(df) && nrow(df) > 0L)
      top_df <- utils::head(df[is.finite(df$z_score), , drop = FALSE], 20L)
      if (nrow(top_df) == 0L) {
        return(ggplot2::ggplot() + ggplot2::labs(title = .tr("Aucun z-score (permutations = 0)")) + ts_theme("minimal"))
      }
      hs_cols <- if (exists("spatial_hotspot_colors", mode = "function")) {
        spatial_hotspot_colors(shared_rv)
      } else c("NS" = "#999999", "Hotspot" = "#B2182B", "Coldspot" = "#2166AC")
      pal_vals <- c(
        "NS" = unname(hs_cols["NS"] %||% "#999999"),
        "Hotspot" = unname(hs_cols["Hotspot (chaud)"] %||% hs_cols["Hotspot"] %||% "#B2182B"),
        "Coldspot" = unname(hs_cols["Coldspot (froid)"] %||% hs_cols["Coldspot"] %||% "#2166AC")
      )
      top_df$pair_name <- factor(top_df$pair_name, levels = rev(top_df$pair_name))
      ggplot2::ggplot(top_df, ggplot2::aes(x = pair_name, y = z_score, fill = signif)) +
        ggplot2::geom_col(width = 0.72) +
        ggplot2::geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", color = "#475569") +
        ggplot2::scale_fill_manual(values = pal_vals, drop = FALSE) +
        ggplot2::coord_flip() +
        ts_theme("minimal", 12) +
        ggplot2::labs(
          title = .tr("Top 20 paires L-R par z-score spatial"),
          x = NULL, y = "z-score", fill = .tr("Signification")
        )
    })
  })
}

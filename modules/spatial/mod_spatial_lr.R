# =============================================================================
# modules/spatial/mod_spatial_lr.R — Ligand-Receptor paires (B5 core)
# =============================================================================
# Spatial co-occurrence scoring of Ligand-Receptor (L-R) pairs across k-NN
# neighborhoods using spatial_lr_score(). Supports a curated built-in panel
# (human/mouse canonical pairs) or a user-supplied CSV (ligand, receptor).
# =============================================================================

.spatial_lr_detect_species <- function(avail_genes) {
  g <- as.character(avail_genes %||% character(0))
  g <- g[!is.na(g) & nzchar(g) & !grepl("^Gene_[0-9]+$", g)]
  if (length(g) == 0L) return("human")
  g_sub <- utils::head(g, 500L)
  n_upper <- sum(grepl("^[A-Z][A-Z0-9-]+$", g_sub))
  n_title <- sum(grepl("^[A-Z][a-z][a-z0-9-]+$", g_sub))
  if (n_title > n_upper) "mouse" else "human"
}

.spatial_lr_builtin_pairs <- function(species = "all") {
  human_df <- data.frame(
    ligand = c(
      "CD274", "CCL5", "CXCL12", "VEGFA", "TGFB1", "TNF", "IL6", "CCL2",
      "SPP1", "COL1A1", "FN1", "LGALS9", "CD47", "APOE", "CSF1", "CXCL9",
      "CXCL10", "IFNG", "EGF", "PDGFB", "HGF", "IGF1", "BMP4", "WNT5A",
      "DLL4", "JAG1", "ICAM1", "VCAM1", "SEMA3A", "NAMPT",
      "PDCD1LG2", "CTLA4", "CD80", "CD86", "IL10", "IL1B", "CCL3", "CCL4",
      "CXCL13", "CXCL16", "FGF2", "VEGFC", "ANGPT2", "MDK", "PTN"
    ),
    receptor = c(
      "PDCD1", "CCR5", "CXCR4", "KDR", "TGFBR1", "TNFRSF1A", "IL6R", "CCR2",
      "CD44", "ITGB1", "ITGA5", "HAVCR2", "SIRPA", "LRP1", "CSF1R", "CXCR3",
      "CXCR3", "IFNGR1", "EGFR", "PDGFRB", "MET", "IGF1R", "BMPR1A", "FZD5",
      "NOTCH1", "NOTCH1", "ITGAL", "ITGA4", "NRP1", "INSR",
      "PDCD1", "CD80", "CD28", "CD28", "IL10RA", "IL1R1", "CCR5", "CCR5",
      "CXCR5", "CXCR6", "FGFR1", "FLT4", "TEK", "NCL", "PTPRZ1"
    ),
    stringsAsFactors = FALSE
  )
  mouse_df <- data.frame(
    ligand = c(
      "Cd274", "Ccl5", "Cxcl12", "Vegfa", "Tgfb1", "Tnf", "Il6", "Ccl2",
      "Spp1", "Col1a1", "Fn1", "Lgals9", "Cd47", "Apoe", "Csf1", "Cxcl9",
      "Cxcl10", "Ifng", "Egf", "Pdgfb", "Hgf", "Igf1", "Bmp4", "Wnt5a",
      "Dll4", "Jag1", "Icam1", "Vcam1", "Sema3a", "Nampt",
      "Pdcd1lg2", "Ctla4", "Cd80", "Cd86", "Il10", "Il1b", "Ccl3", "Ccl4",
      "Cxcl13", "Cxcl16", "Fgf2", "Vegfc", "Angpt2", "Mdk", "Ptn"
    ),
    receptor = c(
      "Pdcd1", "Ccr5", "Cxcr4", "Kdr", "Tgfbr1", "Tnfrsf1a", "Il6r", "Ccr2",
      "Cd44", "Itgb1", "Itga5", "Havcr2", "Sirpa", "Lrp1", "Csf1r", "Cxcr3",
      "Cxcr3", "Ifngr1", "Egfr", "Pdgfrb", "Met", "Igf1r", "Bmpr1a", "Fzd5",
      "Notch1", "Notch1", "Itgal", "Itga4", "Nrp1", "Insr",
      "Pdcd1", "Cd80", "Cd28", "Cd28", "Il10ra", "Il1r1", "Ccr5", "Ccr5",
      "Cxcr5", "Cxcr6", "Fgfr1", "Flt4", "Tek", "Ncl", "Ptprz1"
    ),
    stringsAsFactors = FALSE
  )
  if (identical(species, "human")) return(human_df)
  if (identical(species, "mouse")) return(mouse_df)
  rbind(human_df, mouse_df)
}

.spatial_lr_load_database <- function(species = "auto", avail_genes = NULL) {
  sp <- if (identical(species, "auto")) .spatial_lr_detect_species(avail_genes) else species
  if (!sp %in% c("human", "mouse")) sp <- "human"
  if (requireNamespace("CellChat", quietly = TRUE)) {
    db_obj <- tryCatch(
      getExportedValue("CellChat", paste0("CellChatDB.", sp)),
      error = function(e) NULL
    )
    inter <- if (is.list(db_obj)) db_obj$interaction else NULL
    if (is.data.frame(inter) && all(c("ligand", "receptor") %in% colnames(inter))) {
      lig <- trimws(vapply(strsplit(as.character(inter$ligand), "_"), `[`, character(1), 1L))
      rec <- trimws(vapply(strsplit(as.character(inter$receptor), "_"), `[`, character(1), 1L))
      keep <- !is.na(lig) & nzchar(lig) & !is.na(rec) & nzchar(rec)
      df <- unique(data.frame(ligand = lig[keep], receptor = rec[keep], stringsAsFactors = FALSE))
      if (nrow(df) > 0L) {
        return(list(pairs = df, source = paste0("cellchatdb_", sp), species = sp, n_total = nrow(df)))
      }
    }
  }
  df <- .spatial_lr_builtin_pairs(species = sp)
  list(pairs = df, source = paste0("embedded_canonical_", sp), species = sp, n_total = nrow(df))
}

mod_spatial_lr_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-light", style = "font-size:0.8rem;",
        bsicons::bs_icon("info-circle"), " ",
        i18n$t("Évalue la co-occurrence spatiale de paires ligand-récepteur dans les voisinages k-NN.")),
    uiOutput(ns("lr_db_badge")),
    selectInput(
      ns("lr_species"),
      i18n$t("Base L-R (espèce)"),
      choices = c("Auto" = "auto", "Human" = "human", "Mouse" = "mouse"),
      selected = "auto"
    ),
    numericInput(ns("k_neighbors"), i18n$t("Voisins spatiaux (neighbors.k)"), 30, min = 5, max = 200, step = 5),
    numericInput(ns("n_perm"), i18n$t("Permutations (enveloppe nulle)"), 100, min = 0, max = 500, step = 10),
    tags$details(
      class = "mb-2 border rounded p-2",
      tags$summary(
        class = "small fw-semibold text-muted",
        style = "cursor:pointer;",
        i18n$t("Avancé / CSV personnalisé")
      ),
      div(
        class = "mt-2",
        fileInput(
          ns("lr_csv"),
          i18n$t("Paires L-R personnalisées (CSV : ligand, receptor)"),
          accept = c(".csv", ".tsv", ".txt")
        )
      )
    ),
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
      div(class = "d-flex flex-wrap justify-content-between align-items-end gap-2 mb-2",
          uiOutput(ns("slot_pair_selector")),
          downloadButton(ns("dl_lr_spot_png"), i18n$t("Export PNG"), class = "btn-sm btn-outline-primary")),
      card(full_screen = TRUE, fill = FALSE,
           card_body(fillable = FALSE, plotOutput(ns("lr_spot_map"), height = "520px")))
    ),
    nav_panel(
      i18n$t("Distribution z-score"),
      value = "lr_hist_tab",
      div(class = "d-flex flex-wrap justify-content-between align-items-center gap-2 mb-2",
          div(class = "alert alert-light small mb-0", style = "font-size:0.8rem;",
              i18n$t("Top 20 paires ligand-récepteur colorées selon le verdict Hotspot / Coldspot / NS.")),
          downloadButton(ns("dl_lr_hist_png"), i18n$t("Export PNG"), class = "btn-sm btn-outline-primary")),
      card(full_screen = TRUE, fill = FALSE,
           card_body(fillable = FALSE, plotOutput(ns("lr_signif_hist"), height = "460px")))
    ),
    nav_panel(
      i18n$t("Champ vectoriel L-R"),
      value = "lr_vector_tab",
      div(class = "alert alert-light small mb-2", style = "font-size:0.8rem;",
          i18n$t("Champ de vecteurs directionnels émetteur (ligand) → récepteur lissé sur la paire L-R sélectionnée.")),
      card(full_screen = TRUE, fill = FALSE,
           card_body(fillable = FALSE, plotOutput(ns("lr_vector_field_plot"), height = "520px")))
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
      updateSelectInput(session, "lr_species", label = .tr("Base L-R (espèce)"))
      updateNumericInput(session, "k_neighbors", label = .tr("Voisins spatiaux (neighbors.k)"))
      updateNumericInput(session, "n_perm", label = .tr("Permutations (enveloppe nulle)"))
    }, ignoreInit = TRUE)

    output$lr_db_badge <- renderUI({
      global_data$language
      sk <- global_data$spatial_obj$sketch %||% global_data$spatial_obj$full
      avail <- if (!is.null(sk)) tryCatch(rownames(sk), error = function(e) NULL) else NULL
      db_info <- .spatial_lr_load_database(species = input$lr_species %||% "auto", avail_genes = avail)
      has_cc <- startsWith(db_info$source, "cellchatdb_")
      div(
        class = "mb-2 d-flex align-items-center gap-1 flex-wrap",
        tags$span(
          class = paste("badge", if (has_cc) "text-bg-success" else "text-bg-info"),
          if (has_cc) paste0("CellChatDB (", db_info$species, ")")
          else paste0(.tr("Base canonique intégrée"), " (", db_info$species, ")")
        ),
        tags$span(class = "small text-muted", sprintf("%d %s", db_info$n_total, .tr("paires")))
      )
    })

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

      avail_genes <- rownames(sk)
      lr_pairs <- NULL
      lr_source <- "custom_csv"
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
        db_info <- .spatial_lr_load_database(species = input$lr_species %||% "auto", avail_genes = avail_genes)
        lr_pairs <- db_info$pairs
        lr_source <- db_info$source
      }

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
        lr_source = lr_source,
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

    .make_lr_spot_map <- function() {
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
      df_plot$x <- suppressWarnings(as.numeric(df_plot$x))
      df_plot$y <- suppressWarnings(as.numeric(df_plot$y))
      df_plot$lr_score <- suppressWarnings(as.numeric(df_plot$lr_score))
      df_plot <- df_plot[is.finite(df_plot$x) & is.finite(df_plot$y) & is.finite(df_plot$lr_score), , drop = FALSE]
      if (nrow(df_plot) == 0L) {
        return(ggplot2::ggplot() +
                 ggplot2::annotate("text", x = 0.5, y = 0.5,
                                   label = .tr("Aucun spot valide pour cette paire L-R."), color = "grey45") +
                 ts_theme("void"))
      }

      ps <- shared_rv$lr_result$pair_scores
      row_p <- if (!is.null(ps) && nrow(ps) > 0L) ps[ps$pair_name == pair, , drop = FALSE] else NULL
      sub_txt <- if (!is.null(row_p) && nrow(row_p) >= 1L) {
        sprintf("mean=%.3f | z=%.2f | p=%.3g (%s)",
                row_p$mean_score[1L], row_p$z_score[1L], row_p$p_value[1L], row_p$signif[1L])
      } else {
        NULL
      }

      p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = x, y = y, color = lr_score)) +
        ggplot2::geom_point(size = 2.2, alpha = 0.9) +
        ggplot2::coord_fixed() +
        ts_theme("minimal", 12) +
        ggplot2::labs(title = paste0(.tr("Score spatial L-R"), " : ", pair),
                      subtitle = sub_txt,
                      color = .tr("Score L-R"), x = "X", y = "Y")
      if (exists("spatial_continuous_scale", mode = "function")) {
        p <- p + spatial_continuous_scale(shared_rv, aesthetic = "color")
      }
      p
    }
    output$lr_spot_map <- renderPlot({
      global_data$language
      .make_lr_spot_map()
    })
    output$dl_lr_spot_png <- downloadHandler(
      filename = function() sprintf("spatial_lr_map_%s.png", format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        p <- .make_lr_spot_map()
        ggplot2::ggsave(file, plot = p, width = 8.5, height = 7, dpi = 300)
      }
    )

    .make_lr_signif_hist <- function() {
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
    }
    output$lr_signif_hist <- renderPlot({
      global_data$language
      .make_lr_signif_hist()
    })
    output$dl_lr_hist_png <- downloadHandler(
      filename = function() sprintf("spatial_lr_zscore_%s.png", format(Sys.Date(), "%Y-%m-%d")),
      content = function(file) {
        p <- .make_lr_signif_hist()
        ggplot2::ggsave(file, plot = p, width = 9, height = 6, dpi = 300)
      }
    )

    # ── LIT-12c : Directional L-R Quiver Vector Field ───────────────────────
    output$lr_vector_field_plot <- renderPlot({
      global_data$language
      req(shared_rv$lr_result, exists("ts_compute_lr_vector_field", mode = "function"))
      pair <- input$selected_lr_pair %||% {
        ps <- shared_rv$lr_result$pair_scores
        if (!is.null(ps) && nrow(ps) > 0L) ps$pair_name[1L] else NULL
      }
      validate(need(!is.null(pair) && nzchar(pair), .tr("Sélectionnez une paire L-R.")))
      parts <- strsplit(as.character(pair), "_|\\s*-\\s*")[[1L]]
      validate(need(length(parts) >= 2L, .tr("Format de paire L-R non reconnu.")))
      so <- global_data$spatial_obj
      req(so, so$coords)
      cdf <- as.data.frame(so$coords)
      x_c <- intersect(c("x", "imagecol", "imagerow_x", "coord_x"), colnames(cdf))[1L]
      y_c <- intersect(c("y", "imagerow", "imagerow_y", "coord_y"), colnames(cdf))[1L]
      req(!is.na(x_c), !is.na(y_c))
      lig_expr <- .litw3_extract_spatial_expr(so, parts[1L])
      rec_expr <- .litw3_extract_spatial_expr(so, parts[2L])
      validate(need(!is.null(lig_expr) && !is.null(rec_expr),
                    .tr("Expression ligand/récepteur indisponible dans l'objet spatial.")))
      vf <- ts_compute_lr_vector_field(cdf[[x_c]], cdf[[y_c]], lig_expr, rec_expr, k = 8L, grid_n = 12L)
      validate(need(!is.null(vf), .tr("Données insuffisantes pour le champ vectoriel L-R.")))
      ts_plot_lr_vector_field(vf, pair_name = pair)
    })
  })
}

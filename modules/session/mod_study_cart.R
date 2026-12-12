# ==============================================================================
# modules/session/mod_study_cart.R
# Track 2b Slice 2 — Extracted from app.R server():
#   - BH-28 / P2.1 : Cross-Omics Study Cart observers & badge sync
# ==============================================================================

ts_resolve_bulk_de_df <- function(global_data) {
  de <- global_data$bulk_de_results %||%
    (if (is.list(global_data$bulk_obj)) global_data$bulk_obj$de_results %||% global_data$bulk_obj$de_table else NULL)
  if (is.data.frame(de) && nrow(de) > 0L) return(de)
  rv <- global_data$bulk_shared_rv
  if (!is.null(rv)) {
    ct <- rv$contrasts
    if (is.list(ct) && length(ct) > 0L) {
      ac <- rv$active_contrast
      sel <- if (!is.null(ac) && ac %in% names(ct)) ct[[ac]] else ct[[1L]]
      if (is.data.frame(sel) && nrow(sel) > 0L) return(sel)
    }
  }
  NULL
}

register_study_cart_server <- function(input, output, session, global_data,
                                       .tr, open_concordance_modal = NULL) {
  # ── BH-28 / P2.1 : Cross-Omics Study Cart observers ─────────────────────────
  observe({
    pad <- global_data$gene_scratchpad
    n_g <- ts_cart_total_count(pad)
    session$sendCustomMessage("ts_scratchpad_badge", list(count = n_g))
  })

  output$scratchpad_status_ui <- renderUI({
    global_data$language
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    conc <- ts_cart_concordance_summary(
      pad$genes %||% character(0),
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      bulk_de = ts_resolve_bulk_de_df(global_data),
      max_genes = 6L
    )
    ts_study_cart_render_body(pad, concordance_df = conc, tr_fn = .tr)
  })

  observeEvent(input$scratchpad_add_btn, {
    parsed <- ts_scratchpad_parse(input$scratchpad_paste_input %||% "")
    if (length(parsed) == 0L) {
      showNotification(.tr("Aucun symbole de gène valide détecté."), type = "warning", duration = 3)
      return()
    }
    before_n <- length((global_data$gene_scratchpad %||% ts_scratchpad_new())$genes)
    global_data$gene_scratchpad <- ts_scratchpad_add(
      global_data$gene_scratchpad, parsed, source = "manual"
    )
    after_n <- length(global_data$gene_scratchpad$genes)
    updateTextAreaInput(session, "scratchpad_paste_input", value = "")
    showNotification(
      sprintf(.tr("🧬 %d gène(s) ajouté(s) au panier (total : %d)."), after_n - before_n, after_n),
      type = "message", duration = 3
    )
  })

  observeEvent(input$scratchpad_remove_gene, {
    g <- input$scratchpad_remove_gene
    req(is.character(g), nzchar(g))
    global_data$gene_scratchpad <- ts_scratchpad_remove(global_data$gene_scratchpad, g)
  })

  observeEvent(input$scratchpad_clear_btn, {
    global_data$gene_scratchpad <- ts_scratchpad_clear(global_data$gene_scratchpad)
    showNotification(.tr("🧬 Panier de gènes vidé."), type = "message", duration = 2)
  })

  observeEvent(input$scratchpad_remove_item, {
    it <- input$scratchpad_remove_item
    req(is.list(it), is.character(it$category), is.character(it$value))
    if (it$category %in% c("clusters", "signatures", "rois")) {
      global_data$gene_scratchpad <- ts_cart_remove_item(
        global_data$gene_scratchpad, category = it$category, items = it$value
      )
    }
  })

  observeEvent(input$cart_pin_sc_cluster, {
    obj <- global_data$sc_obj
    if (is.null(obj)) {
      showNotification(.tr("Aucun objet Single-Cell chargé."), type = "warning", duration = 3)
      return()
    }
    cl <- tryCatch(utils::head(sort(unique(as.character(SeuratObject::Idents(obj)))), 4L),
                   error = function(e) character(0))
    if (length(cl) == 0L) {
      showNotification(.tr("Aucun cluster SC détecté."), type = "warning", duration = 3)
      return()
    }
    global_data$gene_scratchpad <- ts_cart_add_item(global_data$gene_scratchpad, "clusters", cl)
    showNotification(sprintf(.tr("📌 %d cluster(s) SC épinglé(s)."), length(cl)), type = "message", duration = 3)
  })

  observeEvent(input$cart_pin_spatial_roi, {
    sp <- global_data$spatial_obj
    if (is.null(sp) || is.null(sp$sketch)) {
      showNotification(.tr("Aucun objet Spatial chargé."), type = "warning", duration = 3)
      return()
    }
    md <- sp$sketch@meta.data
    roi_col <- intersect(c("roi_label", "niche_cluster", "seurat_clusters", "region"), colnames(md))[1L]
    vals <- if (!is.na(roi_col)) utils::head(sort(unique(as.character(md[[roi_col]]))), 4L) else c("ROI_1")
    global_data$gene_scratchpad <- ts_cart_add_item(global_data$gene_scratchpad, "rois", vals)
    showNotification(sprintf(.tr("📌 %d ROI(s) spatiale(s) épinglée(s)."), length(vals)), type = "message", duration = 3)
  })

  observeEvent(input$cart_pin_bulk_sig, {
    sig <- global_data$cross_omics_signature
    lbl <- if (is.list(sig) && nzchar(sig$source_label %||% "")) {
      sig$source_label
    } else if (!is.null(global_data$bulk_obj)) {
      "Bulk_Active_Cohort"
    } else {
      NULL
    }
    if (is.null(lbl)) {
      showNotification(.tr("Aucune signature Bulk DE active."), type = "warning", duration = 3)
      return()
    }
    global_data$gene_scratchpad <- ts_cart_add_item(global_data$gene_scratchpad, "signatures", lbl)
    showNotification(sprintf(.tr("📌 Signature '%s' épinglée."), lbl), type = "message", duration = 3)
  })

  observeEvent(input$cart_project_target, {
    target <- as.character(input$cart_project_target %||% "")
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    genes <- pad$genes %||% character(0)
    if (length(genes) == 0L) {
      showNotification(.tr("🧬 Le Panier de gènes est vide."), type = "warning", duration = 3)
      return()
    }
    if (identical(target, "sc_viz")) {
      global_data$cart_project_req <- list(target = "sc_viz", genes = genes, ts = as.numeric(Sys.time()))
      bslib::nav_select("main_nav", "tab_sc", session = session)
    } else if (identical(target, "spatial_viz")) {
      global_data$cart_project_req <- list(target = "spatial_viz", genes = genes, ts = as.numeric(Sys.time()))
      bslib::nav_select("main_nav", "tab_spatial", session = session)
    } else if (identical(target, "bulk")) {
      bslib::nav_select("main_nav", "tab_bulk", session = session)
      showNotification(sprintf(.tr("🧬 %d gène(s) du Panier prêts dans l'onglet Bulk RNA."), length(genes)),
                       type = "message", duration = 3)
    } else if (identical(target, "pathways")) {
      dest <- if (!is.null(global_data$sc_obj)) "tab_sc" else "tab_bulk"
      bslib::nav_select("main_nav", dest, session = session)
      showNotification(sprintf(.tr("🧬 %d gène(s) prêts pour l'enrichissement Pathways (ORA/GSEA)."), length(genes)),
                       type = "message", duration = 3)
    } else if (identical(target, "concordance")) {
      if (is.function(open_concordance_modal)) open_concordance_modal()
    }
  }, ignoreInit = TRUE)

  invisible(TRUE)
}

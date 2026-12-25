# ==============================================================================
# modules/session/mod_study_cart.R
# Track 2b Slice 2 — Extracted from app.R server():
#   - BH-28 / P2.1 : Cross-Omics Study Cart observers & badge sync
# ==============================================================================

study_cart_pip_ui <- function(i18n, .tr_plain) {
  div(
    id = "global_scratchpad_pip",
    class = "card shadow-lg border-info",
    style = "display:none; position:fixed; bottom:18px; right:18px; width:345px; max-height:78vh; overflow-y:auto; z-index:1045;",
    div(
      id = "global_scratchpad_pip_header",
      class = "card-header bg-info text-white d-flex justify-content-between align-items-center py-2 px-3",
      style = "cursor:move; user-select:none;",
      span(class = "small fw-bold", i18n$t("🧬 Panier d'étude Cross-Omics")),
      div(
        class = "d-flex align-items-center gap-1",
        tags$button(
          type = "button",
          id = "scratchpad_shade_btn",
          class = "btn btn-link text-white p-0 px-1 text-decoration-none ts-shade-btn",
          style = "font-size:0.85rem;line-height:1;",
          title = "Replier / Déplier (Window-shade)",
          onclick = "if(window.__tsDock){window.__tsDock.toggleShade('global_scratchpad_pip');}",
          "▾"
        ),
        tags$button(
          type = "button",
          id = "scratchpad_minimize_btn",
          class = "btn btn-link text-white p-0 px-1 text-decoration-none fw-bold",
          style = "font-size:0.95rem;line-height:1;",
          title = "Réduire dans le dock",
          onclick = "if(window.__tsDock){window.__tsDock.minimize('global_scratchpad_pip','ts_dock_pill_scratchpad');}",
          "—"
        ),
        tags$button(
          type = "button",
          class = "btn btn-link text-white p-0 px-1 text-decoration-none fw-bold",
          style = "font-size:1.1rem;line-height:1;",
          `aria-label` = "Close",
          onclick = "if(window.__tsDock){window.__tsDock.minimize('global_scratchpad_pip','ts_dock_pill_scratchpad');}",
          "×"
        )
      )
    ),
    div(
      class = "card-body p-3",
      p(class = "small text-muted mb-2",
        i18n$t("Panier transversal partagé entre Bulk DE, Single-Cell et Spatial.")),
      uiOutput("scratchpad_status_ui"),
      div(
        class = "mt-2",
        textAreaInput(
          "scratchpad_paste_input",
          NULL,
          rows = 2,
          width = "100%",
          placeholder = .tr_plain("Coller gènes (ex: TP53, CD4, PTPRC ou c(...))")
        )
      ),
      div(
        class = "d-flex gap-1 mt-1",
        actionButton("scratchpad_add_btn", i18n$t("➕ Ajouter"), class = "btn-info btn-sm flex-fill fw-semibold"),
        tags$button(
          type = "button",
          id = "scratchpad_copy_r_btn",
          class = "btn btn-outline-secondary btn-sm flex-fill",
          onclick = "if(window.__tsCopyScratchpadR){window.__tsCopyScratchpadR(this);}",
          i18n$t("📋 Copier R")
        ),
        actionButton("scratchpad_clear_btn", i18n$t("🗑️ Vider"), class = "btn-outline-danger btn-sm")
      ),
      div(
        class = "d-flex flex-wrap gap-1 mt-2 pt-2 border-top",
        actionButton("cart_pin_sc_cluster", i18n$t("+ Clusters SC"), class = "btn-outline-info btn-xs flex-fill", style = "font-size:0.72rem;"),
        actionButton("cart_pin_spatial_roi", i18n$t("+ ROIs Spatial"), class = "btn-outline-success btn-xs flex-fill", style = "font-size:0.72rem;"),
        actionButton("cart_pin_bulk_sig", i18n$t("+ Signature DE"), class = "btn-outline-warning btn-xs flex-fill", style = "font-size:0.72rem;")
      )
    ),
    tags$script(HTML("
      (function(){
        var el = document.getElementById('global_scratchpad_pip');
        var hdr = document.getElementById('global_scratchpad_pip_header');
        if (!el || !hdr) return;
        hdr.addEventListener('dblclick', function(e){
          if (!e.target.closest('button') && window.__tsDock) window.__tsDock.toggleShade('global_scratchpad_pip');
        });
        var dx = 0, dy = 0, sx = 0, sy = 0;
        hdr.onmousedown = function(e) {
          if (e.target.closest('button')) return;
          e.preventDefault();
          sx = e.clientX; sy = e.clientY;
          document.onmouseup = function() { document.onmouseup = null; document.onmousemove = null; };
          document.onmousemove = function(ev) {
            dx = sx - ev.clientX; dy = sy - ev.clientY;
            sx = ev.clientX; sy = ev.clientY;
            el.style.right = 'auto'; el.style.bottom = 'auto';
            el.style.top = Math.max(8, el.offsetTop - dy) + 'px';
            el.style.left = Math.max(8, el.offsetLeft - dx) + 'px';
          };
        };
        window.__tsCopyScratchpadR = function(btn) {
          var box = document.getElementById('scratchpad_status_ui');
          var rTxt = box ? (box.querySelector('[data-r-vec]') || {}).getAttribute('data-r-vec') : null;
          var txt = rTxt || 'character(0)';
          if (navigator.clipboard && navigator.clipboard.writeText) {
            navigator.clipboard.writeText(txt).catch(function(){});
          }
          var old = btn.textContent;
          btn.textContent = '✓ Copié !';
          setTimeout(function(){ btn.textContent = old; }, 1400);
        };
        if (window.Shiny && Shiny.addCustomMessageHandler) {
          Shiny.addCustomMessageHandler('ts_scratchpad_badge', function(msg) {
            var txt = (msg && typeof msg.count !== 'undefined') ? String(msg.count) : '0';
            var b = document.getElementById('ts_dock_count_scratchpad');
            if (b) b.textContent = txt;
            document.querySelectorAll('.ts-study-cart-badge').forEach(function(el) {
              el.textContent = txt;
            });
          });
          Shiny.addCustomMessageHandler('ts_open_study_cart', function(msg) {
            if (window.__tsDock && typeof window.__tsDock.restore === 'function') {
              window.__tsDock.restore('global_scratchpad_pip', 'ts_dock_pill_scratchpad');
            } else {
              var p = document.getElementById('global_scratchpad_pip');
              if (p) p.style.display = 'block';
            }
          });
        }
      })();
    "))
  )
}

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
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Study Cart Add"))) return()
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
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Study Cart Remove"))) return()
    g <- input$scratchpad_remove_gene
    req(is.character(g), nzchar(g))
    global_data$gene_scratchpad <- ts_scratchpad_remove(global_data$gene_scratchpad, g)
  })

  observeEvent(input$scratchpad_clear_btn, {
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Study Cart Clear"))) return()
    global_data$gene_scratchpad <- ts_scratchpad_clear(global_data$gene_scratchpad)
    showNotification(.tr("🧬 Panier de gènes vidé."), type = "message", duration = 2)
  })

  observeEvent(input$scratchpad_remove_item, {
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Study Cart Remove"))) return()
    it <- input$scratchpad_remove_item
    req(is.list(it), is.character(it$category), is.character(it$value))
    if (it$category %in% c("clusters", "signatures", "rois")) {
      global_data$gene_scratchpad <- ts_cart_remove_item(
        global_data$gene_scratchpad, category = it$category, items = it$value
      )
    }
  })

  observeEvent(input$cart_pin_sc_cluster, {
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Study Cart Pin"))) return()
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
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Study Cart Pin"))) return()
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
    if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Study Cart Pin"))) return()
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

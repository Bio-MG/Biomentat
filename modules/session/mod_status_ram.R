# ==============================================================================
# modules/session/mod_status_ram.R
# Track 2b Slice 4 — Extracted from app.R server():
#   - Global Object Status indicator (output$global_status_panel)
#   - RAM monitor, manual GC & hot RAM limits (mem_usage, gc_btn, apply_ram_settings)
# ==============================================================================

register_status_ram_server <- function(input, output, session, global_data) {
  # === STATUT DES OBJETS — INDICATEUR DE PROGRESSION GLOBAL (point 8) ===

  output$global_status_panel <- renderUI({
    global_data$language
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(as.character(key))
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) as.character(key))
    }
    
    # ── Single-Cell state ────────────────────────────────────────────────
    
    sc_state <- if (is.null(global_data$sc_obj)) {
      
      list(icon = "⚪", label = .tr("Single-Cell"), detail = .tr("Aucune donnée"))
      
    } else {
      
      n_cells   <- ncol(global_data$sc_obj)
      
      n_samples <- length(unique(global_data$sc_obj$orig.ident))
      
      has_clusters <- "seurat_clusters" %in% colnames(global_data$sc_obj@meta.data)
      
      list(
        
        icon   = if (has_clusters) "🟢" else "🟡",
        
        label  = .tr("Single-Cell"),
        
        detail = paste0(format(n_cells, big.mark = ","), " ", .tr("cellules,"), " ", n_samples, " ", .tr("échantillon(s)"), if (has_clusters) paste0(" ", .tr("— pipeline exécuté")) else paste0(" ", .tr("— pipeline non lancé")))
        
      )
      
    }
    
    
    
    # ── Bulk state ───────────────────────────────────────────────────────
    
    bulk_state <- if (is.null(global_data$bulk_obj)) {
      
      list(icon = "⚪", label = .tr("Bulk RNA"), detail = .tr("Aucune donnée"))
      
    } else {
      
      n_samples <- ncol(global_data$bulk_obj$counts)
      
      list(
        
        icon   = "🟢",
        
        label  = .tr("Bulk RNA"),
        
        detail = .t_fmt(.tr("{n} échantillon(s) importé(s)"), n = n_samples)
        
      )
      
    }
    
    
    
    # ── Spatial state ────────────────────────────────────────────────────
    
    spatial_state <- if (is.null(global_data$spatial_obj)) {
      
      list(icon = "⚪", label = .tr("Spatial"), detail = .tr("Aucune donnée"))
      
    } else {
      
      obj <- global_data$spatial_obj
      
      n_sketch <- if (!is.null(obj$sketch)) ncol(obj$sketch) else 0L
      
      n_total  <- obj$n_total %||% n_sketch
      
      is_unloaded_active <- isTRUE(obj$unloaded) || is.null(obj$sketch)
      
      disk_ok  <- (!is.null(obj$bpcells_dir) && dir.exists(obj$bpcells_dir)) ||
        (!is.null(obj$lazy_snapshot_path) && file.exists(obj$lazy_snapshot_path))
      
      ds_list <- global_data$spatial_datasets %||% list()
      n_ds     <- length(ds_list)
      n_ds_unloaded <- if (n_ds > 0L) {
        sum(vapply(ds_list, function(d) isTRUE(d$unloaded) || is.null(d$sketch), logical(1)))
      } else {
        0L
      }
      n_ds_loaded <- n_ds - n_ds_unloaded
      
      ds_summary_txt <- if (n_ds_unloaded > 0L) {
        paste0(" ", .t_fmt(.tr("— {loaded}/{total} en RAM ({unloaded} sur disque)"),
                           loaded = n_ds_loaded, total = n_ds, unloaded = n_ds_unloaded))
      } else if (n_ds > 1L) {
        paste0(" ", .t_fmt(.tr("— {n} échantillons charges"), n = n_ds))
      } else {
        ""
      }
      
      sketch_txt <- if (is_unloaded_active) {
        .tr("déchargé sur disque")
      } else {
        paste0(format(n_sketch, big.mark = ","), " ", .tr("en RAM, sketch"))
      }
      
      list(
        
        icon   = if (!disk_ok) "🟠" else if (is_unloaded_active) "🟡" else "🟢",
        
        label  = .tr("Spatial"),
        
        detail = paste0(format(n_total, big.mark = ","), " ", .tr("elements"), " (", sketch_txt, ")",
                         
                         if (!disk_ok) paste0(" ", .tr("— disque introuvable")) else "",
                         
                         ds_summary_txt,
                         
                         if (!is.null(global_data$spatial_reference)) {
                           
                           paste0(" ", .t_fmt(.tr("— référence partagée : {c} cellules"), c = format(global_data$spatial_reference$n_cells %||% 0, big.mark = ",")))
                           
                         } else "")
        
      )
      
    } 
    
    
    
    render_row <- function(state) {
      
      div(style = "padding:4px 0;border-bottom:1px solid #eee;font-size:0.82rem;",
          
          tags$strong(paste(state$icon, state$label)),
          
          tags$br(),
          
          tags$span(style = "color:#666;", state$detail))
      
    }
    
    
    
    tagList(render_row(sc_state), render_row(bulk_state), render_row(spatial_state))
    
  })

  # === GESTION RAM ===
  
  output$mem_usage <- renderText({

    input$gc_btn

    invalidateLater(10000)  # Mise à jour toutes les 10 s — plus de gc() forcé dans le chemin de rendu (QW-1)

    mem_mb <- ts_process_rss_mb()
    if (is.na(mem_mb)) mem_mb <- round(sum(gc(full = FALSE)[, 2]))  # repli : tas R seul — gc()[, 2] est DÉJÀ en Mo, ne PAS diviser

    n_d <- tryCatch(if (requireNamespace("mirai", quietly = TRUE) && isTRUE(mirai::daemons_set())) mirai::status()$connections else 0L, error = function(e) 0L)
    if (is.numeric(n_d) && length(n_d) == 1L && is.finite(n_d) && n_d > 0L) {
      paste0("💾 ", mem_mb, " MB (session R · ", n_d, " daemons)")
    } else {
      paste0("💾 ", mem_mb, " MB (session R)")
    }

  })
  
  
  
  observeEvent(input$gc_btn, {

    # Chantier 6 (2026-11-08) : « effet mesurable ou suppression » (PROPOSAL).
    # clean_mem() n'était qu'un gc() muet — le notification n'apprenait rien.
    # Le bouton rend maintenant sa MESURE : Mo utilisés par R avant → après.
    # Honnêteté : gc() collecte l'intérieur de R ; la restitution à l'OS est
    # un autre mécanisme (et les gros objets restent tant que l'utilisateur
    # ne les purge pas — voir le panneau Objets Chargés).
    before <- if (exists("memory.size", where = baseenv()) ||
                  exists("memory.size", envir = globalenv())) {
      tryCatch(memory.size(FALSE), error = function(e) NA_real_)
    } else NA_real_
    clean_mem()
    after <- if (!is.na(before)) tryCatch(memory.size(FALSE), error = function(e) NA_real_) else NA_real_
    used_now <- sum(gc()[, 2])
    .tr_gc <- function(k) { tr <- global_data$i18n; if (is.null(tr)) return(k); tryCatch(.strip_i18n_html(tr$t(k)), error=function(e) k) }
    if (!is.na(before) && !is.na(after)) {
      showNotification(.t_fmt(.tr_gc("🧹 RAM R : {a} → {b} Mo (collectés : {f} Mo). Les gros objets se purgent dans « Objets Chargés »."),
                              a = round(before), b = round(after),
                              f = sprintf("%+.0f", after - before)),
                     type = "message", duration = 8)
    } else {
      showNotification(.t_fmt(.tr_gc("🧹 RAM R : {u} Mo utilisés (gc forcé)."),
                              u = round(used_now)),
                     type = "message", duration = 8)
    }

  })

  # === PARAMÈTRES RAM AJUSTABLES À CHAUD ===

  observeEvent(input$apply_ram_settings, {
    .tr_ram <- function(k) { tr <- global_data$i18n; if (is.null(tr)) return(k); tryCatch(.strip_i18n_html(tr$t(k)), error=function(e) k) }
    if (exists("ts_guard_reviewer_readonly", mode = "function") &&
        isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr_ram, action_label = "RAM"))) {
      return(invisible(NULL))
    }
    options(future.globals.maxSize = input$ram_future_gb * 1024^3)
    
    options(shiny.maxRequestSize    = input$ram_upload_gb * 1024^3)
    showNotification(
      
      .t_fmt(.tr_ram("✓ Limites mises à jour : {a} Go (tâches parallèles), {b} Go (upload max)."),
              
              a = input$ram_future_gb, b = input$ram_upload_gb),
      
      type = "message", duration = 5
      
    )
    
  })
}

# ==============================================================================
# modules/session/mod_session_io.R
# Track 2b Slice 5 (Final) — Extracted from app.R server():
#   - Session save (.rds), weight estimation, load (.rds) & pending results bus
# ==============================================================================

register_session_io_server <- function(input, output, session, global_data, .tr) {
  # === SAUVEGARDE / CHARGEMENT DE SESSION (point 7) ===
  
  # Lane 3b (2026-11-14) : la ré-injection des résultats d'analyse doit
  # passer APRÈS les purges du cycle de chargement — l'observer d'epoch de
  # mod_sc (F08) purge shared_rv$velocity_result et l'observer sc_obj de
  # mod_sc_velocity RESET le panneau ; les observers s'exécutent dans l'ordre
  # de création, celui-ci étant créé APRÈS mod_sc_server(), il s'exécute
  # APRÈS ces purges dans le MÊME cycle de flush que le bump d'epoch. Les
  # hooks one-shot des modules (velocity_restore / communication_restore)
  # s'exécutent ensuite au cycle suivant, plus aucune purge en attente.
  observeEvent(global_data$session_results_pending, {
    pay <- global_data$session_results_pending
    global_data$session_results_pending <- NULL  # one-shot
    if (!is.list(pay)) return()
    shared <- global_data$sc_shared
    if (!is.null(shared)) {
      if (!is.null(pay$velocity_restore)) {
        shared$velocity_restore <- pay$velocity_restore
      }
      if (!is.null(pay$communication_restore)) {
        shared$communication_restore <- pay$communication_restore
      }
      if (!is.null(pay$provenance)) shared$provenance <- pay$provenance
      # P4.1b (gap n°3) : panier de viz du rapport SC — ré-appliqué TEL QUEL.
      # Affectation INCONDITIONNELLE : un snapshot antérieur sans panier le
      # laisse VIDE (le bump d'epoch l'a déjà purgé — jamais de panier d'un
      # ancien monde mélangé au monde restauré).
      shared$report_viz_list <- pay$report_viz_list %||% list()
      if (is.list(pay$sc_extra)) {
        for (nm in names(pay$sc_extra)) {
          val <- pay$sc_extra[[nm]]
          if (!is.null(val)) shared[[nm]] <- val
        }
      }
    }
    bulk_rv <- global_data$bulk_shared_rv
    if (!is.null(bulk_rv) && is.list(pay$bulk_restore)) {
      for (nm in names(pay$bulk_restore)) {
        val <- pay$bulk_restore[[nm]]
        if (!is.null(val)) bulk_rv[[nm]] <- val
      }
      if (length(pay$bulk_restore$contrasts %||% list()) > 0L) {
        bulk_rv$de_decl_valid <- TRUE
      }
    }
  })

  # Lane 3 (2026-11-14) : poids estimé du snapshot AVANT écriture — le panneau
  # énonce honnêtement ce qui est embarqué et à quel coût (§K proposition 2).
  output$save_session_weight <- renderText({
    shared <- global_data$sc_shared
    parts <- list(global_data$sc_obj, global_data$sc_datasets,
                  global_data$bulk_obj, global_data$bulk_datasets,
                  global_data$bulk_multi_comparison,
                  global_data$spatial_obj, global_data$spatial_datasets,
                  global_data$spatial_results_cache, global_data$spatial_reference,
                  global_data$spatial_multi_integration)
    extra <- if (!is.null(shared)) list(
      shared$velocity_result, shared$communication_result,
      shared$communication_collection, shared$communication_ccc_registry,
      shared$communication_ccc_comparison, shared$communication_ctx_view,
      shared$report_viz_list, shared$provenance) else list()
    total_bytes <- sum(vapply(c(parts, extra), function(x)
      if (is.null(x)) 0 else as.numeric(object.size(x)), numeric(1)))
    est_mb <- if (exists("ts_estimate_rds_size_mb", mode = "function")) {
      ts_estimate_rds_size_mb(total_bytes)
    } else {
      NA_real_
    }
    total_mb <- if (is.numeric(est_mb) && length(est_mb) == 1L && is.finite(est_mb)) {
      est_mb
    } else {
      total_bytes / 1024^2
    }
    global_data$language
    has_results <- !is.null(shared) &&
      (!is.null(shared$velocity_result) || !is.null(shared$communication_result))
    n_runs <- length(shared$communication_ccc_registry %||% list())
    if (total_mb < 0.1 && !has_results) {
      return(.tr("Snapshot : vide — importez d'abord des données."))
    }
    res_label <- if (has_results) {
      sprintf(.tr("résultats d'analyse (CellChat ×%d run(s), velocity ✓)"), n_runs)
    } else {
      .tr("aucun résultat d'analyse")
    }
    sprintf(.tr("Snapshot estimé ≈ %.0f Mo — datasets + %s."), total_mb, res_label)
  })

  output$save_session_btn <- downloadHandler(
    
    filename = function() paste0("biomentat_session_", Sys.Date(), ".rds"),
    
    content  = function(file) {
      on.exit(
        tryCatch(session$sendCustomMessage("ts_save_session_done", list()), error = function(e) NULL),
        add = TRUE
      )

      # Lane 3 (2026-11-14) : résultats d'analyse embarqués dans le snapshot —
      # velocity (vecteurs d'embedding consommés par Communication/viz) +
      # communication (table canonique + objet CellChat) + registre comparatif
      # CC-2 + journal de provenance. Référence partagée publiée par
      # mod_sc_server (global_data$sc_shared — NULL avant init du module sc).
      shared <- global_data$sc_shared
      bulk_rv <- global_data$bulk_shared_rv
      bulk_allow <- c(
        "counts_mapped", "counts_original", "mapping_applied", "mapping_summary",
        "mapping_summary_data", "filtered_counts", "vst_mat", "contrasts",
        "active_contrast", "active_condition_col", "pathway_results",
        "pathway_scores", "pathway_db", "pathway_mode", "pathway_padj_method",
        "pathway_dir_results", "pathway_comp_results", "multimethod_de",
        "multimethod_consensus", "wgcna_power", "wgcna_modules",
        "signature_scores", "pattern_result", "dose_result", "survival_km",
        "survival_cox", "survival_glmnet", "network_result", "de_bypass", "de_decl_valid",
        "lfc_thresh", "padj_thresh", "heatmap_top_n", "heatmap_annot",
        "pca_color_by", "pca_shape_by", "pca_manual_colors",
        "volcano_role_colors", "bulk_palette", "provenance"
      )
      bulk_results_snap <- if (!is.null(bulk_rv)) {
        stats::setNames(lapply(bulk_allow, function(k) bulk_rv[[k]]), bulk_allow)
      } else NULL

      session_snapshot <- list(

        sc_obj      = global_data$sc_obj,

        sc_datasets = global_data$sc_datasets,

        bulk_obj    = global_data$bulk_obj,

        bulk_datasets = global_data$bulk_datasets,

        bulk_multi_comparison = global_data$bulk_multi_comparison,

        bulk_results = bulk_results_snap,

        spatial_obj = global_data$spatial_obj,

        spatial_datasets = global_data$spatial_datasets,

        active_spatial_dataset = global_data$active_spatial_dataset,

        spatial_results_cache = global_data$spatial_results_cache,

        spatial_reference = global_data$spatial_reference,

        spatial_multi_integration = global_data$spatial_multi_integration,

        results = if (!is.null(shared)) list(
          velocity_result             = shared$velocity_result,
          velocity_panel_state        = shared$velocity_panel_state,
          communication_result        = shared$communication_result,
          communication_collection    = shared$communication_collection,
          active_communication_sample = shared$active_communication_sample,
          ccc_registry                = shared$communication_ccc_registry,
          ccc_comparison              = shared$communication_ccc_comparison,
          communication_ctx_view      = shared$communication_ctx_view,
          report_viz_list             = shared$report_viz_list,
          provenance                  = shared$provenance,
          markers_data                = shared$markers_data,
          correlated_genes            = shared$correlated_genes,
          corr_target_gene            = shared$corr_target_gene,
          pathway_results             = shared$pathway_results,
          pathway_db                  = shared$pathway_db,
          qc_snapshot                 = shared$qc_snapshot,
          pseudobulk_result           = shared$pseudobulk_result,
          population_rarity_result    = shared$population_rarity_result,
          da_design_result            = shared$da_design_result,
          da_milo_result              = shared$da_milo_result,
          da_sccoda_result            = shared$da_sccoda_result,
          traj_reduction              = shared$traj_reduction,
          traj_method                 = shared$traj_method,
          traj_genes                  = shared$traj_genes
        ) else NULL,

        saved_at        = Sys.time(),

        gene_scratchpad = global_data$gene_scratchpad,

        bpcells_asset   = local({
          sc_cur <- global_data$sc_obj
          bp_dir <- tryCatch(sc_cur@misc$bpcells_cell_major_dir, error = function(e) NULL)
          if (is.character(bp_dir) && length(bp_dir) == 1L && nzchar(bp_dir) && dir.exists(bp_dir)) {
            cs <- if (exists("ts_session_asset_checksum", mode = "function")) {
              tryCatch(ts_session_asset_checksum(bp_dir, kind = "dir"), error = function(e) NULL)
            } else NULL
            list(dir = bp_dir, checksum = cs)
          } else NULL
        }),

        app_version     = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) {
          paste0("Biomentat ", BIOMENTAT_VERSION)
        } else {
          "Biomentat v1.7.0"
        }

      )

      saveRDS(session_snapshot, file, compress = FALSE)

      sz <- suppressWarnings(file.info(file)$size)
      if (!is.na(sz)) {
        is_en_toast <- identical(tolower(as.character(global_data$language %||% "fr")[1L]), "en")
        fmt_toast <- if (is_en_toast) {
          paste0("💾 Session saved (%.1f MB). Analysis results included: ",
                 "velocity %s · communication %s · CellChat registry %d run(s) · CCC contexts %s · viz basket %d.")
        } else {
          paste0("💾 Session sauvegardée (%.1f Mo). Résultats d'analyse inclus : ",
                 "velocity %s · communication %s · registre CellChat %d run(s) · contextes CCC %s · panier viz %d.")
        }
        showNotification(
          sprintf(fmt_toast,
                  sz / 1024^2,
                  if (is.null(session_snapshot$results) ||
                      is.null(session_snapshot$results$velocity_result)) "✗" else "✓",
                  if (is.null(session_snapshot$results) ||
                      is.null(session_snapshot$results$communication_result)) "✗" else "✓",
                  length(session_snapshot$results$ccc_registry %||% list()),
                  if (is.null(session_snapshot$results) ||
                      is.null(session_snapshot$results$communication_ctx_view)) "✗" else "✓",
                  length(session_snapshot$results$report_viz_list %||% list())),
          type = "message", duration = 8
        )
      }

    }
    
  )
  
  
  
  observeEvent(input$load_session_file, {
    
    req(input$load_session_file)
    
    
    
    tryCatch({

      # .rda/.RData accepté (contrat RDATA_IMPORT_CONTRACT.md) : workspace à
      # objet unique = snapshot ; multi-objets -> message orientant.
      if (rdata_is_supported_file(input$load_session_file$datapath)) {
        rda_env <- rdata_load_env(input$load_session_file$datapath)
        rda_names <- ls(envir = rda_env)
        if (length(rda_names) > 1L) {
          showNotification(
            "❌ Le fichier .RData contient plusieurs objets — sauvegardez le snapshot de session seul (un objet unique) puis rechargez-le.",
            type = "error", duration = 10
          )
          rdata_free(rda_env)
          return()
        }
        snapshot <- rdata_extract_object(rda_env, rda_names[1])
        rdata_free(rda_env)
      } else {
        snapshot <- readRDS(input$load_session_file$datapath)
      }
      
      
      
      if (!is.list(snapshot) || !all(c("sc_obj", "bulk_obj", "spatial_obj") %in% names(snapshot))) {
        
        showNotification(
          
          "❌ Fichier de session invalide — structure non reconnue.",
          
          type = "error", duration = 8
          
        )
        
        return()
        
      }
      
      
      
      # Gate #20: attempt checksum-verified BPCells relink if on-disk matrix dir moved
      sc_restored <- snapshot$sc_obj
      bp_meta <- snapshot$bpcells_asset
      bp_dir <- if (is.list(bp_meta) && is.character(bp_meta$dir) && length(bp_meta$dir) == 1L) {
        bp_meta$dir
      } else {
        tryCatch(sc_restored@misc$bpcells_cell_major_dir, error = function(e) NULL)
      }
      if (!is.null(sc_restored) && is.character(bp_dir) && length(bp_dir) == 1L &&
          nzchar(bp_dir) && !dir.exists(bp_dir)) {
        bp_cs <- if (is.list(bp_meta)) bp_meta$checksum else NULL
        found_dir <- NULL
        if (!is.null(bp_cs) && nzchar(bp_cs) &&
            exists("ts_session_find_asset_by_checksum", mode = "function")) {
          found_dir <- tryCatch(
            ts_session_find_asset_by_checksum(
              expected_checksum = bp_cs,
              search_dirs = c(dirname(input$load_session_file$datapath), tempdir(), getwd()),
              kind = "dir"
            ),
            error = function(e) NULL
          )
        }
        if (!is.null(found_dir) && dir.exists(found_dir) &&
            exists("sc_bpcells_relink_matrix_dir", mode = "function")) {
          rl <- tryCatch(
            sc_bpcells_relink_matrix_dir(sc_restored, new_dir = found_dir,
                                         expected_checksum = bp_cs),
            error = function(e) NULL
          )
          if (is.list(rl) && isTRUE(rl$relinked) && !is.null(rl$object)) {
            sc_restored <- rl$object
            showNotification(
              sprintf("✓ Dossier BPCells retrouvé et relié via SHA-256 : %s", basename(found_dir)),
              type = "message", duration = 8
            )
          }
        } else {
          showNotification(
            sprintf("⚠️ Dossier BPCells introuvable (%s) — certaines opérations disque nécessiteront une reconversion.",
                    bp_dir),
            type = "warning", duration = 10
          )
        }
      }
      global_data$sc_obj      <- sc_restored

      # MD-4 : conteneur absent des snapshots antérieurs — repli list() propre.
      global_data$sc_datasets <- snapshot$sc_datasets %||% list()

      global_data$bulk_obj    <- snapshot$bulk_obj

      # MD-1 : conteneur absent des snapshots antérieurs — repli list() propre.
      global_data$bulk_datasets <- snapshot$bulk_datasets %||% list()

      # MD-2 : résultat de comparaison absent des snapshots antérieurs.
      global_data$bulk_multi_comparison <- snapshot$bulk_multi_comparison %||% NULL

      if (!is.null(snapshot$gene_scratchpad) && is.list(snapshot$gene_scratchpad)) {
        global_data$gene_scratchpad <- snapshot$gene_scratchpad
      }

      global_data$spatial_obj <- snapshot$spatial_obj
      
      global_data$spatial_datasets <- snapshot$spatial_datasets %||%
        (if (!is.null(snapshot$spatial_obj)) {
          stats::setNames(list(snapshot$spatial_obj), snapshot$spatial_obj$project %||% "Échantillon_1")
        } else list())
      
      global_data$active_spatial_dataset <- snapshot$active_spatial_dataset %||%
        (if (length(global_data$spatial_datasets) > 0) names(global_data$spatial_datasets)[1] else NULL)
      
      # v10 (backlog court-terme #2/#1) : absents des sessions sauvegardees
      
      # AVANT cette version -- %||% list()/NULL degrade proprement (cache
      
      # vide / pas de reference partagee) plutot que d'echouer sur un
      
      # snapshot ancien.
      
      global_data$spatial_results_cache <- snapshot$spatial_results_cache %||% list()
      
      global_data$spatial_reference     <- snapshot$spatial_reference %||% NULL
      
      global_data$spatial_multi_integration <- snapshot$spatial_multi_integration %||% NULL
      
      # F08 (revue externe 2026-10-28) : restaurer une session REMPLACE les
      # jeux SC et Bulk. Sans bump d'epoch, les résultats partagés du jeu
      # précédent survivent et le rapport consolidé mélange deux jeux.
      .ts_bump_all_epochs(global_data)

      # Lane 3b (2026-11-14) : la restauration passe par le PENDING PAYLOAD —
      # l'observer session_results_pending (créé après mod_sc_server) réinjecte
      # APRÈS les purges d'epoch/sc_obj du même cycle de flush. Directement
      # poser shared$velocity_result ici = purgé juste après par l'observer
      # d'epoch (bug mesuré par l'opérateur : « velocity nothing saved »).
      # Anciens formats : dégradation HONNÊTE annoncée (pas de restauration
      # silencieuse partielle).
      shared <- global_data$sc_shared
      res <- snapshot$results
      bulk_res <- snapshot$bulk_results
      if ((!is.null(shared) && is.list(res)) || is.list(bulk_res)) {
        sc_extra_keys <- c(
          "markers_data", "correlated_genes", "corr_target_gene",
          "pathway_results", "pathway_db", "qc_snapshot", "pseudobulk_result",
          "population_rarity_result", "da_design_result", "da_milo_result",
          "da_sccoda_result", "traj_reduction", "traj_method", "traj_genes"
        )
        sc_extra_pay <- if (is.list(res)) {
          stats::setNames(lapply(sc_extra_keys, function(k) res[[k]]), sc_extra_keys)
        } else NULL
        if (!is.list(res)) res <- list()
        global_data$session_results_pending <- list(
          velocity_restore = list(
            velocity_result = res$velocity_result,
            panel_state     = res$velocity_panel_state
          ),
          communication_restore = if (!is.null(res$communication_result)) list(
            result        = res$communication_result,
            collection    = res$communication_collection,
            active_sample = res$active_communication_sample,
            ccc_registry  = res$ccc_registry,
            ccc_comparison = res$ccc_comparison,
            # PAS 1 (idéation saves 2026-11-17) : état léger des contextes —
            # absent des snapshots antérieurs = NULL propre.
            ctx_view      = res$communication_ctx_view
          ) else NULL,
          # P4.1b (gap n°3) : panier de viz du rapport SC — absent du snapshot
          # (format antérieur) = NULL → ré-appliqué vide (dégradation honnête).
          report_viz_list = res$report_viz_list,
          provenance = res$provenance,
          sc_extra = sc_extra_pay,
          bulk_restore = bulk_res
        )
        showNotification(
          paste0(
            "✓ Résultats d'analyse restaurés : velocity ",
            ifelse(is.null(res$velocity_result) && is.null(res$velocity_panel_state),
                   "absent du snapshot",
                   ifelse(is.null(res$velocity_panel_state), "✓ (résultat seul)",
                          "✓ (panneau complet)")),
            " · communication ",
            ifelse(is.null(res$communication_result), "absent du snapshot", "✓"),
            ifelse(length(res$ccc_registry %||% list()) > 0,
                   paste0(" (registre CellChat : ", length(res$ccc_registry),
                          " run(s) — Comparaison CC-2 disponible)"), ""),
            ifelse(is.null(res$communication_ctx_view), "",
                   " · contextes CCC (params de vue) ✓"),
            ifelse(length(res$report_viz_list %||% list()) > 0,
                   paste0(" · panier viz (", length(res$report_viz_list), ") ✓"), ""),
            " — rien n'est ré-inféré ni recalculé."),
          type = "message", duration = 8
        )
      } else if (is.null(res)) {
        showNotification(
          paste0("ℹ️ Snapshot d'un format antérieur : les résultats d'analyse ",
                 "(velocity/communication CellChat) ne sont pas embarqués — ",
                 "re-sauvegardez depuis cette version pour les inclure."),
          type = "warning", duration = 10
        )
      }
      
      
      
      saved_label <- if (!is.null(snapshot$saved_at)) {
        
        format(snapshot$saved_at, "%Y-%m-%d %H:%M")
        
      } else "date inconnue"
      
      
      
      showNotification(
        
        paste("✓ Session restaurée (sauvegardée le", saved_label, ")"),
        
        type = "message", duration = 6
        
      )
      
      
      
      if (!is.null(snapshot$spatial_obj)) {
        
        disk_ok <- !is.null(snapshot$spatial_obj$bpcells_dir) &&
          
          dir.exists(snapshot$spatial_obj$bpcells_dir)
        
        if (!disk_ok) {
          
          showNotification(
            
            paste0("⚠️ Session Spatial : donnees BPCells introuvables sur ce disque ",
                   
                   "(", snapshot$spatial_obj$bpcells_dir %||% "chemin inconnu", "). ",
                   
                   "Seule la vue \"sketch\" est disponible — reimportez pour relancer ",
                   
                   "clustering/deconvolution."),
            
            type = "warning", duration = 12
            
          )
          
        }
        
      }
      
      # v10 (backlog court-terme #1) : la reference scRNA-seq PARTAGEE est un
      
      # artefact sur DISQUE (tempdir(), voir prepare_reference_artifact())
      
      # -- jamais garanti survivre a un redemarrage/changement de machine,
      
      # contrairement au sketch (qui, lui, est bien serialise dans le .rds).
      
      # Meme logique d'avertissement que pour bpcells_dir ci-dessus.
      
      if (!is.null(global_data$spatial_reference)) {
        
        ref_disk_ok <- !is.null(global_data$spatial_reference$path) &&
          
          file.exists(global_data$spatial_reference$path)
        
        if (!ref_disk_ok) {
          
          showNotification(
            
            paste0("⚠️ Référence scRNA-seq partagee : artefact introuvable sur ce disque — ",
                   
                   "re-uploadez-la depuis l'onglet Import > Spatial avant de relancer RCTD/",
                   
                   "Label Transfer."),
            
            type = "warning", duration = 12
            
          )
          
          global_data$spatial_reference <- NULL
          
        }
        
      }
      
    }, error = function(e) {
      
      showNotification(
        
        paste("❌ Erreur lors du chargement de la session:", conditionMessage(e)),
        
        type = "error", duration = 10
        
      )
      
    })
    
  })

  # ── Fast manual disk checkpoint (Wave B) ──────────────────────────────────
  observeEvent(input$save_checkpoint_manual_btn, {
    if (is.function(global_data$session_checkpoint_publish)) {
      ok <- isTRUE(tryCatch(global_data$session_checkpoint_publish("manual"),
                            error = function(e) FALSE))
      if (ok) {
        showNotification(.tr("Checkpoint disque lancé en arrière-plan."),
                         type = "message", duration = 5)
      } else {
        showNotification(.tr("Impossible de lancer le checkpoint (aucune donnée lourde ou pool inactif)."),
                         type = "warning", duration = 6)
      }
      return()
    }
    if (!exists("ts_session_checkpoint_write_async", mode = "function") ||
        !exists("TS_SESSION_CHECKPOINT_LAYER1_TARGETS", inherits = TRUE)) {
      showNotification(.tr("Moteur de checkpoint indisponible."),
                       type = "error", duration = 6)
      return()
    }
    l1 <- list()
    for (nm in TS_SESSION_CHECKPOINT_LAYER1_TARGETS) {
      v <- tryCatch(global_data[[nm]], error = function(e) NULL)
      if (identical(nm, "spatial_datasets")) {
        if (is.list(v) && length(v) > 0L) l1[[nm]] <- v
      } else if (!is.null(v)) {
        l1[[nm]] <- v
      }
    }
    if (length(l1) == 0L) {
      showNotification(.tr("Aucune donnée lourde chargée à enregistrer."),
                       type = "warning", duration = 5)
      return()
    }
    if (exists("init_spatial_daemons", mode = "function")) {
      tryCatch(init_spatial_daemons(), error = function(e) NULL)
    }
    l2 <- ts_session_checkpoint_layer2(
      pipeline_steps_completed = character(0),
      manual_pipeline = global_data$manual_pipeline,
      business_state = global_data$business_state
    )
    l3 <- ts_session_checkpoint_layer3(list())
    res <- tryCatch(
      ts_session_checkpoint_write_async(
        layers = list(layer1 = l1, layer2 = l2, layer3 = l3),
        trigger = "manual",
        dataset_ids = character(0)
      ),
      error = function(e) list(ok = FALSE, reasons = conditionMessage(e))
    )
    if (!isTRUE(res$ok)) {
      showNotification(
        paste(.tr("Checkpoint disque refusé :"),
              paste(as.character(res$reasons %||% "raison inconnue"), collapse = " | ")),
        type = "warning", duration = 8
      )
      return()
    }
    showNotification(.tr("Checkpoint disque lancé en arrière-plan."),
                     type = "message", duration = 5)
    promises::then(
      res$deferred,
      onFulfilled = function(val) {
        ck_id <- tryCatch(as.character(val$id)[1], error = function(e) "?")
        showNotification(
          sprintf(.tr("✓ Checkpoint disque enregistré (%s)."), ck_id),
          type = "message", duration = 6
        )
      },
      onRejected = function(err) {
        showNotification(
          paste(.tr("Erreur checkpoint disque :"), conditionMessage(err)),
          type = "error", duration = 8
        )
      }
    )
  })
}

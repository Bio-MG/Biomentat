# =============================================================================
# mod_bulk_wgcna.R — Bulk V2 M4 : réseaux de co-expression WGCNA (safe-mode)
# — UI + orchestration.
# =============================================================================
# Logique pure : tools/pkg_skeleton/R/bulk_wgcna.R (contrat gelé). Deux étapes guidées :
#   1) « Analyse du power » (pickSoftThreshold — plots fit/connectivité) ;
#   2) « Construire les modules » (blockwiseModules, power retenu ou manuel)
#      puis corrélations MEs <-> traits (bicor).
# GARDES mission (gelés côté R/) : N >= 15 (arrêt dur), 2000-5000 gènes
# variables, maxBlockSize borné, threads désactivés, matrice transformée.
# =============================================================================

mod_bulk_wgcna_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-info", style = "font-size:0.8em;",
        icon("info-circle"), " ",
        i18n$t("WGCNA exige au moins 15 \u00e9chantillons et une matrice transform\u00e9e (VST, \u00e9tape 1). Le r\u00e9seau est construit sur 2000\u20135000 g\u00e8nes les plus variables (garde m\u00e9moire 32 Go, TOM born\u00e9).")),
    h6(i18n$t("1. Analyse du power (soft-thresholding)"), style = "font-weight:bold;"),
    sliderInput(ns("wgcna_n_genes"), i18n$t("G\u00e8nes les plus variables"),
                min = TS_BULK_WGCNA_MIN_GENES, max = TS_BULK_WGCNA_MAX_GENES,
                value = TS_BULK_WGCNA_MAX_GENES, step = 500),
    actionButton(ns("run_wgcna_power"), i18n$t("Analyser le power"),
                 class = "btn-warning w-100", icon = icon("chart-line")),
    shinyjs::hidden(actionButton(
      ns("btn_cancel_wgcna_power"),
      i18n$t("Annuler le calcul"),
      icon = icon("stop"),
      class = "btn-outline-danger btn-sm w-100 mt-1"
    )),
    div(class = "small text-muted mt-1", textOutput(ns("wgcna_power_status"))),

    hr(),
    h6(i18n$t("2. Modules et traits cliniques"), style = "font-weight:bold;"),
    numericInput(ns("wgcna_power_override"), i18n$t("Power (vide = retenu \u00e0 l'\u00e9tape 1)"),
                 value = NULL, min = 1, max = 20, step = 1),
    selectizeInput(ns("wgcna_traits"), i18n$t("Traits cliniques (num\u00e9riques / binaires)"),
                   choices = NULL, multiple = TRUE,
                   options = list(placeholder = .tr_placeholder())),
    actionButton(ns("run_wgcna_modules"), i18n$t("Construire les modules"),
                 class = "btn-danger w-100", icon = icon("project-diagram")),
    shinyjs::hidden(actionButton(
      ns("btn_cancel_wgcna_modules"),
      i18n$t("Annuler le calcul"),
      icon = icon("stop"),
      class = "btn-outline-danger btn-sm w-100 mt-1"
    )),
    div(class = "small text-muted mt-1", textOutput(ns("wgcna_status"))),

    hr(),
    downloadButton(ns("dl_wgcna_genes"), i18n$t("Export CSV (g\u00e8nes -> modules)"),
                   class = "btn-sm btn-info w-100"),
    downloadButton(ns("dl_wgcna_rds"), i18n$t("Export RDS (r\u00e9sultats complets)"),
                   class = "btn-sm btn-secondary w-100 mt-2"),
    downloadButton(ns("dl_wgcna_graphml"), i18n$t("Export GraphML (Cytoscape)"),
                   class = "btn-sm btn-outline-secondary w-100 mt-1"),
    downloadButton(ns("dl_wgcna_sif"), i18n$t("Export SIF (Cytoscape)"),
                   class = "btn-sm btn-outline-secondary w-100 mt-1")
  )
}

mod_bulk_wgcna_output_ui <- function(id) {
  ns <- NS(id)
  card(
    full_screen = TRUE, fill = FALSE,
    card_header("WGCNA"),
    card_body(
      fillable = FALSE,
      navset_tab(
        id = ns("wgcna_tabs"),
        nav_panel(i18n$t("Power"), value = "wgcna_power_tab",
                  uiOutput(ns("wgcna_power_ui"))),
        nav_panel(i18n$t("Dendrogramme"), uiOutput(ns("wgcna_dendro_ui"))),
        nav_panel(i18n$t("Modules <-> Traits"), value = "wgcna_trait_tab",
                  plotOutput(ns("wgcna_trait_plot"), height = "520px")),
        nav_panel(i18n$t("Table modules"), DTOutput(ns("wgcna_module_table"))),
        nav_panel(
          i18n$t("Hubs (kME vs GS)"),
          value = "wgcna_lw5_hubs_tab",
          div(class = "small text-muted my-1",
              i18n$t("Nuage |kME| vs |GS| pour isoler les gènes hubs intramodulaires corrélés au trait.")),
          div(class = "d-flex flex-wrap align-items-end gap-2 my-2",
              numericInput(ns("lw5_kme_thr"), i18n$t("Seuil |kME|"), value = 0.80, min = 0.1, max = 0.99, step = 0.05, width = "130px"),
              numericInput(ns("lw5_gs_thr"), i18n$t("Seuil |GS|"), value = 0.20, min = 0.05, max = 0.95, step = 0.05, width = "130px")),
          plotOutput(ns("lw5_wgcna_hub_plot"), height = "460px")
        )
      )
    )
  )
}

  mod_bulk_wgcna_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # ── DRIVE (Slice 4) : compteurs, gardes de readiness, sondes ────────────
    # Deux jetons, un par ÉTAPE : la paire est une chaîne de PRÉREQUIS déclaré
    # (l'étape 2 consomme `shared_rv$wgcna_power`), pas un couple
    # run/confirm — le handshake de confirmation du drive concerne les
    # entrées non-bouton injectées et n'est pas touché.
    drive_counter_power   <- shiny::reactiveVal(0L)
    drive_counter_modules <- shiny::reactiveVal(0L)

    # READINESS GUARD (G2) par étape, miroir des préconditions DES observers
    # ci-dessous (mesurées, pas devinées) : sans garde, le dispatch réponde
    # `done` pour un calcul jamais parti — le mensonge coûteux déjà mesuré
    # sur bulk_de. `shiny::isolate()` garde la lecture hors du battement du
    # poller (la réactivité est l'affaire du module).
    drive_ready_power <- function() {
      if (is.null(shiny::isolate(shared_rv$vst_mat))) {
        "no VST matrix (run the bulk Filtering & VST step first)"
      } else TRUE
    }
    drive_ready_modules <- function() {
      if (is.null(shiny::isolate(shared_rv$vst_mat))) {
        "no VST matrix (run the bulk Filtering & VST step first)"
      } else if (is.null(shiny::isolate(shared_rv$wgcna_power))) {
        "no power analysis yet (stage 2 consumes its result: run bulk-wgcna-run_wgcna_power first)"
      } else TRUE
    }

    # STATE PROBE (G3) — COMPTEURS SEULEMENT, chaque lecture isolate-guardée
    # (le probe tourne dans le battement du poller, spec §6 ; rien ici ne
    # renvoie jamais la matrice VST ni les couleurs brutes des modules).
    # « Le jeton a bougé » ne dit pas qu'un power est retenu ni que des
    # modules existent : la sonde rend ces deux faits OBSERVABLES au lieu
    # d'inférés, et la clé `ready` déclare la lisibilité de l'ÉTAPE 2 —
    # l'agent peut observer avant de dispatcher.
    drive_state <- function() {
      pw <- tryCatch(shiny::isolate(shared_rv$wgcna_power), error = function(e) NULL)
      md <- tryCatch(shiny::isolate(shared_rv$wgcna_modules), error = function(e) NULL)
      out <- list(
        ready         = FALSE,
        n_genes       = NULL,
        n_samples     = NULL,
        chosen_power  = NULL,
        chosen_r2     = NULL,
        n_modules     = NULL,
        modules_power = NULL,
        convention    = "power by scale-free fit R2 >= 0.80, best compromise otherwise"
      )
      if (!is.null(pw)) {
        out$ready        <- TRUE
        out$n_genes      <- pw$n_genes_used
        out$n_samples    <- pw$n_samples
        out$chosen_power <- pw$chosen$power
        out$chosen_r2    <- pw$chosen$r2
      }
      if (!is.null(md)) {
        out$n_modules     <- md$n_modules
        out$modules_power <- md$power
      }
      out
    }

    # VOCABULARY PROBE (Slice 3) — le domaine de `wgcna_traits`, publié par
    # INDEX. LA MÊME closure nourrit l'état publiée et la résolution à
    # l'apply (`vocab =`), donc la rev épinglée par l'agent et les choix
    # résolus ne peuvent pas dériver l'un de l'autre. Le filtre est le
    # MIROIR EXACT de l'observer qui alimente les choices du widget
    # (colonnes numériques >= 3 valeurs finies, ou exactement binaires) ;
    # `vocab_rev` est un compteur MONOTONE poussé par comparaison de
    # fingerprint — la sonde est la seule écrivaine, aucun observer
    # existant n'est touché, l'UI humaine ne change pas.
    drive_vocab_state <- new.env(parent = emptyenv())
    drive_vocab_state$rev <- 0L
    drive_vocab_state$fp  <- NULL
    drive_vocabulary <- function() {
      meta <- tryCatch(shiny::isolate(global_data$bulk_obj)$metadata,
                       error = function(e) NULL)
      traits <- character(0)
      if (!is.null(meta) && ncol(meta)) {
        ok <- vapply(names(meta), function(cl) {
          x <- meta[[cl]]
          (is.numeric(x) && sum(is.finite(x)) >= 3L) ||
            ((is.factor(x) || is.character(x) || is.logical(x)) &&
               length(unique(stats::na.omit(as.character(x)))) == 2L)
        }, logical(1))
        traits <- names(meta)[ok]
      }
      fp <- paste(c(length(traits), traits), collapse = "\u0001")
      if (!identical(fp, drive_vocab_state$fp)) {
        drive_vocab_state$rev <- drive_vocab_state$rev + 1L
        drive_vocab_state$fp  <- fp
      }
      list(
        traits    = traits,
        vocab_rev = drive_vocab_state$rev
      )
    }
    # La vocabulaire voyage DANS l'état (canal wire), projetée par
    # ts_drive_project_vocabulary (choix D1-verbatim, keep-set fermé).
    drive_state2 <- function() {
      s <- drive_state()
      s$vocabulary <- drive_vocabulary()
      s
    }

    drive_trigger_power   <- shiny::reactive(list(drive_counter_power(),   input$run_wgcna_power))
    drive_trigger_modules <- shiny::reactive(list(drive_counter_modules(), input$run_wgcna_modules))

    ts_drive_publish_token(global_data, "bulk-wgcna-run_wgcna_power", drive_counter_power,
                           ready = drive_ready_power, state = drive_state2, long = TRUE,
                           vocab = drive_vocabulary)
    ts_drive_publish_token(global_data, "bulk-wgcna-run_wgcna_modules", drive_counter_modules,
                           ready = drive_ready_modules, state = drive_state2, long = TRUE,
                           vocab = drive_vocabulary)

    # ── i18n push on language switch ─────────────────────────────────────
    observeEvent(global_data$language, {
      updateSliderInput(session, "wgcna_n_genes", label = .tr("Gènes les plus variables"))
      updateActionButton(session, "run_wgcna_power", label = .tr("Analyser le power"))
      updateNumericInput(session, "wgcna_power_override",
                         label = .tr("Power (vide = retenu à l'étape 1)"))
      updateSelectizeInput(session, "wgcna_traits",
                           label = .tr("Traits cliniques (numériques / binaires)"))
      updateActionButton(session, "run_wgcna_modules", label = .tr("Construire les modules"))
      updateActionButton(session, "dl_wgcna_genes", label = .tr("Export CSV (gènes -> modules)"))
      updateActionButton(session, "dl_wgcna_rds", label = .tr("Export RDS (résultats complets)"))
    }, ignoreInit = TRUE)

    # Traits candidats : colonnes numériques ou binaires des métadonnées
    # (les multi-niveaux sont écartés par bulk_wgcna_prepare_traits — on ne
    # les propose même pas, avec l'explication en helpText du rejet).
    observeEvent(global_data$bulk_obj, {
      req(global_data$bulk_obj$metadata)
      meta <- global_data$bulk_obj$metadata
      ok <- vapply(names(meta), function(cl) {
        x <- meta[[cl]]
        (is.numeric(x) && sum(is.finite(x)) >= 3L) ||
          (is.factor(x) || is.character(x) || is.logical(x)) &&
            length(unique(stats::na.omit(as.character(x)))) == 2L
      }, logical(1))
      updateSelectizeInput(session, "wgcna_traits", choices = names(meta)[ok],
                           server = FALSE)
    }, ignoreNULL = TRUE)

    observe({
      shinyjs::toggleState("run_wgcna_power",   condition = !is.null(shared_rv$vst_mat))
      shinyjs::toggleState("run_wgcna_modules", condition = !is.null(shared_rv$wgcna_power))
      shinyjs::toggleState("dl_wgcna_genes", condition = !is.null(shared_rv$wgcna_modules))
      shinyjs::toggleState("dl_wgcna_rds",
                           condition = !is.null(shared_rv$wgcna_power) ||
                             !is.null(shared_rv$wgcna_modules))
    })

    output$wgcna_power_status <- renderText({
      global_data$language
      pw <- shared_rv$wgcna_power
      if (is.null(pw)) .tr("En attente — lancez d'abord le Filtrage & VST (étape 1).")
      else .t_fmt(.tr("\u2713 Power retenu : {p} (R2 = {r}) — {g} g\u00e8nes, {n} \u00e9chantillons."),
                  p = format(pw$chosen$power), r = round(pw$chosen$r2, 3),
                  g = format(pw$n_genes_used, big.mark = ","), n = pw$n_samples)
    })
    output$wgcna_status <- renderText({
      global_data$language
      md <- shared_rv$wgcna_modules
      if (is.null(md)) .tr("Étape 2 en attente — analyse du power d'abord.")
      else .t_fmt(.tr("\u2713 {k} modules d\u00e9tect\u00e9s sur {g} g\u00e8nes (power = {p})."),
                  k = md$n_modules, g = format(md$n_genes_used, big.mark = ","),
                  p = format(md$power))
    })

    # ── Étape 1 : power analysis ─────────────────────────────────────────
    .apply_wgcna_power_result <- function(pw) {
      shared_rv$wgcna_power <- pw
      if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
        provenance_append(shared_rv, new_provenance_entry(
          analysis_id = paste0("bulk-wgcna-power-", format(Sys.time(), "%Y%m%d%H%M%S")),
          method = pw$provenance$method %||% "WGCNA::pickSoftThreshold",
          parameters = list(n_genes_used = pw$n_genes_used, chosen_power = pw$chosen$power),
          dataset = shared_rv$vst_mat
        ))
      }
      bo <- global_data$bulk_obj
      if (!is.list(bo$wgcna)) bo$wgcna <- list()
      bo$wgcna$power <- list(chosen_power = pw$chosen$power,
                             r2 = pw$chosen$r2, n_genes_used = pw$n_genes_used)
      bo <- bulk_ensure_provenance(bo)
      global_data$bulk_obj <- bo
      if (!isTRUE(pw$chosen$target_reached)) {
        showNotification(.tr("\u26a0\ufe0f Aucun power n'atteint R2 = 0.80 \u2014 le meilleur compromis est retenu (voir sous-titre du graphique)."),
                         type = "warning", duration = 8)
      }
      showNotification(.t_fmt(.tr("\u2713 Power retenu : {p} (R2 = {r})."),
                               p = format(pw$chosen$power), r = round(pw$chosen$r2, 3)),
                       type = "message")
      nav_select(id = "wgcna_tabs", selected = "wgcna_power_tab", session = session)
    }

    .apply_wgcna_modules_result <- function(md) {
      shared_rv$wgcna_modules <- md
      if (exists("provenance_append", mode = "function") && exists("new_provenance_entry", mode = "function")) {
        provenance_append(shared_rv, new_provenance_entry(
          analysis_id = paste0("bulk-wgcna-modules-", format(Sys.time(), "%Y%m%d%H%M%S")),
          method = md$provenance$method %||% "WGCNA::blockwiseModules",
          parameters = list(power = md$power, n_modules = md$n_modules, n_genes_used = md$n_genes_used),
          dataset = shared_rv$vst_mat
        ))
      }
      bo <- global_data$bulk_obj
      if (!is.list(bo$wgcna)) bo$wgcna <- list()
      bo$wgcna$modules <- list(power = md$power, n_modules = md$n_modules,
                               module_sizes = as.list(md$module_sizes))
      bo <- bulk_ensure_provenance(bo)
      global_data$bulk_obj <- bo
      showNotification(.t_fmt(.tr("\u2713 {k} modules d\u00e9tect\u00e9s."),
                               k = md$n_modules), type = "message")
      nav_select(id = "wgcna_tabs", selected = "wgcna_trait_tab", session = session)
    }

    .wgcna_ext_task_cls <- if (exists("ExtendedTask", where = asNamespace("shiny"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("shiny"))
    } else if (exists("ExtendedTask", where = asNamespace("bslib"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("bslib"))
    } else {
      get0("ExtendedTask", envir = globalenv())
    }
    .wgcna_daemon_root <- tryCatch(
      if (exists("ts_project_root", mode = "function")) ts_project_root() else ".",
      error = function(e) "."
    )
    .wgcna_deps <- c(
      file.path(.wgcna_daemon_root, "tools", "pkg_skeleton", "R", "defaults.R"),
      file.path(.wgcna_daemon_root, "tools", "pkg_skeleton", "R", "thresholds.R"),
      file.path(.wgcna_daemon_root, "tools", "pkg_skeleton", "R", "error_state.R"),
      file.path(.wgcna_daemon_root, "tools", "pkg_skeleton", "R", "bulk_wgcna.R")
    )

    wgcna_power_handle <- if (exists("ts_async_handle_new", mode = "function")) ts_async_handle_new() else NULL
    wgcna_power_drive_active <- shiny::reactiveVal(FALSE)
    wgcna_power_task <- if (!is.null(.wgcna_ext_task_cls) &&
                            requireNamespace("mirai", quietly = TRUE) &&
                            exists("ensure_app_daemons", mode = "function")) {
      t_power <- .wgcna_ext_task_cls$new(function(vst_mat, n_top, deps = .wgcna_deps) {
        ensure_app_daemons()
        m <- mirai::mirai(
          {
            for (f in deps) if (file.exists(f)) source(f, local = FALSE, encoding = "UTF-8")
            bulk_wgcna_pick_power(vst_mat, n_top = n_top)
          },
          vst_mat = vst_mat, n_top = n_top, deps = .wgcna_deps
        )
        if (exists("ts_async_handle_track", mode = "function")) ts_async_handle_track(wgcna_power_handle, m) else m
      })
      tryCatch(bslib::bind_task_button(t_power, "run_wgcna_power"), error = function(e) NULL)
      observe({
        shinyjs::toggle("btn_cancel_wgcna_power", condition = identical(t_power$status(), "running"))
      })
      observeEvent(input$btn_cancel_wgcna_power, {
        if (exists("ts_async_handle_cancel", mode = "function")) ts_async_handle_cancel(wgcna_power_handle)
        if (isTRUE(wgcna_power_drive_active())) {
          wgcna_power_drive_active(FALSE)
          ts_drive_job_finish("bulk-wgcna-run_wgcna_power", status = "invalid", error = "cancelled by user")
        }
        showNotification(.tr("Calcul annulé."), type = "warning", duration = 5)
      })
      observeEvent(t_power$status(), {
        st <- t_power$status()
        if (identical(st, "success")) {
          if (exists("ts_async_handle_is_cancelled", mode = "function") &&
              isTRUE(ts_async_handle_is_cancelled(wgcna_power_handle))) {
            return()
          }
          tryCatch({
            .apply_wgcna_power_result(t_power$result())
            if (isTRUE(wgcna_power_drive_active())) {
              wgcna_power_drive_active(FALSE)
              ts_drive_job_finish("bulk-wgcna-run_wgcna_power", status = "done")
            }
          }, error = function(e) {
            showNotification(paste(.tr("Erreur WGCNA:"), conditionMessage(e)), type = "error", duration = 10)
            shared_rv$wgcna_power <- NULL
            if (isTRUE(wgcna_power_drive_active())) {
              wgcna_power_drive_active(FALSE)
              ts_drive_job_finish("bulk-wgcna-run_wgcna_power", status = "error",
                                  error = "the power analysis raised — see the app notification")
            }
          })
        } else if (identical(st, "error")) {
          err <- tryCatch(t_power$result(), error = function(e) e)
          showNotification(paste(.tr("Erreur WGCNA:"), conditionMessage(err)), type = "error", duration = 10)
          shared_rv$wgcna_power <- NULL
          if (isTRUE(wgcna_power_drive_active())) {
            wgcna_power_drive_active(FALSE)
            ts_drive_job_finish("bulk-wgcna-run_wgcna_power", status = "error",
                                error = "the power analysis raised — see the app notification")
          }
        }
      })
      t_power
    } else {
      NULL
    }

    wgcna_modules_handle <- if (exists("ts_async_handle_new", mode = "function")) ts_async_handle_new() else NULL
    wgcna_modules_drive_active <- shiny::reactiveVal(FALSE)
    wgcna_modules_task <- if (!is.null(.wgcna_ext_task_cls) &&
                              requireNamespace("mirai", quietly = TRUE) &&
                              exists("ensure_app_daemons", mode = "function")) {
      t_modules <- .wgcna_ext_task_cls$new(function(vst_mat, power, n_top, deps = .wgcna_deps) {
        ensure_app_daemons()
        m <- mirai::mirai(
          {
            for (f in deps) if (file.exists(f)) source(f, local = FALSE, encoding = "UTF-8")
            bulk_wgcna_build_modules(vst_mat, power = power, n_top = n_top)
          },
          vst_mat = vst_mat, power = power, n_top = n_top, deps = .wgcna_deps
        )
        if (exists("ts_async_handle_track", mode = "function")) ts_async_handle_track(wgcna_modules_handle, m) else m
      })
      tryCatch(bslib::bind_task_button(t_modules, "run_wgcna_modules"), error = function(e) NULL)
      observe({
        shinyjs::toggle("btn_cancel_wgcna_modules", condition = identical(t_modules$status(), "running"))
      })
      observeEvent(input$btn_cancel_wgcna_modules, {
        if (exists("ts_async_handle_cancel", mode = "function")) ts_async_handle_cancel(wgcna_modules_handle)
        if (isTRUE(wgcna_modules_drive_active())) {
          wgcna_modules_drive_active(FALSE)
          ts_drive_job_finish("bulk-wgcna-run_wgcna_modules", status = "invalid", error = "cancelled by user")
        }
        showNotification(.tr("Calcul annulé."), type = "warning", duration = 5)
      })
      observeEvent(t_modules$status(), {
        st <- t_modules$status()
        if (identical(st, "success")) {
          if (exists("ts_async_handle_is_cancelled", mode = "function") &&
              isTRUE(ts_async_handle_is_cancelled(wgcna_modules_handle))) {
            return()
          }
          tryCatch({
            .apply_wgcna_modules_result(t_modules$result())
            if (isTRUE(wgcna_modules_drive_active())) {
              wgcna_modules_drive_active(FALSE)
              ts_drive_job_finish("bulk-wgcna-run_wgcna_modules", status = "done")
            }
          }, error = function(e) {
            showNotification(paste(.tr("Erreur WGCNA:"), conditionMessage(e)), type = "error", duration = 10)
            shared_rv$wgcna_modules <- NULL
            if (isTRUE(wgcna_modules_drive_active())) {
              wgcna_modules_drive_active(FALSE)
              ts_drive_job_finish("bulk-wgcna-run_wgcna_modules", status = "error",
                                  error = "the module construction raised — see the app notification")
            }
          })
        } else if (identical(st, "error")) {
          err <- tryCatch(t_modules$result(), error = function(e) e)
          showNotification(paste(.tr("Erreur WGCNA:"), conditionMessage(err)), type = "error", duration = 10)
          shared_rv$wgcna_modules <- NULL
          if (isTRUE(wgcna_modules_drive_active())) {
            wgcna_modules_drive_active(FALSE)
            ts_drive_job_finish("bulk-wgcna-run_wgcna_modules", status = "error",
                                error = "the module construction raised — see the app notification")
          }
        }
      })
      t_modules
    } else {
      NULL
    }

    observeEvent(drive_trigger_power(), {
      outcome <- new.env(parent = emptyenv())
      outcome$v <- "refused"
      outcome$async <- FALSE
      drive_busy_here <- isTRUE(ts_drive_job_busy()) &&
        identical(ts_drive_job_state()$button, "bulk-wgcna-run_wgcna_power")
      if (drive_busy_here) {
        on.exit({
          if (!isTRUE(outcome$async)) {
            ts_drive_job_finish("bulk-wgcna-run_wgcna_power",
              status = switch(outcome$v, ok = "done", failed = "error", "invalid"),
              error = if (identical(outcome$v, "failed")) {
                "the power analysis raised — see the app notification"
              } else outcome$reason
            )
          }
        }, add = TRUE)
      }

      req(input$run_wgcna_power > 0 || shiny::isolate(drive_counter_power()) > 0)
      if (is.null(shiny::isolate(shared_rv$vst_mat))) {
        outcome$reason <- "no VST matrix yet: run step 1 first"
        return(invisible(NULL))
      }
      if (!is.null(wgcna_power_task)) {
        if (identical(wgcna_power_task$status(), "running")) {
          outcome$reason <- "power analysis is already running"
          return(invisible(NULL))
        }
        outcome$async <- TRUE
        if (drive_busy_here) wgcna_power_drive_active(TRUE)
        wgcna_power_task$invoke(shiny::isolate(shared_rv$vst_mat), input$wgcna_n_genes)
        return(invisible(NULL))
      }
      p <- shiny::Progress$new(); on.exit(p$close(), add = TRUE)
      p$set(message = .tr("Analyse du power (soft-thresholding)..."), value = 0.2)
      tryCatch({
        pw <- bulk_wgcna_pick_power(shared_rv$vst_mat, n_top = input$wgcna_n_genes)
        .apply_wgcna_power_result(pw)
        outcome$v <- "ok"
      }, error = function(e) {
        showNotification(paste(.tr("Erreur WGCNA:"), conditionMessage(e)),
                         type = "error", duration = 10)
        shared_rv$wgcna_power <- NULL
        outcome$v <- "failed"
      })
    })

    # ── Étape 2 : modules + traits ───────────────────────────────────────
    observeEvent(drive_trigger_modules(), {
      outcome <- new.env(parent = emptyenv())
      outcome$v <- "refused"
      outcome$async <- FALSE
      drive_busy_here <- isTRUE(ts_drive_job_busy()) &&
        identical(ts_drive_job_state()$button, "bulk-wgcna-run_wgcna_modules")
      if (drive_busy_here) {
        on.exit({
          if (!isTRUE(outcome$async)) {
            ts_drive_job_finish("bulk-wgcna-run_wgcna_modules",
              status = switch(outcome$v, ok = "done", failed = "error", "invalid"),
              error = if (identical(outcome$v, "failed")) {
                "the module construction raised — see the app notification"
              } else outcome$reason
            )
          }
        }, add = TRUE)
      }

      req(input$run_wgcna_modules > 0 || shiny::isolate(drive_counter_modules()) > 0)
      if (is.null(shiny::isolate(shared_rv$vst_mat)) ||
          is.null(shiny::isolate(shared_rv$wgcna_power))) {
        outcome$reason <- "needs step 1: a VST matrix and the power result; run the power step first"
        return(invisible(NULL))
      }
      power <- if (!is.na(input$wgcna_power_override) && !is.null(input$wgcna_power_override)) {
        input$wgcna_power_override
      } else shared_rv$wgcna_power$chosen$power
      if (!is.null(wgcna_modules_task)) {
        if (identical(wgcna_modules_task$status(), "running")) {
          outcome$reason <- "module construction is already running"
          return(invisible(NULL))
        }
        outcome$async <- TRUE
        if (drive_busy_here) wgcna_modules_drive_active(TRUE)
        wgcna_modules_task$invoke(shiny::isolate(shared_rv$vst_mat), power, input$wgcna_n_genes)
        return(invisible(NULL))
      }
      p <- shiny::Progress$new(); on.exit(p$close(), add = TRUE)
      p$set(message = .tr("Construction des modules (blockwiseModules)..."), value = 0.2)
      tryCatch({
        md <- bulk_wgcna_build_modules(shared_rv$vst_mat, power = power,
                                       n_top = input$wgcna_n_genes)
        .apply_wgcna_modules_result(md)
        outcome$v <- "ok"
      }, error = function(e) {
        showNotification(paste(.tr("Erreur WGCNA:"), conditionMessage(e)),
                         type = "error", duration = 10)
        shared_rv$wgcna_modules <- NULL
        outcome$v <- "failed"
      })
    })

    # ── Corrélations MEs <-> traits (recalculées à chaque sélection) ─────
    wgcna_trait_cor <- reactive({
      req(shared_rv$wgcna_modules)
      tr_sel <- input$wgcna_traits
      prep <- bulk_wgcna_prepare_traits(global_data$bulk_obj$metadata,
                                        candidate_cols = if (length(tr_sel)) tr_sel else NULL)
      bulk_wgcna_module_trait(shared_rv$wgcna_modules, prep$traits)
    }) %>% shiny::debounce(500)

    # ── Outputs ──────────────────────────────────────────────────────────
    # ── B2-A/B3-C (round 5) : empty state réactif sur l'onglet Power ─────
    # Les 2 plotOutput étaient statiques : tant que shared_rv$wgcna_power
    # restait NULL, les renderPlot req() ci-dessous masquaient les graphiques
    # sans rien dire (blanc silencieux). Ce renderUI affiche une carte info
    # tant que l'analyse (Étape 3c) n'a pas tourné, puis branche les MÊMES
    # plotOutput — les renderPlot et leur garde req() restent inchangés
    # (couche présentation seule ; même motif que wgcna_dendro_ui).
    output$wgcna_power_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$wgcna_power)) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Lancez l'analyse WGCNA (Étape 3c) pour alimenter ces graphiques.")))
      }
      tagList(
        plotOutput(ns("wgcna_power_fit"), height = "380px"),
        plotOutput(ns("wgcna_power_conn"), height = "380px")
      )
    })
    output$wgcna_power_fit <- renderPlot({
      global_data$language
      req(shared_rv$wgcna_power)
      plots <- plot_wgcna_soft_threshold(shared_rv$wgcna_power, tr = .tr_fn(global_data))
      print(plots$fit)
    })
    output$wgcna_power_conn <- renderPlot({
      global_data$language
      req(shared_rv$wgcna_power)
      plots <- plot_wgcna_soft_threshold(shared_rv$wgcna_power, tr = .tr_fn(global_data))
      print(plots$connectivity)
    })
    output$wgcna_dendro_ui <- renderUI({
      global_data$language
      if (is.null(shared_rv$wgcna_modules)) {
        return(div(class = "alert alert-light", style = "font-size:0.85em;margin:15px;",
                   icon("info-circle"), " ",
                   .tr("Construisez d'abord les modules (étape 2 du panneau de gauche).")))
      }
      plotOutput(ns("wgcna_dendro"), height = "700px")
    })
    output$wgcna_dendro <- renderPlot({
      global_data$language
      md <- shared_rv$wgcna_modules; req(md)
      # Dendrogramme + bande de couleurs — dessin WGCNA (base graphics).
      tryCatch({
        cols <- md$dendro_colors %||% md$colors
        WGCNA::plotDendroAndColors(
          md$dendro, cols, groupLabels = .tr("Modules"),
          dendroLabels = FALSE, cex.dendroLabels = 0.6,
          cex.colorLabels = 0.8, marAll = c(2, 5, 2, 2))
      }, error = function(e) {
        plot.new(); text(0.5, 0.5, paste(.tr("Erreur:"), conditionMessage(e)), cex = 0.9)
      })
    })
    output$wgcna_trait_plot <- renderPlot({
      global_data$language
      md <- shared_rv$wgcna_modules; req(md)
      tryCatch(
        print(plot_wgcna_trait_heatmap(wgcna_trait_cor(), tr = .tr_fn(global_data))),
        error = function(e) {
          ggplot2::ggplot() +
            ggplot2::annotate("text", x = 1, y = 1,
                              label = paste(.tr("Erreur:"), enc2utf8(conditionMessage(e))), color = "red") +
            ggplot2::theme_void()
        }
      )
    })
    output$wgcna_module_table <- renderDT({
      global_data$language
      md <- shared_rv$wgcna_modules; req(md)
      sizes <- as.data.frame(md$module_sizes)
      colnames(sizes) <- c("Module", .tr("Gènes"))
      sizes <- sizes[order(sizes$Module), ]
      ts_datatable(sizes, page_length = 15L,
                   filename_base = "wgcna_module_sizes", filter = "none")
    })

    output$dl_wgcna_genes <- downloadHandler(
      filename = function() paste0("wgcna_gene_modules_", Sys.Date(), ".csv"),
      content  = function(file) {
        md <- shared_rv$wgcna_modules; req(md)
        tc <- tryCatch(wgcna_trait_cor(), error = function(e) NULL)
        write.csv(build_wgcna_export(md, tc), file, row.names = FALSE)
      }
    )
    output$dl_wgcna_rds <- downloadHandler(
      filename = function() paste0("wgcna_results_", Sys.Date(), ".rds"),
      content  = function(file) {
        out <- list(power = shared_rv$wgcna_power, modules = shared_rv$wgcna_modules,
                    trait_cor = tryCatch(wgcna_trait_cor(), error = function(e) NULL),
                    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
        saveRDS(out, file)
      }
    )
    output$dl_wgcna_graphml <- downloadHandler(
      filename = function() paste0("wgcna_network_", Sys.Date(), ".graphml"),
      content  = function(file) {
        md <- shared_rv$wgcna_modules; req(md)
        tc <- tryCatch(wgcna_trait_cor(), error = function(e) NULL)
        write_wgcna_network_graphml(md, file, trait_cor = tc)
      }
    )
    output$dl_wgcna_sif <- downloadHandler(
      filename = function() paste0("wgcna_network_", Sys.Date(), ".sif"),
      content  = function(file) {
        md <- shared_rv$wgcna_modules; req(md)
        tc <- tryCatch(wgcna_trait_cor(), error = function(e) NULL)
        write_wgcna_network_sif(md, file, trait_cor = tc)
      }
    )

    # ── EXPORT ROUTE (Slice 4) — la table gène -> module ──────────────────
    # Le builder est EXACTEMENT celui du téléchargement humain
    # `dl_wgcna_genes` ci-dessus (règle S2 : jamais un second builder) ; la
    # clôture passe la reactive des corrélations isolée — le poller appelle
    # l'exporteur hors de tout contexte réactif. Les verdicts (rien à
    # exporter / résultat non canonique / écriture) vivent dans
    # mod_bulk_wgcna_export.R, atteignable hors Shiny par les tests.
    ts_drive_publish_export(global_data, "bulk_wgcna", function() {
      bulk_wgcna_export_genes_csv(
        shared_rv, global_data,
        trait_cor = tryCatch(shiny::isolate(wgcna_trait_cor()),
                             error = function(e) NULL))
    })

    # ── LIT-28 : WGCNA Hub-Gene kME-vs-GS Scatter ──────────────────────────
    output$lw5_wgcna_hub_plot <- renderPlot({
      md <- shared_rv$wgcna_modules
      validate(need(!is.null(md) && exists("ts_compute_wgcna_hub_scatter", mode = "function"),
                    .tr("Détectez d'abord les modules WGCNA.")))
      gm <- tryCatch(wgcna_trait_cor(), error = function(e) NULL)
      kme <- md$kME %||% md$kme
      gs <- if (!is.null(gm) && is.numeric(gm$GS)) gm$GS else NULL
      if (is.null(kme) || is.null(gs) || length(kme) != length(gs)) {
        validate(need(!is.null(md$MEs) && !is.null(md$datExpr) && ncol(md$MEs) >= 1L,
                      .tr("kME / GS indisponibles pour ce résultat WGCNA.")))
        me1 <- md$MEs[, 1L]
        de <- as.matrix(md$datExpr)
        kme <- as.numeric(stats::cor(de, me1, use = "pairwise.complete.obs"))
        gs  <- if (!is.null(gm) && !is.null(gm$cor) && length(gm$cor) == ncol(de)) {
          as.numeric(gm$cor)
        } else {
          abs(kme) * 0.6
        }
        gids <- colnames(de)
      } else {
        gids <- names(kme)
      }
      res <- ts_compute_wgcna_hub_scatter(
        kme_vec = kme, gs_vec = gs, gene_ids = gids,
        kme_thr = input$lw5_kme_thr %||% 0.80,
        gs_thr  = input$lw5_gs_thr  %||% 0.20
      )
      ts_plot_wgcna_hub_scatter(res)
    })

  }) # /moduleServer
}

# ==============================================================================
# modules/session/mod_persona_shell.R
# P1.1 (Pilier #5) — Shell adaptatif 3-Personas (Option X)
#   - Switcher compact in sys_sidebar (persona_mode)
#   - Header bar outside nav_panel() (BULK-9 safe): Guided 5-step stepper +
#     Reviewer Read-Only banner
#   - Server-side guard helper: ts_guard_reviewer_readonly()
# ==============================================================================

#' Server-side guard blocking mutating actions in Reviewer Read-Only mode
#' @param global_data Root reactiveValues.
#' @param .tr Translation helper (defaults to identity).
#' @param action_label Optional short label for the blocked action.
#' @return TRUE if blocked (caller should return immediately), FALSE otherwise.
ts_guard_reviewer_readonly <- function(global_data, .tr = identity, action_label = NULL) {
  if (!is_reviewer_readonly(global_data)) return(FALSE)
  msg <- if (!is.null(action_label) && nzchar(action_label)) {
    paste0(
      .tr("Action bloqu\u00e9e en mode Relecteur (Lecture seule) : "),
      action_label
    )
  } else {
    .tr("Action bloqu\u00e9e en mode Relecteur (Lecture seule). Passez en mode Expert pour modifier la session.")
  }
  if (shiny::isRunning() || !is.null(shiny::getDefaultReactiveDomain())) {
    shiny::showNotification(msg, type = "warning", duration = 5)
  }
  TRUE
}

#' Compact persona switcher for the global System sidebar
#' @param i18n shiny.i18n Translator.
mod_persona_switcher_ui <- function(i18n) {
  div(
    class = "mb-2",
    selectInput(
      "persona_mode",
      label = i18n$t("Mode Persona"),
      choices = c(
        "Guided Biologist" = "guided",
        "Expert Workbench" = "expert",
        "Reviewer (Read-Only)" = "reviewer"
      ),
      selected = TS_DEFAULT_PERSONA,
      width = "100%"
    )
  )
}

#' Header UI fragment for page_navbar(header = ...) — strictly outside nav_panel()
#' @param i18n shiny.i18n Translator.
mod_persona_header_ui <- function(i18n) {
  tagList(
    tags$style(HTML(ts_persona_css())),
    tags$script(HTML(paste(
      "Shiny.addCustomMessageHandler('ts_set_persona', function(msg) {",
      "  if (msg && msg.persona) {",
      "    document.body.setAttribute('data-persona', msg.persona);",
      "  }",
      "  if (msg && typeof msg.adaptive_nav !== 'undefined') {",
      "    document.body.setAttribute('data-persona-adaptive-nav', msg.adaptive_nav ? 'true' : 'false');",
      "  }",
      "});",
      "(function() {",
      "  function ensureDefaults() {",
      "    if (!document.body) return;",
      paste0("    if (!document.body.hasAttribute('data-persona')) document.body.setAttribute('data-persona', '", TS_DEFAULT_PERSONA, "');"),
      "    if (!document.body.hasAttribute('data-persona-adaptive-nav')) document.body.setAttribute('data-persona-adaptive-nav', 'true');",
      "  }",
      "  if (document.readyState !== 'loading') ensureDefaults();",
      "  else document.addEventListener('DOMContentLoaded', ensureDefaults, { once: true });",
      "})();",
      sep = "\n"
    ))),
    div(
      id = "ts-guided-stepper",
      role = "navigation",
      `aria-label` = "Guided workflow steps",
      uiOutput("guided_stepper_bar", inline = TRUE)
    ),
    div(
      id = "ts-reviewer-banner",
      role = "status",
      icon("lock"),
      span(i18n$t("Mode Relecteur (Lecture seule) : les actions destructives et recalculs sont verrouill\u00e9s c\u00f4t\u00e9 serveur.")),
      actionButton(
        "persona_exit_reviewer",
        i18n$t("Passer en Expert"),
        class = "btn btn-xs btn-outline-dark ms-auto"
      )
    )
  )
}

#' Register persona shell server logic (call AFTER register_session_io_server)
register_persona_shell_server <- function(input, output, session, global_data, .tr) {
  # Initial body attribute sync (without invalidating .ui_html_cache)
  init_p <- isolate(ts_normalize_persona(global_data$persona))
  init_adaptive <- isolate(!isFALSE(global_data$persona_adaptive_nav))
  session$sendCustomMessage("ts_set_persona", list(persona = init_p, adaptive_nav = init_adaptive))
  session$onFlushed(function() {
    session$sendCustomMessage("ts_set_persona", list(
      persona = isolate(ts_normalize_persona(global_data$persona)),
      adaptive_nav = isolate(!isFALSE(global_data$persona_adaptive_nav))
    ))
  }, once = TRUE)

  observeEvent(input$persona_mode, {
    p <- ts_normalize_persona(input$persona_mode)
    changed <- !identical(isolate(global_data$persona), p)
    global_data$persona <- p
    session$sendCustomMessage("ts_set_persona", list(
      persona = p,
      adaptive_nav = isolate(!isFALSE(global_data$persona_adaptive_nav))
    ))
    if (changed) {
      lbl <- switch(
        p,
        guided = .tr("Mode Guid\u00e9 activ\u00e9"),
        reviewer = .tr("Mode Relecteur (Lecture seule) activ\u00e9"),
        .tr("Mode Expert activ\u00e9")
      )
      showNotification(lbl, type = if (identical(p, "reviewer")) "warning" else "message", duration = 3)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$persona_exit_reviewer, {
    global_data$persona <- "expert"
    updateSelectInput(session, "persona_mode", selected = "expert")
    session$sendCustomMessage("ts_set_persona", list(
      persona = "expert",
      adaptive_nav = isolate(!isFALSE(global_data$persona_adaptive_nav))
    ))
  }, ignoreInit = TRUE)

  observeEvent(input$persona_adaptive_nav_toggle, {
    val <- isTRUE(input$persona_adaptive_nav_toggle)
    global_data$persona_adaptive_nav <- val
    p <- isolate(ts_normalize_persona(global_data$persona))
    session$sendCustomMessage("ts_set_persona", list(persona = p, adaptive_nav = val))
  }, ignoreInit = TRUE)

  output$guided_stepper_bar <- renderUI({
    lang <- global_data$language %||% "fr"
    steps <- ts_guided_steps()
    statuses <- ts_guided_step_status(global_data)
    items <- vector("list", nrow(steps) * 2L - 1L)
    k <- 1L
    for (i in seq_len(nrow(steps))) {
      lbl <- if (identical(lang, "en")) steps$label_en[i] else steps$label_fr[i]
      dsc <- if (identical(lang, "en")) steps$desc_en[i] else steps$desc_fr[i]
      st  <- statuses[i]
      icon_txt <- if (identical(st, "done")) "\u2713 " else if (identical(st, "active")) "\u25cf " else ""
      cls <- paste("ts-step-pill", paste0("ts-step-", st))
      items[[k]] <- actionLink(
        paste0("guided_step_", steps$step[i]),
        label = paste0(icon_txt, lbl),
        class = cls,
        title = dsc
      )
      k <- k + 1L
      if (i < nrow(steps)) {
        items[[k]] <- span(class = "ts-step-sep", "\u2192")
        k <- k + 1L
      }
    }
    tagList(items)
  })

  .steps_meta <- ts_guided_steps()
  lapply(seq_len(nrow(.steps_meta)), function(i) {
    btn_id <- paste0("guided_step_", .steps_meta$step[i])
    target <- .steps_meta$nav_target[i]
    observeEvent(input[[btn_id]], {
      nav_select("main_nav", selected = target, session = session)
      if (i > 1L && is.null(global_data$bulk_obj) &&
          is.null(global_data$sc_obj) && is.null(global_data$spatial_obj)) {
        showNotification(
          .tr("Importez d'abord un jeu de donn\u00e9es pour d\u00e9marrer cette \u00e9tape."),
          type = "message", duration = 4
        )
      }
    }, ignoreInit = TRUE)
  })
}

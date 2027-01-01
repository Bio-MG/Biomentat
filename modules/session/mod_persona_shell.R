# ==============================================================================
# modules/session/mod_persona_shell.R
# P1.1 (Pilier #5) — Shell adaptatif 3-Personas (Option X)
# A-AI-09 (LatchBio Plots) — One-click code-hidden App Mode + theme presets
#   - Switcher compact in sys_sidebar (persona_mode, app_mode_enabled, app_mode_theme)
#   - Header bar outside nav_panel() (BULK-9 safe): Guided 5-step stepper +
#     Reviewer Read-Only banner + floating App Mode exit pill
#   - Server-side guard helper: ts_guard_reviewer_readonly()
# ==============================================================================

#' Local HTML-strip helper for plain-text i18n labels (isolated test safe)
#' @param x Character or shiny.tag returned by i18n$t() / .tr(), or raw key.
#' @param tr_obj Optional translator (list with $t or function).
#' @return Length-1 plain character string.
.persona_tr_plain <- function(x, tr_obj = NULL) {
  raw <- if (!is.null(tr_obj)) {
    if (is.function(tr_obj)) {
      tryCatch(tr_obj(x), error = function(e) x)
    } else if (!is.null(tr_obj$t) && is.function(tr_obj$t)) {
      tryCatch(tr_obj$t(x), error = function(e) x)
    } else {
      x
    }
  } else {
    x
  }
  if (is.null(raw) || length(raw) == 0L) return("")
  flat <- paste(as.character(raw), collapse = "")
  flat <- gsub("<[^>]+>", "", flat)
  flat <- gsub("&lt;", "<", flat, fixed = TRUE)
  flat <- gsub("&gt;", ">", flat, fixed = TRUE)
  flat <- gsub("&quot;", "\"", flat, fixed = TRUE)
  flat <- gsub("&#39;|&apos;", "'", flat)
  flat <- gsub("&amp;", "&", flat, fixed = TRUE)
  flat
}

#' Build C13-safe named theme choices for App Mode
.persona_app_mode_theme_choices <- function(labels, lang = NULL) {
  th <- ts_app_mode_themes()
  plain <- vapply(labels, .persona_tr_plain, character(1L))
  if (identical(lang, "en") && identical(plain, th$label_fr)) {
    plain <- th$label_en
  }
  stats::setNames(th$id, plain)
}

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
  if (is.null(i18n)) i18n <- list(t = identity)
  theme_choices <- .persona_app_mode_theme_choices(list(
    i18n$t("Clair \u00e9pur\u00e9"),
    i18n$t("Publication nette"),
    i18n$t("Ardoise Bio"),
    i18n$t("Contraste \u00e9lev\u00e9"),
    i18n$t("Papier chaud")
  ))
  shiny::div(
    class = "mb-2",
    shiny::selectInput(
      "persona_mode",
      label = i18n$t("Mode Persona"),
      choices = c(
        "Guided Biologist" = "guided",
        "Expert Workbench" = "expert",
        "Reviewer (Read-Only)" = "reviewer"
      ),
      selected = TS_DEFAULT_PERSONA,
      width = "100%"
    ),
    shiny::div(
      class = "mt-2 pt-2 border-top",
      bslib::input_switch(
        "app_mode_enabled",
        label = i18n$t("Mode App (Pr\u00e9sentation)"),
        value = FALSE
      ),
      shiny::selectInput(
        "app_mode_theme",
        label = i18n$t("Th\u00e8me App Mode"),
        choices = theme_choices,
        selected = TS_DEFAULT_APP_MODE_THEME,
        width = "100%"
      )
    )
  )
}

#' Header UI fragment for page_navbar(header = ...) — strictly outside nav_panel()
#' @param i18n shiny.i18n Translator.
mod_persona_header_ui <- function(i18n) {
  if (is.null(i18n)) i18n <- list(t = identity)
  shiny::tagList(
    shiny::tags$style(shiny::HTML(ts_persona_css())),
    shiny::tags$style(shiny::HTML(ts_app_mode_css())),
    shiny::tags$script(shiny::HTML(paste(
      "Shiny.addCustomMessageHandler('ts_set_persona', function(msg) {",
      "  if (msg && msg.persona) {",
      "    document.body.setAttribute('data-persona', msg.persona);",
      "  }",
      "  if (msg && typeof msg.adaptive_nav !== 'undefined') {",
      "    document.body.setAttribute('data-persona-adaptive-nav', msg.adaptive_nav ? 'true' : 'false');",
      "  }",
      "});",
      "Shiny.addCustomMessageHandler('ts_set_app_mode', function(msg) {",
      "  if (!document.body || !msg) return;",
      "  if (typeof msg.enabled !== 'undefined') {",
      "    var modeVal = msg.enabled ? 'on' : 'off';",
      "    document.body.dataset.appMode = modeVal;",
      "    document.body.setAttribute('data-app-mode', modeVal);",
      "  }",
      "  if (msg.theme) {",
      "    document.body.dataset.appTheme = msg.theme;",
      "    document.body.setAttribute('data-app-theme', msg.theme);",
      "  }",
      "});",
      "(function() {",
      "  function ensureDefaults() {",
      "    if (!document.body) return;",
      paste0("    if (!document.body.hasAttribute('data-persona')) document.body.setAttribute('data-persona', '", TS_DEFAULT_PERSONA, "');"),
      "    if (!document.body.hasAttribute('data-persona-adaptive-nav')) document.body.setAttribute('data-persona-adaptive-nav', 'true');",
      "    if (!document.body.hasAttribute('data-app-mode')) {",
      "      document.body.dataset.appMode = 'off';",
      "      document.body.setAttribute('data-app-mode', 'off');",
      "    }",
      "    if (!document.body.hasAttribute('data-app-theme')) {",
      paste0("      document.body.dataset.appTheme = '", TS_DEFAULT_APP_MODE_THEME, "';"),
      paste0("      document.body.setAttribute('data-app-theme', '", TS_DEFAULT_APP_MODE_THEME, "');"),
      "    }",
      "  }",
      "  if (document.readyState !== 'loading') ensureDefaults();",
      "  else document.addEventListener('DOMContentLoaded', ensureDefaults, { once: true });",
      "})();",
      sep = "\n"
    ))),
    shiny::div(
      id = "ts-guided-stepper",
      role = "navigation",
      `aria-label` = "Guided workflow steps",
      shiny::uiOutput("guided_stepper_bar", inline = TRUE)
    ),
    shiny::div(
      id = "ts-reviewer-banner",
      role = "status",
      shiny::icon("lock"),
      shiny::span(i18n$t("Mode Relecteur (Lecture seule) : les actions destructives et recalculs sont verrouill\u00e9s c\u00f4t\u00e9 serveur.")),
      shiny::actionButton(
        "persona_exit_reviewer",
        i18n$t("Passer en Expert"),
        class = "btn btn-xs btn-outline-dark ms-auto"
      )
    ),
    shiny::div(
      id = "ts-app-mode-exit-pill",
      role = "region",
      `aria-label` = "App Mode exit control",
      shiny::span(class = "small fw-semibold", i18n$t("Mode App actif")),
      shiny::actionButton(
        "app_mode_exit_btn",
        i18n$t("Quitter Mode App"),
        class = "btn btn-xs btn-outline-primary rounded-pill"
      )
    )
  )
}

#' Register persona shell server logic (call AFTER register_session_io_server)
register_persona_shell_server <- function(input, output, session, global_data, .tr) {
  # Initial body attribute sync (without invalidating .ui_html_cache)
  init_p <- isolate(ts_normalize_persona(global_data$persona))
  init_adaptive <- isolate(!isFALSE(global_data$persona_adaptive_nav))
  init_app_mode <- isTRUE(isolate(global_data$app_mode))
  init_app_theme <- ts_app_mode_normalize(isolate(global_data$app_mode_theme))
  session$sendCustomMessage("ts_set_persona", list(persona = init_p, adaptive_nav = init_adaptive))
  session$sendCustomMessage("ts_set_app_mode", list(enabled = init_app_mode, theme = init_app_theme))
  session$onFlushed(function() {
    session$sendCustomMessage("ts_set_persona", list(
      persona = isolate(ts_normalize_persona(global_data$persona)),
      adaptive_nav = isolate(!isFALSE(global_data$persona_adaptive_nav))
    ))
    session$sendCustomMessage("ts_set_app_mode", list(
      enabled = isTRUE(isolate(global_data$app_mode)),
      theme = ts_app_mode_normalize(isolate(global_data$app_mode_theme))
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

  observeEvent(input$app_mode_enabled, {
    enabled <- isTRUE(input$app_mode_enabled)
    changed <- !identical(isTRUE(isolate(global_data$app_mode)), enabled)
    global_data$app_mode <- enabled
    theme <- ts_app_mode_normalize(isolate(global_data$app_mode_theme))
    session$sendCustomMessage("ts_set_app_mode", list(enabled = enabled, theme = theme))
    if (changed) {
      msg <- if (enabled) .tr("Mode App (Pr\u00e9sentation) activ\u00e9") else .tr("Mode App d\u00e9sactiv\u00e9")
      showNotification(msg, type = "message", duration = 3)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$app_mode_theme, {
    theme <- ts_app_mode_normalize(input$app_mode_theme)
    global_data$app_mode_theme <- theme
    enabled <- isTRUE(isolate(global_data$app_mode))
    session$sendCustomMessage("ts_set_app_mode", list(enabled = enabled, theme = theme))
  }, ignoreInit = TRUE)

  observeEvent(input$app_mode_exit_btn, {
    global_data$app_mode <- FALSE
    tryCatch(
      bslib::update_switch("app_mode_enabled", value = FALSE, session = session),
      error = function(e) NULL
    )
    theme <- ts_app_mode_normalize(isolate(global_data$app_mode_theme))
    session$sendCustomMessage("ts_set_app_mode", list(enabled = FALSE, theme = theme))
    showNotification(.tr("Mode App d\u00e9sactiv\u00e9"), type = "message", duration = 3)
  }, ignoreInit = TRUE)

  observeEvent(global_data$language, {
    lang <- global_data$language
    theme_choices <- .persona_app_mode_theme_choices(list(
      .tr("Clair \u00e9pur\u00e9"),
      .tr("Publication nette"),
      .tr("Ardoise Bio"),
      .tr("Contraste \u00e9lev\u00e9"),
      .tr("Papier chaud")
    ), lang = lang)
    cur_theme <- ts_app_mode_normalize(isolate(global_data$app_mode_theme))
    tryCatch(
      updateSelectInput(
        session,
        "app_mode_theme",
        label = .persona_tr_plain(.tr("Th\u00e8me App Mode")),
        choices = theme_choices,
        selected = cur_theme
      ),
      error = function(e) NULL
    )
    tryCatch(
      bslib::update_switch(
        "app_mode_enabled",
        label = .persona_tr_plain(.tr("Mode App (Pr\u00e9sentation)")),
        session = session
      ),
      error = function(e) NULL
    )
    tryCatch(
      updateActionButton(
        session,
        "app_mode_exit_btn",
        label = .persona_tr_plain(.tr("Quitter Mode App"))
      ),
      error = function(e) NULL
    )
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

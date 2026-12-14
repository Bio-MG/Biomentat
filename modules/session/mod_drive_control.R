# ==============================================================================
# modules/session/mod_drive_control.R
# Track 2b Slice 5 (Final) — Extracted from app.R server():
#   - Dev-only status badge, DSTV-3 activity line, agent control UI & poller
# ==============================================================================

register_drive_control_server <- function(input, output, session, global_data,
                                          .drive, .tr) {
  # ── DEV-ONLY STATUS BADGE ─────────────────────────────────────────────────
  # A LIGHTWEIGHT, DEDICATED reactive state — deliberately NOT derived from
  # global_data, Seurat objects, matrices, plots, reports or long-running jobs.
  # Deriving it from any of those would (a) invalidate expensive reactives on
  # every protocol beat and (b) couple a dev affordance to the data path. This
  # value is written ONLY on a real protocol transition (see `.drive$events`).
  drive_state <- shiny::reactiveVal(ts_drive_badge_model())

  # DSTV-3 (C2) — the activity line's dedicated reactive state, on the SAME
  # discipline as the badge above: written ONLY when the emitter actually
  # wrote state.json (one event per real hash change, drained below in the
  # poller), never on an idle tick — zero re-render churn (fiche :85/:103).
  drive_activity <- shiny::reactiveVal(NULL)

  # This session is "selected" when ready.json names ITS token. With several
  # tabs open the last one to boot owns the file, so only that tab badges.
  .drive_selected <- function() {
    hb <- ts_drive_read_ready()
    !is.null(hb) && identical(as.character(hb$session_token), .drive$token)
  }

  # Read the badge view. `visible` is FALSE unless the dev protocol is on, the
  # session is live and selected, and it is armed — so in every other case
  # `output$drive_badge` renders NOTHING and the UI is untouched.
  output$drive_badge <- shiny::renderUI({
    st <- drive_state()
    vis <- ts_drive_badge_visible(
      enabled     = identical(Sys.getenv("TRANSCRIPTO_DEV_DRIVE"), "1"),
      interactive = isTRUE(ts_drive_interactive()),
      selected    = .drive_selected(),
      armed       = isTRUE(.drive$armed()),
      state       = st$state
    )
    if (!vis) return(NULL)
    ts_drive_badge_ui(ts_drive_badge_view(st))
  })

  # Chantier 6 (2026-11-08) — écho badge des runs FAITS À LA SOURIS. Les
  # modules publient `global_data$badge_ui_run <- list(module=, action=)` à la
  # fin d'un run réussi ; ce seul observateur le projette sur le badge (état
  # "ui", pas de seq drive). Un événement drive ultérieur réécrit le badge
  # par-dessus — l'écho ne masque jamais la vérité du protocole.
  shiny::observeEvent(global_data$badge_ui_run, {
    r <- global_data$badge_ui_run
    if (!is.list(r) || is.null(r$module)) return()
    m <- ts_drive_badge_model()
    m$state <- "ui"
    m$module <- r$module
    m$action <- r$action %||% ""
    drive_state(m)
  }, ignoreNULL = TRUE)

  # Chantier 6 — bannière last-wins : cette page N'EST PAS la session
  # pilotée. Réactive via drive_control (rafraîchi à chaque battement) — la
  # lecture ready.json de .drive_selected() est non réactive par elle-même.
  output$drive_not_selected_note <- shiny::renderUI({
    ctl <- drive_control()
    if (!isTRUE(ts_drive_interactive())) return(NULL)
    if (is.null(ctl)) return(NULL)
    # la note n'a de sens que si le protocole VIT (une session drive est
    # attachée quelque part — ready.json existe) et que ce n'est pas nous
    if (is.null(ts_drive_read_ready())) return(NULL)
    if (.drive_selected()) return(NULL)
    htmltools::tags$span(
      id = "ts_drive_not_selected",
      style = paste("display:inline-block; font-size:11px; padding:2px 8px;",
                    "border-radius:10px; background:rgba(108,117,125,.15);",
                    "color:#6c757d; vertical-align:middle;"),
      "\U0001f4c4 Cette page n'est pas la session pilot\u00e9e (le drive pilote un autre onglet)."
    )
  })

  # ── AGENT CONTROL PANEL — the human's side of `arm.json` ──────────────────
  # A dedicated, CHEAP reactive state on the same discipline as the badge: the
  # projection is recomputed on every protocol beat (two small reads the tick
  # already performs), but the reactive value is written ONLY when it CHANGED —
  # a `set()` per beat would repaint the sidebar 1.25 times per second and steal
  # focus from whatever the human is typing.
  #
  # Why it exists at all: the drive was ONE-WAY on `arm.json`. Only an external
  # agent wrote it, so a human had no way to tell whether an agent held the
  # session — MEASURED 2026-10-24, where the operator could not see the drive at
  # all and every symptom read as "the app ignores the agent".
  drive_control <- shiny::reactiveVal(NULL)

  .drive_control_now <- function() {
    ts_drive_control_state(
      token       = .drive$token,
      interactive = isTRUE(ts_drive_interactive()),
      ready       = ts_drive_read_ready(),
      arm         = ts_drive_read_json(ts_drive_path("arm.json")),
      # The wildcard is the launcher's privilege: `TRANSCRIPTO_DEV_DRIVE=1` is
      # set for that process only (tools/launch_dev_drive.R), never in .Renviron.
      wildcard_ok = identical(Sys.getenv("TRANSCRIPTO_DEV_DRIVE"), "1")
    )
  }

  .drive_control_refresh <- function(force = FALSE) {
    st <- .drive_control_now()
    if (isTRUE(force) || !identical(st, drive_control())) drive_control(st)
    invisible(st)
  }

  # First paint: the panel must be honest BEFORE the first tick (~800 ms).
  .drive_control_refresh(force = TRUE)

  # FIX 2026-11-08 (feedback opérateur) — checkpoints de session ON PAR DÉFAUT
  # quand l'agent pilote CETTE session. Déclencheur : drive_control() passe à
  # state="armed" (armed_self ou armed_wildcard — l'agent tient le handshake).
  # Le flip passe par bslib::update_switch sur l'input namespacé
  # "session_ckpt-enabled" : le module ASR-3 exécute donc son chemin
  # d'activation ÉPROUVÉ (publisher enregistré, pool booté, scan du magasin),
  # sans duplication de logique. Garde UNIQUETÉ (flag une fois par session) :
  # un flip manuel OFF de l'opérateur pendant une session agent n'est JAMAIS
  # écrasé (les battements suivants re-déclenchent l'observer — heartbeat_n
  # change — mais le flag bloque) ; l'observateur n'active que vers ON, ne
  # désactive jamais. Rétention : le défaut moteur vaut déjà 3 checkpoints
  # par dataset (TS_SESSION_CHECKPOINT_RETENTION_N, session_checkpoint.R:68)
  # et la purge au-delà de N conserve les plus récents — « garder les 3
  # derniers, jamais plus » est donc le comportement existant, sans réglage
  # supplémentaire. OFF sans drive : inchangé (contrat ASR §4 opt-in humain).
  .drive_ckpt_auton <- shiny::reactiveVal(FALSE)
  shiny::observeEvent(drive_control(), {
    st <- drive_control()
    if (!is.list(st) || !identical(st$state, "armed")) return(invisible(NULL))
    if (isTRUE(.drive_ckpt_auton())) return(invisible(NULL))
    .drive_ckpt_auton(TRUE)
    if (isTRUE(input[["session_ckpt-enabled"]])) return(invisible(NULL))
    bslib::update_switch(id = "session_ckpt-enabled", value = TRUE,
                         session = session)
  })

  output$drive_control_ui <- shiny::renderUI({
    global_data$language                      # re-render on language switch
    st <- drive_control()
    if (is.null(st)) return(NULL)
    label <- switch(
      st$state,
      unavailable  = .tr("Contr\u00f4le agent indisponible (session non interactive)"),
      no_handshake = switch(
        st$reason,
        other_session     = .tr("Un autre onglet d\u00e9tient le handshake agent"),
        handshake_invalid = .tr("Handshake agent invalide"),
        .tr("Aucun handshake agent publi\u00e9 pour cette session")
      ),
      idle = switch(
        st$reason,
        arm_invalid = .tr("Aucun agent \u2014 arm.json illisible, vous gardez le contr\u00f4le"),
        .tr("Aucun agent \u2014 vous gardez le contr\u00f4le")
      ),
      armed = switch(
        st$reason,
        armed_wildcard = .tr("AGENT EN CONTR\u00d4LE (wildcard dev)"),
        .tr("AGENT EN CONTR\u00d4LE \u2014 cette session est pilot\u00e9e")
      ),
      armed_other = switch(
        st$reason,
        wildcard_refused = .tr("Armement wildcard refus\u00e9 (lanceur dev requis)"),
        .tr("Une autre session est arm\u00e9e")
      ),
      ""
    )
    # ONE button, and its label states the direction. The three flags are
    # mutually exclusive by construction (idle arms, armed disarms, armed_other
    # may be taken over), so there is no ambiguous case to handle — and when
    # none holds (no handshake) no button is offered, because there is nothing
    # this tab may honestly do.
    btn <- if (isTRUE(st$can_arm)) {
      shiny::actionButton("drive_control_toggle",
                          .tr("Donner le contr\u00f4le \u00e0 un agent"),
                          class = "btn-xs btn-outline-warning w-100 mt-2")
    } else if (isTRUE(st$can_disarm)) {
      shiny::actionButton("drive_control_toggle",
                          .tr("Reprendre le contr\u00f4le"),
                          class = "btn-xs btn-outline-success w-100 mt-2")
    } else if (isTRUE(st$can_takeover)) {
      # A leftover arm.json from a session that no longer exists must not lock
      # the operator out of their own app (MEASURED live, :6515). The takeover
      # is an explicit click, and it only ever writes OUR token.
      shiny::actionButton("drive_control_toggle",
                          .tr("Reprendre le contr\u00f4le pour cette session"),
                          class = "btn-xs btn-outline-warning w-100 mt-2")
    } else NULL
    ts_drive_control_ui(
      st, label = label, button = btn,
      # The human has to be able to NAME this session when an agent is attached
      # (`transcripto_drive_status` publishes the same derived id), otherwise
      # "drive my session" is ambiguous as soon as a second tab exists.
      # MEASURED 2026-10-26: the fixed label "ID de session :" made a conflict
      # state read as if the DISPLAYED id were the other session's, when it is
      # always THIS connection's own derived id — the label now says which.
      session_id    = .drive$session_id,
      session_label = switch(
        st$state,
        armed        = .tr("ID de session (donnez-le \u00e0 l'agent) :"),
        armed_other  = .tr("Votre connexion (non arm\u00e9e) :"),
        no_handshake = .tr("Votre connexion (sans handshake) :"),
        .tr("ID de session :")
      ),
      hint = .tr("Un agent externe (MCP) peut piloter cette session pour des tests ou du d\u00e9bogage. L'app applique arm.json au tick suivant (~800 ms).")
    )
  })

  # DSTV-3 (C2/C3) — the agent-activity line: « Agent : module X — action A —
  # il y a Ns ». The reactive state (`drive_activity`) is written ONLY on a
  # real state.json write (hash change, drained in the poller above) — the
  # renderUI NEVER re-runs on an idle tick. The display gates live HERE, not
  # in the drain: interactive (the protocol gate), the headless discriminant
  # (fiche :87 « une session headless n'affiche rien de nouveau ») and armed
  # (the line says « Agent : » — an unarmed session is the human navigating).
  # The event carries armed, so the DISARM write is what removes the line
  # without a second subscription. Absent view => NO element at all (the
  # `sprintf("… : %s", "")` trap, same rule as the session line above).
  output$drive_activity_line <- shiny::renderUI({
    global_data$language                      # re-render on language switch
    view <- drive_activity()
    if (is.null(view)) return(NULL)
    if (!isTRUE(ts_drive_activity_visible(
          interactive = isTRUE(ts_drive_interactive()),
          viewer      = view$viewer,
          armed       = isTRUE(view$armed)))) return(NULL)
    age <- sprintf("%.0f", max(0, suppressWarnings(as.numeric(view$age_s)[1])))
    # ASR-5 (contrat SESSION_CHECKPOINT_RESTORE_CONTRACT.md §8 row ASR-5) :
    # la santé checkpoint de la ligne sessions[] est rendue en ligne
    # secondaire — le champ est déjà rédigé/borné par la vue
    # (ts_drive_activity_view) ; absent -> AUCUN élément (le piège
    # sprintf("… : %s", ""), même règle que la ligne d'activité au-dessus).
    ck_txt <- suppressWarnings(as.character(view$checkpoint)[1])
    ck_bit <- if (is.null(ck_txt) || is.na(ck_txt) || !nzchar(ck_txt)) NULL else
      shiny::div(
        style = "font-size:0.68rem; margin-top:1px; line-height:1.25;",
        sprintf(.tr("Checkpoint : %s"), ck_txt)
      )
    shiny::div(
      id = "ts_drive_activity_line",
      style = "margin-top:4px; font-size:0.72rem; line-height:1.3;",
      sprintf(.tr("Agent : module %s \u2014 action %s \u2014 il y a %s s"),
              view$module, view$action, age),
      ck_bit
    )
  })

  # Arm / disarm. The STATE decides the direction, never the click count: the
  # button label and the write must not be able to disagree.
  observeEvent(input$drive_control_toggle, {
    st <- drive_control()
    if (is.null(st)) return()
    target <- isTRUE(st$can_arm) || isTRUE(st$can_takeover)  # else take it back
    res <- ts_drive_write_arm(.drive$token, target)
    if (!isTRUE(res$wrote)) {
      showNotification(paste0(.tr("\u00c9chec du contr\u00f4le agent : "), res$reason),
                       type = "error", duration = 8)
      return(invisible(NULL))
    }
    .drive_control_refresh(force = TRUE)
    showNotification(
      if (target) .tr("Contr\u00f4le donn\u00e9 \u00e0 l'agent \u2014 il peut piloter cette session.")
      else .tr("Contr\u00f4le repris \u2014 l'agent ne peut plus piloter cette session."),
      type = "message", duration = 5
    )
    invisible(NULL)
  }, ignoreInit = TRUE)

  # The ONE reactive beat of the protocol. `invalidateLater()` is the only
  # polling style used (spec §6) — not `reactiveFileReader`, to avoid a second
  # mechanism. `R/` carries the decision; this observer only beats the heart.
  #
  # No `isolate()` is needed on `global_data`: the tick runs INSIDE this
  # observer, so reads of the reactiveValues are legitimately reactive. An
  # `isolate()` wrapper would ALSO be possible; what is forbidden is reading a
  # reactive value outside any reactive consumer.
  observe({
    # The single gate keeping production inert (spec §1).
    if (!isTRUE(ts_drive_interactive())) return()
    invalidateLater(.drive$poll_ms, session)

    tick <- .drive$on_tick(
      global_data,
      # `effects()` is how the poller reaches module-owned counters without any
      # reactive machinery living in R/. Two modes: bump one button, or list a
      # module's announced tokens.
      effects = function(input_id, mode = "bump", module = NULL, request = NULL) {
        # G3: `import_file` does NOT touch a counter. It calls the module's
        # published IMPORTER with an already-validated request. Returning NULL
        # means "no importer published", which the watcher reports as a missing
        # SEAM — never as a rejected file. Handled BEFORE the registry guard
        # below, because `ts_drive_importer_of()` does its own lookup and a
        # missing registry is one of the cases it already answers.
        if (identical(mode, "import")) {
          imp <- ts_drive_importer_of(global_data, module)
          if (is.null(imp)) return(NULL)
          return(imp(request))
        }
        # S2: `export_result` reaches a module's published EXPORTER, exactly as
        # `import_file` reaches its importer, and for the same reason it is handled
        # HERE and before the registry guard: the exporter is a function the poller
        # calls, not a counter it increments.
        #
        # MEASURED, and the omission was invisible offline. This branch was missing
        # at first, so an unknown `mode` fell THROUGH to the registry path below,
        # which returned atomic `FALSE` (an empty `ids` loop), and the watcher's
        # `!isTRUE(out$ok)` then raised "$ operator is invalid for atomic vectors".
        # The error escaped the ONE reactive beat, so the poller observer DIED: the
        # handshake stopped being rewritten and the session was reported lost. The
        # unit tests could not see it because they supply their own `effects` stub,
        # so only a live session found it — which is the whole argument for running
        # the real app.
        #
        # `exp()` takes NO ARGUMENTS, and that is deliberate. The module publishes a
        # closure over ITS OWN `shared_rv`, so the route is bound to the state that
        # produced the result and cannot be pointed at another module's store. It
        # also means this seam needs no `shared_rv`, which does not exist at app
        # scope (see the note at :699) — passing one here was the second, quieter
        # version of the same mistake.
        if (identical(mode, "export")) {
          exp <- ts_drive_export_of(global_data, module)
          if (is.null(exp)) return(NULL)
          return(exp())
        }
        reg <- global_data$drive_registry
        if (!is.environment(reg)) {
          # Should be unreachable: the registry is created a few lines above.
          # If it ever isn't, the protocol must SAY so rather than report a
          # silently unbound button (which would read as "G2 not implemented").
          message("[drive] drive_registry is missing — button binds unavailable")
          if (identical(mode, "tokens")) return(list())
          return(FALSE)
        }
        ids <- if (identical(mode, "tokens")) {
          if (is.null(module)) ls(reg) else ls(reg)[vapply(ls(reg), function(i) {
            identical(ts_drive_module_of(i), module)
          }, logical(1))]
        } else if (is.null(input_id)) {
          character(0)
        } else {
          input_id
        }
        if (identical(mode, "tokens")) {
          return(stats::setNames(lapply(ids, function(i) reg[[i]]), ids))
        }
        ok <- FALSE
        for (i in ids) ok <- isTRUE(ts_drive_bump_token(reg[[i]])) || ok
        ok
      }
    )

    # Navigation is an EFFECT (bslib + session), so it is performed here, from
    # the one-shot plan the tick stored. A plan is read ONCE: an idle tick
    # afterwards must not replay a tab jump the human has since undone.
    plan <- .drive$pending_nav()
    if (!is.null(plan)) ts_drive_perform_nav(session, plan)

    # Badge: apply ONLY the transitions the tick actually produced. An idle
    # tick returns an empty list, so the badge is untouched — no reactive
    # invalidation, no repaint, nothing. This keeps the badge OBSERVATIONAL:
    # it never triggers a pipeline, never touches `input`, never clears data.
    evs <- .drive$pending_events()
    if (length(evs) > 0L) {
      st <- drive_state()
      for (e in evs) {
        st <- ts_drive_badge_advance(
          st, e$event, status = e$status, ack_seq = e$ack_seq,
          module = e$module, action = e$action,
          elapsed_s = e$elapsed_s, error = e$error
        )
      }
      drive_state(st)
    }

    # Activity line (DSTV-3, C2): drain the ONE-SHOT events the emitter queued
    # on each real state.json write — the hash-change subscription the fiche
    # asks for (:85). No write -> empty list -> the reactive state is untouched
    # -> zero churn. The LAST event is the current truth; the DISPLAY gates
    # (interactive / headless / armed) live in the renderUI below, so an
    # unarmed write is what makes the line disappear when the agent lets go.
    acts <- ts_drive_pending_activity_events()
    if (length(acts) > 0L) {
      drive_activity(ts_drive_activity_view(acts[[length(acts)]]))
    }

    # Agent control: recompute the projection on every beat, but publish it to
    # the sidebar only when it changed (see `.drive_control_refresh`). This is
    # also what makes an arm/disarm written by an EXTERNAL agent visible here
    # within one tick, without polling anything new.
    .drive_control_refresh()
  })
}

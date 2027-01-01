# ==============================================================================
# test-p11-persona-shell.R — Tests for P1.1 (Pilier #5) Shell 3-Personas
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/persona_shell.R")
source_project_file("modules/session/mod_persona_shell.R")

test_that("ts_normalize_persona handles valid, mixed-case, and invalid inputs", {
  expect_identical(ts_normalize_persona("guided"), "guided")
  expect_identical(ts_normalize_persona(" EXPERT "), "expert")
  expect_identical(ts_normalize_persona("Reviewer"), "reviewer")
  expect_identical(ts_normalize_persona(NULL), "expert")
  expect_identical(ts_normalize_persona(""), "expert")
  expect_identical(ts_normalize_persona("unknown_mode"), "expert")
  expect_identical(ts_normalize_persona(NA_character_), "expert")
})

test_that("is_reviewer_readonly returns TRUE only for reviewer persona", {
  expect_false(is_reviewer_readonly(NULL))
  expect_false(is_reviewer_readonly(list(persona = "expert")))
  expect_false(is_reviewer_readonly(list(persona = "guided")))
  expect_true(is_reviewer_readonly(list(persona = "reviewer")))
  expect_true(is_reviewer_readonly(list(persona = "Reviewer")))
})

test_that("ts_guided_steps returns 5 linear steps with valid metadata", {
  st <- ts_guided_steps()
  expect_s3_class(st, "data.frame")
  expect_equal(nrow(st), 5L)
  expect_identical(st$id, c("import", "qc", "compare", "interpret", "export"))
  expect_true(all(nzchar(st$label_fr)))
  expect_true(all(nzchar(st$label_en)))
  expect_true(all(st$nav_target %in% c("tab_import_bulk", "tab_bulk")))
})

test_that("ts_guided_step_status tracks progression NULL-safely", {
  s0 <- ts_guided_step_status(NULL)
  expect_equal(length(s0), 5L)
  expect_identical(s0, c("active", "pending", "pending", "pending", "pending"))

  gd <- list(
    bulk_obj = list(counts = matrix(1, 2, 2)),
    bulk_shared_rv = list(
      vst_mat = matrix(1, 2, 2),
      contrasts = list(A_vs_B = data.frame(gene = "g1")),
      pathway_results = data.frame(term = "t1")
    )
  )
  s1 <- ts_guided_step_status(gd)
  expect_identical(s1, rep("done", 5L))
})

test_that("ts_persona_css targets all 3 personas declaratively", {
  css <- ts_persona_css()
  expect_match(css, 'data-persona="guided"', fixed = TRUE)
  expect_match(css, 'data-persona="expert"', fixed = TRUE)
  expect_match(css, 'data-persona="reviewer"', fixed = TRUE)
  expect_match(css, "#ts-guided-stepper", fixed = TRUE)
  expect_match(css, "#ts-reviewer-banner", fixed = TRUE)
})

test_that("ts_guard_reviewer_readonly blocks in reviewer mode and allows otherwise", {
  expect_false(ts_guard_reviewer_readonly(list(persona = "expert")))
  expect_false(ts_guard_reviewer_readonly(list(persona = "guided")))
  expect_true(ts_guard_reviewer_readonly(list(persona = "reviewer")))
})

test_that("app.R preserves .ui_html_cache, BULK-9 header placement, and mod_session_io order", {
  app_txt <- paste(readLines(file.path(ts_project_root(), "app.R"), warn = FALSE), collapse = "\n")
  expect_match(app_txt, "\\.ui_html_cache")
  expect_match(app_txt, "mod_persona_header_ui\\(i18n\\)")
  expect_match(app_txt, "mod_persona_switcher_ui\\(i18n\\)")
  pos_sc <- regexpr("mod_sc_server\\(", app_txt)[[1L]]
  pos_io <- regexpr("register_session_io_server\\(", app_txt)[[1L]]
  pos_ps <- regexpr("register_persona_shell_server\\(", app_txt)[[1L]]
  expect_true(pos_sc > 0L && pos_io > pos_sc && pos_ps > pos_io)
})

# --- A-AI-09 (LatchBio Plots) App Mode + Theme Presets -----------------------

test_that("TS_APP_MODE_THEMES and ts_app_mode_themes define 5 complete presets", {
  expect_identical(
    TS_APP_MODE_THEMES,
    c("clean_light", "publication_crisp", "bio_slate", "high_contrast", "warm_paper")
  )
  th <- ts_app_mode_themes()
  expect_s3_class(th, "data.frame")
  expect_identical(
    names(th),
    c("id", "label_fr", "label_en", "bg", "card_bg", "text_color", "accent", "border", "font_stack")
  )
  expect_identical(th$id, TS_APP_MODE_THEMES)
  expect_equal(nrow(th), 5L)
  for (col in c("label_fr", "label_en", "font_stack")) {
    expect_true(all(nzchar(th[[col]])), info = col)
  }
  for (col in c("bg", "card_bg", "text_color", "accent", "border")) {
    expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", th[[col]])), info = col)
  }
})

test_that("ts_app_mode_normalize handles valid, case-insensitive, NULL, and invalid inputs", {
  expect_identical(ts_app_mode_normalize("clean_light"), "clean_light")
  expect_identical(ts_app_mode_normalize(" BIO_SLATE "), "bio_slate")
  expect_identical(ts_app_mode_normalize("Publication_Crisp"), "publication_crisp")
  expect_identical(ts_app_mode_normalize("high_contrast"), "high_contrast")
  expect_identical(ts_app_mode_normalize("warm_paper"), "warm_paper")
  expect_identical(ts_app_mode_normalize(NULL), "clean_light")
  expect_identical(ts_app_mode_normalize(""), "clean_light")
  expect_identical(ts_app_mode_normalize("unknown_theme"), "clean_light")
  expect_identical(ts_app_mode_normalize(NA_character_), "clean_light")
  expect_identical(ts_app_mode_normalize(123), "clean_light")
})

test_that("ts_app_mode_css hides dev chrome on mode=on, keeps exit reachable, and scopes off", {
  css <- ts_app_mode_css()
  expect_type(css, "character")
  expect_length(css, 1L)

  # Hidden selectors when data-app-mode="on"
  for (sel in c(
    "#drive_badge",
    "#drive_not_selected_note",
    "#ts-utility-dock",
    ".ts-dev-chrome",
    "#conc_repro_code_pre",
    "#conc_r_history_pre",
    ".ts-dev-only"
  )) {
    expect_match(css, sel, fixed = TRUE)
  }

  # G4: Exit pill hidden when off, shown when on; switch stays reachable
  expect_match(css, "#ts-app-mode-exit-pill { display: none !important; }", fixed = TRUE)
  expect_match(css, 'body[data-app-mode="off"] #ts-app-mode-exit-pill { display: none !important; }', fixed = TRUE)
  expect_match(css, 'body[data-app-mode="on"] #ts-app-mode-exit-pill {', fixed = TRUE)
  expect_match(css, "display: inline-flex !important;", fixed = TRUE)
  expect_match(css, 'body[data-app-mode="on"] #app_mode_enabled {', fixed = TRUE)

  # All 5 themes have declarative CSS variable blocks
  for (tid in TS_APP_MODE_THEMES) {
    expect_match(css, sprintf('body[data-app-mode="on"][data-app-theme="%s"]', tid), fixed = TRUE)
  }
  expect_match(css, "--ts-app-bg:", fixed = TRUE)
  expect_match(css, "--ts-app-card-bg:", fixed = TRUE)
  expect_match(css, "--ts-app-text:", fixed = TRUE)
  expect_match(css, "--ts-app-accent:", fixed = TRUE)
  expect_match(css, "--ts-app-border:", fixed = TRUE)
  expect_match(css, "--ts-app-font:", fixed = TRUE)
})

test_that("mod_persona_switcher_ui and mod_persona_header_ui render cleanly without global .tr_plain", {
  skip_if_not_installed("xml2")
  expect_false(exists(".tr_plain", envir = globalenv(), inherits = FALSE))

  mock_i18n_html <- list(
    t = function(k) {
      shiny::tags$span(class = "i18n", `data-key` = k, k)
    }
  )

  sw_html <- paste(as.character(mod_persona_switcher_ui(mock_i18n_html)), collapse = "\n")
  expect_match(sw_html, 'id="app_mode_enabled"', fixed = TRUE)
  expect_match(sw_html, 'id="app_mode_theme"', fixed = TRUE)

  sw_doc <- xml2::read_html(sw_html)
  opts <- xml2::xml_find_all(sw_doc, '//select[@id="app_mode_theme"]/option')
  expect_length(opts, 5L)
  expect_identical(xml2::xml_attr(opts, "value"), TS_APP_MODE_THEMES)
  opt_texts <- xml2::xml_text(opts)
  expect_false(any(grepl("<span|</span", opt_texts)))
  expect_identical(opt_texts, ts_app_mode_themes()$label_fr)

  hdr_html <- paste(as.character(mod_persona_header_ui(mock_i18n_html)), collapse = "\n")
  expect_match(hdr_html, 'id="ts-app-mode-exit-pill"', fixed = TRUE)
  expect_match(hdr_html, 'id="app_mode_exit_btn"', fixed = TRUE)
  expect_match(hdr_html, "ts_set_app_mode", fixed = TRUE)
  expect_match(hdr_html, "dataset.appMode", fixed = TRUE)
  expect_match(hdr_html, "dataset.appTheme", fixed = TRUE)
})

test_that("register_persona_shell_server handles app_mode_enabled, app_mode_theme, app_mode_exit_btn, and language switch", {
  gd <- shiny::reactiveValues(
    persona = "expert",
    persona_adaptive_nav = TRUE,
    app_mode = FALSE,
    app_mode_theme = "clean_light",
    language = "fr",
    bulk_obj = NULL,
    sc_obj = NULL,
    spatial_obj = NULL
  )
  sent_msgs <- list()
  srv <- function(input, output, session) {
    orig_send <- session$sendCustomMessage
    session$sendCustomMessage <- function(type, message) {
      sent_msgs[[length(sent_msgs) + 1L]] <<- list(type = type, message = message)
      orig_send(type, message)
    }
    register_persona_shell_server(input, output, session, gd, .tr = identity)
  }

  shiny::testServer(srv, {
    # Initial sync emitted ts_set_app_mode off/clean_light
    app_msgs0 <- Filter(function(m) identical(m$type, "ts_set_app_mode"), sent_msgs)
    expect_true(length(app_msgs0) >= 1L)
    expect_false(isTRUE(app_msgs0[[1L]]$message$enabled))
    expect_identical(app_msgs0[[1L]]$message$theme, "clean_light")

    # Prime inputs (observers use ignoreInit = TRUE)
    session$setInputs(
      app_mode_enabled = FALSE,
      app_mode_theme = "clean_light",
      app_mode_exit_btn = 0L
    )

    # Turn App Mode ON and pick bio_slate theme
    session$setInputs(app_mode_enabled = TRUE)
    expect_true(isTRUE(gd$app_mode))
    session$setInputs(app_mode_theme = "bio_slate")
    expect_identical(gd$app_mode_theme, "bio_slate")

    last_app <- tail(Filter(function(m) identical(m$type, "ts_set_app_mode"), sent_msgs), 1L)[[1L]]
    expect_true(isTRUE(last_app$message$enabled))
    expect_identical(last_app$message$theme, "bio_slate")

    # Invalid theme falls back cleanly to clean_light
    session$setInputs(app_mode_theme = "not_a_theme")
    expect_identical(gd$app_mode_theme, "clean_light")

    # Valid theme warm_paper
    session$setInputs(app_mode_theme = "warm_paper")
    expect_identical(gd$app_mode_theme, "warm_paper")

    # One-click exit pill button turns App Mode OFF while preserving chosen theme
    session$setInputs(app_mode_exit_btn = 1L)
    expect_false(isTRUE(gd$app_mode))
    last_exit <- tail(Filter(function(m) identical(m$type, "ts_set_app_mode"), sent_msgs), 1L)[[1L]]
    expect_false(isTRUE(last_exit$message$enabled))
    expect_identical(last_exit$message$theme, "warm_paper")

    # Language switch updates without error
    gd$language <- "en"
    session$flushReact()
    expect_identical(gd$app_mode_theme, "warm_paper")
  })
})

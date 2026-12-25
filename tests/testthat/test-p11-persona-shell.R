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

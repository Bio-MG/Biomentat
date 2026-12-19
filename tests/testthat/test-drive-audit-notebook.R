# =============================================================================
# test-drive-audit-notebook.R — BK-12 : lecture JSONL & export Quarto/Rmd
# =============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/drive_watcher.R")

test_that("BK-12 : ts_drive_read_audit gere fichier manquant et fichier vide", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_nb_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  expected_cols <- c("timestamp", "seq", "tool", "status", "summary", "raw_json")

  missing_path <- file.path(tmp, "does_not_exist.jsonl")
  df_missing <- ts_drive_read_audit(missing_path)
  expect_s3_class(df_missing, "data.frame")
  expect_identical(names(df_missing), expected_cols)
  expect_identical(nrow(df_missing), 0L)

  empty_path <- file.path(tmp, "empty.jsonl")
  file.create(empty_path)
  df_empty <- ts_drive_read_audit(empty_path)
  expect_s3_class(df_empty, "data.frame")
  expect_identical(names(df_empty), expected_cols)
  expect_identical(nrow(df_empty), 0L)

  ws_path <- file.path(tmp, "whitespace.jsonl")
  writeLines(c("", "   ", "\t"), ws_path)
  df_ws <- ts_drive_read_audit(ws_path)
  expect_identical(nrow(df_ws), 0L)
})

test_that("BK-12 : ts_drive_read_audit parse JSONL valide et tolere les lignes malformees", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_nb_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  p <- file.path(tmp, "agent_audit.jsonl")
  lines <- c(
    '{"timestamp":"2026-11-21T10:00:00Z","seq":1,"tool":"run_de","status":"done","summary":"DE ok | 12 genes"}',
    "{not valid json",
    '{"timestamp":"2026-11-21T10:01:00Z","seq":2,"action":"load_data","status":"done","module":"import","elapsed_s":0.5}',
    '{"timestamp":"2026-11-21T10:02:00Z","seq":3,"command":"export_tsv","status":"error","error":"disk full"}'
  )
  writeLines(lines, p, useBytes = TRUE)

  expect_warning(
    df <- ts_drive_read_audit(p),
    "Skipping malformed audit JSONL line 2"
  )
  expect_identical(nrow(df), 3L)
  expect_identical(df$seq, c(1L, 2L, 3L))
  expect_identical(df$tool, c("run_de", "load_data", "export_tsv"))
  expect_identical(df$status, c("done", "done", "error"))
  expect_identical(df$summary[1], "DE ok | 12 genes")
  expect_match(df$summary[2], "module=import")
  expect_match(df$summary[3], "error=disk full")
  expect_identical(df$raw_json[1], lines[1])
})

test_that("BK-12 : ts_drive_read_audit respecte limit et rejette limit invalide", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_nb_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  p <- file.path(tmp, "agent_audit.jsonl")
  for (i in 1:5) {
    ts_drive_append_audit(
      list(seq = i, tool = paste0("tool_", i), status = "done",
           timestamp = sprintf("2026-11-21T10:0%d:00Z", i)),
      audit_path = p
    )
  }

  df2 <- ts_drive_read_audit(p, limit = 2)
  expect_identical(nrow(df2), 2L)
  expect_identical(df2$seq, c(4L, 5L))
  expect_identical(df2$tool, c("tool_4", "tool_5"))

  expect_error(ts_drive_read_audit(p, limit = 0), "positive integer")
  expect_error(ts_drive_read_audit(p, limit = -1), "positive integer")
})

test_that("BK-12 : ts_drive_export_audit_qmd genere .qmd et .Rmd en memoire et sur disque", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_nb_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  p <- file.path(tmp, "agent_audit.jsonl")
  ts_drive_append_audit(
    list(seq = 1L, tool = "qc_pca", status = "done",
         summary = "pipe|escaped", timestamp = "2026-11-21T09:00:00Z"),
    audit_path = p
  )
  ts_drive_append_audit(
    list(seq = 2L, action = "de_limma", status = "done",
         summary = "ok", timestamp = "2026-11-21T09:05:00Z"),
    audit_path = p
  )

  res_qmd <- ts_drive_export_audit_qmd(p, out_path = NULL, format = "qmd")
  expect_null(res_qmd$path)
  expect_identical(res_qmd$format, "qmd")
  expect_identical(res_qmd$n_events, 2L)
  qmd_txt <- paste(res_qmd$content, collapse = "\n")
  expect_match(qmd_txt, "format: html", fixed = TRUE)
  expect_match(qmd_txt, "Total events**: 2", fixed = TRUE)
  expect_match(qmd_txt, "2026-11-21T09:00:00Z .. 2026-11-21T09:05:00Z", fixed = TRUE)
  expect_match(qmd_txt, "pipe\\|escaped", fixed = TRUE)
  # ⚠️ Garde test-search-path-poisoning.R : le motif interdit ne doit jamais
  # exister en littéral dans ce fichier — construit par paste0 (même convention
  # que le garde lui-même).
  expect_match(qmd_txt, paste0("library(json", "lite)"), fixed = TRUE)

  rmd_out <- file.path(tmp, "nested", "audit_report.Rmd")
  res_rmd <- ts_drive_export_audit_qmd(
    p,
    out_path = rmd_out,
    title = "Custom Audit",
    format = "rmd"
  )
  expect_identical(res_rmd$path, rmd_out)
  expect_identical(res_rmd$format, "rmd")
  expect_true(file.exists(rmd_out))
  disk_lines <- readLines(rmd_out, warn = FALSE, encoding = "UTF-8")
  expect_identical(disk_lines, res_rmd$content)
  rmd_txt <- paste(disk_lines, collapse = "\n")
  expect_match(rmd_txt, 'title: "Custom Audit"', fixed = TRUE)
  expect_match(rmd_txt, "output: html_document", fixed = TRUE)

  empty_qmd <- ts_drive_export_audit_qmd(file.path(tmp, "missing.jsonl"), format = "qmd")
  expect_identical(empty_qmd$n_events, 0L)
  expect_match(paste(empty_qmd$content, collapse = "\n"), "_No audit events recorded._", fixed = TRUE)
})

# =============================================================================
# M1 (H-23) — Deterministic Quarto Export, Redaction, Replay & Confinement
# =============================================================================

test_that("H-23 : date: est derivee de maniere deterministe du JSONL et les sorties sont identiques octet par octet", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_det_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  p <- file.path(tmp, "agent_audit.jsonl")
  lines <- c(
    '{"timestamp":"2026-10-01T08:00:00Z","seq":1,"tool":"import_bulk","status":"done","summary":"step 1"}',
    '{"timestamp":"2026-10-05T14:30:00Z","seq":2,"tool":"run_de","status":"done","summary":"step 2"}',
    '{"timestamp":"2026-10-03T09:15:00Z","seq":3,"tool":"run_de","status":"error","summary":"step 3"}'
  )
  writeLines(lines, p, useBytes = TRUE)

  out1 <- file.path(tmp, "out1.qmd")
  out2 <- file.path(tmp, "out2.qmd")
  r1 <- ts_drive_export_audit_qmd(p, out_path = out1, format = "qmd")
  r2 <- ts_drive_export_audit_qmd(p, out_path = out2, format = "qmd")

  expect_identical(r1$content, r2$content)
  txt1 <- paste(r1$content, collapse = "\n")
  expect_match(txt1, 'date: "2026-10-05"', fixed = TRUE)

  raw1 <- readBin(out1, what = "raw", n = file.info(out1)$size)
  raw2 <- readBin(out2, what = "raw", n = file.info(out2)$size)
  expect_identical(raw1, raw2)
  expect_false(any(raw1 == as.raw(0x0d)))

  # Override explicite report_date
  r_custom <- ts_drive_export_audit_qmd(p, out_path = NULL, format = "qmd", report_date = "2026-12-18")
  expect_match(paste(r_custom$content, collapse = "\n"), 'date: "2026-12-18"', fixed = TRUE)

  # Journal vide/absent -> 1970-01-01
  r_empty <- ts_drive_export_audit_qmd(file.path(tmp, "absent.jsonl"), out_path = NULL, format = "qmd")
  expect_match(paste(r_empty$content, collapse = "\n"), 'date: "1970-01-01"', fixed = TRUE)
})

test_that("H-23 : redaction des secrets sans troncature a 80 caracteres", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_redact_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  long_tail <- paste(rep("benign_segment", 8L), collapse = "_") # > 110 chars
  p <- file.path(tmp, "agent_audit.jsonl")
  lines <- c(
    sprintf(
      '{"timestamp":"2026-11-01T12:00:00Z","seq":1,"tool":"drive_arm","status":"done","session_token":"SECRET_SESS_XYZ","approval_token":"SECRET_APP_999","nested":{"api_key":"SECRET_API_KEY_123","password":"SECRET_PASS_456"},"summary":"token=SECRET_INLINE_TOK %s"}',
      long_tail
    ),
    '{"timestamp":"2026-11-01T12:01:00Z","seq":2,"tool":"drive_run","status":"done","authorization":"Bearer SECRET_BEARER_AAA","secret":"SECRET_VAL_BBB","summary":"api_key:SECRET_INLINE_KEY"}'
  )
  writeLines(lines, p, useBytes = TRUE)

  res <- ts_drive_export_audit_qmd(p, out_path = NULL, format = "qmd")
  txt <- paste(res$content, collapse = "\n")

  for (sec in c("SECRET_SESS_XYZ", "SECRET_APP_999", "SECRET_API_KEY_123",
                "SECRET_PASS_456", "SECRET_INLINE_TOK", "SECRET_BEARER_AAA",
                "SECRET_VAL_BBB", "SECRET_INLINE_KEY")) {
    expect_false(grepl(sec, txt, fixed = TRUE), info = paste("Unredacted secret found:", sec))
  }
  expect_match(txt, "[REDACTED]", fixed = TRUE)
  # Pas de troncature a 80 caracteres sur la partie benigne
  expect_match(txt, long_tail, fixed = TRUE)
})

test_that("H-23 : sections Execution Summary et Reproducible Pipeline Replay presentes et ordonnees", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_sections_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  p <- file.path(tmp, "agent_audit.jsonl")
  writeLines(c(
    '{"timestamp":"2026-11-02T10:00:00Z","seq":1,"tool":"z_tool","status":"done","summary":"first"}',
    '{"timestamp":"2026-11-02T10:01:00Z","seq":2,"tool":"a_tool","status":"error","summary":"second"}',
    '{"timestamp":"2026-11-02T10:02:00Z","seq":3,"tool":"a_tool","status":"done","summary":"third"}'
  ), p, useBytes = TRUE)

  res <- ts_drive_export_audit_qmd(p, out_path = NULL, format = "qmd")
  txt <- paste(res$content, collapse = "\n")

  expect_match(txt, "## Overview", fixed = TRUE)
  expect_match(txt, "Unique tools/actions", fixed = TRUE)
  expect_match(txt, "Status breakdown", fixed = TRUE)
  expect_match(txt, "## Execution Summary", fixed = TRUE)
  expect_match(txt, "## Audit Events", fixed = TRUE)
  expect_match(txt, "## Reproducible Pipeline Replay", fixed = TRUE)
  expect_match(txt, paste0("library(json", "lite)"), fixed = TRUE)
  expect_match(txt, "eval=FALSE", fixed = TRUE)
})

test_that("H-23 : confinement des chemins rejette .. , extensions invalides et chemins hors drive/temp", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_conf_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  valid_jsonl <- file.path(tmp, "agent_audit.jsonl")
  writeLines('{"timestamp":"2026-11-02T10:00:00Z","seq":1,"tool":"t1","status":"done"}', valid_jsonl)

  # Segments .. rejetes avant normalisation
  expect_error(
    ts_drive_export_audit_qmd(file.path(tmp, "..", basename(tmp), "agent_audit.jsonl")),
    class = "drive_audit_error"
  )
  expect_error(
    ts_drive_export_audit_qmd(valid_jsonl, out_path = file.path(tmp, "..", "escape.qmd")),
    class = "drive_audit_error"
  )

  # Extensions non autorisees
  expect_error(
    ts_drive_export_audit_qmd(file.path(tmp, "approval.json")),
    class = "drive_audit_error"
  )
  expect_error(
    ts_drive_export_audit_qmd(valid_jsonl, out_path = file.path(tmp, "bad.txt")),
    class = "drive_audit_error"
  )

  # Chemins hors drive_root / tempdir()
  root <- ts_project_root()
  expect_error(
    ts_drive_export_audit_qmd(file.path(root, ".Renviron")),
    class = "drive_audit_error"
  )
  expect_error(
    ts_drive_export_audit_qmd(valid_jsonl, out_path = file.path(root, "app.R")),
    class = "drive_audit_error"
  )
  expect_error(
    ts_drive_export_audit_qmd(valid_jsonl, out_path = file.path(root, "evil_outside.qmd")),
    class = "drive_audit_error"
  )
})

test_that("H-23 regression: JSON null before secret keys and inside arrays still redacts secrets", {
  skip_if_not_installed("jsonlite")
  tmp <- tempfile("audit_null_red_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  p <- file.path(tmp, "agent_audit.jsonl")
  writeLines(
    '{"timestamp":"2026-12-18T10:00:00Z","seq":1,"tool":"drive_arm","status":"done","error":null,"session_token":"SECRET_AFTER_NULL","items":[{"a":null,"api_key":"SECRET_ARR_AFTER_NULL"}]}',
    p,
    useBytes = TRUE
  )

  res <- ts_drive_export_audit_qmd(p, out_path = NULL, format = "qmd")
  txt <- paste(res$content, collapse = "\n")

  expect_false(grepl("SECRET_AFTER_NULL", txt, fixed = TRUE))
  expect_false(grepl("SECRET_ARR_AFTER_NULL", txt, fixed = TRUE))
  expect_match(txt, "[REDACTED]", fixed = TRUE)
})

# =============================================================================
# scripts/mcp_server.R — Biomentat MCP server (stdio, NATIVE JSON-RPC)
# =============================================================================
# M1 — READ-ONLY drive tools. Native handler: NO mcptools, NO btw, NO ellmer.
# Only jsonlite (already in renv.lock) is used, and only for the protocol layer.
#
# Usage (from anywhere — `--no-init-file` is REQUIRED, see "stdout purity"):
#   Rscript --no-init-file scripts/mcp_server.R          # serve (blocks, stdio)
#   Rscript --no-init-file scripts/mcp_server.R --check  # diagnose, then exit
#
# WHY --no-init-file (MEASURED, not stylistic)
#   `.Rprofile` sources `renv/activate.R`, whose synchronized-check prints two
#   lines to STDOUT — i.e. straight into the MCP transport, before the first
#   frame. That happens during R startup, so it CANNOT be suppressed from
#   inside this script. Skipping `.Rprofile` (while keeping `.Renviron`) is the
#   only in-band fix; the launcher then puts the project library on
#   `.libPaths()` itself. Measured: `RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE` also
#   works, but it must be set in the client's environment, not here.
#
# WHAT IT DOES
#   Reads the live drive session's own files (`tools/_drive/ready.json`,
#   `tools/_drive/result.json`) and projects them through a whitelist. It never
#   talks to R, never touches the app, and NEVER WRITES — no `arm.json`, no
#   `scenario.json`, no `unlink()`. The drive protocol is reused, not extended.
#
# FRAMING — MCP-conformant NEWLINE-DELIMITED JSON (transport correction)
#   The MCP stdio transport specifies: "Messages are delimited by newlines, and
#   MUST NOT contain embedded newlines." One JSON-RPC message per line, and
#   nothing else on stdout.
#   This REPLACES the earlier LSP-style `Content-Length: N\r\n\r\n` framing,
#   which the reference client cannot read: @modelcontextprotocol/sdk splits the
#   stream on LF, so the literal header line was handed to JSON.parse and threw.
#   MEASURED: with Content-Length framing the SDK's `initialize` TIMED OUT; with
#   newline-delimited JSON it completes.
#   - Input: read bytes until LF, drop one trailing CR (CRLF clients), parse the
#     line. Blank lines are ignored; a malformed line is answered with -32700 and
#     the loop CONTINUES (recovery, not shutdown).
#   - Output: `cat()` the single-line body plus ONE newline, then `flush()`.
#     `cat()` is deliberate — `writeBin()`/`writeChar()` write NOTHING to stdout
#     on this host. Windows text mode turns that newline into CRLF; a trailing CR
#     is stripped by conformant NDJSON readers (the SDK does so explicitly).
#   - Bodies are single-line (pretty = FALSE); jsonlite escapes CR/LF inside
#     strings, and a `fixed` substitution guarantees no literal newline escapes.
# =============================================================================

# --- 0. Bootstrap: project root, library paths, jsonlite ---------------------

.ts_stderr <- function(...) cat(..., "\n", sep = "", file = stderr())

.cmd_args <- commandArgs(trailingOnly = FALSE)
.file_arg <- .cmd_args[grepl("^--file=", .cmd_args)]
if (length(.file_arg) == 0L) {
  stop("mcp_server: cannot determine the script path (no --file= argument). ",
       "Launch via Rscript, e.g. Rscript --no-init-file scripts/mcp_server.R",
       call. = FALSE)
}
.script_path <- normalizePath(sub("^--file=", "", .file_arg[1L]),
                              winslash = "/", mustWork = FALSE)
.script_dir <- dirname(.script_path)

.ts_find_root <- function(start_dir) {
  dir <- start_dir
  for (i in seq_len(5L)) {
    if (file.exists(file.path(dir, "app.R")) &&
        file.exists(file.path(dir, "renv", "activate.R"))) return(dir)
    parent <- dirname(dir)
    if (identical(parent, dir)) break
    dir <- parent
  }
  NULL
}

.project_root <- .ts_find_root(.script_dir)
if (is.null(.project_root)) {
  stop("mcp_server: project root not found (expected app.R + renv/activate.R above ",
       .script_dir, "). Do not move this script out of scripts/.", call. = FALSE)
}

# Put the project library on the search path WITHOUT activating renv (which is
# what pollutes stdout). Globs cover both `<os>/R-<ver>/<arch>` and `<os>/R-<ver>`.
.ts_renv_libs <- function(root) {
  # 🔴 MESURÉ 2026-12-04 : un glob R-* prenait AUSSI renv/library/.../R-4.4.
  # Sous R 4.6.2, cette librairie périmée était prépendée AVANT R-4.6 dans
  # .libPaths() ; DOSE 4.4 (sans export `geneID`) gagnait la résolution et
  # `library(clusterProfiler)` échouait pour TOUS les fichiers suivants d'une
  # même process (série polluée / shards propres => EQUIVALENT FALSIFIED).
  # Un seul runtime de R par process : filtrer sur la version QUI TOURNE.
  tag <- sprintf("R-%s.%s", getRversion()$major, getRversion()$minor)
  cand <- unique(c(
    Sys.glob(file.path(root, "renv", "library", "*", tag, "*")),
    Sys.glob(file.path(root, "renv", "library", "*", tag))
  ))
  cand[dir.exists(cand)]
}
.renv_libs <- .ts_renv_libs(.project_root)
if (length(.renv_libs)) .libPaths(c(.renv_libs, .libPaths()))

.ts_have_jsonlite <- requireNamespace("jsonlite", quietly = TRUE)

# --- 1. `--check`: diagnose, then exit (diagnostics go to STDERR) ------------
# Deliberately NOT gated behind a hard require: a check that dies when a
# dependency is missing cannot diagnose the missing dependency.

.args <- commandArgs(trailingOnly = TRUE)
if ("--check" %in% .args) {
  .ts_stderr("mcp_server check:")
  .ts_stderr("  project_root : ", .project_root)
  .ts_stderr("  renv_libs    : ", if (length(.renv_libs)) paste(.renv_libs, collapse = ", ") else "(none)")
  .ts_stderr("  jsonlite     : ", if (.ts_have_jsonlite) as.character(utils::packageVersion("jsonlite")) else "MISSING")
  .ts_stderr("  otel         : ", if (requireNamespace("otel", quietly = TRUE)) as.character(utils::packageVersion("otel")) else "MISSING")
  .ts_stderr("  duckdb       : ", if (requireNamespace("duckdb", quietly = TRUE)) as.character(utils::packageVersion("duckdb")) else "MISSING")
  .ts_stderr("  transport    : stdio (no network port)")
  .ts_stderr("  tools        : transcripto_drive_status, transcripto_drive_read_result (read-only)")
  .ts_stderr("                 transcripto_drive_state (M2: passive, read-only)")
  .ts_stderr("                 transcripto_drive_datasets (P2 PoC datasets: passive, read-only, session-free)")
  .ts_stderr("                 transcripto_drive_snapshot (M3a: passive, read-only)")
  .ts_stderr("                 transcripto_drive_import (S3/§H.6: controlled import, scenario.json only; import_file + import_path)")
  .ts_stderr("                 transcripto_drive_set_inputs (M3b: controlled write, scenario.json only)")
  .ts_stderr("                 transcripto_drive_run (M3c: controlled run, run_pipeline only)")
  .ts_stderr("                 transcripto_drive_wait (M4: bounded observation; <=1 snapshot, post-terminal)")
  .ts_stderr("                 transcripto_drive_set_armed (M2: arm/disarm; writes arm.json only)")
  .ts_stderr("                 transcripto_drive_export (S2/S2b: the artefact of ONE declared route)")
  .ts_stderr("                 transcripto_drive_read (R1: bounded read of the CURRENT export verdict)")
  .ts_stderr("                 transcripto_drive_abort_inflight (W6.3: deadlock recovery, clears scenario.json)")
  .ts_stderr("                 transcripto_capabilities, transcripto_query_s3_store (F-11 typed, read-only)")
  .ts_stderr("                 transcripto_sc_summary, transcripto_cross_omics_summary (Wave 4 read-only)")
  .ts_stderr("  dependencies : mcptools/btw/ellmer NOT required")
  # The tool-schema and reader checks need the drive files SOURCED, so they run
  # in a SECOND phase further down (section 1b). Everything above is
  # bootstrap-only and can be answered before anything is sourced.
}

if (!.ts_have_jsonlite) {
  stop("mcp_server: 'jsonlite' is not available on .libPaths(). From the project ",
       "root run: renv::restore()", call. = FALSE)
}

# --- 2. Reuse the EXISTING drive readers (sourced, never duplicated) ---------
# Capture any stray stdout from `source()` so the transport stream stays pure.
.ts_source_quiet <- function(path) {
  capture.output(source(path, local = FALSE), type = "output")
  invisible(TRUE)
}
.ts_allowlist_path <- if (file.exists(file.path(.project_root, "R", "core", "drive_allowlist.R"))) {
  file.path(.project_root, "R", "core", "drive_allowlist.R")
} else {
  file.path(.project_root, "tools", "pkg_skeleton", "R", "drive_allowlist.R")
}
.ts_source_quiet(.ts_allowlist_path)
.ts_drive_watcher_path <- if (file.exists(file.path(.project_root, "R", "core", "drive_watcher.R"))) {
  file.path(.project_root, "R", "core", "drive_watcher.R")
} else {
  file.path(.project_root, "tools", "pkg_skeleton", "R", "drive_watcher.R")
}
.ts_source_quiet(.ts_drive_watcher_path)
# PoC « répertoire de datasets » (fiche PROPOSAL_DATASET_DIRECTORY_POC_2026-11-02.md
# §3.4, jalon P2) : le moteur du scan + ses dépendances runtime (le lecteur de
# manifeste v1 biomentat_handoff, câblé dans app.R au jalon P1 ; la résolution
# racine .sc_project_root du checkpoint). Ces fichiers n'ont JAMAIS vécu sous
# R/core — chemin unique, pas de fallback dual.
.ts_source_quiet(file.path(.project_root, "tools", "pkg_skeleton", "R",
                           "session_checkpoint.R"))
.ts_source_quiet(file.path(.project_root, "tools", "pkg_skeleton", "R",
                           "biomentat_handoff.R"))
.ts_source_quiet(file.path(.project_root, "tools", "pkg_skeleton", "R",
                           "dataset_directory.R"))
.ts_bulk_sig_path <- file.path(.project_root, "tools", "pkg_skeleton", "R", "bulk_signatures.R")
if (file.exists(.ts_bulk_sig_path)) {
  .ts_source_quiet(.ts_bulk_sig_path)
}
for (.f11_dep in c("capability_registry.R", "sc_zarr_anndata_store.R", "sc_duckdb_query.R", "mcp_typed_otel.R", "mcp_router_viewer.R")) {
  .f11_p <- file.path(.project_root, "tools", "pkg_skeleton", "R", .f11_dep)
  if (file.exists(.f11_p)) .ts_source_quiet(.f11_p)
}
ts_drive_boot(.project_root)

# --- 3. Framing: newline-delimited JSON (MCP stdio) -------------------------

#' Serialise one JSON-RPC message to a SINGLE line of JSON.
#' `pretty = FALSE` keeps the structure on one line, and jsonlite escapes CR/LF
#' inside strings; the two `fixed` substitutions are defence in depth so that no
#' literal newline can ever reach the wire, whatever a future payload contains.
.ts_json <- function(x) {
  s <- as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", pretty = FALSE))
  s <- gsub("\n", " ", s, fixed = TRUE)
  s <- gsub("\r", " ", s, fixed = TRUE)
  s
}

#' The empty JSON OBJECT `{}`. jsonlite renders `list()` as `[]`, but an MCP
#' result envelope is an object — `ping` must answer `{}`.
.ts_empty_object <- function() stats::setNames(list(), character(0))

#' Write one message: the JSON body, then ONE newline, then flush.
#' `cat()` is deliberate: `writeBin()`/`writeChar()` write NOTHING to stdout on
#' this host. Windows text mode turns the newline into CRLF, and a conformant
#' NDJSON reader strips a trailing CR (the official SDK does exactly that).
.ts_write_message <- function(payload) {
  cat(payload, "\n", sep = "", file = stdout())
  flush(stdout())
}

#' Read one message, byte by byte, until LF (the MCP stdio delimiter).
#' @return NULL on clean EOF with nothing buffered; list(text=, eof=FALSE) for a
#'   complete line; list(text=, eof=TRUE) for a final line with no trailing LF;
#'   list(text=, too_long=TRUE) when the line exceeds `max_bytes`.
.ts_read_message <- function(con, max_bytes = 1048576L) {
  buf <- raw(0)
  repeat {
    b <- readBin(con, "raw", n = 1L)
    if (length(b) == 0L) {
      if (length(buf) == 0L) return(NULL)
      return(list(text = rawToChar(buf), eof = TRUE))
    }
    if (identical(b, as.raw(10L))) return(list(text = rawToChar(buf), eof = FALSE))
    buf <- c(buf, b)
    if (length(buf) > max_bytes) return(list(text = rawToChar(buf), too_long = TRUE))
  }
}

#' Drop ONE trailing CR (so CRLF clients are accepted) without using a regex.
.ts_strip_cr <- function(text) {
  if (endsWith(text, "\r")) substr(text, 1L, nchar(text) - 1L) else text
}

# --- 4. JSON-RPC envelopes --------------------------------------------------
# PROTOCOL errors are JSON-RPC `error` objects (standard codes).
# DOMAIN errors are TOOL results with `isError: true` and a structured payload —
# the MCP tool-result schema has no `code` field, so domain codes live in the
# content. The two channels are never conflated.

.ts_result <- function(id, result) list(jsonrpc = "2.0", id = id, result = result)
.ts_error <- function(id, code, message) {
  list(jsonrpc = "2.0", id = id, error = list(code = code, message = message))
}

.ts_tool_ok <- function(structured, text) {
  list(content = list(list(type = "text", text = text)),
       structuredContent = structured, isError = FALSE)
}
.ts_tool_err <- function(code, message, hint = NULL, detail = NULL) {
  sc <- list(code = code, message = message, hint = hint)
  # `detail` is OPTIONAL and additive: every existing caller keeps the same
  # envelope, so M1/M2 answers are unchanged.
  if (!is.null(detail)) sc$detail <- detail
  list(content = list(list(type = "text", text = paste0(code, ": ", message))),
       structuredContent = sc,
       isError = TRUE)
}

.ts_domain_codes <- c("NO_SESSION", "STALE_SESSION", "RESULT_SESSION_MISMATCH",
                      "INVALID_PROTOCOL", "READ_FAILED",
                      # M2 — arm/disarm
                      "AMBIGUOUS_SESSION", "SESSION_MISMATCH", "ARM_WRITE_FAILED",
                      # M3b — controlled set_inputs. A WRITE needs a vocabulary a
                      # READ does not: who is allowed to be written to, what may
                      # be written, and whether the write landed.
                      "SESSION_ASSERTION_REQUIRED", "SESSION_NOT_ARMED",
                      "MODULE_NOT_ALLOWED", "INPUT_NOT_ALLOWED",
                      "INPUT_MODULE_MISMATCH", "VALUE_REFUSED",
                      "PAYLOAD_REFUSED", "PAYLOAD_TOO_LARGE", "SEQ_STALE",
                      "SCENARIO_WRITE_FAILED",
                      # M3c — controlled run
                      "ACTION_NOT_ALLOWED", "ACTION_AMBIGUOUS",
                      "BUTTON_MODULE_MISMATCH", "JOB_ALREADY_RUNNING",
                      # M4 — long-job observation
                      "SESSION_LOST", "OBSERVE_FAILED",
                      "OBSERVE_SKIPPED_NO_TERMINAL",
                      # R1 — the bounded read. ONE new code: the missing-target
                      # state, derived STATELESSLY from result.json (a done
                      # export verdict of the LIVE session whose descriptor is
                      # not already a read verdict). Everything else the read
                      # can refuse reuses existing codes: INVALID_PROTOCOL,
                      # READ_FAILED, RESULT_SESSION_MISMATCH (attribution), the
                      # session family, PAYLOAD_REFUSED (malformed values) —
                      # there is no route/handle argument, so no handle code.
                      "NO_EXPORT_TARGET",
                      # P2 PoC datasets (2026-11-03) — the second passive tool.
                      # OUTSIDE_ALLOWLIST: the resolved datasets root fails the
                      # SAME S11 confinement every import path goes through
                      # (fail-closed, never widened). SCAN_FAILED: the root
                      # could not be resolved or listed at all.
                      "OUTSIDE_ALLOWLIST", "SCAN_FAILED",
                      # Slice 3 — session-derived inputs, addressed by index.
                      # INPUT_NOT_READY: the module's published vocabulary is
                      # absent or the key list is empty (data not loaded).
                      # VOCAB_STALE: the payload pins a revision the session
                      # has moved past — re-snapshot. INDEX_OUT_OF_RANGE: an
                      # index past the choices as they stand at apply time
                      # (the residual race after VOCAB_STALE). The malformed
                      # shapes reuse VALUE_REFUSED / PAYLOAD_REFUSED.
                      "INPUT_NOT_READY", "VOCAB_STALE", "INDEX_OUT_OF_RANGE",
                      # F3 — one-in-flight guard: a scenario the app has not
                      # consumed yet must not be silently REPLACED (the
                      # measured one-slot loss).
                      "SCENARIO_IN_FLIGHT")
# M3a — the passive snapshot tool adds NO new code on purpose: it is a READ, so
# every refusal it can produce is one of the six above (NO_SESSION,
# STALE_SESSION, INVALID_PROTOCOL, READ_FAILED, RESULT_SESSION_MISMATCH,
# SESSION_MISMATCH). A read-only tool that needed a new error vocabulary would
# be a sign it was doing more than reading.

#' F3 (2026-10-06) — the ONE-IN-FLIGHT guard, called before EVERY scenario
#' write.
#'
#' MEASURED (real-world cycle, docs/archive/mcp_m0_m4_2026-09-24/mcp_realworld_test.md F3): scenario.json is
#' ONE slot, consumed one per poller beat; the tools only validated
#' `seq > last_seq`, so a fast agent writing seq 14, 15, 16 in ~100 ms lost 14
#' and 15 SILENTLY — never acked, never refused. This guard makes the tools'
#' own documented discipline ("write ONE scenario.json, then stop") enforceable
#' instead of advisory:
#'
#'   scenario.json exists AND scenario.seq > ready.json:last_seq (SAME token)
#'     → refuse, SCENARIO_IN_FLIGHT, nothing written.
#'
#' `scenario.seq <= last_seq` means the slot was consumed (the app never
#' deletes the file, it advances last_seq) — overwriting it is the normal
#' leftover state and stays allowed. Absent or unreadable slot → allowed.
#'
#' TOKEN-SCOPED, deliberately: a scenario pinned to ANOTHER session is ignored
#' by this session's app (the watcher refuses a session_token mismatch), so
#' overwriting it loses nothing — the bare seq rule would false-refuse every
#' write after an app restart that left a scenario in the slot.
#'
#' Residual, stated honestly: two server processes can still interleave
#' read-scenario / write-scenario within milliseconds — there is no portable
#' file lock in base R on Windows. The guard narrows the hazard from "any
#' write within one poller beat" to that millisecond window, and each loser
#' now gets an honest refusal instead of a silent drop.
#'
#' @return NULL when the write may proceed, else a ready-made tool error.
.ts_inflight_refusal <- function() {
  path <- ts_drive_path("scenario.json")
  if (!file.exists(path)) return(NULL)
  scn <- tryCatch(jsonlite::fromJSON(path, simplifyVector = FALSE),
                  error = function(e) NULL)
  if (is.null(scn)) return(NULL)
  inflight <- suppressWarnings(as.integer(.as_chr(scn$seq) %|NA|% NA_integer_))
  if (is.na(inflight) || inflight < 1L) return(NULL)
  hb <- ts_drive_read_ready()
  if (is.null(hb)) return(NULL)   # session state is refused UPSTREAM, not here
  if (!identical(.as_chr(scn$session_token %|NA|% ""),
                 .as_chr(hb$session_token))) return(NULL)
  last_seq <- suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% 0L))
  if (inflight <= last_seq) return(NULL)
  .ts_tool_err(
    "SCENARIO_IN_FLIGHT",
    sprintf(paste("scenario seq %d is on the wire but the session has",
                  "acknowledged only up to %d; writing now would silently",
                  "replace it."), inflight, last_seq),
    "poll transcripto_drive_read_result until ack_seq reaches the inflight seq, then write the next decision as a HIGHER seq — corrections are new decisions; there is no bypass.",
    detail = list(inflight_seq = inflight, last_seq = last_seq))
}

# --- 5. Sanitising and small helpers ---------------------------------------

.as_chr <- function(x) {
  if (is.null(x) || length(x) != 1L) return(NA_character_)
  v <- suppressWarnings(as.character(x))
  if (length(v) != 1L || is.na(v)) NA_character_ else v
}

#' Sanitise free text for the wire: drops everything after the first LF,
#' replaces paths and token-shaped runs, truncates.
#' `known` is LOAD-BEARING: without it the 8+-char token heuristic redacts the
#' protocol's own vocabulary (the measured "snapshot" trap).
.ts_clean <- function(x, max_chars = 200L) {
  ts_drive_badge_sanitize(x, max_chars,
                          known = c(TS_DRIVE_STATUSES, TS_DRIVE_MODULES, TS_DRIVE_ACTIONS,
                                    TS_DRIVE_VIEWERS))
}

.ts_parse_iso <- function(x) {
  s <- .as_chr(x)
  if (is.na(s)) return(NA)
  t <- tryCatch(as.POSIXct(s, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                error = function(e) NA)
  if (length(t) != 1L || is.na(t)) return(NA)
  as.numeric(t)
}

#' Best-effort OS liveness for a PID. `NA` means "could not determine" and is
#' NEVER reported as dead. Only called when the heartbeat is already stale —
#' that is when it distinguishes "the app exited" from "the app is alive but not
#' beating because a SYNCHRONOUS job is in flight".
.ts_pid_alive <- function(pid) {
  p <- suppressWarnings(as.integer(pid))
  if (length(p) != 1L || is.na(p)) return(NA)
  if (.Platform$OS.type != "windows") {
    return(tryCatch(file.exists(file.path("/proc", as.character(p))),
                    error = function(e) NA))
  }
  out <- tryCatch(suppressWarnings(
    system2("tasklist", c("/FO", "CSV", "/NH"), stdout = TRUE, stderr = FALSE)),
    error = function(e) NULL)
  if (is.null(out) || !length(out)) return(NA)
  any(grepl(paste0('","', p, '","'), out, fixed = TRUE))
}

# --- 6. Session validation (existing contract, reused) ----------------------

#' Resolve the current session, or a domain error describing why not.
#' @return list(ok = TRUE, hb =, fresh =, age =, pid_alive =) or
#'         list(ok = FALSE, result = <tool error>).
.ts_session <- function() {
  hb <- ts_drive_read_ready()
  if (is.null(hb)) {
    return(list(ok = FALSE, result = .ts_tool_err(
      "NO_SESSION",
      "No drive session is attached: tools/_drive/ready.json is absent.",
      "Start the app (tools/launch_dev_drive.R) and open the Viewer or a localhost tab.")))
  }
  proto <- .as_chr(hb$protocol)
  if (is.na(proto) || !identical(proto, TS_DRIVE_PROTOCOL)) {
    return(list(ok = FALSE, result = .ts_tool_err(
      "INVALID_PROTOCOL",
      sprintf("ready.json declares protocol '%s'; expected '%s'.",
              .ts_clean(proto %|NA|% "(absent)"), TS_DRIVE_PROTOCOL),
      "The handshake was written by a different build; do not trust it.")))
  }
  if (is.null(hb$pid) || is.null(hb$started_at)) {
    return(list(ok = FALSE, result = .ts_tool_err(
      "INVALID_PROTOCOL",
      "ready.json is missing the session identity fields (pid, started_at).",
      "Session identity is (pid, started_at); without them no result can be trusted.")))
  }
  age <- ts_drive_ready_age()
  fresh <- ts_drive_ready_fresh()
  alive <- NA
  if (!fresh) alive <- .ts_pid_alive(hb$pid)
  if (!fresh) {
    hint <- if (isTRUE(alive)) {
      paste0("The process is ALIVE but the heartbeat is older than ",
             ts_drive_hb_timeout(), " s. A long SYNCHRONOUS job blocks the event loop ",
             "and stops the beat: check the job state before concluding the session is dead.")
    } else if (identical(alive, FALSE)) {
      "The process is gone: this is a leftover handshake from a closed session."
    } else {
      "Process liveness could not be determined."
    }
    return(list(ok = FALSE, result = .ts_tool_err(
      "STALE_SESSION",
      sprintf("ready.json heartbeat is stale (age %s s > timeout %s s).",
              if (is.finite(age)) round(age, 1) else "Inf", ts_drive_hb_timeout()),
      hint)))
  }
  list(ok = TRUE, hb = hb, fresh = TRUE, age = age, pid_alive = alive)
}

`%|NA|%` <- function(a, b) if (is.null(a) || length(a) != 1L || is.na(a)) b else a

# --- 7. The two READ-ONLY tools --------------------------------------------

.ts_tool_status <- function() {
  s <- .ts_session()
  if (!s$ok) return(s$result)
  hb <- s$hb
  # C1/C2/I10: read job state from wire result.json (live session only),
  # never from the server process's own empty .ts_drive_state$job slot.
  res <- tryCatch(ts_drive_read_result(), error = function(e) NULL)
  wire_valid <- is.list(res) &&
    identical(.as_chr(res$protocol), TS_DRIVE_PROTOCOL) &&
    !is.na(.ts_parse_iso(res$applied_at)) &&
    (is.na(.ts_parse_iso(hb$started_at)) ||
       .ts_parse_iso(res$applied_at) >= .ts_parse_iso(hb$started_at))
  wire_status <- if (wire_valid) .ts_clean(.as_chr(res$status) %|NA|% "", 40L) else ""
  job_info <- list(
    busy  = isTRUE(wire_valid) && identical(wire_status, "running"),
    state = wire_status
  )
  if (wire_valid && is.list(res$job)) {
    if (!is.null(res$job$job_id)) {
      job_info$job_id <- .ts_clean(.as_chr(res$job$job_id) %|NA|% "", 60L)
    }
    if (!is.null(res$job$started_at)) {
      job_info$started_at <- .ts_clean(.as_chr(res$job$started_at) %|NA|% "", 40L)
    }
    if (!is.null(res$job$ended_at)) {
      job_info$ended_at <- .ts_clean(.as_chr(res$job$ended_at) %|NA|% "", 40L)
    }
  }
  structured <- list(
    session = list(
      present            = TRUE,
      protocol           = TS_DRIVE_PROTOCOL,
      # The DERIVED correlation id: how a client NAMES this session (M3b pins it
      # in `expect.session_id`) without the raw token ever being published.
      session_id         = .ts_session_id(.as_chr(hb$pid), .as_chr(hb$started_at),
                                          .as_chr(hb$session_token)),
      viewer             = .ts_clean(.as_chr(hb$viewer) %|NA|% "unknown", 40L),
      pid                = suppressWarnings(as.integer(hb$pid)),
      pid_alive          = s$pid_alive,
      started_at         = .ts_clean(.as_chr(hb$started_at), 40L),
      heartbeat_age_s    = if (is.finite(s$age)) round(s$age, 1) else NA_real_,
      heartbeat_timeout_s = ts_drive_hb_timeout(),
      fresh              = TRUE,
      session_token      = "<redacted>",
      # The APP's published view (`ready.json.armed`) — NOT ts_drive_arm_state(),
      # which is gated by ts_drive_interactive() and therefore answers
      # "non-interactive session" -> FALSE forever under Rscript. The M2
      # arm/disarm tool already reads ready.json.armed; this makes the two
      # read-only tools AGREE instead of contradicting each other.
      armed              = isTRUE(hb$armed),
      last_seq           = suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% NA_integer_))
    ),
    job = job_info,
    scope = list(read_only = TRUE,
                 modules = TS_DRIVE_MODULES,
                 buttons = TS_DRIVE_BUTTONS,
                 allowlisted_inputs = length(TS_DRIVE_ALLOWLIST))
  )
  text <- sprintf("drive session live: viewer=%s pid=%s age=%.1fs armed=%s job_busy=%s",
                  structured$session$viewer, structured$session$pid,
                  structured$session$heartbeat_age_s, structured$session$armed,
                  structured$job$busy)
  .ts_tool_ok(structured, text)
}

.ts_tool_read_result <- function() {
  s <- .ts_session()
  if (!s$ok) return(s$result)
  hb <- s$hb

  res <- ts_drive_read_result()
  if (is.null(res)) {
    # Absent is an EMPTY state, not a failure: the session is live, nothing has
    # been driven yet.
    return(.ts_tool_ok(
      list(present = FALSE, session = list(pid = suppressWarnings(as.integer(hb$pid)),
                                           started_at = .ts_clean(.as_chr(hb$started_at), 40L))),
      "no result.json yet: the session is live but no scenario has been applied"))
  }

  rproto <- .as_chr(res$protocol)
  if (is.na(rproto) || !identical(rproto, TS_DRIVE_PROTOCOL)) {
    return(.ts_tool_err(
      "INVALID_PROTOCOL",
      sprintf("result.json declares protocol '%s'; expected '%s'.",
              .ts_clean(rproto %|NA|% "(absent)"), TS_DRIVE_PROTOCOL),
      "The verdict was written by a different build."))
  }

  # Identity: never trust ack_seq alone. result.json carries NO session token,
  # so the only available cross-check is that it must not PREDATE this session.
  applied <- .ts_parse_iso(res$applied_at)
  started <- .ts_parse_iso(hb$started_at)
  if (is.na(applied)) {
    return(.ts_tool_err(
      "READ_FAILED",
      "result.json has no parseable applied_at, so its session cannot be established.",
      "A verdict without a timestamp cannot be attributed to the live session."))
  }
  if (!is.na(started) && applied < started) {
    return(.ts_tool_err(
      "RESULT_SESSION_MISMATCH",
      "result.json predates the live session: it is a leftover verdict from a previous session.",
      "Compare (pid, started_at) before trusting any result; ack_seq alone is not evidence.",
      detail = list(no_verdict_yet = TRUE, leftover_from_previous_session = TRUE)))
  }

  status <- .as_chr(res$status)
  # N1 (2026-10-06): `errors`/`warnings` are ARRAYS on the wire, never scalars.
  # The old `%|NA|% list()` coalescing returns the FALLBACK for anything that
  # is not length 1 — so a verdict carrying TWO refusal reasons (group_ref AND
  # group_target, both VOCAB_STALE) published `[]` and the agent lost every
  # reason. MEASURED live (real-world retest 2026-10-06, seq 6): the reasons
  # were on the disk, `read_result` still showed none. A missing key is the
  # only empty case; present keys pass through whatever their length.
  errs <- if (is.null(res$errors)) list() else as.list(res$errors)
  warns <- if (is.null(res$warnings)) list() else as.list(res$warnings)
  snap <- res$snapshot
  active_mod <- .ts_clean(.as_chr(res$active_module) %|NA|% "", 40L)
  structured <- list(
    present       = TRUE,
    protocol      = TS_DRIVE_PROTOCOL,
    ack_seq       = suppressWarnings(as.integer(.as_chr(res$ack_seq) %|NA|% NA_integer_)),
    status        = .ts_clean(status %|NA|% "", 40L),
    status_terminal = tryCatch(isTRUE(ts_drive_status_terminal(status)),
                               error = function(e) NA),
    applied_at    = .ts_clean(.as_chr(res$applied_at), 40L),
    active_module = active_mod,
    armed         = isTRUE(res$armed),
    preserve_data = isTRUE(res$preserve_data),
    errors        = lapply(utils::head(errs, 5L), .ts_clean, max_chars = 200L),
    warnings      = lapply(utils::head(warns, 5L), .ts_clean, max_chars = 200L),
    errors_total  = length(errs),
    warnings_total = length(warns),
    # F2 (2026-10-06): the snapshot is projected by THE SAME projector as
    # `transcripto_drive_snapshot` and the wait-observe path — not by a private
    # 4-key keep-set that had drifted into a contract. The object summary keeps
    # its keys; the module blocks (and the published vocabulary they carry)
    # arrive with their own disclosure, because a projection that can DROP must
    # publish HOW MUCH it dropped.
    snapshot      = if (is.null(snap)) NULL else {
      sp <- .ts_project_snapshot(snap, active_module = active_mod)
      list(
        has_data     = sp$object$has_data,
        object_class = sp$object$object_class,
        n_genes      = sp$object$n_genes,
        n_samples    = sp$object$n_samples,
        error_state  = sp$object$error_state,
        modules      = sp$modules,
        redaction    = .ts_redaction_note(sp$dropped, sp$truncated))
    },
    # R1 — ADDITIVE: the verdict's descriptor, exactly as the APP projected it
    # (keep-set + sanitiser at the writer — the projection point IS the app's;
    # the server passes the app-projected structure through, like the snapshot
    # fields above). Until R1 this was written into result.json and never
    # surfaced: an export `done` gave the caller nothing to name, and the
    # export tool's own note already promised this field. For a read verdict
    # this carries the bounded read block (preview + col_summary).
    descriptor    = res$descriptor,
    session = list(pid = suppressWarnings(as.integer(hb$pid)),
                   started_at = .ts_clean(.as_chr(hb$started_at), 40L),
                   identity_ok = TRUE)
  )
  text <- sprintf("drive result: status=%s seq=%s module=%s terminal=%s",
                  structured$status, structured$ack_seq, structured$active_module,
                  structured$status_terminal)
  .ts_tool_ok(structured, text)
}

#' Read-only passive state digest published automatically by live poller.
#' Does not require arming, scenario authoring, or session assertions.
.ts_tool_state <- function() {
  state <- tryCatch(ts_drive_read_state(), error = function(e) NULL)
  if (is.null(state)) {
    return(.ts_tool_err(
      "NO_SESSION",
      "No passive state is available: tools/_drive/state.json is absent.",
      "Ensure the app is running in interactive/drive mode."
    ))
  }
  hb <- tryCatch(ts_drive_read_ready(), error = function(e) NULL)
  ts_st <- .ts_parse_iso(state$timestamp)
  state$state_fresh <- if (!is.na(ts_st)) {
    as.numeric(difftime(Sys.time(), ts_st, units = "secs")) <= ts_drive_hb_timeout()
  } else {
    FALSE
  }
  state$session_match <- if (is.list(hb) && !is.null(hb$session_token)) {
    identical(.as_chr(state$session_token), .as_chr(hb$session_token))
  } else {
    NA
  }
  if (!is.null(state$session_token)) {
    state$session_token <- "<redacted>"
  }
  text <- sprintf("drive state: module=%s status=%s errors=%d hash=%s",
                  state$active_module %|NA|% "unknown",
                  state$pipeline_status %|NA|% "unknown",
                  if (is.list(state$errors)) length(state$errors) else 0L,
                  state$content_hash %|NA|% "none")
  .ts_tool_ok(state, text)
}

.ts_tool_read_audit <- function(max_rows = 50L) {
  max_rows <- if (is.null(max_rows)) 50L else as.integer(max_rows)[1L]
  if (is.na(max_rows) || max_rows < 1L || max_rows > 500L) {
    return(.ts_tool_err("INVALID_BOUNDS", "max_rows must be between 1 and 500."))
  }
  df <- tryCatch(ts_drive_read_audit(), error = function(e) NULL)
  if (is.null(df)) {
    return(.ts_tool_err("AUDIT_READ_ERROR", "Failed to read agent_audit.jsonl."))
  }
  total <- nrow(df)
  tail_df <- if (total > 0L) utils::tail(df, min(total, max_rows)) else df
  by_tool <- if (total > 0L) as.list(table(as.character(df$tool))) else list()
  by_status <- if (total > 0L) as.list(table(as.character(df$status))) else list()
  payload <- list(
    total_events = total,
    returned_events = nrow(tail_df),
    by_tool = by_tool,
    by_status = by_status,
    events = tail_df
  )
  text <- sprintf("audit log: %d total event(s), %d returned", total, nrow(tail_df))
  .ts_tool_ok(payload, text)
}

.ts_mcp_confine_drive_path <- function(path, allowed_exts, label = "path") {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(trimws(path))) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "OUTSIDE_ALLOWLIST",
      sprintf("%s must be a non-empty string inside tools/_drive/.", label),
      "Provide a path inside tools/_drive/ with an allowed extension."
    )))
  }
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path)) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "OUTSIDE_ALLOWLIST",
      sprintf("%s contains forbidden '..' traversal.", label),
      "Do not use '..' segments; confine paths to tools/_drive/."
    )))
  }
  raw_ext <- tools::file_ext(path)
  ext <- if (nzchar(raw_ext)) tolower(paste0(".", raw_ext)) else ""
  if (!nzchar(ext) || !(ext %in% tolower(allowed_exts))) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "OUTSIDE_ALLOWLIST",
      sprintf("%s extension '%s' is not allowed (expected: %s).",
              label, if (nzchar(ext)) ext else "(none)", paste(allowed_exts, collapse = ", ")),
      "Only .jsonl for audit_path and .qmd/.rmd for out_path are permitted."
    )))
  }
  drive_root <- sub("/+$", "", normalizePath(
    dirname(ts_drive_path("agent_audit.jsonl")),
    winslash = "/", mustWork = FALSE
  ))
  is_abs <- grepl("^(/|\\\\|[A-Za-z]:[/\\\\])", path)
  if (!is_abs) {
    rel <- sub("^tools[/\\\\]_drive[/\\\\]", "", path)
    path <- file.path(drive_root, rel)
  }
  norm_p <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (dir.exists(norm_p)) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "OUTSIDE_ALLOWLIST",
      sprintf("%s resolves to a directory, not a file.", label),
      "Provide a file path inside tools/_drive/."
    )))
  }
  p_low <- tolower(norm_p)
  r_low <- tolower(drive_root)
  in_root <- nzchar(r_low) && (identical(p_low, r_low) || startsWith(p_low, paste0(r_low, "/")))
  if (!in_root) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "OUTSIDE_ALLOWLIST",
      sprintf("%s '%s' is outside the tools/_drive/ root.", label, .ts_clean(norm_p)),
      "MCP audit export confines both audit_path and out_path strictly to tools/_drive/."
    )))
  }
  list(ok = TRUE, path = norm_p)
}

.ts_tool_export_audit <- function(format = "qmd",
                                  title = "Biomentat Agent Audit Notebook",
                                  audit_path = NULL,
                                  out_path = NULL) {
  format <- tolower(as.character(format %||% "qmd")[1L])
  if (!format %in% c("qmd", "rmd")) {
    return(.ts_tool_err("INVALID_FORMAT", "format must be 'qmd' or 'rmd'."))
  }
  title <- as.character(title %||% "Biomentat Agent Audit Notebook")[1L]
  if (!nzchar(trimws(title))) title <- "Biomentat Agent Audit Notebook"

  raw_audit <- if (is.null(audit_path)) ts_drive_path("agent_audit.jsonl") else audit_path
  chk_audit <- .ts_mcp_confine_drive_path(raw_audit, allowed_exts = ".jsonl", label = "audit_path")
  if (!isTRUE(chk_audit$ok)) return(chk_audit$err)
  resolved_audit <- chk_audit$path

  raw_out <- if (is.null(out_path)) ts_drive_path(sprintf("audit_notebook.%s", format)) else out_path
  chk_out <- .ts_mcp_confine_drive_path(raw_out, allowed_exts = c(".qmd", ".rmd"), label = "out_path")
  if (!isTRUE(chk_out$ok)) return(chk_out$err)
  resolved_out <- chk_out$path

  res <- tryCatch(
    ts_drive_export_audit_qmd(
      audit_path = resolved_audit,
      out_path = resolved_out,
      title = title,
      format = format
    ),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    return(.ts_tool_err("AUDIT_EXPORT_ERROR", conditionMessage(res)))
  }
  content_lines <- as.character(res$content %||% character(0L))
  n_events <- as.integer(res$n_events %||% 0L)
  content_str <- paste(content_lines, collapse = "\n")
  payload <- list(
    path = gsub("\\\\", "/", res$path %||% resolved_out),
    audit_path = gsub("\\\\", "/", resolved_audit),
    format = res$format %||% format,
    n_events = n_events,
    n_lines = length(content_lines),
    content_bytes = nchar(content_str, type = "bytes"),
    deterministic = TRUE,
    preview = paste(utils::head(content_lines, 25L), collapse = "\n")
  )
  text <- sprintf("exported %s audit notebook (%d events, %d lines) to %s",
                  payload$format, payload$n_events, payload$n_lines, basename(payload$path))
  .ts_tool_ok(payload, text)
}

.ts_tool_analyze_cmap <- function(up_genes, down_genes = character(0), top_n = 10L) {
  if (!exists("score_cmap_connectivity", mode = "function") ||
      !exists(".cmap_builtin_perturbagen_pack", mode = "function")) {
    return(.ts_tool_err("CMAP_UNAVAILABLE", "bulk_signatures.R CMap engine is not loaded."))
  }
  up_genes <- unique(trimws(as.character(unlist(up_genes))))
  up_genes <- up_genes[nzchar(up_genes)]
  down_genes <- unique(trimws(as.character(unlist(down_genes))))
  down_genes <- down_genes[nzchar(down_genes) & !down_genes %in% up_genes]
  if (length(up_genes) + length(down_genes) < 4L) {
    return(.ts_tool_err("EMPTY_SIGNATURE", "Provide at least 4 distinct genes across up_genes and down_genes."))
  }
  top_n <- if (is.null(top_n)) 10L else as.integer(top_n)[1L]
  if (is.na(top_n) || top_n < 1L || top_n > 50L) {
    return(.ts_tool_err("INVALID_BOUNDS", "top_n must be between 1 and 50."))
  }
  de_stats <- c(
    stats::setNames(rep(1.0, length(up_genes)), up_genes),
    stats::setNames(rep(-1.0, length(down_genes)), down_genes)
  )
  pack <- .cmap_builtin_perturbagen_pack()
  res <- tryCatch(
    score_cmap_connectivity(de_stats = de_stats, signatures_pack = pack),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    return(.ts_tool_err("CMAP_ERROR", conditionMessage(res)))
  }
  tbl <- if (is.list(res) && is.data.frame(res$table)) res$table else res
  hits <- if (is.data.frame(tbl) && nrow(tbl) > 0L) utils::head(tbl, top_n) else tbl
  payload <- list(
    n_up = length(up_genes),
    n_down = length(down_genes),
    pack_size = length(unique(pack$perturbagen)),
    hits = hits
  )
  text <- sprintf("CMap connectivity scored %d up / %d down genes against %d perturbagens",
                  length(up_genes), length(down_genes), length(unique(pack$perturbagen)))
  .ts_tool_ok(payload, text)
}

.ts_tool_router_search <- function(query = "", modality = NULL, category = NULL,
                                   read_only = NULL, include_schema = FALSE, limit = 15L) {
  if (!exists("ts_mcp_router_search", mode = "function")) {
    return(.ts_tool_err("ROUTER_UNAVAILABLE", "mcp_router_viewer.R is not loaded."))
  }
  specs <- lapply(.ts_tool_order, function(nm) get(nm, envir = .ts_tool_registry, inherits = FALSE))
  res <- ts_mcp_router_search(
    tool_specs = specs,
    query = query,
    modality = modality,
    category = category,
    read_only = read_only,
    include_schema = include_schema,
    limit = limit
  )
  if (!isTRUE(res$ok)) {
    return(.ts_tool_err("ROUTER_SEARCH_ERROR", res$error %||% "Tool search failed."))
  }
  text <- sprintf("Router search '%s': %d matched (%d returned of %d registered)",
                  res$query, res$n_matched, res$returned, res$total_registered)
  .ts_tool_ok(res, text)
}

.ts_tool_router_call_placeholder <- function(tool_name, arguments = list()) {
  .ts_tool_err("ROUTER_DISPATCH_ONLY", "transcripto_router_call_tool must be invoked via .ts_dispatch().")
}

.ts_tool_spatial_viewer_state <- function(command_action = NULL, command_params = NULL) {
  if (!exists("ts_spatial_viewer_state_summary", mode = "function")) {
    return(.ts_tool_err("VIEWER_UNAVAILABLE", "mcp_router_viewer.R is not loaded."))
  }
  drive_dir <- tryCatch(ts_drive_dir(), error = function(e) file.path(.project_root, "tools", "_drive"))
  st_summary <- ts_spatial_viewer_state_summary(drive_dir = drive_dir)
  if (!is.null(command_action) && nzchar(trimws(as.character(command_action)[1L]))) {
    cmd_preview <- ts_spatial_viewer_command_spec(command_action, command_params %||% list())
    if (!isTRUE(cmd_preview$ok)) {
      return(.ts_tool_err("INVALID_VIEWER_COMMAND", cmd_preview$error %||% "Invalid viewer command."))
    }
    st_summary$command_preview <- cmd_preview
  }
  text <- sprintf("Spatial viewer state: alive=%s loaded=%s tab=%s gene=%s",
                  if (isTRUE(st_summary$session_alive)) "yes" else "no",
                  if (isTRUE(st_summary$dataset_loaded)) "yes" else "no",
                  st_summary$spatial_tab %||% "",
                  st_summary$selected_gene %||% "")
  .ts_tool_ok(st_summary, text)
}

.ts_tool_capabilities <- function(domain = "all", n_genes = NULL, n_cells = NULL) {
  if (!exists("ts_mcp_capability_catalog", mode = "function")) {
    return(.ts_tool_err("CAPABILITY_UNAVAILABLE", "mcp_typed_otel.R is not loaded."))
  }
  res <- tryCatch(
    ts_mcp_capability_catalog(domain = domain, n_genes = n_genes, n_cells = n_cells),
    error = function(e) list(ok = FALSE, error = conditionMessage(e))
  )
  if (!isTRUE(res$ok)) {
    return(.ts_tool_err("CAPABILITY_ERROR", res$error %||% "Capability lookup failed."))
  }
  text <- sprintf("Biomentat capabilities (%s): %d entries (otel=%s, duckdb=%s)",
                  res$domain, res$n_capabilities,
                  if (isTRUE(res$otel_available)) "yes" else "no",
                  if (isTRUE(res$duckdb_available)) "yes" else "no")
  .ts_tool_ok(res, text)
}

.ts_tool_query_s3_store <- function(path, columns = NULL, filter_col = NULL,
                                    filter_values = NULL, group_by = NULL, limit = 100L) {
  if (!exists("ts_duckdb_query_s3_obs", mode = "function")) {
    return(.ts_tool_err("S3_QUERY_UNAVAILABLE", "sc_duckdb_query.R is not loaded."))
  }
  cols_chr <- if (!is.null(columns)) as.character(unlist(columns)) else NULL
  fvals_chr <- if (!is.null(filter_values)) as.character(unlist(filter_values)) else NULL
  res <- tryCatch(
    ts_duckdb_query_s3_obs(
      store_path = path,
      columns = cols_chr,
      filter_col = filter_col,
      filter_values = fvals_chr,
      group_by = group_by,
      limit = as.integer(limit %||% 100L)
    ),
    error = function(e) list(ok = FALSE, error = conditionMessage(e))
  )
  if (!isTRUE(res$ok)) {
    return(.ts_tool_err("S3_QUERY_ERROR", res$error %||% "S3 query failed."))
  }
  text <- sprintf("S3 store obs query (%s): %d rows x %d columns",
                  res$backend, res$n_rows, length(res$columns))
  .ts_tool_ok(res, text)
}

.ts_read_drive_json_ro <- function(filename) {
  p <- file.path(.project_root, "tools", "_drive", filename)
  if (!file.exists(p)) return(NULL)
  tryCatch(jsonlite::fromJSON(p, simplifyVector = FALSE), error = function(e) NULL)
}

.ts_tool_sc_summary <- function(path = NULL) {
  if (!is.null(path) && nzchar(trimws(as.character(path)[1L]))) {
    p <- as.character(path)[1L]
    if (!file.exists(p)) {
      return(.ts_tool_err("FILE_NOT_FOUND", sprintf("Path does not exist: %s", p)))
    }
    ext <- tolower(tools::file_ext(p))
    if (ext == "json") {
      obj <- tryCatch(jsonlite::fromJSON(p, simplifyVector = FALSE), error = function(e) NULL)
      if (is.null(obj)) {
        return(.ts_tool_err("READ_FAILED", "Could not parse JSON SC summary."))
      }
      sc <- obj$single_cell %||% obj$sc %||% obj
      out <- list(
        has_sc = TRUE,
        n_cells = as.integer(sc$n_cells %||% NA_integer_),
        n_genes = as.integer(sc$n_genes %||% NA_integer_),
        clusters = sc$clusters %||% list(),
        reductions = sc$reductions %||% character(0),
        source = "file_json"
      )
      return(.ts_tool_ok(out, sprintf("SC summary (file_json): n_cells=%s, n_genes=%s",
                                      out$n_cells, out$n_genes)))
    }
    if (ext %in% c("parquet", "zarr", "h5ad") && exists("ts_duckdb_query_s3_obs", mode = "function")) {
      res <- tryCatch(ts_duckdb_query_s3_obs(store_path = p, limit = 50L),
                      error = function(e) list(ok = FALSE, error = conditionMessage(e)))
      if (!isTRUE(res$ok)) {
        return(.ts_tool_err("S3_QUERY_ERROR", res$error %||% "Could not summarize store."))
      }
      out <- list(
        has_sc = TRUE,
        n_cells = as.integer(res$n_rows %||% NA_integer_),
        n_genes = NA_integer_,
        clusters = list(),
        reductions = character(0),
        columns = res$columns %||% character(0),
        source = paste0("store_", res$backend %||% ext)
      )
      return(.ts_tool_ok(out, sprintf("SC summary (%s): %d obs rows x %d cols",
                                      out$source, out$n_cells, length(out$columns))))
    }
    return(.ts_tool_err("UNSUPPORTED_FORMAT", sprintf("Unsupported SC summary path extension: .%s", ext)))
  }

  st <- .ts_read_drive_json_ro("state.json")
  rv <- .ts_read_drive_json_ro("result.json")
  snap <- (rv$snapshot %||% list())
  mods <- (snap$modules %||% list())
  sc_mod <- mods$single_cell %||% mods$sc %||% st$sc %||% list()
  has_sc <- isTRUE(sc_mod$has_data) || isTRUE(sc_mod$loaded) || (!is.null(sc_mod$n_cells) && sc_mod$n_cells > 0)
  out <- list(
    has_sc = has_sc,
    n_cells = as.integer(sc_mod$n_cells %||% 0L),
    n_genes = as.integer(sc_mod$n_genes %||% 0L),
    clusters = sc_mod$clusters %||% list(),
    reductions = sc_mod$reductions %||% character(0),
    source = if (!is.null(rv) || !is.null(st)) "drive_state" else "none"
  )
  .ts_tool_ok(out, sprintf("SC summary (%s): has_sc=%s, n_cells=%d, n_genes=%d",
                          out$source, if (isTRUE(out$has_sc)) "yes" else "no", out$n_cells, out$n_genes))
}

.ts_tool_cross_omics_summary <- function() {
  st <- .ts_read_drive_json_ro("state.json")
  rv <- .ts_read_drive_json_ro("result.json")
  snap <- (rv$snapshot %||% list())
  mods <- (snap$modules %||% list())
  has_bulk <- isTRUE((mods$bulk %||% st$bulk)$has_data) || isTRUE(snap$has_data)
  has_sc <- isTRUE((mods$single_cell %||% mods$sc %||% st$sc)$has_data)
  has_sp <- isTRUE((mods$spatial %||% st$spatial)$has_data)
  pad <- st$gene_scratchpad %||% snap$gene_scratchpad %||% list()
  pad_genes <- as.character(unlist(pad$genes %||% character(0)))
  n_active <- sum(c(has_bulk, has_sc, has_sp))
  out <- list(
    modalities = list(bulk = has_bulk, sc = has_sc, spatial = has_sp),
    ready_for_concordance = n_active >= 2L,
    shared_gene_count = as.integer(snap$shared_gene_count %||% 0L),
    scratchpad_genes = utils::head(pad_genes, 50L),
    source = if (!is.null(rv) || !is.null(st)) "drive_state" else "none"
  )
  .ts_tool_ok(out, sprintf("Cross-omics summary (%s): bulk=%s, sc=%s, spatial=%s, ready=%s",
                          out$source, has_bulk, has_sc, has_sp, out$ready_for_concordance))
}

# --- 7a2. PoC datasets (P2, 2026-11-03) — the SECOND passive tool ------------
#
# `transcripto_drive_datasets` (fiche PROPOSAL_DATASET_DIRECTORY_POC_2026-11-02.md
# §3.4, AC4/T7): list the datasets deposited in the datasets root. READ-ONLY
# like tool n°11, and SESSION-FREE where tool n°11 needs a live channel:
# a directory listing answers before the app is ever started. The root is
# resolved by the P0 engine (ts_datasets_dir, 3 levels) and CONFINED by the
# existing S11 rule for directories — the SAME containment every import path
# goes through, never a widened allowlist. The listing runs the engine's
# LIGHT scan (validate = FALSE — supported and frozen by T5): manifest
# summaries and paths, NO v1 verdicts (the app-side scan, P1 UI, validates).
#
# ZERO writes: no state.json, no arm.json, nothing — measured by T7-3.

.ts_tool_datasets_one <- function(mod_key = NULL) {
  root <- tryCatch(
    if (is.null(mod_key)) ts_datasets_dir() else ts_datasets_dir(modality = mod_key),
    error = function(e) NULL
  )
  if (is.null(root)) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "SCAN_FAILED",
      "The datasets root could not be resolved.",
      "Check TRANSCRIPTO_DATASETS_DIR / TRANSCRIPTO_DRIVE_DATA_DIR.")))
  }
  conf <- tryCatch(
    .ts_drive_resolve_import_path(root, ts_drive_import_roots()),
    error = function(e) list(ok = FALSE, path = NULL, reason = conditionMessage(e)))
  if (!isTRUE(conf$ok)) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "OUTSIDE_ALLOWLIST",
      sprintf("the datasets root '%s' is outside the allowlisted roots: %s",
              .ts_clean(root), .ts_clean(conf$reason %|NA|% "unknown")),
      paste0("Set TRANSCRIPTO_DATASETS_DIR inside the project root, tempdir(), ",
             "or a TRANSCRIPTO_DRIVE_DATA_DIR entry. The allowlist is never ",
             "widened by a tool."))))
  }
  scan <- tryCatch({
    if (identical(mod_key, "sc") && exists("ts_sc_dataset_dir_scan", mode = "function")) {
      ts_sc_dataset_dir_scan(datasets_dir = root)
    } else if (identical(mod_key, "spatial") && exists("ts_spatial_dataset_dir_scan", mode = "function")) {
      ts_spatial_dataset_dir_scan(datasets_dir = root)
    } else {
      ts_dataset_dir_scan(datasets_dir = root, validate = FALSE)
    }
  }, error = function(e) NULL)
  if (is.null(scan)) {
    return(list(ok = FALSE, err = .ts_tool_err(
      "SCAN_FAILED",
      sprintf("the datasets root '%s' could not be listed.", .ts_clean(root)),
      "Check the directory's readability.")))
  }
  entries <- lapply(names(scan), function(id) {
    en <- scan[[id]]
    list(dataset_id = id,
         modality = mod_key %||% "default",
         format = en$format %||% NULL,
         species = en$manifest$species %|NA|% NULL,
         matrix_type = en$manifest$matrix_type %|NA|% NULL,
         dir = en$paths$dir %|NA|% NULL,
         file = en$paths$file %|NA|% NULL,
         mtime = if (is.null(en$mtime) || is.na(en$mtime)) NULL
                 else format(en$mtime, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
  })
  list(ok = TRUE, root = root, entries = entries)
}

.ts_tool_datasets <- function(modality = NULL) {
  mod <- .as_chr(modality)
  if (is.na(mod) || !nzchar(trimws(mod))) {
    one <- .ts_tool_datasets_one(NULL)
    if (!isTRUE(one$ok)) return(one$err)
    by_mod <- list()
    for (m in c("bulk", "sc", "spatial")) {
      sub_res <- .ts_tool_datasets_one(m)
      if (isTRUE(sub_res$ok)) {
        by_mod[[m]] <- list(datasets_dir = sub_res$root, count = length(sub_res$entries), datasets = sub_res$entries)
      }
    }
    payload <- list(
      datasets_dir = one$root,
      count = length(one$entries),
      validate = FALSE,
      read_only = TRUE,
      datasets = one$entries,
      by_modality = by_mod)
    return(.ts_tool_ok(payload, sprintf(
      "datasets: %d found in %s (light listing, validate=FALSE — no v1 verdicts)",
      length(one$entries), .ts_clean(one$root))))
  }
  mod <- tolower(trimws(mod))
  if (!mod %in% c("bulk", "sc", "spatial", "all")) {
    return(.ts_tool_err("INVALID_MODALITY", sprintf("Unknown modality '%s'.", .ts_clean(mod)),
                        "Use 'bulk', 'sc', 'spatial', or 'all'."))
  }
  mods <- if (identical(mod, "all")) c("bulk", "sc", "spatial") else mod
  all_entries <- list()
  roots <- list()
  for (m in mods) {
    one <- .ts_tool_datasets_one(m)
    if (isTRUE(one$ok)) {
      roots[[m]] <- one$root
      all_entries <- c(all_entries, one$entries)
    }
  }
  payload <- list(
    modality = mod,
    datasets_dirs = roots,
    count = length(all_entries),
    validate = FALSE,
    read_only = TRUE,
    datasets = all_entries)
  .ts_tool_ok(payload, sprintf(
    "datasets (%s): %d found across %d root(s)", mod, length(all_entries), length(roots)))
}

# --- 7b. M2 — the ONE controlled arm/disarm tool ----------------------------
#
# Scope is deliberately narrow: write tools/_drive/arm.json and nothing else.
# No snapshot, no set_inputs, no run, no wait, no analysis. The app applies the
# arm on its own next poll tick; this server does not wait for it (waiting is
# explicitly out of scope for M2).
#
# The token written is ALWAYS the one the live session publishes in ready.json.
# A caller-supplied token is only ever an ASSERTION (`expect`), never a source.
# The wildcard "*" is therefore unreachable: a session publishing it is refused
# as ambiguous, and pinning it yields SESSION_MISMATCH.

.ts_expect_fields <- c("pid", "started_at", "session_token", "session_id")

#' Validate the live session, and an optional identity assertion.
#'
#' THE one place that answers "is there a live session I may write to, and is it
#' the one the caller thinks it is?". Extracted from the M2 arm/disarm tool so
#' that M3b cannot drift from it: a second, independently written copy of these
#' checks is exactly how two write tools come to disagree about what is live.
#'
#' @param expect Assertion object (or NULL). An ASSERTION, never a source.
#' @param require_assertion TRUE for a write that must NAME its session: then
#'   `expect$session_id` is mandatory. It is the DERIVED id (never the token),
#'   so it is obtainable through this server without publishing a secret, and it
#'   is non-wildcard by construction.
#' @param allow_stale TRUE lets a stale handshake through WITHOUT a pin — the
#'   `wait` tool's graded mode, where observing a stalled session is the job.
#' @param rescue_pinned_alive TRUE enables THE ARMING BOOTSTRAP: a stale
#'   handshake is accepted when the caller PINS the session identity
#'   (`session_id`, or `pid` + `started_at`) AND the pinned pid is ALIVE, and
#'   the pin is still validated below (a wrong pin fails closed as
#'   SESSION_MISMATCH). Only `set_armed` passes it: the poller beats only while
#'   ARMED (drive_watcher.R: `cursor$armed && due`), so an unarmed session goes
#'   stale within `ts_drive_hb_timeout()` and arming — the one write that
#'   RESTORES liveness — must remain reachable, or every session's first action
#'   is a hand-written `arm.json` that bypasses the tool. Writes that CHANGE
#'   analysis state (set_inputs, run, export) never get the rescue: a stale
#'   heartbeat is exactly when the session's true state is unknown.
#' @return list(ok, error, hb, pid, started, token, age). On refusal `ok` is
#'   FALSE and `error` is the ready-made tool result.
.ts_session_assert <- function(expect = NULL, require_assertion = FALSE,
                               allow_stale = FALSE, rescue_pinned_alive = FALSE) {
  refuse <- function(code, message, hint = NULL) {
    list(ok = FALSE, error = .ts_tool_err(code, message, hint))
  }

  # --- 1. session present ---------------------------------------------------
  hb <- ts_drive_read_ready()
  if (is.null(hb)) {
    return(refuse(
      "NO_SESSION",
      "No drive session is attached: tools/_drive/ready.json is absent.",
      "Start the app (tools/launch_dev_drive.R) and open the Viewer or a localhost tab."))
  }

  # --- 2. protocol ----------------------------------------------------------
  proto <- .as_chr(hb$protocol)
  if (is.na(proto) || !identical(proto, TS_DRIVE_PROTOCOL)) {
    return(refuse(
      "INVALID_PROTOCOL",
      sprintf("ready.json declares protocol '%s'; expected '%s'.",
              .ts_clean(proto %|NA|% "(absent)"), TS_DRIVE_PROTOCOL),
      "The handshake was written by a different build; refusing to use it."))
  }

  # --- 3. identity complete, and unambiguous --------------------------------
  pid <- suppressWarnings(as.integer(.as_chr(hb$pid)))
  started <- .as_chr(hb$started_at)
  token <- .as_chr(hb$session_token)
  missing <- character(0)
  if (is.na(pid)) missing <- c(missing, "pid")
  if (is.na(started) || !nzchar(started)) missing <- c(missing, "started_at")
  if (is.na(token) || !nzchar(token)) missing <- c(missing, "session_token")
  if (length(missing)) {
    return(refuse(
      "AMBIGUOUS_SESSION",
      sprintf("The live session does not declare a usable identity: %s missing or empty.",
              paste(missing, collapse = ", ")),
      "Without (pid, started_at, session_token) this session cannot be told apart from another."))
  }
  if (identical(token, "*")) {
    return(refuse(
      "AMBIGUOUS_SESSION",
      "The live session declares the wildcard token '*', which this server never accepts.",
      "A wildcard would address any session. Relaunch so the app publishes a real token."))
  }

  # --- 4. heartbeat freshness ----------------------------------------------
  age <- ts_drive_ready_age()
  fresh <- ts_drive_ready_fresh()
  if (!fresh) {
    alive <- .ts_pid_alive(pid)
    hint <- if (isTRUE(alive)) {
      paste0("The process is ALIVE but the heartbeat is older than ",
             ts_drive_hb_timeout(), " s. A long SYNCHRONOUS job stops the beat; so does an ",
             "app launched WITHOUT tools/launch_dev_drive.R (the arm gate then never fires).")
    } else if (identical(alive, FALSE)) {
      "The process is gone: this is a leftover handshake from a closed session."
    } else {
      "Process liveness could not be determined."
    }
    if (!isTRUE(allow_stale)) {
      # THE ARMING BOOTSTRAP. A stale handshake is survivable only for the one
      # write that restores liveness, and only under a pin the next section
      # validates. The liveness check is on the LIVE session's pid — the same
      # pid the pin must name, so a wrong pin cannot buy the rescue.
      rescued <- FALSE
      if (isTRUE(rescue_pinned_alive) && isTRUE(alive) && is.list(expect)) {
        pins_sid <- !is.null(expect$session_id) &&
          nzchar(.as_chr(expect$session_id) %|NA|% "")
        pins_pair <- !is.null(expect$pid) && !is.null(expect$started_at) &&
          nzchar(.as_chr(expect$started_at) %|NA|% "")
        rescued <- pins_sid || pins_pair
      }
      if (!rescued) {
        return(refuse(
          "STALE_SESSION",
          sprintf("ready.json heartbeat is stale (age %s s > timeout %s s).",
                  if (is.finite(age)) round(age, 1) else "Inf", ts_drive_hb_timeout()),
          hint))
      }
    }
  }

  # --- 5. identity assertion ------------------------------------------------
  sid <- .ts_session_id(pid, started, token)
  ex_token <- if (is.list(expect)) expect$session_token else NULL
  ex_sid <- if (is.list(expect)) expect$session_id else NULL
  if (require_assertion) {
    if (is.null(ex_sid) || is.na(.as_chr(ex_sid)) || !nzchar(.as_chr(ex_sid))) {
      return(refuse(
        "SESSION_ASSERTION_REQUIRED",
        "This write requires `expect.session_id`: it must NAME the session it writes to.",
        paste0("Read transcripto_drive_status (or transcripto_drive_snapshot) and pin its ",
               "`session_id`. The wildcard '*' is never accepted, and the raw token is ",
               "never published.")))
    }
    if (identical(.as_chr(ex_sid), "*")) {
      return(refuse(
        "AMBIGUOUS_SESSION",
        "The assertion pins the wildcard '*', which this server never accepts.",
        "A wildcard would address any session; pin the derived session_id."))
    }
  }
  if (!is.null(expect)) {
    if (!is.null(ex_sid)) {
      want <- .as_chr(ex_sid)
      if (is.na(want) || !identical(want, sid)) {
        return(refuse(
          "SESSION_MISMATCH",
          "The live session's derived id does not match the pinned value.",
          "The session you inspected is gone; re-read transcripto_drive_status."))
      }
    }
    if (!is.null(expect$pid)) {
      want <- suppressWarnings(as.integer(.as_chr(expect$pid)))
      if (is.na(want) || !identical(want, pid)) {
        return(refuse(
          "SESSION_MISMATCH",
          "The live session's pid does not match the pinned value.",
          "The session you inspected is gone; re-read transcripto_drive_status."))
      }
    }
    if (!is.null(expect$started_at)) {
      want <- .as_chr(expect$started_at)
      if (is.na(want) || !identical(want, started)) {
        return(refuse(
          "SESSION_MISMATCH",
          "The live session's started_at does not match the pinned value.",
          "A different session has taken over; re-read transcripto_drive_status."))
      }
    }
    if (!is.null(ex_token)) {
      want <- .as_chr(ex_token)
      if (is.na(want) || !identical(want, token)) {
        return(refuse(
          "SESSION_MISMATCH",
          "The live session's token does not match the pinned value.",
          "Never pin '*': this server always writes the session's own token."))
      }
    }
  }

  list(ok = TRUE, error = NULL, hb = hb, pid = pid, started = started,
       token = token, age = age, fresh = fresh)
}

.ts_tool_set_armed <- function(armed, expect = NULL) {
  # THE ARMING BOOTSTRAP: the only tool that may rescue a stale handshake (a
  # live pin required; see .ts_session_assert). Disarming a stalled session is
  # rescued by the same gate, which is what makes an abandoned session
  # reachable again without a restart.
  a <- .ts_session_assert(expect, rescue_pinned_alive = TRUE)
  if (!isTRUE(a$ok)) return(a$error)
  hb <- a$hb; pid <- a$pid; started <- a$started; token <- a$token; age <- a$age

  # --- 6. atomic write, reusing the drive's own writer ----------------------
  observed_before <- isTRUE(hb$armed)
  payload <- list(protocol = TS_DRIVE_PROTOCOL, token = token, armed = isTRUE(armed))
  wrote <- tryCatch(ts_drive_write_json(payload, ts_drive_path("arm.json")),
                    error = function(e) FALSE)
  if (!isTRUE(wrote)) {
    return(.ts_tool_err(
      "ARM_WRITE_FAILED",
      "The atomic write of tools/_drive/arm.json did not land.",
      "Another process may be holding the file; retry, or check tools/check_writers.R."))
  }

  structured <- list(
    action = if (isTRUE(armed)) "arm" else "disarm",
    armed = isTRUE(armed),
    wrote = TRUE,
    arm_file = "arm.json",            # basename only — never an absolute path
    wildcard_used = FALSE,
    rescued_stale = !isTRUE(a$fresh),
    session = list(
      pid = pid,
      started_at = .ts_clean(started, 40L),
      viewer = .ts_clean(.as_chr(hb$viewer) %|NA|% "unknown", 40L),
      heartbeat_age_s = if (is.finite(age)) round(age, 1) else NA_real_,
      heartbeat_timeout_s = ts_drive_hb_timeout(),
      session_token = "<redacted>"
    ),
    pinned = list(
      session_id = !is.null(expect$session_id),
      pid = !is.null(expect$pid),
      started_at = !is.null(expect$started_at),
      session_token = !is.null(expect$session_token)
    ),
    observed_armed_before = observed_before,
    note = paste0("arm.json is written; the app applies it on its next poll tick (~800 ms). ",
                  "This tool does not wait. A stale heartbeat is accepted ONLY under the ",
                  "arming bootstrap: the caller pins the session identity and the pinned ",
                  "pid is alive (rescued_stale = true).")
  )
  .ts_tool_ok(structured,
              sprintf("%s: arm.json written (armed=%s, pid %s)",
                      structured$action, isTRUE(armed), pid))
}

#' Emergency in-band deadlock recovery (Tool 13, ANTIGRAVITY_PROPOSALS.md):
#' purges an orphaned/stalled `scenario.json`, records an `"aborted"` receipt
#' in `result.json` (when an inflight seq was present), and releases the
#' `SCENARIO_IN_FLIGHT` lock without requiring manual filesystem surgery.
.ts_tool_abort_inflight <- function(expect = NULL) {
  a <- .ts_session_assert(expect, rescue_pinned_alive = TRUE)
  if (!isTRUE(a$ok)) return(a$error)
  hb <- a$hb; pid <- a$pid; started <- a$started; token <- a$token; age <- a$age

  scn_path <- ts_drive_path("scenario.json")
  res_path <- ts_drive_path("result.json")
  last_seq <- suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% 0L))
  if (is.na(last_seq)) last_seq <- 0L

  had_scenario <- file.exists(scn_path)
  scn <- if (had_scenario) {
    tryCatch(jsonlite::fromJSON(scn_path, simplifyVector = FALSE), error = function(e) NULL)
  } else NULL
  prev_seq <- suppressWarnings(as.integer(.as_chr(scn$seq) %|NA|% NA_integer_))
  same_token <- is.null(scn$session_token) ||
    identical(.as_chr(scn$session_token %|NA|% ""), token)

  removed <- FALSE
  wrote_receipt <- FALSE
  if (had_scenario) {
    unlink(scn_path)
    if (file.exists(scn_path)) {
      return(.ts_tool_err(
        "ABORT_FAILED",
        "Could not remove tools/_drive/scenario.json.",
        "Another process may be holding scenario.json; retry or inspect tools/check_writers.R."))
    }
    removed <- TRUE
    if (!is.na(prev_seq) && prev_seq >= 1L && same_token) {
      receipt <- list(
        protocol      = TS_DRIVE_PROTOCOL,
        session_token = token,
        seq           = prev_seq,
        ack_seq       = prev_seq,
        status        = "aborted",
        reason        = "aborted_by_transcripto_drive_abort_inflight",
        aborted_at    = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
      )
      wrote_receipt <- isTRUE(tryCatch(
        ts_drive_write_json(receipt, res_path),
        error = function(e) FALSE
      ))
    }
  }

  structured <- list(
    aborted          = isTRUE(removed),
    removed_scenario = isTRUE(removed),
    wrote_receipt    = isTRUE(wrote_receipt),
    previous_seq     = if (is.na(prev_seq)) NULL else prev_seq,
    last_seq         = last_seq,
    scenario_file    = "scenario.json",
    result_file      = "result.json",
    rescued_stale    = !isTRUE(a$fresh),
    session = list(
      pid                 = pid,
      started_at          = .ts_clean(started, 40L),
      viewer              = .ts_clean(.as_chr(hb$viewer) %|NA|% "unknown", 40L),
      heartbeat_age_s     = if (is.finite(age)) round(age, 1) else NA_real_,
      heartbeat_timeout_s = ts_drive_hb_timeout(),
      session_token       = "<redacted>"
    )
  )
  msg <- if (isTRUE(removed)) {
    sprintf("abort_inflight: removed scenario.json (previous_seq=%s, pid %s)",
            if (is.na(prev_seq)) "unknown" else as.character(prev_seq), pid)
  } else {
    sprintf("abort_inflight: no scenario.json on wire (last_seq=%d, pid %s)",
            last_seq, pid)
  }
  .ts_tool_ok(structured, msg)
}

# --- 7d. M3a — the PASSIVE, READ-ONLY snapshot tool -------------------------
#
# WHAT M3a IS, AND WHAT IT DELIBERATELY IS NOT.
#   M3a is a PASSIVE observation: it reads the verdict the app ALREADY published
#   (`tools/_drive/result.json`) and projects it through a CLOSED allowlist. It
#   writes nothing, sets no Shiny input, fires no button, arms nothing, and never
#   polls.
#   An ACTIVE snapshot — writing a `snapshot` scenario and waiting for its
#   `ack_seq` — is a DIFFERENT operation (a controlled write plus a wait) and is
#   deliberately NOT here; it belongs to M4, where the synchronous long job makes
#   a fresh snapshot per poll the only honest way to observe progress.
#
# WHY THE RAW PAYLOAD IS NEVER REUSED.
#   The app's `snapshot` object is built for the APP, not for the wire. Measured:
#   `mod_bulk_filter.R` publishes `samples = colnames(counts)` — SAMPLE NAMES, i.e.
#   biological identifiers — and `mod_bulk_de_run.R` publishes `active_contrast`,
#   a user label. `error_state` / `probe_error` are free text that can embed a
#   path. The projection below is therefore built FIELD BY FIELD from an
#   allowlist: a field this code does not name cannot escape, whatever a module
#   starts publishing tomorrow. That is the difference between a projection and a
#   filter.

# Scalar field names that MAY cross the wire, at any level of the module state.
# Anything not listed is dropped and COUNTED — never silently ignored.
.ts_snapshot_module_allow <- c(
  # counters
  "n_genes", "n_samples", "n_contrasts", "n_padj_finite", "n_significant",
  "n_results", "has_data", "bypass", "ready",
  # bounded scalars
  "elapsed_s", "seq",
  # short enums / fixed strings (sanitised and truncated below)
  "status", "state", "module", "action", "convention", "probe_error",
  # per-step outcomes of the SC auto-pipeline, read INSIDE the `steps` slot.
  # Five states, no free text: `ran` / `skipped` (not selected) / `ignored`
  # (selected, attempted, declined by the pipeline's own size guard) / `error`
  # (selected, no result). The distinction is the whole point — collapsing
  # `ignored` into `ran` would claim a computation that never happened.
  "mapping", "qc", "norm", "pca", "clusters", "umap", "tsne", "singler",
  "markers", "pathway", "correlation", "trajectory",
  # Slice 4 — the bulk_wgcna probe: `ready` declares stage-2 READABILITY (the
  # power analysis has run), `chosen_power`/`chosen_r2` are the retained
  # soft-threshold, `modules_power` the power the build actually ran at (it
  # can differ: the override), `n_modules` the module count. All scalars;
  # the VST matrix and the module colours never travel.
  "chosen_power", "chosen_r2", "n_modules", "modules_power"
)

# SLOT names that may be opened and recursed into. The measured shape of
# `bulk_filter`'s probe is `list(filtered_counts = list(...), vst_mat = list(...))`
# — its top level is slot NAMES, not counters — so without this the whole module
# would project to nothing. The set is CLOSED on purpose: a slot a module starts
# publishing is a disclosure decision, not a side effect. `steps` is the SC
# auto-pipeline's per-step record — scalars only, one level deep.
.ts_snapshot_slot_allow <- c("filtered_counts", "vst_mat", "steps")

# Bounds. Every one is enforced below and echoed in `redaction.limits`.
# max_modules = 10: the Bulk pattern action is the tenth drivable module, and a
# smaller cap would silently truncate a runnable module out of snapshots.
.ts_snapshot_max_modules <- 10L
.ts_snapshot_max_fields  <- 12L
.ts_snapshot_max_depth   <- 2L
.ts_snapshot_max_string  <- 120L
.ts_snapshot_max_bytes   <- 8192L

# F2 (2026-10-06): the vocabulary branch's own bound. The APP empties a choice
# list beyond TS_DRIVE_VOCAB_MAX_CHOICES (4096) rather than truncate; this
# server cap is FAR below that, so a genuinely huge published list IS truncated
# here — which is exactly why the truncation is DISCLOSED (truncated flag +
# dropped count), never silent. Measured real vocabularies (condition columns,
# group levels, gene-set sources) sit in the tens; 64 leaves orders of
# magnitude of headroom while bounding the wire.
.ts_vocab_max_choices <- 64L

#' A scalar we are willing to publish: length 1, never NA, never non-finite.
.ts_snapshot_scalar <- function(x) {
  if (is.null(x) || length(x) != 1L) return(FALSE)
  if (is.logical(x)) return(!is.na(x))
  if (is.numeric(x)) return(is.finite(x))
  if (is.character(x)) return(!is.na(x))
  FALSE
}

#' Project ONE module's published VOCABULARY block (F2, 2026-10-06).
#'
#' The module projector below keeps SCALARS only, so the app-published
#' `vocabulary` list used to fall on the floor at every read surface — while
#' `set_inputs` demanded `{index, vocab_rev}` keyed on that very vocabulary.
#' This branch is its read half. Rules, in order:
#'   * CLOSED key set: only `TS_DRIVE_VOCABULARY_KEYS[[module]]` (+ `vocab_rev`,
#'     `vocab_error`) is read; anything else is a DROPPED-FIELD COUNT, never a
#'     leak.
#'   * D1 verbatim guard on every choice: a refused choice (path-like, control
#'     chars, over the cell cap) lands JSON `null` AT ITS POSITION — the index
#'     the agent computes must stay aligned with the app's real widget choices.
#'     Refusal count folds into `dropped_field_count`.
#'   * BOUNDS: the choice list is capped at `.ts_vocab_max_choices` — truncate
#'     AND disclose (`truncated`), never a silent cut. `vocab_rev` always
#'     travels as an integer: it is the pin `set_inputs` validates against.
#'   * The app's own `vocab_error` (its empty-list fail-closed marker) passes
#'     through, cleaned.
#'
#' PURE. Returns NULL when the block is absent or the module declares no
#' vocabulary, so the caller falls through to the scalar path.
#'
#' @return list(value = named list, dropped = integer, truncated = logical)
.ts_project_vocabulary <- function(vocab, module) {
  keys <- TS_DRIVE_VOCABULARY_KEYS[[module]]
  if (!is.list(vocab) || !length(vocab) || is.null(keys)) return(NULL)
  out <- list(); dropped <- 0L; truncated <- FALSE
  keep <- c(keys, "vocab_rev", "vocab_error")
  dropped <- dropped + length(setdiff(names(vocab), keep))
  vocab <- vocab[intersect(keep, names(vocab))]
  for (k in keys) {
    v <- vocab[[k]]
    if (is.null(v)) next
    v <- as.character(v)
    if (length(v) > .ts_vocab_max_choices) {
      dropped <- dropped + (length(v) - .ts_vocab_max_choices)
      v <- v[seq_len(.ts_vocab_max_choices)]
      truncated <- TRUE
    }
    g <- if (length(v)) ts_drive_verbatim_guard(v) else character(0)
    dropped <- dropped + sum(is.na(g))
    out[[k]] <- g
  }
  if (!is.null(vocab$vocab_rev)) {
    out$vocab_rev <- suppressWarnings(as.integer(vocab$vocab_rev))
  }
  if (!is.null(vocab$vocab_error)) {
    out$vocab_error <- .ts_clean(as.character(vocab$vocab_error), 200L)
  }
  list(value = out, dropped = dropped, truncated = truncated)
}

#' Project ONE module's published state through the closed allowlist.
#'
#' Recurses at most `.ts_snapshot_max_depth` levels (the measured shape is
#' `list(<slot> = list(n_genes, n_samples, samples))`) and keeps SCALARS only.
#' A vector (`samples`), a matrix, or anything deeper is DROPPED — except the
#' module's own top-level `vocabulary` block, which `.ts_project_vocabulary()`
#' projects by ITS rule when the module declares one (F2): the branch is keyed
#' on the module NAME, so a vocabulary nested inside a slot is still a drop.
#'
#' @return list(value = named list, dropped = integer, truncated = logical)
.ts_snapshot_project_module <- function(state, module = NULL, depth = 1L) {
  out <- list(); dropped <- 0L; truncated <- FALSE
  if (!is.list(state)) return(list(value = out, dropped = 1L, truncated = FALSE))
  nms <- names(state)
  for (i in seq_along(nms)) {
    if (length(out) >= .ts_snapshot_max_fields) { dropped <- dropped + 1L; next }
    nm <- nms[[i]]
    v <- state[[i]]
    if (identical(nm, "vocabulary") && !is.null(module) && is.list(v)) {
      pv <- .ts_project_vocabulary(v, module)
      if (!is.null(pv)) {
        dropped <- dropped + pv$dropped
        truncated <- truncated || pv$truncated
        if (length(pv$value)) out[[nm]] <- pv$value
        next
      }
    }
    if (.ts_snapshot_scalar(v)) {
      if (!nm %in% .ts_snapshot_module_allow) { dropped <- dropped + 1L; next }
      if (is.character(v)) v <- .ts_clean(v, .ts_snapshot_max_string)
      out[[nm]] <- v
    } else if (is.list(v) && length(v) && depth < .ts_snapshot_max_depth &&
               nm %in% .ts_snapshot_slot_allow) {
      # A SLOT: only the allowlisted scalars INSIDE it are published.
      sub <- .ts_snapshot_project_module(v, depth = depth + 1L)
      dropped <- dropped + sub$dropped
      truncated <- truncated || isTRUE(sub$truncated)
      if (length(sub$value)) out[[nm]] <- sub$value
    } else {
      dropped <- dropped + 1L
    }
  }
  list(value = out, dropped = dropped, truncated = truncated)
}

#' The bounded, redacted projection of `result.json`'s `snapshot`.
#'
#' @return list(object, modules, dropped, truncated)
.ts_project_snapshot <- function(snap, active_module = NULL) {
  object <- list(has_data = FALSE, object_class = NULL, n_genes = NULL,
                 n_samples = NULL, error_state = NULL)
  modules <- list(); dropped <- 0L; truncated <- FALSE

  if (is.list(snap)) {
    object$has_data     <- isTRUE(snap$has_data)
    object$object_class <- .ts_clean(.as_chr(snap$object_class) %|NA|% "", 40L)
    object$n_genes      <- suppressWarnings(as.integer(.as_chr(snap$n_genes) %|NA|% NA_integer_))
    object$n_samples    <- suppressWarnings(as.integer(.as_chr(snap$n_samples) %|NA|% NA_integer_))
    object$error_state  <- .ts_clean(.as_chr(snap$error_state) %|NA|% "", 60L)

    mods <- snap$modules
    if (is.list(mods) && length(mods)) {
      # CLOSED set: a module name this server does not know is not published.
      known <- intersect(names(mods), TS_DRIVE_MODULES)
      dropped <- dropped + length(setdiff(names(mods), TS_DRIVE_MODULES))
      if (length(known) > .ts_snapshot_max_modules) {
        # B6/I6: prioritize the active module so it is never dropped by cap.
        if (!is.null(active_module) && length(active_module) == 1L &&
            !is.na(active_module) && nzchar(active_module) &&
            active_module %in% known) {
          known <- c(active_module, setdiff(known, active_module))
        }
        dropped <- dropped + (length(known) - .ts_snapshot_max_modules)
        known <- known[seq_len(.ts_snapshot_max_modules)]
        truncated <- TRUE
      }
      for (k in known) {
        # F2: the module NAME rides along — the vocabulary branch is keyed on
        # TS_DRIVE_VOCABULARY_KEYS[[module]] and must not fire for a nested
        # namesake inside a slot.
        pm <- .ts_snapshot_project_module(mods[[k]], module = k)
        dropped <- dropped + pm$dropped
        truncated <- truncated || isTRUE(pm$truncated)
        if (length(pm$value)) modules[[k]] <- pm$value
      }
    }
  }

  # Hard byte cap. Module detail is dropped rather than allowed to grow: the
  # object summary is what an agent polls for, and it must always fit.
  bytes <- nchar(.ts_json(list(object = object, modules = modules)), type = "bytes")
  if (bytes > .ts_snapshot_max_bytes && length(modules)) {
    dropped <- dropped + length(modules)
    modules <- list()
    truncated <- TRUE
  }
  list(object = object, modules = modules, dropped = dropped, truncated = truncated)
}

#' The disclosure contract, published WITH the answer so a reader can audit it.
.ts_redaction_note <- function(dropped, truncated) {
  list(
    policy = "snapshot-allowlist-v1",
    dropped_field_count = as.integer(dropped),
    truncated = isTRUE(truncated),
    limits = list(max_modules = .ts_snapshot_max_modules,
                  max_fields_per_module = .ts_snapshot_max_fields,
                  max_depth = .ts_snapshot_max_depth,
                  max_string_chars = .ts_snapshot_max_string,
                  max_output_bytes = .ts_snapshot_max_bytes),
    never_published = c("sample names", "gene names", "spot or cell IDs",
                        "coordinates", "cluster labels", "matrices",
                        "session token", "pid", "started_at",
                        "absolute paths", "raw log text")
  )
}

#' A DERIVED correlation id for the live session.
#'
#' Deliberately NOT a cryptographic primitive: it exists so two observations can
#' be correlated, and so an agent can PIN the session it inspected, without this
#' server ever publishing `pid`, `started_at` or the token. Bounded 31-bit
#' accumulators keep the arithmetic exact in doubles.
.ts_session_id <- function(pid, started_at, token) {
  b <- utf8ToInt(paste(pid, started_at, token, sep = "|"))
  h1 <- 5381; h2 <- 52711
  for (x in b) {
    h1 <- (h1 * 33 + x) %% 2147483647
    h2 <- (h2 * 65599 + x) %% 2147483647
  }
  sprintf("%08x%08x", as.integer(h1), as.integer(h2))
}

#' DSTV-1 (A3, fiche :63) — the passive channel's business_state scalars.
#'
#' Reads tools/_drive/state.json (READ-ONLY) and returns the five fiche-frozen
#' scalars under the SAME closed coercion the producer emits: `has_data` /
#' `deconv_done` logical, `object_class` character, `n_elements` /
#' `n_clusters` numeric, unknowns NULL. The redaction policy is unchanged:
#' scalars only, closed shape, no projection widened (README.md:77-82); the
#' state document itself is a declaration, so `completion_verified` stays
#' FALSE upstream of any caller (caveat O11, mcp_server.R:2871-2873).
.ts_dstv1_passive_business_state <- function() {
  st <- tryCatch(ts_drive_read_state(), error = function(e) NULL)
  bs <- if (!is.null(st) && is.list(st$business_state)) st$business_state else list()
  oc <- tryCatch(as.character(bs$object_class)[1], error = function(e) NA_character_)
  ne <- tryCatch(suppressWarnings(as.numeric(bs$n_elements)[1]), error = function(e) NA_real_)
  nc <- tryCatch(suppressWarnings(as.numeric(bs$n_clusters)[1]), error = function(e) NA_real_)
  list(
    has_data     = isTRUE(bs$has_data),
    object_class = if (!is.na(oc) && nzchar(oc)) oc else NULL,
    n_elements   = if (!is.na(ne) && is.finite(ne)) ne else NULL,
    n_clusters   = if (!is.na(nc) && is.finite(nc)) nc else NULL,
    deconv_done  = isTRUE(bs$deconv_done)
  )
}

.ts_tool_snapshot <- function(expect = NULL) {
  s <- .ts_session()
  if (!s$ok) return(s$result)
  hb <- s$hb

  sid <- .ts_session_id(.as_chr(hb$pid), .as_chr(hb$started_at),
                        .as_chr(hb$session_token))

  # Optional pin, on the M2 pattern: an ASSERTION, never a source.
  if (!is.null(expect) && !is.null(expect$session_id)) {
    want <- .as_chr(expect$session_id)
    if (is.na(want) || !identical(want, sid)) {
      return(.ts_tool_err(
        "SESSION_MISMATCH",
        "The live session's derived id does not match the pinned value.",
        "The session you observed is gone; re-read transcripto_drive_status."))
    }
  }

  session <- list(
    session_id          = sid,
    viewer              = .ts_clean(.as_chr(hb$viewer) %|NA|% "unknown", 40L),
    armed               = isTRUE(hb$armed),
    identity_ok         = TRUE,
    fresh               = TRUE,
    heartbeat_age_s     = if (is.finite(s$age)) round(s$age, 1) else NA_real_,
    heartbeat_timeout_s = ts_drive_hb_timeout(),
    last_seq            = suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% NA_integer_))
  )

  res <- ts_drive_read_result()
  if (is.null(res)) {
    # An ABSENT verdict is an EMPTY observation, not a failure — and it is STALE
    # by definition: nothing has been published for this session yet.
    return(.ts_tool_ok(
      list(
        present        = FALSE,
        protocol       = TS_DRIVE_PROTOCOL,
        session        = session,
        observation    = list(
          ack_seq = NULL, age_s = NULL, stale = TRUE, non_terminal = TRUE,
          stale_reason = "no verdict has been published for this session"),
        protocol_state = list(status = NULL, terminal = FALSE, acknowledged = FALSE),
        business_state = c(
          list(
            active_module = NULL, completion_verified = FALSE,
            note = "no verdict published yet; nothing to observe"),
          # DSTV-1 (A3, trou T3 — le site même de l'aveuglement mesuré) : la
          # voie passive (state.json) enrichit le business_state ; sous policy
          # de rédaction inchangée (fiche :63, scalaires clos uniquement).
          .ts_dstv1_passive_business_state()),
        object         = list(has_data = FALSE, object_class = NULL, n_genes = NULL,
                              n_samples = NULL, error_state = NULL),
        modules        = list(),
        redaction      = .ts_redaction_note(0L, FALSE)
      ),
      sprintf("drive snapshot: no verdict yet (session %s)", sid)))
  }

  rproto <- .as_chr(res$protocol)
  if (is.na(rproto) || !identical(rproto, TS_DRIVE_PROTOCOL)) {
    return(.ts_tool_err(
      "INVALID_PROTOCOL",
      sprintf("result.json declares protocol '%s'; expected '%s'.",
              .ts_clean(rproto %|NA|% "(absent)"), TS_DRIVE_PROTOCOL),
      "The verdict was written by a different build."))
  }

  applied <- .ts_parse_iso(res$applied_at)
  if (is.na(applied)) {
    return(.ts_tool_err(
      "READ_FAILED",
      "result.json has no parseable applied_at, so its session cannot be established.",
      "A verdict without a timestamp cannot be attributed to the live session."))
  }
  started <- .ts_parse_iso(hb$started_at)
  if (!is.na(started) && applied < started) {
    return(.ts_tool_err(
      "RESULT_SESSION_MISMATCH",
      "result.json predates the live session: it is a leftover verdict.",
      "Compare (pid, started_at) before trusting any verdict.",
      detail = list(no_verdict_yet = TRUE, leftover_from_previous_session = TRUE)))
  }

  status   <- .ts_clean(.as_chr(res$status) %|NA|% "", 40L)
  terminal <- tryCatch(isTRUE(ts_drive_status_terminal(status)), error = function(e) FALSE)
  age_s    <- as.numeric(difftime(Sys.time(), applied, units = "secs"))
  timeout  <- ts_drive_hb_timeout()

  # STALENESS — what a passive read CAN know, and nothing more. Two independent
  # reasons, both derived from the files themselves:
  #   * the verdict is explicitly NON-TERMINAL (`applied` / `running`), so it
  #     does not describe a settled state;
  #   * the verdict is older than the heartbeat timeout, so it may predate the
  #     session's current state.
  # It deliberately does NOT consult `ts_drive_job_busy()`: the job lives in the
  # APP's process, so from THIS process that call is a constant FALSE — the same
  # silent lie as `ts_drive_arm_state()`.
  stale_reasons <- character(0)
  non_term <- !terminal
  aged <- is.finite(age_s) && age_s > timeout
  if (non_term) {
    stale_reasons <- c(stale_reasons,
                       sprintf("the verdict is not terminal (status '%s')", status))
  }
  if (aged) {
    stale_reasons <- c(stale_reasons, sprintf(
      "the verdict is %.1f s old, beyond the %s s heartbeat timeout", age_s, timeout))
  }
  stale <- length(stale_reasons) > 0L
  stale_kind <- if (non_term && aged) {
    "both"
  } else if (non_term) {
    "non_terminal"
  } else if (aged) {
    "verdict_aged_session_live"
  } else {
    NULL
  }

  active_mod <- .ts_clean(.as_chr(res$active_module) %|NA|% "", 40L)
  proj <- .ts_project_snapshot(res$snapshot, active_module = active_mod)
  errs <- if (is.null(res$errors)) list() else as.list(res$errors)
  warns <- if (is.null(res$warnings)) list() else as.list(res$warnings)
  passive_bs <- .ts_dstv1_passive_business_state()
  state_conflict <- !identical(isTRUE(passive_bs$has_data), isTRUE(proj$object$has_data))

  structured <- list(
    present  = TRUE,
    protocol = TS_DRIVE_PROTOCOL,
    session  = session,
    observation = list(
      ack_seq      = suppressWarnings(as.integer(.as_chr(res$ack_seq) %|NA|% NA_integer_)),
      age_s        = if (is.finite(age_s)) round(age_s, 1) else NULL,
      stale        = stale,
      stale_kind   = stale_kind,
      session_alive = if (isTRUE(s$pid_alive)) TRUE else isTRUE(.ts_pid_alive(hb$pid)),
      non_terminal = !terminal,
      stale_reason = if (length(stale_reasons)) paste(stale_reasons, collapse = "; ") else NULL
    ),
    # PROTOCOL state and BUSINESS state are published as two SEPARATE objects on
    # purpose: a protocol acknowledgement is not a business outcome, and merging
    # them is exactly how `done` came to be read as "the pipeline finished".
    protocol_state = list(
      status       = status,
      terminal     = terminal,
      acknowledged = TRUE
    ),
    business_state = c(
      list(
        active_module       = active_mod,
        completion_verified = FALSE,
        state_conflict      = state_conflict,
        note = paste0("M3a is a PASSIVE read of a published verdict: it cannot verify ",
                      "that any pipeline finished. `terminal` is a statement about the ",
                      "PROTOCOL, not about the analysis.")),
      # DSTV-1 (A3) : les scalaires passifs enrichissent aussi le cas verdict.
      passive_bs
    ),
    errors         = lapply(utils::head(errs, 5L), .ts_clean, max_chars = 200L),
    warnings       = lapply(utils::head(warns, 5L), .ts_clean, max_chars = 200L),
    errors_total   = length(errs),
    warnings_total = length(warns),
    object    = proj$object,
    modules   = proj$modules,
    redaction = .ts_redaction_note(proj$dropped, proj$truncated)
  )

  .ts_tool_ok(structured, sprintf(
    "drive snapshot: status=%s terminal=%s stale=%s modules=%d",
    status, terminal, stale, length(proj$modules)))
}

# --- 7e. M3b — the controlled `set_inputs` tool -----------------------------
#
# WHAT M3b IS.
#   It writes ONE `scenario.json` with `action = "set_inputs"` through the
#   drive's OWN atomic writer, then STOPS. It clicks nothing, runs no action,
#   waits for nothing, and never touches a Shiny input directly: the app's
#   poller applies the scenario on its next tick, and only while armed. The
#   answer is therefore an ACKNOWLEDGEMENT OF A WRITE — never a claim that an
#   input was applied.
#
# WHY A VALUE SCHEMA EXISTS HERE AT ALL.
#   The app's allowlist (`TS_DRIVE_ALLOWLIST`, reused from `R/core/` at boot)
#   says WHICH inputs exist and their widget `kind`, but it does NOT constrain
#   the VALUE. Measured (M3 audit, finding F-A): `updateSelectInput(selected =
#   <not a choice>)` does not raise, so the app answers `applied` for an input
#   that never changed. M3b closes that by validating the value HERE, BEFORE
#   anything is written.
#
# WHY FIVE ALLOWLISTED INPUTS WERE DELIBERATELY NOT EXPOSED — AND HOW SLICE 3
# EXPOSES THEM WITHOUT RE-OPENING THE HOLE.
#   `condition_col`, `covariates`, `group_ref`, `group_target` take their value
#   domain from the LIVE session's metadata, and `scores_source` from
#   `bulk_gene_set_choices()`. This server cannot read either, so it cannot
#   honour "reject unsupported values" for them — and exposing an input whose
#   domain we cannot check would re-open exactly the hole this tool closes.
#   SLICE 3 closes it differently: the app PUBLISHES the domain (its state
#   probe carries a `vocabulary` block with a monotone `vocab_rev`), and the
#   wire value becomes an INTEGER INDEX into that published list — never the
#   raw name (D1: the choices are verbatim, the address is structural). The
#   server validates 1..N against the published vocabulary of the moment and
#   refuses INPUT_NOT_READY / VOCAB_STALE / INDEX_OUT_OF_RANGE; the app
#   resolves the index into ITS OWN choices at apply time and re-checks. A raw
#   string for these ids is refused HERE — the indexed surface is the agent's;
#   the app's own internal path still accepts names.

# --- the value schema (server-side policy, cross-checked against the app) ----
# `min`/`max` are GENEROUS server-side bounds, not an app contract: they exist
# to reject nonsense, not to second-guess a legitimate analysis setting.
TS_MCP_INPUT_SCHEMA <- list(
  # ── import_bulk ──────────────────────────────────────────────────────────
  "import_bulk-bulk_import_mode"    = list(type = "enum", values = c("merged_matrix", "per_sample")),
  "import_bulk-counts_format"       = list(type = "enum", values = c("rows", "cols")),
  "import_bulk-counts_has_header"   = list(type = "boolean"),
  "import_bulk-counts_has_rownames" = list(type = "boolean"),
  "import_bulk-metadata_has_header" = list(type = "boolean"),
  "import_bulk-metadata_has_rownames" = list(type = "boolean"),
  "import_bulk-ps_fill_zero"        = list(type = "boolean"),
  "import_bulk-infer_delimiter"     = list(type = "text", max_chars = 16L),
  "import_bulk-project_name"        = list(type = "text", max_chars = 120L),
  "import_bulk-multi_label"         = list(type = "text", max_chars = 120L),
  "import_bulk-min_counts"          = list(type = "number", min = 0, max = 1e7),
  "import_bulk-ps_dup_threshold"    = list(type = "number", min = 0, max = 1),
  # ── bulk_de (the four metadata-driven selects ARE here since Slice 3 —
  #    by INDEX against the app's published vocabulary) ─────────────────────
  "bulk-de-condition_col"           = list(type = "index"),
  "bulk-de-covariates"              = list(type = "index_list", max_items = 8L, allow_empty = TRUE),
  "bulk-de-group_ref"               = list(type = "index"),
  "bulk-de-group_target"            = list(type = "index"),
  "bulk-de-de_engine"               = list(type = "enum", values = c("deseq2", "edger", "limma", "generic_omics", "mnar")),
  "bulk-de-shrink_lfc"              = list(type = "boolean"),
  "bulk-de-lfc_thresh"              = list(type = "number", min = -100, max = 100),
  "bulk-de-padj_thresh"             = list(type = "number", min = 0, max = 1),
  "bulk-de-heatmap_top_n"           = list(type = "number", min = 1, max = 1000, integer = TRUE),
  # ── bulk_filter ──────────────────────────────────────────────────────────
  "bulk-filter-min_count"           = list(type = "number", min = 0, max = 1e7),
  "bulk-filter-min_samples"         = list(type = "number", min = 0, max = 1e6, integer = TRUE),
  "bulk-filter-min_count_per_sample" = list(type = "number", min = 0, max = 1e6),
  # ── bulk_pathways (scores_source exposed since Slice 3, by INDEX) ────────
  "bulk-pathways-scores_source"     = list(type = "index"),
  "bulk-pathways-enrich_mode"       = list(type = "enum", values = c("ora", "gsea")),
  "bulk-pathways-pathway_source"    = list(type = "enum", values = c("up", "down", "all_sig", "manual")),
  "bulk-pathways-pathway_db"        = list(type = "enum", values = c("GOBP", "KEGG", "Reactome")),
  "bulk-pathways-pathway_org"       = list(type = "enum", values = c("human", "mouse")),
  "bulk-pathways-pathway_pval"      = list(type = "number", min = 0, max = 1),
  "bulk-pathways-scores_org"        = list(type = "enum", values = c("human", "mouse")),
  "bulk-pathways-scores_method"     = list(type = "enum", values = c("ssgsea", "gsva", "plage", "zscore")),
  "bulk-pathways-scores_min_size"   = list(type = "number", min = 1, max = 100000, integer = TRUE),
  "bulk-pathways-scores_max_size"   = list(type = "number", min = 1, max = 100000, integer = TRUE),
  # ── bulk_wgcna (Slice 4) — the two stage widgets, plus the ONE
  #    session-derived select addressed by INDEX ─────────────────────────────
  # `wgcna_power_override` ABSENT means "power kept at step 1" (the UI's own
  # empty-input semantics): the field is simply not sent, the app then reads
  # its default. There is no null sentinel on the wire — absence IS the
  # honest encoding of the UI's empty input.
  "bulk-wgcna-wgcna_n_genes"        = list(type = "number", min = 2000, max = 5000, integer = TRUE),
  "bulk-wgcna-wgcna_power_override" = list(type = "number", min = 1, max = 20, integer = TRUE),
  "bulk-wgcna-wgcna_traits"         = list(type = "index_list", max_items = 32L, allow_empty = TRUE),
  # ── spatial (DSTV-2 B1, 2026-10-31) — the five declared viz inputs ─────────
  # Measured in modules/spatial/mod_spatial_viz.R (ids `spatial-viz-*`, nested
  # module): `color_by` has a STATIC domain (the UI's own choices, :24-28) so it
  # is exposed as `enum` — the raw string is the wire shape, exactly the fiche
  # criterion #3 payload {color_by: "cluster"}; `gene` (:47, choices NULL until
  # data, updated :849) and `deconv_celltype` (:78 uiOutput, :963-966) are
  # SESSION-DERIVED, so they follow the Slice-3 doctrine and are exposed BY
  # INDEX against the app's published vocabulary (TS_DRIVE_SESSION_INPUTS);
  # the two sliders carry the MEASURED widget bounds (:90 1-20 step 1,
  # :91 0.1-1), the same convention as the wgcna entries above.
  "spatial-viz-color_by"        = list(type = "enum", values = c("qc", "cluster", "deconv", "niche", "gene")),
  "spatial-viz-gene"            = list(type = "index"),
  "spatial-viz-deconv_celltype" = list(type = "index"),
  "spatial-viz-pt_radius"       = list(type = "number", min = 1, max = 20, integer = TRUE),
  "spatial-viz-pt_opacity"      = list(type = "number", min = 0.1, max = 1)
)

# Payload bounds.
TS_MCP_MAX_INPUTS        <- 24L
TS_MCP_MAX_PAYLOAD_BYTES <- 4096L

#' Cross-check the value schema against the APP's own allowlist.
#'
#' The schema is a SECOND table, so it can drift. This makes the drift
#' detectable instead of silent: every id must exist in `TS_DRIVE_ALLOWLIST`,
#' its `type` must match the widget `kind`, and a BUTTON must never be settable.
#' Returns `character(0)` when consistent. Surfaced by `--check`.
.ts_mcp_schema_problems <- function() {
  problems <- character(0)
  for (id in names(TS_MCP_INPUT_SCHEMA)) {
    e <- ts_drive_allowlist_get(id)
    if (is.null(e)) {
      problems <- c(problems, sprintf("%s: not in TS_DRIVE_ALLOWLIST", id)); next
    }
    sch <- TS_MCP_INPUT_SCHEMA[[id]]
    # Slice 3: a `select` may be exposed as `enum` (static domain) or as
    # `index` / `index_list` (session-derived domain, published vocabulary).
    want <- switch(e$kind,
                   checkbox = "boolean", numeric = "number", text = "text",
                   radio = "enum", select = c("enum", "index", "index_list"),
                   button = "FORBIDDEN", "?")
    if (identical(want, "FORBIDDEN")) {
      problems <- c(problems, sprintf("%s: is a BUTTON and must never be settable", id))
    } else if (!identical(sch$type, want) &&
               !(length(want) > 1L && sch$type %in% want)) {
      problems <- c(problems, sprintf("%s: schema type '%s' != widget kind '%s' (expects '%s')",
                                      id, sch$type, e$kind, paste(want, collapse = "|")))
    }
    if (identical(sch$type, "enum") && !length(sch$values)) {
      problems <- c(problems, sprintf("%s: enum with no values", id))
    }
    if (sch$type %in% c("index", "index_list") && length(sch$values)) {
      problems <- c(problems, sprintf("%s: an indexed input carries no static values — its domain is the app's published vocabulary", id))
    }
    if (identical(sch$type, "index_list") &&
        (!is.numeric(sch$max_items) || sch$max_items < 1L)) {
      problems <- c(problems, sprintf("%s: index_list without a max_items bound", id))
    }
    if (identical(sch$type, "number") &&
        (!is.numeric(sch$min) || !is.numeric(sch$max) || sch$min > sch$max)) {
      problems <- c(problems, sprintf("%s: number without a valid min/max", id))
    }
    if (identical(sch$type, "text") && (!is.numeric(sch$max_chars) || sch$max_chars < 1L)) {
      problems <- c(problems, sprintf("%s: text without max_chars", id))
    }
  }
  problems
}

#' Input ids the app allows but M3b does NOT expose. Named, never silent.
.ts_mcp_not_exposed <- function() {
  all_ids <- names(TS_DRIVE_ALLOWLIST)
  settable <- all_ids[vapply(all_ids, function(id) {
    e <- ts_drive_allowlist_get(id)
    !is.null(e) && !identical(e$kind, "button")
  }, logical(1))]
  setdiff(settable, names(TS_MCP_INPUT_SCHEMA))
}

#' Validate ONE value against its schema. Never throws, never echoes the value.
#' @return list(ok, reason)
.ts_input_value_ok <- function(id, value) {
  sch <- TS_MCP_INPUT_SCHEMA[[id]]
  if (is.null(sch)) return(list(ok = FALSE, reason = "no value schema for this input"))
  v <- value
  # Slice 3 — the INDEXED shapes. The wire value is an object
  # `{index, vocab_rev}`: `index` is the position in the app's PUBLISHED
  # vocabulary (1-based; a vector of DISTINCT positions for `index_list`),
  # `vocab_rev` the revision the caller pinned from its last observation. Only
  # the SHAPE is checked here — the vocabulary itself (ready / stale / range)
  # is checked against result.json by the tool, which is where that state
  # lives. The value is never echoed, in any refusal.
  if (sch$type %in% c("index", "index_list")) {
    if (!is.list(v) || is.null(names(v)) ||
        !setequal(names(v), c("index", "vocab_rev"))) {
      return(list(ok = FALSE, reason = paste0(
        "must be an object `{index, vocab_rev}`: `index` is the position in ",
        "the app's published vocabulary, `vocab_rev` the revision pinned from ",
        "the last observation (a raw string is refused — this input is ",
        "addressed by index since Slice 3)")))
    }
    rvr <- suppressWarnings(as.integer(v$vocab_rev))
    if (length(rvr) != 1L || is.na(rvr) || rvr < 0L) {
      return(list(ok = FALSE, reason = "`vocab_rev` must be one non-negative integer"))
    }
    idx <- tryCatch(suppressWarnings(as.numeric(v$index)), error = function(e) NA_real_)
    # Slice 4 (2026-10-05): an EMPTY index list is a valid shape when the
    # entry declares allow_empty — the generic scalar check below would refuse
    # it before the index_list branch ever ran (a latent Slice 3 gap: an
    # empty `bulk-de-covariates` passed neither the shape check nor the
    # apply-time resolution it was promised). The domain state (empty vs
    # populated vocabulary) stays the tool's business.
    if (!length(idx) && identical(sch$type, "index_list") && isTRUE(sch$allow_empty)) {
      return(list(ok = TRUE, reason = NULL))
    }
    if (!length(idx) || any(is.na(idx)) || any(!is.finite(idx)) || any(idx < 1)) {
      return(list(ok = FALSE, reason = "`index` must be one integer >= 1 (or a list of them)"))
    }
    if (any(idx != trunc(idx))) {
      return(list(ok = FALSE, reason = "`index` must be integer(s)"))
    }
    if (identical(sch$type, "index") && length(idx) != 1L) {
      return(list(ok = FALSE, reason = "`index` must be exactly one integer"))
    }
    if (identical(sch$type, "index_list")) {
      if (!isTRUE(sch$allow_empty) && !length(idx)) {
        return(list(ok = FALSE, reason = "`index` must not be empty"))
      }
      if (length(idx) > (sch$max_items %||% 8L)) {
        return(list(ok = FALSE, reason = sprintf(
          "`index` carries %d positions; the declared maximum is %d",
          length(idx), sch$max_items %||% 8L)))
      }
      if (any(duplicated(idx))) {
        return(list(ok = FALSE, reason = "`index` positions must be distinct"))
      }
    }
    return(list(ok = TRUE, reason = NULL))
  }
  if (is.list(v) || length(v) != 1L) {
    return(list(ok = FALSE, reason = "must be a single scalar"))
  }
  if (identical(sch$type, "boolean")) {
    if (!is.logical(v) || is.na(v)) return(list(ok = FALSE, reason = "must be true or false"))
    return(list(ok = TRUE, reason = NULL))
  }
  if (identical(sch$type, "number")) {
    n <- suppressWarnings(as.numeric(v))
    if (is.na(n) || !is.finite(n)) return(list(ok = FALSE, reason = "must be a finite number"))
    if (isTRUE(sch$integer) && n != trunc(n)) return(list(ok = FALSE, reason = "must be an integer"))
    if (n < sch$min || n > sch$max) {
      return(list(ok = FALSE, reason = sprintf("out of the accepted range [%s, %s]", sch$min, sch$max)))
    }
    return(list(ok = TRUE, reason = NULL))
  }
  if (identical(sch$type, "text")) {
    if (!is.character(v) || is.na(v)) return(list(ok = FALSE, reason = "must be a string"))
    if (nchar(v) > sch$max_chars) {
      return(list(ok = FALSE, reason = sprintf("longer than %d characters", sch$max_chars)))
    }
    # Control characters via code point, so the source carries no escape sequence.
    if (grepl(intToUtf8(10L), v, fixed = TRUE) || grepl(intToUtf8(13L), v, fixed = TRUE)) {
      return(list(ok = FALSE, reason = "must not contain a line break"))
    }
    return(list(ok = TRUE, reason = NULL))
  }
  if (identical(sch$type, "enum")) {
    if (!is.character(v) || is.na(v)) return(list(ok = FALSE, reason = "must be a string"))
    if (!v %in% sch$values) {
      return(list(ok = FALSE,
                  reason = sprintf("must be one of: %s", paste(sch$values, collapse = ", "))))
    }
    return(list(ok = TRUE, reason = NULL))
  }
  list(ok = FALSE, reason = "unsupported schema type")
}

#' Validate ONE indexed input against the vocabulary the app PUBLISHED.
#'
#' result.json is the only view of the session's domain this server has, and
#' the snapshot's `vocabulary` block is that view. The check is exactly the
#' mirror of the app's apply-time re-check (`ts_drive_resolve_session_inputs`)
#' — same three states, same order — so a refusal here is never contradicted
#' later: at worst the app re-derives the same refusal from fresher state.
#' Counts and revisions are named; the choice NAMES are never echoed here (the
#' published block itself is the agent's source for them).
#' @return list(ok = TRUE) or list(ok = FALSE, code, reason)
.ts_vocabulary_ok <- function(id, module, value) {
  entry <- TS_DRIVE_SESSION_INPUTS[[id]]
  if (is.null(entry)) {
    return(list(ok = FALSE, code = "VALUE_REFUSED", reason = "not a session-derived input"))
  }
  res <- ts_drive_read_result()
  vocab <- NULL
  if (!is.null(res) && !is.null(res$snapshot) &&
      !is.null(res$snapshot$modules) && !is.null(res$snapshot$modules[[module]])) {
    vocab <- res$snapshot$modules[[module]]$vocabulary
  }
  if (is.null(vocab) || !is.list(vocab)) {
    return(list(ok = FALSE, code = "INPUT_NOT_READY", reason = paste0(
      "the app has published no vocabulary for this module — its data is not ",
      "loaded; load it and re-snapshot (transcripto_drive_snapshot refreshes ",
      "result.json)")))
  }
  choices <- vocab[[entry$key]]
  if (is.null(choices) || !length(choices) ||
      (!is.null(vocab$vocab_error) && nzchar(as.character(vocab$vocab_error)))) {
    return(list(ok = FALSE, code = "INPUT_NOT_READY", reason = sprintf(
      "the published domain '%s' is empty (its data is not loaded)", entry$key)))
  }
  rev <- suppressWarnings(as.integer(value$vocab_rev %||% NA_integer_))
  cur <- suppressWarnings(as.integer(vocab$vocab_rev %||% NA_integer_))
  if (length(rev) != 1L || is.na(rev) || length(cur) != 1L || is.na(cur) ||
      rev != cur) {
    return(list(ok = FALSE, code = "VOCAB_STALE", reason = sprintf(
      "payload pins vocabulary revision %s; the session publishes %s — re-snapshot and retry",
      if (length(rev) == 1L && !is.na(rev)) as.character(rev) else "(absent)",
      if (length(cur) == 1L && !is.na(cur)) as.character(cur) else "(absent)")))
  }
  idx <- tryCatch(suppressWarnings(as.integer(value$index)), error = function(e) NA_integer_)
  if (any(idx > length(choices), na.rm = TRUE) || any(is.na(idx))) {
    return(list(ok = FALSE, code = "INDEX_OUT_OF_RANGE", reason = sprintf(
      "index points past the %d published choices", length(choices))))
  }
  list(ok = TRUE)
}

.ts_tool_set_inputs <- function(seq, module, inputs, preserve_data = TRUE, expect = NULL) {
  # A WRITE names its session: the assertion is mandatory and non-wildcard.
  a <- .ts_session_assert(expect, require_assertion = TRUE)
  if (!isTRUE(a$ok)) return(a$error)
  hb <- a$hb; pid <- a$pid; started <- a$started; token <- a$token; age <- a$age

  # --- arm state ------------------------------------------------------------
  # An unarmed session never consumes a scenario, so writing one would be a
  # SILENT no-op. Refuse instead of pretending.
  if (!isTRUE(hb$armed)) {
    return(.ts_tool_err(
      "SESSION_NOT_ARMED",
      "The live session is not armed, so it would never consume this scenario.",
      "Arm it with transcripto_drive_set_armed first; the write would otherwise be a silent no-op."))
  }

  # --- module ---------------------------------------------------------------
  if (!is.character(module) || length(module) != 1L || is.na(module) ||
      !module %in% TS_MCP_SET_INPUT_MODULES) {
    return(.ts_tool_err(
      "MODULE_NOT_ALLOWED",
      sprintf("module '%s' is outside the M3b input allowlist.", .ts_clean(module %|NA|% "(absent)")) ,
      sprintf("Allowed modules: %s.", paste(TS_MCP_SET_INPUT_MODULES, collapse = ", "))))
  }

  # --- C8/I12: enforce preserve_data promise --------------------------------
  if (!isTRUE(preserve_data)) {
    return(.ts_tool_err(
      "PAYLOAD_REFUSED",
      "preserve_data=FALSE is refused by design in this grade.",
      "Omit preserve_data or pass preserve_data=TRUE."))
  }

  # --- inputs shape ---------------------------------------------------------
  if (!is.list(inputs) || !length(inputs)) {
    return(.ts_tool_err("PAYLOAD_REFUSED", "`inputs` must be a non-empty object.",
                        "Provide at least one allowlisted inputId."))
  }
  if (length(inputs) > TS_MCP_MAX_INPUTS) {
    return(.ts_tool_err(
      "PAYLOAD_TOO_LARGE",
      sprintf("`inputs` carries %d entries; the limit is %d.", length(inputs), TS_MCP_MAX_INPUTS),
      "Split the write into several scenarios."))
  }
  if (is.null(names(inputs)) || any(!nzchar(names(inputs)))) {
    return(.ts_tool_err("PAYLOAD_REFUSED", "Every entry of `inputs` must be named by its inputId.",
                        "An unnamed entry cannot be validated."))
  }

  # --- per-field validation (BEFORE anything is written) --------------------
  # Each refusal is classified so the caller gets a PRECISE code, and the
  # per-field reasons travel in `detail` — WITHOUT ever echoing a value.
  refused <- list(); kind <- character(0)
  for (id in names(inputs)) {
    if (!id %in% names(TS_MCP_INPUT_SCHEMA)) {
      refused[[id]] <- if (is.null(ts_drive_allowlist_get(id))) {
        "not on the app's allowlist"
      } else {
        "allowed by the app but NOT exposed by M3b (its value domain is not statically verifiable)"
      }
      kind[id] <- "INPUT_NOT_ALLOWED"
      next
    }
    owner <- ts_drive_module_of(id)
    if (!identical(owner, module)) {
      refused[[id]] <- sprintf("belongs to module '%s', not '%s'", owner, module)
      kind[id] <- "INPUT_MODULE_MISMATCH"
      next
    }
    v <- .ts_input_value_ok(id, inputs[[id]])
    if (!isTRUE(v$ok)) { refused[[id]] <- v$reason; kind[id] <- "VALUE_REFUSED"; next }
    # Slice 3: an INDEXED input is validated against the vocabulary the app
    # PUBLISHED in result.json — the one view of the session's domain this
    # server can see. Shape (VALUE_REFUSED) came first; ready/stale/range are
    # domain states and get their own codes.
    if (id %in% names(TS_DRIVE_SESSION_INPUTS)) {
      vv <- .ts_vocabulary_ok(id, module, inputs[[id]])
      if (!isTRUE(vv$ok)) { refused[[id]] <- vv$reason; kind[id] <- vv$code; next }
    }
  }
  # Slice 3: the ref/target PAIR must resolve to different choices — checked
  # here too, so an agent learns it before the write instead of from the app.
  gr <- inputs[["bulk-de-group_ref"]]; gt <- inputs[["bulk-de-group_target"]]
  if (is.list(gr) && is.list(gt) && !is.null(gr$index) && !is.null(gt$index)) {
    a <- suppressWarnings(as.integer(gr$index)); b <- suppressWarnings(as.integer(gt$index))
    if (length(a) == 1L && length(b) == 1L && !is.na(a) && !is.na(b) && a == b) {
      return(.ts_tool_err(
        "PAYLOAD_REFUSED",
        "group_ref and group_target pin the same index; the two groups must differ.",
        "Choose a group_target different from the reference group."))
    }
  }
  if (length(refused)) {
    code <- if ("INPUT_NOT_ALLOWED" %in% kind) "INPUT_NOT_ALLOWED"
            else if ("INPUT_MODULE_MISMATCH" %in% kind) "INPUT_MODULE_MISMATCH"
            else if ("VALUE_REFUSED" %in% kind) "VALUE_REFUSED"
            else if ("INPUT_NOT_READY" %in% kind) "INPUT_NOT_READY"
            else if ("VOCAB_STALE" %in% kind) "VOCAB_STALE"
            else if ("INDEX_OUT_OF_RANGE" %in% kind) "INDEX_OUT_OF_RANGE"
            else "PAYLOAD_REFUSED"
    return(.ts_tool_err(
      code,
      sprintf("%d input(s) refused; NOTHING was written.", length(refused)),
      "Only allowlisted inputs of the named module, with an in-range value, are accepted.",
      detail = list(refused = refused)))
  }

  # --- sequence monotonicity ------------------------------------------------
  seq <- suppressWarnings(as.integer(seq))
  if (is.na(seq) || seq < 1L) {
    return(.ts_tool_err("PAYLOAD_REFUSED", "`seq` must be an integer >= 1.",
                        "The app ignores any scenario whose seq is not greater than its last_seq."))
  }
  last_seq <- suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% 0L))
  if (seq <= last_seq) {
    return(.ts_tool_err(
      "SEQ_STALE",
      sprintf("seq %s is not greater than the session's last_seq %s.", seq, last_seq),
      "A replayed or stale scenario is ignored by the app; re-read the session and use a higher seq."))
  }

  # Slice 3: indexed values are written back NORMALISED to integers — JSON
  # numbers arrive as doubles, and the app resolves with as.integer; the
  # scenario must carry what was validated, in the shape it was validated.
  inputs_out <- inputs
  for (id in intersect(names(inputs), names(TS_DRIVE_SESSION_INPUTS))) {
    v <- inputs[[id]]
    if (is.list(v)) {
      # tryCatch: an index_list arrives from JSON as a list — as.integer(list) raises.
      inputs_out[[id]] <- list(
        index = tryCatch(suppressWarnings(as.integer(v$index)), error = function(e) v$index),
        vocab_rev = suppressWarnings(as.integer(v$vocab_rev)))
    }
  }

  payload <- list(
    protocol      = TS_DRIVE_PROTOCOL,
    seq           = seq,
    session_token = token,
    module        = module,
    action        = "set_inputs",
    preserve_data = isTRUE(preserve_data),
    inputs        = inputs_out
  )
  # Payload byte bound, measured on the SERIALISED scenario (the real thing).
  payload_bytes <- nchar(.ts_json(payload), type = "bytes")
  if (payload_bytes > TS_MCP_MAX_PAYLOAD_BYTES) {
    return(.ts_tool_err(
      "PAYLOAD_TOO_LARGE",
      sprintf("the serialised scenario is %d bytes; the limit is %d.",
              payload_bytes, TS_MCP_MAX_PAYLOAD_BYTES),
      "Reduce the number or the length of the values."))
  }

  # Re-read the session IMMEDIATELY before writing: a second writer between the
  # check above and this line would otherwise be silently overwritten, and the
  # heartbeat could have gone stale in between.
  hb2 <- ts_drive_read_ready()
  if (is.null(hb2) || !identical(.as_chr(hb2$session_token), token)) {
    return(.ts_tool_err("SESSION_MISMATCH",
                        "The session changed between validation and the write.",
                        "Re-read transcripto_drive_status and retry."))
  }
  last2 <- suppressWarnings(as.integer(.as_chr(hb2$last_seq) %|NA|% 0L))
  if (seq <= last2) {
    return(.ts_tool_err(
      "SEQ_STALE",
      sprintf("another scenario was consumed meanwhile (last_seq is now %s).", last2),
      "Re-read the session and use a higher seq."))
  }
  if (!ts_drive_ready_fresh()) {
    return(.ts_tool_err("STALE_SESSION",
                        "The heartbeat went stale between validation and the write.",
                        "Nothing was written; re-read the session."))
  }

  # F3 — one-in-flight guard: refuse rather than silently REPLACE a scenario
  # the app has not consumed yet (docs/mcp_design_F3_inflight_guard.md).
  inflight <- .ts_inflight_refusal()
  if (!is.null(inflight)) return(inflight)

  # --- the existing atomic writer ------------------------------------------
  wrote <- tryCatch(ts_drive_write_json(payload, ts_drive_path("scenario.json")),
                    error = function(e) FALSE)
  if (!isTRUE(wrote)) {
    return(.ts_tool_err(
      "SCENARIO_WRITE_FAILED",
      "The atomic write of tools/_drive/scenario.json did not land.",
      "Another process may be holding the file; retry, or check tools/check_writers.R."))
  }

  structured <- list(
    accepted      = TRUE,
    wrote         = TRUE,
    scenario_file = "scenario.json",     # basename only — never an absolute path
    seq           = seq,
    module        = module,
    action        = "set_inputs",
    preserve_data = isTRUE(preserve_data),
    inputs_accepted = length(names(inputs)),
    input_ids     = names(inputs),       # IDS only — a value is NEVER echoed
    wildcard_used = FALSE,
    session = list(
      pid                 = pid,
      started_at          = .ts_clean(started, 40L),
      viewer              = .ts_clean(.as_chr(hb$viewer) %|NA|% "unknown", 40L),
      heartbeat_age_s     = if (is.finite(age)) round(age, 1) else NA_real_,
      heartbeat_timeout_s = ts_drive_hb_timeout(),
      armed               = TRUE,
      session_token       = "<redacted>"
    ),
    pinned = list(pid = !is.null(expect$pid),
                  started_at = !is.null(expect$started_at),
                  session_token = !is.null(expect$session_token)),
    applied = FALSE,
    redaction = list(
      policy = "set-inputs-v1",
      values_echoed = FALSE,
      limits = list(max_inputs = TS_MCP_MAX_INPUTS,
                    max_payload_bytes = TS_MCP_MAX_PAYLOAD_BYTES),
      # Slice 3: NOTHING is "not exposed" any more — the five session-derived
      # selects are exposed BY INDEX (their wire value is a position in the
      # app's published vocabulary, never the raw name), so the note flips
      # from `not_exposed` to `indexed`. 29 -> 34 exposed inputs. DSTV-2 B1
      # (2026-10-31): 34 -> 39 — the five Spatial viz inputs (one static enum,
      # two more session-derived indexes, two sliders); 6 -> 8 indexed ids.
      indexed = list(ids = as.list(names(TS_DRIVE_SESSION_INPUTS)),
                     note = paste0("value is {index, vocab_rev}: a position ",
                                   "in the app's published vocabulary and the ",
                                   "revision pinned from the last observation"))
    ),
    note = paste0("scenario.json is written; the app applies it on its next poll tick (~800 ms). ",
                  "This tool does NOT wait and does NOT apply anything: `applied` stays false ",
                  "until a later observation shows it.")
  )
  .ts_tool_ok(structured, sprintf(
    "drive set_inputs: seq=%s module=%s inputs=%d written (not applied)",
    seq, module, length(names(inputs))))
}

# --- 7f. M3c — the controlled `run` tool -------------------------------------
#
# WHAT M3c IS.
#   It writes ONE `scenario.json` with `action = "run_pipeline"` through the
#   drive's OWN atomic writer, then STOPS. The app's poller fires the bound
#   button on its next tick. Nothing is clicked here, nothing is computed here,
#   nothing is waited for. `run_pipeline` is the ONLY run action M3c can write.
#
# WHAT M3c CANNOT KNOW, AND THEREFORE REFUSES TO GUESS.
#   Three refusals live in the APP and are deliberately NOT reproduced here:
#     * the module's own READINESS guard ("not ready: no bulk object loaded");
#     * whether the button is actually BOUND (`ts_drive_bind_button()`);
#     * the job's lifecycle once it starts.
#   Inventing any of them here would produce exactly the `done` lie the long-job
#   contract exists to prevent. They arrive in the VERDICT instead.
#
# WHAT M3c *CAN* SEE, AND THEREFORE CHECKS.
#   Contract B ("one job at a time") is enforced by the app against its own
#   in-process job state, which this server cannot read. But the app PUBLISHES
#   that state: a long job writes `status = "running"` to `result.json` at
#   dispatch. The FILE is therefore the signal, and a `running` verdict is
#   treated as a busy session. A job that never published `running` is invisible
#   to us — the app still refuses it, and that refusal arrives as `invalid`.

# The ONLY run action M3c may write. `TS_DRIVE_ACTIONS` also carries
# `import_file` (path-bearing), `snapshot` (M3a/M4), `reset_module`
# (unimplemented) and `set_inputs` (M3b) — none is a run action, and none is
# reachable from this tool.
TS_MCP_RUN_ACTIONS <- c("run_pipeline")
# Six modules are run-only by DECLARED DESIGN, not by omission: the Spatial
# pipeline, the SC auto-pipeline, SC annotation, SC marker and Bulk signature
# actions, and the Bulk pattern action whose one undeclared parameter is
# resolved by rule, publish frozen, non-negotiable parameter sets and do not
# read scenario inputs. `setdiff()` is kept so a future module is settable by default, and the
# refusal is named in the answer.
#
# 🔴 THIS LIST IS A REFUSAL, AND IT IS NOT COVERED BY A CONSTANT ON PURPOSE: the
# MCP server runs in its own process and cannot see the allowlist CONSTANTS
# (TS_DRIVE_SC_*), only the two vectors it sources. Naming them here keeps the
# server self-contained; the counterpart on the app side is the guard in
# ts_drive_apply_scenario() using the same constants. The only automated check
# that the two agree is test-mcp-sc-local.R, which must be re-run whenever either
# side changes — a module forgotten HERE would be settable, which is the one
# failure direction that matters.
#
# DSTV-2 B1 (2026-10-31): the parent module `spatial` becomes settable by the
# setdiff's own default — it joins TS_DRIVE_MODULES (drive_allowlist.R) and is
# NOT added to the exclusion list below, because its five visualisation inputs
# (`spatial-viz-*`, TS_MCP_INPUT_SCHEMA) are honest settable widgets, not a
# frozen parameter set. The pipeline/QC action modules stay excluded.
TS_MCP_SET_INPUT_MODULES <- setdiff(
  TS_DRIVE_MODULES,
  c("spatial_pipeline", "spatial_qc", "sc_pipeline", "sc_annotation",
    "sc_markers", "sc_pathways", "bulk_signatures", "bulk_pattern",
    "bulk_network")
  )

# ── S2: the ONE export tool ──────────────────────────────────────────────────
# S2b AMENDMENT (2026-10-03): the route table grew a second entry, so the tool
# now names WHICH closed route (`module`, enum = TS_DRIVE_EXPORT_ROUTES). This
# is the one choice the caller gained, and it is a choice among declared routes,
# not about the artefact: the handler, the outputId, the destination, the
# filename and the format stay the APP's, per route, exactly as S2 promised.
# The tool still writes a `scenario.json` of its own, exactly as `set_armed`
# writes an `arm.json`.
#
# The schema and this strict field check are two halves of the same promise, and
# both are needed: a schema a client ignores is not a boundary.
TS_MCP_EXPORT_MODULE <- "spatial_qc"

# ── S2c follow-up (option 1, 2026-10-03): the per-route column CONTRACT ──────
# The descriptor's `columns` reaches the caller sanitised (8+-character
# alphanumeric names arrive as <redacted>, positions preserved), so the tool
# description now DECLARES each route's column contract instead of leaving the
# agent to guess which redacted position is which. Server-side mirror of the
# app's `TS_DRIVE_EXPORT_COLUMNS` (drive_allowlist.R), cross-checked against it
# by `.ts_mcp_export_problems()` — surfaced by `--check`, exactly like the
# import schema. Mirroring, not referencing, is the pattern for a reason: the
# description must be buildable even if the app's drive files fail to source,
# and a drift between the two copies must be a DIAGNOSTIC, not a crash.
TS_MCP_EXPORT_COLUMNS <- list(
  spatial_qc = list(
    fixed      = c("id", "value", "gi_star", "p_value", "hotspot")
  ),
  bulk_de = list(
    guaranteed = c("gene", "baseMean", "log2FoldChange", "pvalue", "padj")
  ),
  bulk_pathways = list(
    guaranteed = c("ID", "Description", "pvalue", "p.adjust"),
    mode_ora   = c("ID", "Description", "GeneRatio", "BgRatio", "pvalue",
                   "p.adjust", "qvalue", "geneID", "Count"),
    mode_gsea  = c("ID", "Description", "setSize", "enrichmentScore", "NES",
                   "pvalue", "p.adjust", "qvalue", "rank", "core_enrichment",
                   "Count", "GeneRatio")
  ),
  sc_markers = list(
    guaranteed = c("gene", "cluster", "avg_log2FC", "p_val_adj", "pct.1", "pct.2")
  ),
  sc_pathways = list(
    guaranteed = c("ID", "Description", "pvalue", "p.adjust"),
    mode_ora   = c("ID", "Description", "GeneRatio", "BgRatio", "pvalue",
                   "p.adjust", "qvalue", "geneID", "Count")
  ),
  bulk_filter = list(
    guaranteed = c("gene")
  ),
  bulk_signatures = list(
    fixed      = c("signature", "sample", "score", "method", "analysis_id",
                   "disclaimer")
  ),
  bulk_pattern = list(
    fixed      = c("gene", "cluster")
  ),
  bulk_network = list(
    fixed      = c("node", "symbol", "role", "prize", "degree", "species",
                   "source_db")
  ),
  bulk_wgcna = list(
    # build_wgcna_export(): gene -> module colour, plus the correlation method
    # WHEN the MEs <-> traits step has produced one. Same declared-shape
    # pattern as the ORA/GSEA modes: one route, two deterministic schemas, the
    # differentiator being whether the session's traits were correlated.
    guaranteed  = c("gene", "module"),
    mode_traits = c("gene", "module", "trait_cor_method")
  ),
  sc_embeddings = list(
    guaranteed = c("cell_id"),
    mode_umap  = c("cell_id", "UMAP_1", "UMAP_2"),
    mode_tsne  = c("cell_id", "tSNE_1", "tSNE_2"),
    mode_pca   = c("cell_id", "PC_1", "PC_2")
  ),
  sc_annotation = list(
    guaranteed = c("cell_id", "cluster")
  ),
  sc_trajectory = list(
    guaranteed = c("cell_id", "pseudotime")
  )
)

#' Render the per-route column contract as description text.
#'
#' `fixed`/`mode_*` routes promise the full list in wire order; `guaranteed`
#' routes promise only the identity columns, because the engine extras and
#' their order are the producer's business, not the contract's.
.ts_export_contract_text <- function() {
  paste(vapply(names(TS_MCP_EXPORT_COLUMNS), function(m) {
    e <- TS_MCP_EXPORT_COLUMNS[[m]]
    parts <- character(0)
    if (!is.null(e$fixed))
      parts <- c(parts, sprintf("full (in order): %s", paste(e$fixed, collapse = ", ")))
    if (!is.null(e$mode_ora))
      parts <- c(parts, sprintf("ORA full (in order): %s", paste(e$mode_ora, collapse = ", ")))
    if (!is.null(e$mode_gsea))
      parts <- c(parts, sprintf("GSEA full (in order): %s", paste(e$mode_gsea, collapse = ", ")))
    if (!is.null(e$mode_traits))
      parts <- c(parts, sprintf("traits full (in order): %s", paste(e$mode_traits, collapse = ", ")))
    if (!is.null(e$guaranteed))
      parts <- c(parts, sprintf("guaranteed (extras/order vary): %s",
                                paste(e$guaranteed, collapse = ", ")))
    sprintf("%s -> %s", m, paste(parts, collapse = "; "))
  }, character(1), USE.NAMES = FALSE), collapse = " | ")
}

#' Cross-check the server's column contract mirror against the APP's own
#' `TS_DRIVE_EXPORT_COLUMNS`. Returns `character(0)` when consistent.
#' Surfaced by `--check`.
.ts_mcp_export_problems <- function() {
  problems <- character(0)
  for (m in names(TS_MCP_EXPORT_COLUMNS)) {
    if (!m %in% names(TS_DRIVE_EXPORT_ROUTES)) {
      problems <- c(problems, sprintf("%s: not a route in TS_DRIVE_EXPORT_ROUTES", m))
      next
    }
    app <- TS_DRIVE_EXPORT_COLUMNS[[m]]
    if (is.null(app)) {
      problems <- c(problems, sprintf("%s: no contract in the app's TS_DRIVE_EXPORT_COLUMNS", m))
      next
    }
    if (!identical(sort(names(TS_MCP_EXPORT_COLUMNS[[m]])), sort(names(app)))) {
      problems <- c(problems, sprintf(
        "%s: contract shapes differ (server: %s; app: %s)", m,
        paste(names(TS_MCP_EXPORT_COLUMNS[[m]]), collapse = "/"),
        paste(names(app), collapse = "/")))
      next
    }
    for (k in names(app)) {
      if (!identical(TS_MCP_EXPORT_COLUMNS[[m]][[k]], app[[k]])) {
        problems <- c(problems, sprintf("%s$%s: column list differs from the app's", m, k))
      }
    }
  }
  for (m in names(TS_DRIVE_EXPORT_COLUMNS)) {
    if (!m %in% names(TS_MCP_EXPORT_COLUMNS)) {
      problems <- c(problems,
        sprintf("%s: the app declares a column contract the server does not mirror", m))
    }
  }
  problems
}

# ── R1 — the bounded read: mirror keep-set + coherence cross-check ──────────
#
# TS_MCP_READ_KEYS mirrors TS_DRIVE_READ_KEYS (both sourced from
# R/core/drive_allowlist.R, so the mirror is data-to-data, not memory-to-data).
# .ts_mcp_read_problems() is the --check line: it cannot verify what the APP
# will project (that verdict arrives at R2), but it can verify that THIS
# server's declared surface is coherent with the app's declared table and that
# the declared markers survive the sanitiser unchanged — a marker that the
# sanitiser would rewrite would make the counters unreadable on the wire.

TS_MCP_READ_KEYS <- TS_DRIVE_READ_KEYS

.ts_mcp_read_problems <- function() {
  problems <- character(0)
  if (!identical(TS_MCP_READ_KEYS, TS_DRIVE_READ_KEYS)) {
    problems <- c(problems, "read keys: the server mirror differs from TS_DRIVE_READ_KEYS")
  }
  if (!length(TS_DRIVE_READ_KEYS) || is.null(TS_DRIVE_READ_KEYS)) {
    problems <- c(problems, "read keys: the app declares an empty keep-set")
  }
  for (mk in names(TS_DRIVE_READ_CELL_MARKERS)) {
    mk_val <- TS_DRIVE_READ_CELL_MARKERS[[mk]]
    if (!identical(ts_drive_badge_sanitize(mk_val, 200L), mk_val)) {
      problems <- c(problems, sprintf(
        "cell marker '%s' does not survive the sanitiser verbatim", mk))
    }
  }
  if (!length(TS_DRIVE_READ_CLASSES)) {
    problems <- c(problems, "read classes: the declared class set is empty")
  }
  if (!(TS_DRIVE_READ_DEFAULT_ROWS >= 1L &&
        TS_DRIVE_READ_DEFAULT_ROWS <= TS_DRIVE_READ_MAX_ROWS)) {
    problems <- c(problems, "read rows: the default is not within 1..max")
  }
  if (!(TS_DRIVE_READ_MAX_BYTES > 0L) || !(TS_DRIVE_READ_MAX_COLS > 0L) ||
      !(TS_DRIVE_READ_MAX_FILE_BYTES > 0)) {
    problems <- c(problems, "read bounds: a declared ceiling is not positive")
  }
  problems
}

#' Cross-check the SESSION-DERIVED vocabulary surface (Slice 3).
#'
#' The five indexed ids must be EXACTLY: the select ids whose schema type is
#' index/index_list, the members of `TS_DRIVE_SESSION_INPUTS`, and the modules
#' that declare vocabulary keys. Any disagreement between the three tables is
#' a drift the --check surfaces instead of assuming away.
.ts_mcp_vocab_problems <- function() {
  problems <- character(0)
  indexed <- names(TS_DRIVE_SESSION_INPUTS)
  for (id in indexed) {
    e <- ts_drive_allowlist_get(id)
    if (is.null(e) || !identical(e$kind, "select")) {
      problems <- c(problems, sprintf("%s: indexed but not a select in TS_DRIVE_ALLOWLIST", id))
    }
    sch <- TS_MCP_INPUT_SCHEMA[[id]]
    if (is.null(sch) || !sch$type %in% c("index", "index_list")) {
      problems <- c(problems, sprintf("%s: indexed but absent from TS_MCP_INPUT_SCHEMA as index/index_list", id))
      next
    }
    mod <- TS_DRIVE_SESSION_INPUTS[[id]]$module
    if (is.null(TS_DRIVE_VOCABULARY_KEYS[[mod]])) {
      problems <- c(problems, sprintf("%s: module '%s' declares no vocabulary keys", id, mod))
      next
    }
    key <- TS_DRIVE_SESSION_INPUTS[[id]]$key
    if (!key %in% TS_DRIVE_VOCABULARY_KEYS[[mod]]) {
      problems <- c(problems, sprintf("%s: key '%s' is not declared for module '%s'", id, key, mod))
    }
  }
  # And the converse: every select exposed as index/index_list must BE in the
  # session table — an indexed type without an app-side entry would validate
  # against nothing.
  for (id in names(TS_MCP_INPUT_SCHEMA)) {
    sch <- TS_MCP_INPUT_SCHEMA[[id]]
    if (sch$type %in% c("index", "index_list") && !id %in% indexed) {
      problems <- c(problems, sprintf("%s: index type but not in TS_DRIVE_SESSION_INPUTS", id))
    }
  }
  problems
}

#' The scenario payload for `export_result`, as a REBUILT list.
#'
#' Built field by field rather than assembled from the caller's arguments, so a
#' field this server did not put there cannot reach the app. `import` is absent
#' entirely: the app-side validator refuses every key, so sending even an empty
#' block would be a refusal waiting to happen.
.ts_export_payload <- function(seq, token, module = TS_MCP_EXPORT_MODULE) {
  list(
    protocol      = TS_DRIVE_PROTOCOL,
    seq           = seq,
    session_token = token,
    module        = module,
    action        = "export_result"
  )
}

.ts_tool_export <- function(seq, module, expect = NULL) {
  if (!is.numeric(seq) || length(seq) != 1L || is.na(seq) || seq < 1 || seq != as.integer(seq)) {
    return(.ts_tool_err("PAYLOAD_REFUSED", "`seq` must be an integer >= 1.",
                        "The app ignores any scenario whose seq is not greater than its last_seq."))
  }
  seq <- as.integer(seq)
  # The route must be one of the APP's declared routes: a module the table does
  # not name has no exporter, and dispatching to it would produce a seam error
  # the caller reads as a broken app. Refused HERE, before anything is written.
  if (!is.character(module) || length(module) != 1L || is.na(module) ||
      !module %in% names(TS_DRIVE_EXPORT_ROUTES)) {
    return(.ts_tool_err(
      "MODULE_NOT_ALLOWED",
      sprintf("module '%s' has no export route.", .ts_clean(module %|NA|% "(absent)")),
      sprintf("Declared routes: %s.", paste(names(TS_DRIVE_EXPORT_ROUTES), collapse = ", "))))
  }
  asserted <- .ts_session_assert(expect, require_assertion = TRUE)
  if (!isTRUE(asserted$ok)) return(asserted$error)
  last_seq <- suppressWarnings(as.integer(.as_chr(asserted$hb$last_seq) %|NA|% 0L))
  if (seq <= last_seq) {
    return(.ts_tool_err("SEQ_STALE",
      sprintf("seq %s is not greater than the session's last_seq %s.", seq, last_seq),
      "A replayed or stale scenario is ignored by the app; re-read the session and use a higher seq."))
  }

  payload <- .ts_export_payload(seq, asserted$token, module)
  if (nchar(.ts_json(payload), type = "bytes") > TS_MCP_MAX_PAYLOAD_BYTES) {
    return(.ts_tool_err("PAYLOAD_TOO_LARGE", "the serialised scenario is too large.",
                        "An export carries no values; this should not happen."))
  }

  # F3 — one-in-flight guard: refuse rather than silently REPLACE a scenario
  # the app has not consumed yet (docs/mcp_design_F3_inflight_guard.md).
  inflight <- .ts_inflight_refusal()
  if (!is.null(inflight)) return(inflight)

  # The existing atomic writer, the same one `run` and `set_inputs` use.
  wrote <- tryCatch(ts_drive_write_json(payload, ts_drive_path("scenario.json")),
                    error = function(e) FALSE)
  if (!isTRUE(wrote)) {
    return(.ts_tool_err("SCENARIO_WRITE_FAILED",
      "The atomic write of tools/_drive/scenario.json did not land.",
      "Another process may be holding the file; retry, or check tools/check_writers.R."))
  }

  .ts_tool_ok(list(
    dispatched = "export_result",
    module = module,
    seq = seq,
    chosen_by_caller = list(module = module, route = TS_DRIVE_EXPORT_ROUTES[[module]],
                            handler = NULL, output_id = NULL, destination = NULL,
                            filename = NULL, format = NULL),
    note = paste("The app chose the route, the destination, the filename and the",
                 "format. Read the descriptor from transcripto_drive_read_result",
                 "once the app has acknowledged this seq."),
    disclosure = .ts_redaction_note(0L, FALSE)
  ), paste0("export_result dispatched for module '", module,
            "' at seq ", seq, ". The app picks the artefact; nothing else was selectable."))
}

# ── R1 — the ONE bounded read tool ──────────────────────────────────────────
#
# WHAT IT IS. A dispatcher, like export: it writes ONE scenario.json with
# action=read_export and stops. The APP reads its own file (streaming), bounds
# it, and writes the read verdict into result.json; the caller surfaces it
# through transcripto_drive_read_result — which now projects the verdict's
# `descriptor` (additive field; the export descriptor was already written
# there but never surfaced before R1).
#
# WHAT THE CALLER CANNOT NAME (revue 2026-10-04): a route, a handle, a path.
# The stems carry 8+-character runs the sanitiser redacts
# (bulk_pathways_enrichment, spatial_qc_hotspots, ...), so a caller could not
# echo a valid handle back — the tool reads THE current export verdict, and
# nothing else. The stem stays app-internal knowledge.
#
# NO_EXPORT_TARGET is derived STATELESSLY from result.json at every dispatch
# (and again app-side at apply time in R2). The deciding fields, in order:
#   1. res$protocol == TS_DRIVE_PROTOCOL      (else INVALID_PROTOCOL, reused)
#   2. res$applied_at parseable               (else READ_FAILED, reused)
#      and >= the live session's started_at   (else RESULT_SESSION_MISMATCH,
#                                              the exact existing comparison)
#   3. res$status == "done"                   (the only terminal status that
#                                              carries an artefact)
#   4. res$descriptor non-NULL                (a done export always has one)
#   5. is.null(res$descriptor$preview)        NULL => an EXPORT verdict (the
#                                              target); non-NULL => the verdict
#                                              is already a READ verdict =>
#                                              consumed => NO_EXPORT_TARGET.
# No in-memory variable participates: the check is re-derivable from the drive
# alone, on both sides of the process boundary.

.ts_read_payload <- function(seq, token, max_rows) {
  list(
    protocol      = TS_DRIVE_PROTOCOL,
    seq           = seq,
    session_token = token,
    action        = "read_export",
    max_rows      = as.integer(max_rows)
  )
}

.ts_tool_read <- function(seq, max_rows = NULL, expect = NULL) {
  if (!is.numeric(seq) || length(seq) != 1L || is.na(seq) || seq < 1 ||
      seq != as.integer(seq)) {
    return(.ts_tool_err("PAYLOAD_REFUSED", "`seq` must be an integer >= 1.",
                        "The app ignores any scenario whose seq is not greater than its last_seq."))
  }
  seq <- as.integer(seq)
  rows <- if (is.null(max_rows)) TS_DRIVE_READ_DEFAULT_ROWS else {
    if (!is.numeric(max_rows) || length(max_rows) != 1L || is.na(max_rows) ||
        max_rows < 1 || max_rows != as.integer(max_rows) ||
        max_rows > TS_DRIVE_READ_MAX_ROWS) {
      return(.ts_tool_err("PAYLOAD_REFUSED",
        sprintf("`max_rows` must be an integer between 1 and %s (absent = %s).",
                TS_DRIVE_READ_MAX_ROWS, TS_DRIVE_READ_DEFAULT_ROWS),
        "The app clamps again: the app is the authority on the preview height."))
    }
    as.integer(max_rows)
  }
  # Miroir EXACT de l'assertion d'export : expect.session_id obligatoire
  # (SESSION_ASSERTION_REQUIRED), wildcard refusé (AMBIGUOUS_SESSION),
  # SESSION_MISMATCH sur un pin faux, SESSION_NOT_ARMED/STALE_SESSION sur une
  # session qui ne va pas. Une lecture DÉCLENCHE une action du poller, donc
  # elle exige une session ARMÉE vivante — et elle n'obtient JAMAIS le secours
  # d'armement (elle ne restaure pas la vivacité).
  asserted <- .ts_session_assert(expect, require_assertion = TRUE)
  if (!isTRUE(asserted$ok)) return(asserted$error)
  last_seq <- suppressWarnings(as.integer(.as_chr(asserted$hb$last_seq) %|NA|% 0L))
  if (seq <= last_seq) {
    return(.ts_tool_err("SEQ_STALE",
      sprintf("seq %s is not greater than the session's last_seq %s.", seq, last_seq),
      "A replayed or stale scenario is ignored by the app; re-read the session and use a higher seq."))
  }

  # NO_EXPORT_TARGET — the stateless derivation, exactly as documented above.
  res <- ts_drive_read_result()
  if (is.null(res)) {
    return(.ts_tool_err("NO_EXPORT_TARGET",
      "result.json is absent: nothing has been driven yet, so nothing has been exported.",
      "Dispatch transcripto_drive_export first, read its descriptor via transcripto_drive_read_result, then read."))
  }
  rproto <- .as_chr(res$protocol)
  if (is.na(rproto) || !identical(rproto, TS_DRIVE_PROTOCOL)) {
    return(.ts_tool_err("INVALID_PROTOCOL",
      sprintf("result.json declares protocol '%s'; expected '%s'.",
              .ts_clean(rproto %|NA|% "(absent)"), TS_DRIVE_PROTOCOL),
      "The verdict was written by a different build."))
  }
  applied <- .ts_parse_iso(res$applied_at)
  started <- .ts_parse_iso(.as_chr(asserted$hb$started_at))
  if (is.na(applied)) {
    return(.ts_tool_err("READ_FAILED",
      "result.json has no parseable applied_at, so its verdict cannot be attributed.",
      "A verdict without a timestamp cannot be read."))
  }
  if (!is.na(started) && applied < started) {
    return(.ts_tool_err("RESULT_SESSION_MISMATCH",
      "result.json predates the live session: it is a leftover verdict from a previous session.",
      "Export within THIS session before reading."))
  }
  status <- .as_chr(res$status)
  desc <- res$descriptor
  if (!identical(status, "done") || is.null(desc) || !is.null(desc$preview)) {
    return(.ts_tool_err("NO_EXPORT_TARGET",
      sprintf("the current verdict (status=%s%s) is not a completed export.",
              .ts_clean(status %|NA|% "(absent)"),
              if (!is.null(desc) && !is.null(desc$preview)) ", already a read verdict" else ""),
      "One read per completed export: dispatch transcripto_drive_export again (exports are byte-identical), then read."))
  }

  payload <- .ts_read_payload(seq, asserted$token, rows)
  if (nchar(.ts_json(payload), type = "bytes") > TS_MCP_MAX_PAYLOAD_BYTES) {
    return(.ts_tool_err("PAYLOAD_TOO_LARGE", "the serialised scenario is too large.",
                        "A read carries a counter and a pin; this should not happen."))
  }
  # F3 — one-in-flight guard: refuse rather than silently REPLACE a scenario
  # the app has not consumed yet (docs/mcp_design_F3_inflight_guard.md).
  inflight <- .ts_inflight_refusal()
  if (!is.null(inflight)) return(inflight)
  wrote <- tryCatch(ts_drive_write_json(payload, ts_drive_path("scenario.json")),
                    error = function(e) FALSE)
  if (!isTRUE(wrote)) {
    return(.ts_tool_err("SCENARIO_WRITE_FAILED",
      "The atomic write of tools/_drive/scenario.json did not land.",
      "Another process may be holding the file; retry, or check tools/check_writers.R."))
  }

  .ts_tool_ok(list(
    dispatched = "read_export",
    seq = seq,
    max_rows = rows,
    chosen_by_caller = list(route = NULL, handle = NULL, file = NULL,
                            destination = NULL, format = NULL),
    note = paste("The app resolves the file from the current export verdict's own",
                 "descriptor (statelessly), streams it, and writes a bounded read",
                 "verdict. Surface it via transcripto_drive_read_result. One read",
                 "per completed export: export again to read again."),
    disclosure = .ts_redaction_note(0L, FALSE)
  ), paste0("read_export dispatched at seq ", seq,
            " (preview height ", rows, "). The app picks the file, the bounds and the projection."))
}

# ── S3: the controlled import tool ──────────────────────────────────────────
#
# WHAT S3 IS.
#   It writes ONE `scenario.json` with `action = "import_file"` through the
#   drive's OWN atomic writer, then STOPS. The app's poller consumes it on its
#   next tick while ARMED, and the module's own importer — published through
#   `ts_drive_publish_importer()` — does the load. Nothing is read, loaded or
#   computed here. This is the tool that makes a tool-only client able to
#   BOOTSTRAP a modality: before it, `import_file` was reachable only through a
#   hand-placed scenario file (gapF §2.5 item 5), so no agent could get data in.
#
# THE DIVISION OF AUTHORITY — why this server does NOT check the roots.
#   The app validates an import path against `ts_drive_import_roots()`: the app
#   root, the APP'S `tempdir()`, `TS_DRIVE_IMPORT_EXTRA_ROOTS` and the operator's
#   `TRANSCRIPTO_DRIVE_DATA_DIR`. This server is a DIFFERENT process with a
#   different `tempdir()`, so replicating the root check here would produce
#   verdicts about a different filesystem view — a false ACCEPT is a security
#   hole and a false REFUSE is a mystery. The server therefore enforces only the
#   one rule that is process-independent (no `..` component on the RAW string,
#   the same first rule the app applies), and the app stays the authority on
#   confinement, existence and loader kind. Its refusal arrives as an `invalid`
#   verdict in `result.json`, readable with transcripto_drive_read_result.

# The server-side schema for the `import` block, per importer. Values are
# validated HERE, before anything is written, on the M3b finding (F-A): a
# payload the app would silently mis-apply must be refused at the tool.
# Cross-checked against the app's own `TS_DRIVE_IMPORT_SCHEMA` by
# `.ts_mcp_import_problems()` — surfaced by `--check`.
TS_MCP_IMPORT_SCHEMA <- list(
  import_bulk = list(
    counts_path   = list(type = "path", required = TRUE),
    metadata_path = list(type = "path", required = FALSE),
    mode          = list(type = "enum", values = c("merged_matrix", "per_sample"),
                         required = FALSE)
  ),
  import_spatial = list(
    dir_path    = list(type = "path", required = TRUE),
    sample_name = list(type = "text", max_chars = 120L, required = FALSE),
    technology  = list(type = "enum",
                       values = c("visium", "xenium", "cosmx", "slideseq"),
                       required = FALSE)
  ),
  import_sc = list(
    dir_path    = list(type = "path", required = TRUE),
    sample_name = list(type = "text", max_chars = 120L, required = TRUE)
  ),
  # §H.6 (2026-11-14) : the PATH-driven importer. Its scenario action is
  # `import_path` (NOT import_file) — TS_MCP_PATH_MODULES below decides, and
  # the cross-check pins the mirror against the app's TS_DRIVE_PATH_MODULES.
  # Extension allowlist (loom/h5ad/rds), root confinement and existence stay
  # the APP's verdict (ts_drive_validate_velocity_path at the seam).
  import_velocity = list(
    path = list(type = "path", required = TRUE),
    name = list(type = "text", max_chars = 120L, required = FALSE)
  )
)

#' §H.6 : the importers whose scenario action is `import_path` — the MIRROR of
#' the app's `TS_DRIVE_PATH_MODULES`, cross-checked by `.ts_mcp_import_problems()`
#' (surfaced by `--check`) so the tool cannot route a module with the wrong
#' action: the app refuses the pair with an actionable `invalid` verdict, but
#' a refusal the tool could have prevented is a wasted round-trip.
TS_MCP_PATH_MODULES <- c("import_velocity")

#' Cross-check the import schema against the APP's own importer table.
#' Returns `character(0)` when consistent. Surfaced by `--check`.
.ts_mcp_import_problems <- function() {
  problems <- character(0)
  for (m in names(TS_MCP_IMPORT_SCHEMA)) {
    app <- TS_DRIVE_IMPORT_SCHEMA[[m]]
    if (is.null(app)) {
      problems <- c(problems, sprintf("%s: not an importer in TS_DRIVE_IMPORT_SCHEMA", m))
      next
    }
    allowed <- c(app$required, app$optional)
    for (f in names(TS_MCP_IMPORT_SCHEMA[[m]])) {
      sch <- TS_MCP_IMPORT_SCHEMA[[m]][[f]]
      if (!f %in% allowed) {
        problems <- c(problems, sprintf("%s.%s: not in the app's importer schema", m, f))
        next
      }
      want_required <- f %in% app$required
      if (!identical(isTRUE(sch$required), want_required)) {
        problems <- c(problems, sprintf(
          "%s.%s: required = %s, app says %s", m, f, isTRUE(sch$required), want_required))
      }
      if (identical(sch$type, "enum") && !length(sch$values)) {
        problems <- c(problems, sprintf("%s.%s: enum with no values", m, f))
      }
      if (identical(sch$type, "text") &&
          (!is.numeric(sch$max_chars) || sch$max_chars < 1L)) {
        problems <- c(problems, sprintf("%s.%s: text without max_chars", m, f))
      }
    }
    for (f in app$required) {
      if (is.null(TS_MCP_IMPORT_SCHEMA[[m]][[f]])) {
        problems <- c(problems, sprintf(
          "%s: app-required key '%s' is not exposed by S3", m, f))
      }
    }
    # §H.6 : the action MIRROR. A path-driven importer routed as import_file
    # (or the reverse) is refused by the app, but the tool must never write a
    # scenario it can know is wrong — the same reasoning as the key check
    # above.
    mcp_is_path <- m %in% TS_MCP_PATH_MODULES
    app_is_path <- m %in% TS_DRIVE_PATH_MODULES
    if (!identical(mcp_is_path, app_is_path)) {
      problems <- c(problems, sprintf(
        "%s: action mirror mismatch (server path-driven = %s, app path-driven = %s)",
        m, mcp_is_path, app_is_path))
    }
  }
  # and the reverse direction: every app path-driven module must exist HERE,
  # or the tool's module enum would silently omit it.
  for (m in TS_DRIVE_PATH_MODULES) {
    if (!m %in% TS_MCP_PATH_MODULES) {
      problems <- c(problems, sprintf(
        "%s: app path-driven importer missing from TS_MCP_PATH_MODULES", m))
    }
  }
  problems
}

#' The ONE server-side path rule: one non-empty string with no `..` component on
#' the RAW string. Deliberately the app's first rule and nothing more — see the
#' division of authority above. Never throws, never echoes the value.
#' @return list(ok, reason)
.ts_import_path_ok <- function(v) {
  if (!is.character(v) || length(v) != 1L || is.na(v) || !nzchar(v)) {
    return(list(ok = FALSE, reason = "must be one non-empty string"))
  }
  parts <- strsplit(v, "[/\\\\]+")[[1]]
  if (any(parts == "..")) {
    return(list(ok = FALSE, reason = "must not contain a `..` component"))
  }
  list(ok = TRUE, reason = NULL)
}

#' Validate ONE import block against the S3 schema. Never throws, never echoes
#' a value. Returns list(ok, value, refused, detail) — `value` is the REBUILT
#' block, so a field this code did not put there cannot reach the app.
.ts_import_block_ok <- function(module, block) {
  sch <- TS_MCP_IMPORT_SCHEMA[[module]]
  refused <- list()
  if (is.null(block) || !is.list(block) || !length(block)) {
    refused[[paste0("import")]] <- "must be a non-empty object"
    return(list(ok = FALSE, value = NULL, refused = refused))
  }
  unknown <- setdiff(names(block), names(sch))
  if (length(unknown)) {
    for (k in unknown) refused[[k]] <- "not a key of this importer"
  }
  value <- list()
  for (f in names(sch)) {
    fsch <- sch[[f]]
    v <- block[[f]]
    if (is.null(v)) {
      if (isTRUE(fsch$required)) refused[[f]] <- "required by this importer"
      next
    }
    if (identical(fsch$type, "path")) {
      r <- .ts_import_path_ok(v)
      if (!isTRUE(r$ok)) { refused[[f]] <- r$reason; next }
      value[[f]] <- v
    } else if (identical(fsch$type, "enum")) {
      if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% fsch$values) {
        refused[[f]] <- sprintf("must be one of: %s", paste(fsch$values, collapse = ", "))
        next
      }
      value[[f]] <- v
    } else if (identical(fsch$type, "text")) {
      if (!is.character(v) || length(v) != 1L || is.na(v)) {
        refused[[f]] <- "must be one string"; next
      }
      if (nchar(v) > fsch$max_chars) {
        refused[[f]] <- sprintf("longer than %d characters", fsch$max_chars); next
      }
      if (grepl(intToUtf8(10L), v, fixed = TRUE) || grepl(intToUtf8(13L), v, fixed = TRUE)) {
        refused[[f]] <- "must not contain a line break"; next
      }
      value[[f]] <- v
    } else {
      refused[[f]] <- "unsupported schema type"
    }
  }
  list(ok = !length(refused), value = value, refused = refused)
}

.ts_tool_import <- function(seq, module, block, expect = NULL) {
  # A write names its session: the assertion is mandatory and non-wildcard, and
  # an import gets NO stale rescue (it changes what the session holds).
  a <- .ts_session_assert(expect, require_assertion = TRUE)
  if (!isTRUE(a$ok)) return(a$error)
  hb <- a$hb; pid <- a$pid; started <- a$started; token <- a$token; age <- a$age

  # --- arm state ------------------------------------------------------------
  if (!isTRUE(hb$armed)) {
    return(.ts_tool_err(
      "SESSION_NOT_ARMED",
      "The live session is not armed, so it would never consume this scenario.",
      "Arm it with transcripto_drive_set_armed first; the write would otherwise be a silent no-op."))
  }

  # --- module: one of the THREE importers, not any drivable module ----------
  if (!is.character(module) || length(module) != 1L || is.na(module) ||
      !module %in% names(TS_MCP_IMPORT_SCHEMA)) {
    return(.ts_tool_err(
      "MODULE_NOT_ALLOWED",
      sprintf("module '%s' publishes no importer reachable from S3.",
              .ts_clean(module %|NA|% "(absent)")),
      sprintf("Importers: %s.", paste(names(TS_MCP_IMPORT_SCHEMA), collapse = ", "))))
  }

  # --- the import block, validated BEFORE anything is written ---------------
  blk <- .ts_import_block_ok(module, block)
  if (!isTRUE(blk$ok)) {
    return(.ts_tool_err(
      "PAYLOAD_REFUSED",
      sprintf("%d import field(s) refused; NOTHING was written.", length(blk$refused)),
      "Only the importer's own keys, with a shape-valid value, are accepted. Root confinement, existence and loader kind are the APP's verdict and arrive later as an `invalid` result.",
      detail = list(refused = blk$refused)))
  }

  # --- sequence monotonicity (the M3b rule) ---------------------------------
  seq <- suppressWarnings(as.integer(seq))
  if (is.na(seq) || seq < 1L) {
    return(.ts_tool_err("PAYLOAD_REFUSED", "`seq` must be an integer >= 1.",
                        "The app ignores any scenario whose seq is not greater than its last_seq."))
  }
  last_seq <- suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% 0L))
  if (seq <= last_seq) {
    return(.ts_tool_err(
      "SEQ_STALE",
      sprintf("seq %s is not greater than the session's last_seq %s.", seq, last_seq),
      "A replayed or stale scenario is ignored by the app; re-read the session and use a higher seq."))
  }

  payload <- list(
    protocol      = TS_DRIVE_PROTOCOL,
    seq           = seq,
    session_token = token,
    module        = module,
    # §H.6 : the action is a PROPERTY OF THE MODULE, not of this tool — the
    # path-driven importers are routed as `import_path` (the app refuses the
    # other pairing), the 10x/Spatial importers keep `import_file`.
    action        = if (module %in% TS_MCP_PATH_MODULES) "import_path" else "import_file",
    import        = blk$value
  )
  payload_bytes <- nchar(.ts_json(payload), type = "bytes")
  if (payload_bytes > TS_MCP_MAX_PAYLOAD_BYTES) {
    return(.ts_tool_err(
      "PAYLOAD_TOO_LARGE",
      sprintf("the serialised scenario is %d bytes; the limit is %d.",
              payload_bytes, TS_MCP_MAX_PAYLOAD_BYTES),
      "Shorten the paths."))
  }

  # Re-read the session IMMEDIATELY before writing (the M3b rule).
  hb2 <- ts_drive_read_ready()
  if (is.null(hb2) || !identical(.as_chr(hb2$session_token), token)) {
    return(.ts_tool_err("SESSION_MISMATCH",
                        "The session changed between validation and the write.",
                        "Re-read transcripto_drive_status and retry."))
  }
  last2 <- suppressWarnings(as.integer(.as_chr(hb2$last_seq) %|NA|% 0L))
  if (seq <= last2) {
    return(.ts_tool_err(
      "SEQ_STALE",
      sprintf("another scenario was consumed meanwhile (last_seq is now %s).", last2),
      "Re-read the session and use a higher seq."))
  }
  if (!ts_drive_ready_fresh()) {
    return(.ts_tool_err("STALE_SESSION",
                        "The heartbeat went stale between validation and the write.",
                        "Nothing was written; re-read the session."))
  }

  # F3 — one-in-flight guard: refuse rather than silently REPLACE a scenario
  # the app has not consumed yet (docs/mcp_design_F3_inflight_guard.md).
  inflight <- .ts_inflight_refusal()
  if (!is.null(inflight)) return(inflight)

  wrote <- tryCatch(ts_drive_write_json(payload, ts_drive_path("scenario.json")),
                    error = function(e) FALSE)
  if (!isTRUE(wrote)) {
    return(.ts_tool_err(
      "SCENARIO_WRITE_FAILED",
      "The atomic write of tools/_drive/scenario.json did not land.",
      "Another process may be holding the file; retry, or check tools/check_writers.R."))
  }

  structured <- list(
    accepted      = TRUE,
    wrote         = TRUE,
    scenario_file = "scenario.json",     # basename only — never an absolute path
    seq           = seq,
    module        = module,
    action        = if (module %in% TS_MCP_PATH_MODULES) "import_path" else "import_file",
    import_keys   = names(blk$value),    # KEYS only — a value (a path) is NEVER echoed
    wildcard_used = FALSE,
    session = list(
      pid                 = pid,
      started_at          = .ts_clean(started, 40L),
      viewer              = .ts_clean(.as_chr(hb$viewer) %|NA|% "unknown", 40L),
      heartbeat_age_s     = if (is.finite(age)) round(age, 1) else NA_real_,
      heartbeat_timeout_s = ts_drive_hb_timeout(),
      armed               = TRUE,
      session_token       = "<redacted>"
    ),
    pinned = list(pid = !is.null(expect$pid),
                  started_at = !is.null(expect$started_at),
                  session_token = !is.null(expect$session_token)),
    applied = FALSE,
    authority = list(
      validated_here    = c("key set per importer", "required keys", "enum values",
                            "text bounds", "no `..` component on the raw path"),
      delegated_to_app  = c("root confinement", "file/directory existence",
                            "loader kind", "the load itself"),
      why = paste("the import roots include the APP's tempdir, and this server is a",
                  "different process: a server-side root check would judge a different",
                  "filesystem view. The app's refusal arrives as an `invalid` verdict in",
                  "result.json (transcripto_drive_read_result).")
    ),
    redaction = list(
      policy = "import-v1",
      values_echoed = FALSE,
      limits = list(max_payload_bytes = TS_MCP_MAX_PAYLOAD_BYTES),
      importers = names(TS_MCP_IMPORT_SCHEMA)
    ),
    note = paste0("scenario.json is written; the importer runs on the app's next poll tick ",
                  "(~800 ms) and the load is SYNCHRONOUS: a terminal verdict for this seq is ",
                  "`done` when the object is loaded, `invalid` when the app refused the path, ",
                  "`error` when the importer raised. This tool does NOT wait.")
  )
  .ts_tool_ok(structured, sprintf(
    "drive import: seq=%s module=%s keys=%s written (not applied)",
    seq, module, paste(names(blk$value), collapse = ",")))
}

# module -> the buttons that ARE a run action for it. Closed on purpose.
TS_MCP_RUN_BUTTONS <- list(
  import_bulk   = "import_bulk-btn_load",
  import_spatial = "import_spatial-btn_import",
  bulk_filter   = "bulk-filter-run_filter_norm",
  bulk_de       = c("bulk-de-run_de", "bulk-de-run_dtu"),
  bulk_pathways = c("bulk-pathways-run_pathway", "bulk-pathways-run_scores"),
  bulk_signatures = c("bulk-signatures-run_signatures"),
  bulk_pattern = c("bulk-pattern-run_pattern"),
  bulk_network = c("bulk-network-run_network"),
  bulk_wgcna = c("bulk-wgcna-run_wgcna_power", "bulk-wgcna-run_wgcna_modules"),
  spatial_pipeline = "spatial-pipeline-btn_run_all",
  spatial_qc   = "spatial-qc-btn_hotspots",
  sc_pipeline   = "sc-pipeline-run_auto_pipeline",
  sc_annotation = "sc-annotation-run_annot",
  sc_markers    = "sc-markers-run_markers",
  sc_pathways   = "sc-pathways-run_pathway"
)

#' Cross-check the run allowlist against the app's own button table.
#' Returns character(0) when consistent. Surfaced by `--check`.
.ts_mcp_run_problems <- function() {
  problems <- character(0)
  for (m in names(TS_MCP_RUN_BUTTONS)) {
    if (!m %in% TS_DRIVE_MODULES) {
      problems <- c(problems,
                    sprintf("run allowlist names module '%s', not in TS_DRIVE_MODULES", m))
      next
    }
    for (b in TS_MCP_RUN_BUTTONS[[m]]) {
      if (!b %in% TS_DRIVE_BUTTONS) {
        problems <- c(problems, sprintf("%s: button '%s' is not in TS_DRIVE_BUTTONS", m, b))
      } else if (!identical(ts_drive_button_module(b), m)) {
        problems <- c(problems, sprintf("%s: button '%s' actually belongs to module '%s'",
                                        m, b, ts_drive_button_module(b)))
      }
    }
  }
  # Every drivable module must be reachable. Three ways, not two:
  #   * it names a run button here, so `transcripto_drive_run` can click it;
  #   * it is a declared IMPORTER, which `import_file` reaches directly and which
  #     therefore has no button to click; or
  #   * (DSTV-2 B1, 2026-10-31) it is a SETTABLE module of M3b, which
  #     `transcripto_drive_set_inputs` reaches directly — its five `spatial-viz-*`
  #     inputs are honest settable widgets, and a write needs no button.
  #
  # ⚠️ The importer exemption is new with `import_sc`, and it is not a loosening
  # done to silence a warning. The human SC entry point is a TWO-STEP flow
  # (`btn_add_sample` registers the pair, `btn_load_dir` consumes the list), so
  # `btn_load_dir` is meaningless to an agent — it `req()`s a `sample_list()` that
  # only a human click can fill. Binding it would put a button in
  # `TS_MCP_RUN_BUTTONS` whose every press fails, which is worse than an honest
  # "this module exposes no run action". The two existing importers keep their real
  # buttons, so the check below still holds them to the stricter rule.
  missing <- setdiff(TS_DRIVE_MODULES, names(TS_MCP_RUN_BUTTONS))
  orphans <- setdiff(missing, c(TS_DRIVE_IMPORT_MODULES, TS_DRIVE_EXPORT_MODULES,
                                TS_MCP_SET_INPUT_MODULES))
  if (length(orphans)) {
    problems <- c(problems,
                  sprintf("module(s) with no run action and no importer: %s",
                          paste(orphans, collapse = ", ")))
  }
  problems
}

#' Resolve the run button of a module, or explain why it cannot be resolved.
#' An OMITTED button on a module with SEVERAL run actions is AMBIGUOUS, not a
#' silent default: picking one would run work the caller never named.
#' @return list(ok, button, reason)
.ts_mcp_resolve_button <- function(module, button) {
  allowed <- TS_MCP_RUN_BUTTONS[[module]]
  if (is.null(allowed)) {
    return(list(ok = FALSE, button = NULL,
                reason = sprintf("module '%s' exposes no run action in M3c", module)))
  }
  if (is.null(button)) {
    if (length(allowed) > 1L) {
      return(list(ok = FALSE, button = NULL, reason = sprintf(
        "module '%s' exposes %d run actions (%s); name one with `button`",
        module, length(allowed), paste(allowed, collapse = ", "))))
    }
    return(list(ok = TRUE, button = allowed[[1L]], reason = NULL))
  }
  if (!button %in% allowed) {
    return(list(ok = FALSE, button = NULL, reason = sprintf(
      "button '%s' is not a run action of module '%s' (allowed: %s)",
      button, module, paste(allowed, collapse = ", "))))
  }
  list(ok = TRUE, button = button, reason = NULL)
}

.ts_tool_run <- function(seq, module, button = NULL, preserve_data = TRUE, expect = NULL) {
  # The SAME non-secret assertion as M3b: a write names its session.
  a <- .ts_session_assert(expect, require_assertion = TRUE)
  if (!isTRUE(a$ok)) return(a$error)
  hb <- a$hb; pid <- a$pid; started <- a$started; token <- a$token; age <- a$age

  # --- precondition: armed --------------------------------------------------
  if (!isTRUE(hb$armed)) {
    return(.ts_tool_err(
      "SESSION_NOT_ARMED",
      "The live session is not armed, so it would never consume this scenario.",
      "Arm it with transcripto_drive_set_armed first; the write would otherwise be a silent no-op."))
  }

  # --- precondition: module ------------------------------------------------
  if (!is.character(module) || length(module) != 1L || is.na(module) ||
      !module %in% TS_DRIVE_MODULES) {
    return(.ts_tool_err(
      "MODULE_NOT_ALLOWED",
        sprintf("module '%s' is outside the drive allowlist.",
              .ts_clean(module %|NA|% "(absent)")),
      sprintf("Allowed modules: %s.", paste(TS_DRIVE_MODULES, collapse = ", "))))
  }

  # --- precondition: C8/I12 enforce preserve_data promise ------------------
  if (!isTRUE(preserve_data)) {
    return(.ts_tool_err(
      "PAYLOAD_REFUSED",
      "preserve_data=FALSE is refused by design in this grade.",
      "Omit preserve_data or pass preserve_data=TRUE."))
  }

  # --- precondition: the action is the ONE allowlisted run action -----------
  # Defensive: the allowlist is a constant, but a future edit that widened it
  # must fail loudly rather than silently start writing other actions.
  if (!identical(TS_MCP_RUN_ACTIONS, "run_pipeline")) {
    return(.ts_tool_err(
      "ACTION_NOT_ALLOWED",
      "This build's run allowlist is not exactly 'run_pipeline'; refusing to write.",
      "M3c is authorised for the single controlled run action only."))
  }

  # --- precondition: action / module compatibility --------------------------
  if (!is.null(button) &&
      (!is.character(button) || length(button) != 1L || is.na(button) || !nzchar(button))) {
    return(.ts_tool_err("ACTION_NOT_ALLOWED", "`button` must be one non-empty string.",
                        sprintf("Allowed run actions: %s.",
                                paste(unlist(TS_MCP_RUN_BUTTONS), collapse = ", "))))
  }
  if (!is.null(button) && !button %in% TS_DRIVE_BUTTONS) {
    return(.ts_tool_err(
      "ACTION_NOT_ALLOWED",
      sprintf("unknown run action '%s'.", .ts_clean(button, 60L)),
      sprintf("Allowed run actions: %s.", paste(unlist(TS_MCP_RUN_BUTTONS), collapse = ", "))))
  }
  r <- .ts_mcp_resolve_button(module, button)
  if (!isTRUE(r$ok)) {
    code <- if (is.null(button)) "ACTION_AMBIGUOUS" else "BUTTON_MODULE_MISMATCH"
    return(.ts_tool_err(
      code, r$reason,
      if (is.null(button)) "Name the run action explicitly; M3c never picks one for you."
      else "The button must belong to the module named in the same call."))
  }
  btn <- r$button

  # --- precondition: Contract B, read from the WIRE -------------------------
  res <- ts_drive_read_result()
  last_status <- if (is.list(res)) .as_chr(res$status) else NA_character_
  last_ack <- if (is.list(res)) suppressWarnings(as.integer(.as_chr(res$ack_seq) %|NA|% NA_integer_)) else NA_integer_
  if (identical(last_status, "running")) {
    return(.ts_tool_err(
      "JOB_ALREADY_RUNNING",
      "The session's last published verdict is 'running': a job is already in flight.",
      paste0("Contract B refuses a second job rather than queueing it. Wait for the verdict to ",
             "reach a terminal status (done/error/invalid) before dispatching another run."),
      detail = list(last_ack_seq = last_ack, last_status = last_status)))
  }

  # --- precondition: monotonic sequence -------------------------------------
  seq <- suppressWarnings(as.integer(seq))
  if (is.na(seq) || seq < 1L) {
    return(.ts_tool_err("PAYLOAD_REFUSED", "`seq` must be an integer >= 1.",
                        "The app ignores any scenario whose seq is not greater than its last_seq."))
  }
  last_seq <- suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% 0L))
  if (seq <= last_seq) {
    return(.ts_tool_err(
      "SEQ_STALE",
      sprintf("seq %s is not greater than the session's last_seq %s.", seq, last_seq),
      "A replayed or stale scenario is ignored by the app; re-read the session and use a higher seq."))
  }

  payload <- list(
    protocol      = TS_DRIVE_PROTOCOL,
    seq           = seq,
    session_token = token,
    module        = module,
    action        = "run_pipeline",
    button        = btn,
    preserve_data = isTRUE(preserve_data)
  )
  payload_bytes <- nchar(.ts_json(payload), type = "bytes")
  if (payload_bytes > TS_MCP_MAX_PAYLOAD_BYTES) {
    return(.ts_tool_err(
      "PAYLOAD_TOO_LARGE",
      sprintf("the serialised scenario is %d bytes; the limit is %d.",
              payload_bytes, TS_MCP_MAX_PAYLOAD_BYTES),
      "A run action carries no values; this should not happen."))
  }

  # --- re-validate IMMEDIATELY before writing ------------------------------
  # Between the checks above and the write, the session can die, another writer
  # can move `last_seq`, or a job can start. All three are re-checked here.
  hb2 <- ts_drive_read_ready()
  if (is.null(hb2) || !identical(.as_chr(hb2$session_token), token)) {
    return(.ts_tool_err("SESSION_MISMATCH",
                        "The session changed between validation and the write.",
                        "Re-read transcripto_drive_status and retry."))
  }
  if (!isTRUE(hb2$armed)) {
    return(.ts_tool_err("SESSION_NOT_ARMED",
                        "The session was disarmed between validation and the write.",
                        "Nothing was written."))
  }
  last2 <- suppressWarnings(as.integer(.as_chr(hb2$last_seq) %|NA|% 0L))
  if (seq <= last2) {
    return(.ts_tool_err(
      "SEQ_STALE",
      sprintf("another scenario was consumed meanwhile (last_seq is now %s).", last2),
      "Re-read the session and use a higher seq."))
  }
  if (!ts_drive_ready_fresh()) {
    return(.ts_tool_err("STALE_SESSION",
                        "The heartbeat went stale between validation and the write.",
                        "Nothing was written; re-read the session."))
  }
  res2 <- ts_drive_read_result()
  if (is.list(res2) && identical(.as_chr(res2$status), "running")) {
    return(.ts_tool_err("JOB_ALREADY_RUNNING",
                        "A job started between validation and the write.",
                        "Contract B refuses a second job; nothing was written."))
  }

  # F3 — one-in-flight guard: refuse rather than silently REPLACE a scenario
  # the app has not consumed yet (docs/mcp_design_F3_inflight_guard.md).
  inflight <- .ts_inflight_refusal()
  if (!is.null(inflight)) return(inflight)

  # --- the existing atomic writer ------------------------------------------
  wrote <- tryCatch(ts_drive_write_json(payload, ts_drive_path("scenario.json")),
                    error = function(e) FALSE)
  if (!isTRUE(wrote)) {
    return(.ts_tool_err(
      "SCENARIO_WRITE_FAILED",
      "The atomic write of tools/_drive/scenario.json did not land.",
      "Another process may be holding the file; retry, or check tools/check_writers.R."))
  }

  structured <- list(
    # `accepted` is the ONLY state this tool can honestly report: the scenario is
    # on disk and the app has not consumed it yet.
    state    = "accepted",
    accepted = TRUE,
    wrote    = TRUE,
    scenario_file = "scenario.json",      # basename only — never an absolute path
    seq      = seq,
    module   = module,
    action   = "run_pipeline",
    button   = btn,
    preserve_data = isTRUE(preserve_data),
    state_enum = list("accepted", "applied", "running", "done", "error", "invalid"),
    preconditions = list(
      session_present        = TRUE,
      protocol               = TRUE,
      identity               = TRUE,
      assertion_matched      = TRUE,
      heartbeat_fresh        = TRUE,
      armed                  = TRUE,
      job_not_busy           = TRUE,
      seq_monotonic          = TRUE,
      module_action_compatible = TRUE,
      # Named, so a reader never mistakes "we checked" for "everything is fine".
      delegated_to_app = c("the module's readiness guard",
                           "whether the button is bound",
                           "the job lifecycle, and Contract B against in-process state")
    ),
    protocol_acknowledgement = list(
      written = TRUE,
      ack_seq = NULL,
      note = paste0("the app acknowledges on its next poll tick (~800 ms); ",
                    "this tool does not wait and cannot observe the ack")
    ),
    # PROTOCOL and BUSINESS stay separate objects, exactly as in M3a.
    business_state = list(
      completion_verified = FALSE,
      status = NULL,
      note = paste0("`accepted` is a WRITE acknowledgement, never a business outcome. The run's ",
                    "own state (applied | running | done | error | invalid) is published later in ",
                    "result.json and must be read with transcripto_drive_read_result or ",
                    "transcripto_drive_snapshot.")
    ),
    session = list(
      pid                 = pid,
      started_at          = .ts_clean(started, 40L),
      viewer              = .ts_clean(.as_chr(hb$viewer) %|NA|% "unknown", 40L),
      heartbeat_age_s     = if (is.finite(age)) round(age, 1) else NA_real_,
      heartbeat_timeout_s = ts_drive_hb_timeout(),
      armed               = TRUE,
      session_token       = "<redacted>"
    ),
    pinned = list(session_id = !is.null(expect$session_id),
                  pid = !is.null(expect$pid),
                  started_at = !is.null(expect$started_at)),
    redaction = list(
      policy = "run-v1",
      payload_echoed = FALSE,
      limits = list(max_payload_bytes = TS_MCP_MAX_PAYLOAD_BYTES),
      # Actions that exist in the protocol but are NOT reachable from M3c.
      not_reachable = c("import_file", "snapshot", "reset_module", "set_inputs", "wait")
    )
  )
  .ts_tool_ok(structured, sprintf(
    "drive run: seq=%s module=%s button=%s accepted (NOT applied, NOT done)",
    seq, module, btn))
}

# --- 7g. M4 — long-job observation: `transcripto_drive_wait` -----------------
#
# WHAT M4 IS.
#   ONE tool that TRACKS an already-authorised `run_pipeline`. It adds no action,
#   no module, no button and no write capability, EXCEPT one post-terminal
#   `snapshot` scenario taken on explicit request (`observe = TRUE`) — which is
#   the protocol's OWN fresh-observation mechanism.
#
# THE MEASURED CONSTRAINT THAT GOVERNS EVERYTHING (drive README, "RESIDUAL").
#   A long job is SYNCHRONOUS: it blocks the Shiny event loop, so while it runs
#   NO tick executes, the heartbeat stops BY DESIGN, and nothing can be
#   consumed. Therefore:
#     * progress observation DURING a job is impossible;
#     * a fresh snapshot during a job is BOTH useless (the loop is blocked) AND
#       dangerous — the tick resolves a pending terminal BEFORE consuming
#       anything, so a scenario queued mid-job is consumed on the NEXT beat and
#       can overwrite the very terminal the waiter is looking for.
#   M4 therefore NEVER writes while a run is in flight.
#
# `timeout` MEANS ONLY THAT THIS CALL ENDED. It is never a claim that the job
# failed or finished. `business_state.completion_verified` stays FALSE: no
# application-level completion contract exists, and inferring one from a
# protocol `done` is the exact lie M1–M3c exist to prevent.

TS_MCP_WAIT_DEFAULT_S  <- 120L
TS_MCP_WAIT_MAX_S      <- 600L
TS_MCP_WAIT_DEFAULT_MS <- 500L
TS_MCP_WAIT_MIN_MS     <- 200L
TS_MCP_WAIT_MAX_MS     <- 5000L
TS_MCP_WAIT_STALL      <- 3L
TS_MCP_WAIT_TIMELINE   <- 8L
TS_MCP_OBSERVE_S       <- 60L

# The states this tool can report. `stale` is a FLAG (orthogonal to the protocol
# state), documented as such in `state_semantics` — never confused with a
# terminal state.
TS_MCP_WAIT_STATES <- c("accepted", "applied", "running", "done", "error",
                        "invalid", "ignored", "timeout", "stale", "session_lost")
TS_MCP_WAIT_FIELDS <- c("seq", "module", "timeout_s", "poll_ms", "observe", "expect")
TS_MCP_WAIT_EXPECT_FIELDS <- c("session_id", "pid", "started_at")

.ts_wait_integer <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) &&
    x == trunc(x) && x <= .Machine$integer.max
}

.ts_wait_result <- function(started_at) {
  res <- ts_drive_read_result()
  if (is.null(res)) return(list(ok = TRUE, result = NULL))
  proto <- .as_chr(res$protocol)
  if (is.na(proto) || !identical(proto, TS_DRIVE_PROTOCOL)) {
    return(list(ok = FALSE, error = .ts_tool_err(
      "INVALID_PROTOCOL",
      sprintf("result.json declares protocol '%s'; expected '%s'.",
              .ts_clean(proto %|NA|% "(absent)"), TS_DRIVE_PROTOCOL),
      "The verdict was written by a different build.")))
  }
  started <- .ts_parse_iso(started_at)
  if (is.na(started)) {
    return(list(ok = FALSE, error = .ts_tool_err(
      "READ_FAILED",
      "The live session's started_at is not parseable, so result chronology cannot be checked.",
      "A verdict cannot be attributed to an unidentifiable session.")))
  }
  applied <- .ts_parse_iso(res$applied_at)
  if (is.na(applied)) {
    return(list(ok = FALSE, error = .ts_tool_err(
      "READ_FAILED",
      "result.json has no parseable applied_at, so its session cannot be established.",
      "A verdict without a timestamp cannot be attributed to the live session.")))
  }
  if (applied < started) {
    return(list(ok = FALSE, error = .ts_tool_err(
      "RESULT_SESSION_MISMATCH",
      "result.json predates the live session: it is a leftover verdict from a previous session.",
      "Compare (pid, started_at) before trusting any result; ack_seq alone is not evidence.")))
  }
  list(ok = TRUE, result = res)
}

#' An identity for one verdict, so an UNCHANGED re-read is recognisable.
.ts_wait_fingerprint <- function(res) {
  if (!is.list(res)) return("<none>")
  sprintf("%s|%s|%s",
          .as_chr(res$ack_seq) %|NA|% "NA",
          .as_chr(res$status) %|NA|% "NA",
          .as_chr(res$applied_at) %|NA|% "NA")
}

.ts_wait_terminal <- function(status) {
  if (length(status) != 1L || is.na(status)) return(FALSE)
  tryCatch(isTRUE(ts_drive_status_terminal(status)), error = function(e) FALSE)
}

#' ONE post-terminal fresh snapshot — the protocol's fresh-observation mechanism.
#'
#' Issued ONLY after a terminal verdict, so it can never overwrite the terminal
#' the caller already received. `last_seq` is re-read IMMEDIATELY before the
#' write, so a concurrent writer yields SEQ_STALE instead of a collision.
#' @return list(ok, code, seq, projection, status, ack_seq)
.ts_wait_observe <- function(module, token, run_seq, started_at) {
  hb <- ts_drive_read_ready()
  if (is.null(hb) || !identical(.as_chr(hb$session_token), token)) {
    return(list(ok = FALSE, code = "SESSION_MISMATCH", wrote = FALSE))
  }
  if (!isTRUE(hb$armed)) {
    return(list(ok = FALSE, code = "SESSION_NOT_ARMED", wrote = FALSE))
  }
  last_seq <- suppressWarnings(as.integer(.as_chr(hb$last_seq) %|NA|% 0L))
  obs_seq <- max(last_seq, suppressWarnings(as.integer(run_seq)) %|NA|% 0L) + 1L

  hb2 <- ts_drive_read_ready()
  if (is.null(hb2) || !identical(.as_chr(hb2$session_token), token)) {
    return(list(ok = FALSE, code = "SESSION_MISMATCH", wrote = FALSE))
  }
  last2 <- suppressWarnings(as.integer(.as_chr(hb2$last_seq) %|NA|% 0L))
  if (obs_seq <= last2) return(list(ok = FALSE, code = "SEQ_STALE", wrote = FALSE))

  # F3 — one-in-flight guard. The observe helper answers in its INTERNAL
  # contract (ok/code), which .ts_tool_wait surfaces as `observe_error`.
  inf <- .ts_inflight_refusal()
  if (!is.null(inf)) return(list(ok = FALSE, code = "SCENARIO_IN_FLIGHT",
                                 wrote = FALSE))

  payload <- list(protocol = TS_DRIVE_PROTOCOL, seq = obs_seq, session_token = token,
                  module = module, action = "snapshot", preserve_data = TRUE)
  wrote <- tryCatch(ts_drive_write_json(payload, ts_drive_path("scenario.json")),
                    error = function(e) FALSE)
  if (!isTRUE(wrote)) return(list(ok = FALSE, code = "SCENARIO_WRITE_FAILED", wrote = FALSE))

  deadline <- Sys.time() + TS_MCP_OBSERVE_S
  repeat {
    if (Sys.time() >= deadline) {
      return(list(ok = FALSE, code = "OBSERVE_FAILED", wrote = TRUE))
    }
    vr <- .ts_wait_result(started_at)
    if (!isTRUE(vr$ok)) {
      code <- "READ_FAILED"
      sc <- vr$error$structuredContent
      if (is.list(sc)) {
        candidate <- .as_chr(sc$code)
        if (!is.na(candidate)) code <- candidate
      }
      return(list(ok = FALSE, code = code, wrote = TRUE))
    }
    res <- vr$result
    if (is.list(res)) {
      ack <- suppressWarnings(as.integer(.as_chr(res$ack_seq) %|NA|% NA_integer_))
      st <- .as_chr(res$status)
      if (!is.na(ack) && identical(ack, obs_seq) && .ts_wait_terminal(st)) {
        return(list(ok = TRUE, code = NULL, seq = obs_seq, status = st, ack_seq = ack,
                    projection = .ts_project_snapshot(res$snapshot, active_module = module),
                    wrote = TRUE))
      }
    }
    Sys.sleep(TS_MCP_WAIT_DEFAULT_MS / 1000)
  }
}

.ts_tool_wait <- function(seq, module, timeout_s, poll_ms, observe, expect = NULL) {
  # The SAME non-secret assertion as M3b/M3c.
  a <- .ts_session_assert(expect, require_assertion = TRUE, allow_stale = TRUE)
  if (!isTRUE(a$ok)) return(a$error)
  token <- a$token
  run_seq <- suppressWarnings(as.integer(seq))

  t0 <- Sys.time()
  deadline <- t0 + timeout_s
  interval <- poll_ms / 1000
  state <- "accepted"
  timeline <- list()
  unchanged <- 0L
  last_fp <- NULL
  last_change_at <- t0
  polls <- 0L
  session_lost <- FALSE
  last_res <- NULL
  last_status <- NA_character_
  last_ack <- NA_integer_
  last_age <- NA_real_

  repeat {
    polls <- polls + 1L

    # --- session identity: cheap, and the ONLY liveness check during a job ----
    hb_now <- ts_drive_read_ready()
    if (is.null(hb_now) || !identical(.as_chr(hb_now$session_token), token)) {
      session_lost <- TRUE
      break
    }
    last_seq_now <- suppressWarnings(as.integer(.as_chr(hb_now$last_seq) %|NA|% 0L))
    if (last_seq_now > run_seq) {
      return(.ts_tool_err(
        "SEQ_STALE",
        sprintf("seq %s is behind the live session's accepted sequence window (last_seq %s).",
                run_seq, last_seq_now),
        "Re-read the session and wait for the run sequence it is currently tracking."))
    }

    vr <- .ts_wait_result(a$started)
    if (!isTRUE(vr$ok)) return(vr$error)
    res <- vr$result
    last_res <- res
    fp <- .ts_wait_fingerprint(res)
    if (!identical(fp, last_fp)) {
      last_fp <- fp
      last_change_at <- Sys.time()
      unchanged <- 0L
      if (length(timeline) < TS_MCP_WAIT_TIMELINE) {
        timeline[[length(timeline) + 1L]] <- list(
          at_age_s = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
          ack_seq = if (is.list(res)) suppressWarnings(as.integer(.as_chr(res$ack_seq) %|NA|% NA_integer_)) else NA_integer_,
          status = if (is.list(res)) .ts_clean(.as_chr(res$status) %|NA|% "", 40L) else "")
      }
    } else {
      unchanged <- unchanged + 1L
    }

    last_status <- if (is.list(res)) .as_chr(res$status) else NA_character_
    last_ack <- if (is.list(res)) suppressWarnings(as.integer(.as_chr(res$ack_seq) %|NA|% NA_integer_)) else NA_integer_
    applied_at <- if (is.list(res)) .ts_parse_iso(res$applied_at) else as.POSIXct(NA)
    last_age <- if (inherits(applied_at, "POSIXct") && !is.na(applied_at)) {
      as.numeric(difftime(Sys.time(), applied_at, units = "secs"))
    } else NA_real_

    # --- classify OUR seq ----------------------------------------------------
    if (last_seq_now >= run_seq && !is.na(last_ack) && identical(last_ack, run_seq)) {
      state <- if (identical(last_status, "running")) "running"
               else if (identical(last_status, "applied")) "applied"
               else if (identical(last_status, "done")) "done"
               else if (identical(last_status, "error")) "error"
               else if (identical(last_status, "invalid")) "invalid"
               else if (identical(last_status, "ignored")) "ignored"
               # An UNKNOWN status is NOT terminal (drive README §4): keep waiting.
               else "accepted"
    } else {
      state <- "accepted"          # our scenario is not on the wire yet
    }
    if (.ts_wait_terminal(state)) break

    # --- liveness, WITHOUT punishing a job that must stall the heartbeat -----
    # A stalled heartbeat during `running` is the documented RESIDUAL, not a
    # fault: it never aborts the wait. It is only a signal when the session is
    # genuinely GONE (stale AND the pid is dead AND we are not the running seq).
    if (!identical(state, "running") && !ts_drive_ready_fresh()) {
      if (identical(.ts_pid_alive(.as_chr(hb_now$pid)), FALSE)) {
        session_lost <- TRUE
        break
      }
    }

    remaining <- as.numeric(difftime(deadline, Sys.time(), units = "secs"))
    if (remaining <= 0) { state <- "timeout"; break }
    if (unchanged >= TS_MCP_WAIT_STALL) {
      interval <- min(interval * 2, max(poll_ms / 1000 * 4, 2))
    }
    Sys.sleep(min(interval, remaining))
  }

  if (isTRUE(session_lost)) state <- "session_lost"

  waited_s <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  terminal <- state %in% c("done", "error", "invalid", "ignored", "timeout", "session_lost")

  # --- staleness, on the M3a rule (non-terminal OR older than the timeout) ---
  stale_reasons <- character(0)
  if (!.ts_wait_terminal(last_status) && !isTRUE(session_lost)) {
    stale_reasons <- c(stale_reasons, sprintf(
      "the verdict is not terminal (status '%s')", .ts_clean(last_status %|NA|% "", 40L)))
  }
  if (is.finite(last_age) && last_age > ts_drive_hb_timeout()) {
    stale_reasons <- c(stale_reasons, sprintf(
      "the verdict is %.1f s old, beyond the %s s heartbeat timeout",
      last_age, ts_drive_hb_timeout()))
  }
  stale <- length(stale_reasons) > 0L

  # --- the ONE optional post-terminal fresh observation ---------------------
  obs <- NULL; obs_code <- NULL; writes <- 0L
  if (isTRUE(observe)) {
    if (state %in% c("error", "invalid", "ignored")) {
      # B4/I2: never overwrite a refusal/error verdict with a snapshot scenario.
      obs_code <- "OBSERVE_SKIPPED_ERROR_VERDICT"
    } else if (!identical(state, "done")) {
      # EXPLICIT condition: never write before a terminal protocol state.
      obs_code <- "OBSERVE_SKIPPED_NO_TERMINAL"
    } else {
      o <- .ts_wait_observe(module, token, run_seq, a$started)
      if (isTRUE(o$wrote)) writes <- 1L
      if (isTRUE(o$ok)) obs <- o else obs_code <- o$code
    }
  }

  errs <- if (is.list(last_res) && !is.null(last_res$errors)) as.list(last_res$errors) else list()
  warns <- if (is.list(last_res) && !is.null(last_res$warnings)) as.list(last_res$warnings) else list()
  hb_age <- tryCatch(ts_drive_ready_age(), error = function(e) NA_real_)

  structured <- list(
    state    = state,
    terminal = terminal,
    state_enum = as.list(TS_MCP_WAIT_STATES),
    state_semantics = list(
      accepted  = "the scenario is not on the wire yet; nothing has been acknowledged",
      applied   = "inputs were set; the pipeline has NOT finished",
      running   = "a job is in flight; the heartbeat stalling here is BY DESIGN",
      done      = "protocol terminal for this seq; NOT a claim the analysis finished",
      error     = "protocol terminal, with a cause",
      invalid   = "the app refused the scenario; nothing ran",
      ignored   = "the app ignored it (stale protocol or seq)",
      timeout   = "THIS CALL ended; it says nothing about the job",
      stale     = "reported as observation.stale, orthogonal to state",
      session_lost = "the session disappeared or its token changed"),
    seq    = run_seq,
    module = module,
    waited_s = waited_s,
    polls    = polls,
    observation = list(
      ack_seq            = last_ack,
      status             = .ts_clean(last_status %|NA|% "", 40L),
      age_s              = if (is.finite(last_age)) round(last_age, 1) else NULL,
      changed            = unchanged == 0L,
      unchanged_polls    = unchanged,
      last_change_age_s  = round(as.numeric(difftime(Sys.time(), last_change_at, units = "secs")), 1),
      stalled            = unchanged >= TS_MCP_WAIT_STALL,
      stale              = stale,
      stale_reason       = if (length(stale_reasons)) paste(stale_reasons, collapse = "; ") else NULL,
      heartbeat_stalled_by_job = identical(last_status, "running"),
      note = paste0("an UNCHANGED verdict is classified as stalled, never as progress; ",
                    "during a long job the verdict is static BY DESIGN")
    ),
    timeline = timeline,
    protocol_state = list(
      status   = .ts_clean(last_status %|NA|% "", 40L),
      terminal = .ts_wait_terminal(last_status)
    ),
    business_state = list(
      # NO application-level completion contract exists, so this stays FALSE.
      completion_verified = FALSE,
      source = if (!is.null(obs)) "post-terminal snapshot (module-published state)" else NULL,
      observed_after_terminal = if (!is.null(obs)) TRUE else NULL,
      observe_seq = if (!is.null(obs)) obs$seq else NULL,
      observe_status = if (!is.null(obs)) .ts_clean(obs$status, 40L) else NULL,
      modules = if (!is.null(obs)) obs$projection$modules else list(),
      note = paste0("M4 never claims an analysis finished: a protocol `done` means the token moved ",
                    "or the module declared its job over. With observe=TRUE the module's own ",
                    "published state is returned for the caller to judge.")
    ),
    observe_error = obs_code,
    errors         = lapply(utils::head(errs, 5L), .ts_clean, max_chars = 200L),
    warnings       = lapply(utils::head(warns, 5L), .ts_clean, max_chars = 200L),
    errors_total   = length(errs),
    warnings_total = length(warns),
    session = list(
      session_id          = .ts_session_id(.as_chr(a$hb$pid), .as_chr(a$hb$started_at), token),
      viewer              = .ts_clean(.as_chr(a$hb$viewer) %|NA|% "unknown", 40L),
      heartbeat_age_s     = if (is.finite(hb_age)) round(hb_age, 1) else NA_real_,
      heartbeat_timeout_s = ts_drive_hb_timeout(),
      session_token       = "<redacted>"
    ),
    redaction = list(
      policy = "wait-v1",
      limits = list(timeout_max_s = TS_MCP_WAIT_MAX_S,
                    poll_ms_min = TS_MCP_WAIT_MIN_MS,
                    poll_ms_max = TS_MCP_WAIT_MAX_MS,
                    timeline_max = TS_MCP_WAIT_TIMELINE),
      writes = writes,
      note = "at most ONE write (the post-terminal snapshot); never during a running job"
    )
  )
  .ts_tool_ok(structured, sprintf(
    "drive wait: seq=%s state=%s terminal=%s waited=%.1fs polls=%s",
    run_seq, state, terminal, waited_s, polls))
}

# --- 8. Tool registry and dispatch -----------------------------------------
# BK-12: Formal Declarative MCP Semantic Tool Schema Registration.
# Closed vocabularies for semantic classification, MCP 2025-06-18 annotations,
# and machine-readable intent/modality/side-effect discovery.

TS_MCP_SEMANTIC_CATEGORIES <- c(
  "observation", "session_control", "data_ingestion",
  "configuration", "execution", "export"
)
TS_MCP_SEMANTIC_MODALITIES <- c("bulk", "sc", "spatial", "session")
TS_MCP_SEMANTIC_SIDE_EFFECTS <- c(
  "none", "writes_arm_json", "writes_scenario_json", "clears_scenario_json", "writes_audit_notebook"
)

.ts_tool_registry <- new.env(parent = emptyenv())
.ts_tool_order <- character(0L)

#' Register an MCP tool with formal schema, annotations, and semantic metadata
#'
#' @param name Character scalar tool name.
#' @param description Character scalar tool description.
#' @param inputSchema List representing JSON Schema (`type = "object"`).
#' @param handler Function implementing the tool handler.
#' @param annotations List with `title`, `readOnlyHint`, `destructiveHint`,
#'   `idempotentHint`, `openWorldHint`.
#' @param semantic List with `category`, `modalities`, `intents`, `side_effects`,
#'   `requires_armed`, `requires_session`.
#' @return Invisibly returns the registered tool specification.
.ts_register_tool <- function(name, description, inputSchema, handler,
                              annotations, semantic) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(trimws(name))) {
    stop("mcp_server: tool 'name' must be a non-empty scalar string.", call. = FALSE)
  }
  if (!is.character(description) || length(description) != 1L || is.na(description) || !nzchar(trimws(description))) {
    stop(sprintf("mcp_server: tool '%s' description must be a non-empty scalar string.", name), call. = FALSE)
  }
  if (!is.list(inputSchema) || !identical(inputSchema$type, "object")) {
    stop(sprintf("mcp_server: tool '%s' inputSchema must be an object schema.", name), call. = FALSE)
  }
  if (!is.function(handler)) {
    stop(sprintf("mcp_server: tool '%s' handler must be a function.", name), call. = FALSE)
  }
  req_ann <- c("title", "readOnlyHint", "destructiveHint", "idempotentHint", "openWorldHint")
  if (!is.list(annotations) || !all(req_ann %in% names(annotations))) {
    stop(sprintf("mcp_server: tool '%s' annotations missing required fields.", name), call. = FALSE)
  }
  req_sem <- c("category", "modalities", "intents", "side_effects", "requires_armed", "requires_session")
  if (!is.list(semantic) || !all(req_sem %in% names(semantic))) {
    stop(sprintf("mcp_server: tool '%s' semantic metadata missing required fields.", name), call. = FALSE)
  }
  if (!is.character(semantic$category) || length(semantic$category) != 1L ||
      !semantic$category %in% TS_MCP_SEMANTIC_CATEGORIES) {
    stop(sprintf("mcp_server: tool '%s' invalid semantic category.", name), call. = FALSE)
  }
  if (!is.character(semantic$modalities) || length(semantic$modalities) == 0L ||
      !all(semantic$modalities %in% TS_MCP_SEMANTIC_MODALITIES)) {
    stop(sprintf("mcp_server: tool '%s' invalid semantic modalities.", name), call. = FALSE)
  }
  if (!is.character(semantic$intents) || length(semantic$intents) == 0L ||
      any(!nzchar(trimws(semantic$intents)))) {
    stop(sprintf("mcp_server: tool '%s' semantic intents must be non-empty.", name), call. = FALSE)
  }
  if (!is.character(semantic$side_effects) || length(semantic$side_effects) != 1L ||
      !semantic$side_effects %in% TS_MCP_SEMANTIC_SIDE_EFFECTS) {
    stop(sprintf("mcp_server: tool '%s' invalid semantic side_effects.", name), call. = FALSE)
  }
  ro_hint <- isTRUE(annotations$readOnlyHint)
  no_side <- identical(semantic$side_effects, "none")
  if (!identical(ro_hint, no_side)) {
    stop(sprintf(
      "mcp_server: tool '%s' readOnlyHint (%s) contradicts side_effects ('%s').",
      name, ro_hint, semantic$side_effects
    ), call. = FALSE)
  }

  spec <- list(
    name = name,
    description = description,
    inputSchema = inputSchema,
    annotations = annotations,
    x_semantic = list(
      schema_version = "1.0.0",
      category = semantic$category,
      modalities = as.list(semantic$modalities),
      intents = as.list(semantic$intents),
      side_effects = semantic$side_effects,
      requires_armed = isTRUE(semantic$requires_armed),
      requires_session = isTRUE(semantic$requires_session)
    ),
    handler = handler
  )
  assign(name, spec, envir = .ts_tool_registry)
  if (!name %in% .ts_tool_order) {
    .ts_tool_order <<- c(.ts_tool_order, name)
  }
  invisible(spec)
}

.ts_init_tool_registry <- function() {
  rm(list = ls(envir = .ts_tool_registry, all.names = TRUE), envir = .ts_tool_registry)
  .ts_tool_order <<- character(0L)
  empty_obj <- stats::setNames(list(), character(0))

  # 1. transcripto_drive_export (S2/S2b)
  .ts_register_tool(
    name = "transcripto_drive_export",
    description = paste0(
      "Export the artefact of ONE declared export route by writing ONE ",
      "scenario.json with action=export_result, then stop. The caller names ",
      "only WHICH closed route (`module`: ",
      paste(names(TS_DRIVE_EXPORT_ROUTES), collapse = ", "),
      ") - the app then chooses the handler, the outputId, the destination, ",
      "the filename and the format, writes into an application-controlled ",
      "bounded temporary directory, and returns a redacted descriptor ",
      "(format, file basename, bytes, n_rows, n_cols, column names). No ",
      "sample name, no contrast label, no absolute path and no row data. ",
      "Column contracts (the app's declared schema; the wire sanitises ",
      "8+-character alphanumeric names to <redacted> with positions ",
      "preserved, so map hidden names by position): ",
      .ts_export_contract_text(),
      ". Refuses a session with no result (INVALID), and refuses any field ",
      "beyond `seq`, `module` and `expect`."),
    inputSchema = list(
      type = "object",
      properties = list(
        seq = list(
          type = "integer",
          minimum = 1,
          description = paste0(
            "Protocol counter, must be greater than the session's last_seq. ",
            "Required. It is a sequence number, not a choice about the file.")),
        module = list(
          type = "string", enum = as.list(names(TS_DRIVE_EXPORT_ROUTES)),
          description = paste0(
            "WHICH declared route to export. Required since S2b: a choice ",
            "among the app's closed route table, never about the artefact.")),
        expect = list(
          type = "object",
          description = paste0(
            "Required pin. Each field provided must match the live session ",
            "EXACTLY, otherwise SESSION_MISMATCH. An export writes into the ",
            "live session's own temporary directory, so it must name it."),
          properties = list(
            pid = list(type = "integer"),
            started_at = list(type = "string"),
            session_token = list(type = "string"),
            session_id = list(type = "string")),
          additionalProperties = FALSE)),
      required = c("seq", "module", "expect"),
      additionalProperties = FALSE),
    handler = .ts_tool_export,
    annotations = list(
      title = "Export Declared Route Artefact",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = FALSE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "export",
      modalities = c("bulk", "sc", "spatial"),
      intents = c("export_analysis_table", "trigger_declared_export"),
      side_effects = "writes_scenario_json",
      requires_armed = TRUE,
      requires_session = TRUE
    )
  )

  # 2. transcripto_drive_read (R1)
  .ts_register_tool(
    name = "transcripto_drive_read",
    description = paste0(
      "BOUNDED READ of the current exported artefact by writing ONE ",
      "scenario.json with action=read_export, then stop. The caller names ",
      "NOTHING about the file — no route, no handle, no path: the read ",
      "targets the current export verdict (one read per completed export; ",
      "export again to read again). The APP resolves the file from its own ",
      "verdict, streams it (header + first K data lines, never a full ",
      "load), clamps the preview to max_rows (default 20, ceiling 200) and ",
      "to a 256 KiB serialized block measured AFTER projection, and writes ",
      "a bounded verdict: preview rows plus a per-column summary ",
      "(name, class, n_missing_in_preview only — no min/max/n_distinct/",
      "top values). Preview CELL VALUES travel verbatim under the declared ",
      "D1 policy: max 200 chars; '..', '/', '\\', '~' and control ",
      "characters are refused; a failing cell is replaced by <over-200-chars> ",
      "or <guarded> and counted — cells containing '/' (ORA geneID lists) ",
      "therefore do NOT travel verbatim. Every structural field (file, ",
      "route, handle, columns, module, action, error codes) stays ",
      "sanitised: 8+-character alphanumeric runs arrive as <redacted> with ",
      "positions preserved, so map column names by position with the ",
      "declared contracts: ",
      .ts_export_contract_text(),
      ". Refuses NO_EXPORT_TARGET when there is no completed export to ",
      "read (derived statelessly from result.json), and refuses any field ",
      "beyond `seq`, `max_rows` and `expect`."),
    inputSchema = list(
      type = "object",
      properties = list(
        seq = list(
          type = "integer",
          minimum = 1,
          description = paste0(
            "Protocol counter, must be greater than the session's last_seq. ",
            "Required. It is a sequence number, not a choice about the file.")),
        max_rows = list(
          type = "integer",
          minimum = 1L,
          maximum = 200L,
          description = paste0(
            "Bounded preview height. Absent = 20. The app clamps again: ",
            "the app is the authority on what it streams.")),
        expect = list(
          type = "object",
          description = paste0(
            "Required pin, mirroring the export assertion exactly: ",
            "session_id is MANDATORY (SESSION_ASSERTION_REQUIRED), the ",
            "wildcard '*' is never accepted (AMBIGUOUS_SESSION), and the ",
            "raw session_token is deliberately NOT a field. A read ",
            "triggers an app-side action, so it must name the live, ARMED ",
            "session. A wrong pin fails closed as SESSION_MISMATCH."),
          properties = list(
            pid = list(type = "integer"),
            started_at = list(type = "string"),
            session_id = list(type = "string")),
          additionalProperties = FALSE)),
      required = c("seq", "expect"),
      additionalProperties = FALSE),
    handler = .ts_tool_read,
    annotations = list(
      title = "Read Bounded Export Preview",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = FALSE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "export",
      modalities = c("bulk", "sc", "spatial"),
      intents = c("read_export_preview", "inspect_exported_columns"),
      side_effects = "writes_scenario_json",
      requires_armed = TRUE,
      requires_session = TRUE
    )
  )

  # 3. transcripto_drive_import (S3)
  .ts_register_tool(
    name = "transcripto_drive_import",
    description = paste0(
      "CONTROLLED WRITE. Import data for ONE importer module by writing ONE ",
      "tools/_drive/scenario.json, then stop. The action follows the module: ",
      "import_path for the path-driven importers (import_velocity: path ",
      "required, optional name — points at a CONFINED file, loom/h5ad/rds, ",
      "feeding a fileInput pathway the browser agent cannot drive), ",
      "import_file for the others (import_bulk: counts_path required; ",
      "optional metadata_path, mode merged_matrix|per_sample; import_spatial: ",
      "dir_path required; optional sample_name, technology ",
      "visium|xenium|cosmx|slideseq; import_sc: dir_path + sample_name ",
      "required). Values are validated HERE (key set, required keys, enums, ",
      "text bounds, no `..` component) BEFORE the write. Root confinement, ",
      "existence, extension allowlist and loader kind are the APP's verdict: ",
      "its refusal arrives as an `invalid` verdict in result.json, not as a ",
      "tool error. Requires a live, ARMED session and a non-wildcard ",
      "`expect.session_id`. Never reads a file, never loads data, never ",
      "waits, never echoes a path back. Refusals: NO_SESSION, ",
      "STALE_SESSION, INVALID_PROTOCOL, READ_FAILED, AMBIGUOUS_SESSION, ",
      "SESSION_MISMATCH, SESSION_ASSERTION_REQUIRED, SESSION_NOT_ARMED, ",
      "MODULE_NOT_ALLOWED, PAYLOAD_REFUSED, PAYLOAD_TOO_LARGE, SEQ_STALE, ",
      "SCENARIO_WRITE_FAILED."),
    inputSchema = list(
      type = "object",
      properties = list(
        seq = list(
          type = "integer", minimum = 1L,
          description = paste0(
            "Monotonic scenario sequence. MUST be greater than the session's ",
            "last_seq, otherwise SEQ_STALE.")),
        module = list(
          type = "string", enum = as.list(names(TS_MCP_IMPORT_SCHEMA)),
          description = "The importer the block belongs to."),
        import = list(
          type = "object",
          description = paste0(
            "The importer's block: inputId -> value. Every key must belong ",
            "to the named importer; values are validated against the S3 ",
            "schema. Paths are never echoed back.")),
        expect = list(
          type = "object",
          description = paste0(
            "REQUIRED. A write must NAME its session: `session_id` (the ",
            "DERIVED id published by transcripto_drive_status) is mandatory ",
            "and the wildcard '*' is never accepted."),
          properties = list(
            session_id = list(type = "string"),
            pid = list(type = "integer"),
            started_at = list(type = "string")),
          required = list("session_id"),
          additionalProperties = FALSE)),
      required = list("seq", "module", "import", "expect"),
      additionalProperties = FALSE),
    handler = .ts_tool_import,
    annotations = list(
      title = "Import Dataset Into Live Session",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = FALSE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "data_ingestion",
      modalities = c("bulk", "sc", "spatial"),
      intents = c("import_dataset", "load_counts_matrix", "load_spatial_directory"),
      side_effects = "writes_scenario_json",
      requires_armed = TRUE,
      requires_session = TRUE
    )
  )

  # 4. transcripto_drive_status
  .ts_register_tool(
    name = "transcripto_drive_status",
    description = paste0(
      "Read-only. Report the live Biomentat drive session: protocol, ",
      "viewer mode, pid, started_at, heartbeat freshness and job state. ",
      "Returns a domain error code (NO_SESSION, STALE_SESSION, ",
      "INVALID_PROTOCOL, READ_FAILED) in structuredContent when the session ",
      "is absent, stale or untrustworthy. Never writes and never runs code."),
    inputSchema = list(type = "object", properties = empty_obj,
                       additionalProperties = FALSE),
    handler = .ts_tool_status,
    annotations = list(
      title = "Read Live Session Status",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("session"),
      intents = c("check_session_health", "get_session_id", "check_heartbeat"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 5. transcripto_drive_read_result
  .ts_register_tool(
    name = "transcripto_drive_read_result",
    description = paste0(
      "Read-only. Read the drive verdict (tools/_drive/result.json) of the ",
      "live session: status, ack_seq, applied_at, active_module, errors, ",
      "warnings and the object snapshot. The verdict is only trusted when ",
      "its session identity matches the live session; a leftover verdict ",
      "yields RESULT_SESSION_MISMATCH. Never writes and never runs code."),
    inputSchema = list(type = "object", properties = empty_obj,
                       additionalProperties = FALSE),
    handler = .ts_tool_read_result,
    annotations = list(
      title = "Read Drive Verdict",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("session", "bulk", "sc", "spatial"),
      intents = c("read_last_verdict", "inspect_module_vocabulary"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = TRUE
    )
  )

  # 6. transcripto_drive_snapshot
  .ts_register_tool(
    name = "transcripto_drive_snapshot",
    description = paste0(
      "Read-only and PASSIVE. Report the object snapshot published by the live ",
      "session's LAST verdict (tools/_drive/result.json), through a closed, ",
      "bounded projection: has_data, object_class, n_genes, n_samples, ",
      "error_state and per-module counters. Sample names, gene names, matrices, ",
      "absolute paths, the session token and raw logs are NEVER published. ",
      "Protocol state is reported separately from business state; the answer ",
      "marks whether the observation is stale and NEVER claims an analysis ",
      "finished. This tool issues no scenario and does not wait: it observes ",
      "what the app already published. Refusals: NO_SESSION, STALE_SESSION, ",
      "INVALID_PROTOCOL, READ_FAILED, RESULT_SESSION_MISMATCH, SESSION_MISMATCH."),
    inputSchema = list(
      type = "object",
      properties = list(
        expect = list(
          type = "object",
          description = paste0(
            "Optional pin. If `session_id` is given it must match the live ",
            "session's DERIVED id exactly, otherwise SESSION_MISMATCH. Use it to ",
            "observe the session you inspected and fail loudly if another has ",
            "taken over."),
          properties = list(session_id = list(type = "string")),
          additionalProperties = FALSE)),
      additionalProperties = FALSE),
    handler = .ts_tool_snapshot,
    annotations = list(
      title = "Read Passive Object Snapshot",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("session", "bulk", "sc", "spatial"),
      intents = c("inspect_loaded_data_summary", "check_module_counters"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = TRUE
    )
  )

  # 7. transcripto_drive_set_inputs (M3b)
  .ts_register_tool(
    name = "transcripto_drive_set_inputs",
    description = paste0(
      "CONTROLLED WRITE. Set allowlisted Shiny inputs for ONE module by writing ",
      "ONE tools/_drive/scenario.json with action=set_inputs, then stop. Values ",
      "are validated HERE (type, enum, bounds, length, payload size) BEFORE the ",
      "write, because the app accepts an out-of-range select value silently. ",
      "Five session-derived selects (condition_col, covariates, group_ref, ",
      "group_target, scores_source) are addressed BY INDEX: the wire value is ",
      "{index, vocab_rev} — a position in the app's PUBLISHED vocabulary ",
      "(transcripto_drive_read_result -> snapshot.modules.<module>.vocabulary) ",
      "and the revision pinned from that observation; the app resolves the ",
      "index into its own choices at apply time. ",
      "Requires a live, ARMED session and a non-wildcard `expect.session_token`. ",
      "Refuses unknown modules and inputs, module/input mismatches, stale or ",
      "replayed seq, an oversized payload, and for indexed inputs a missing or ",
      "empty vocabulary (INPUT_NOT_READY), a superseded revision (VOCAB_STALE), ",
      "an out-of-range index (INDEX_OUT_OF_RANGE), or ref == target ",
      "(PAYLOAD_REFUSED). Never clicks a button, never runs an action, never ",
      "waits, never touches a Shiny input directly, and never echoes a value ",
      "back. Refusals: NO_SESSION, STALE_SESSION, INVALID_PROTOCOL, ",
      "READ_FAILED, AMBIGUOUS_SESSION, SESSION_MISMATCH, ",
      "SESSION_ASSERTION_REQUIRED, SESSION_NOT_ARMED, MODULE_NOT_ALLOWED, ",
      "INPUT_NOT_ALLOWED, INPUT_MODULE_MISMATCH, VALUE_REFUSED, PAYLOAD_REFUSED, ",
      "PAYLOAD_TOO_LARGE, SEQ_STALE, INPUT_NOT_READY, VOCAB_STALE, ",
      "INDEX_OUT_OF_RANGE, SCENARIO_WRITE_FAILED."),
    inputSchema = list(
      type = "object",
      properties = list(
        seq = list(
          type = "integer", minimum = 1L,
          description = paste0(
            "Monotonic scenario sequence. MUST be greater than the session's ",
            "last_seq, otherwise SEQ_STALE.")),
        module = list(
           type = "string", enum = as.list(TS_MCP_SET_INPUT_MODULES),
           description = "The one module every input must belong to."),
        inputs = list(
          type = "object",
          description = paste0(
            "inputId -> value. Every id must be exposed by M3b and owned by ",
            "`module`; values are validated against a server-side schema. ",
            "Session-derived selects take {index, vocab_rev} — an index into ",
            "the app's published vocabulary, never the raw name.")),
        preserve_data = list(
          type = "boolean",
          description = "Defaults to true. False is refused by design in this grade."),
        expect = list(
          type = "object",
          description = paste0(
            "REQUIRED. A write must NAME its session: `session_id` (the DERIVED ",
            "id published by transcripto_drive_status) is mandatory and the ",
            "wildcard '*' is never accepted. The raw token is never published."),
          properties = list(
            session_id = list(type = "string"),
            pid = list(type = "integer"),
            started_at = list(type = "string")),
          required = list("session_id"),
          additionalProperties = FALSE)),
      required = list("seq", "module", "inputs", "expect"),
      additionalProperties = FALSE),
    handler = .ts_tool_set_inputs,
    annotations = list(
      title = "Set Module Analysis Parameters",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = FALSE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "configuration",
      modalities = c("bulk", "spatial"),
      intents = c("configure_analysis_parameters", "set_contrast_or_threshold"),
      side_effects = "writes_scenario_json",
      requires_armed = TRUE,
      requires_session = TRUE
    )
  )

  # 8. transcripto_drive_run (M3c)
  .ts_register_tool(
    name = "transcripto_drive_run",
    description = paste0(
      "CONTROLLED WRITE. Start ONE allowlisted run action for ONE module by ",
      "writing ONE tools/_drive/scenario.json with action=run_pipeline, then ",
      "stop. Requires a live, ARMED session and a non-wildcard ",
      "`expect.session_id`. Refuses an unknown or ambiguous action, a button ",
      "belonging to another module, a busy session (Contract B, read from the ",
      "published verdict), a stale or replayed seq, and a non-monotonic seq. ",
      "Reports `accepted` and NOTHING more: the run's own state ",
      "(applied|running|done|error|invalid) is published later in result.json. ",
      "Never clicks a button, never evaluates R, never calls Shiny/Seurat/DESeq2 ",
      "or a pathway function, never waits. Refusals: NO_SESSION, STALE_SESSION, ",
      "INVALID_PROTOCOL, READ_FAILED, AMBIGUOUS_SESSION, SESSION_MISMATCH, ",
      "SESSION_ASSERTION_REQUIRED, SESSION_NOT_ARMED, MODULE_NOT_ALLOWED, ",
      "ACTION_NOT_ALLOWED, ACTION_AMBIGUOUS, BUTTON_MODULE_MISMATCH, ",
      "JOB_ALREADY_RUNNING, PAYLOAD_REFUSED, PAYLOAD_TOO_LARGE, SEQ_STALE, ",
      "SCENARIO_WRITE_FAILED."),
    inputSchema = list(
      type = "object",
      properties = list(
        seq = list(
          type = "integer", minimum = 1L,
          description = paste0(
            "Monotonic scenario sequence. MUST be greater than the session's ",
            "last_seq, otherwise SEQ_STALE.")),
        module = list(
          type = "string", enum = as.list(TS_DRIVE_MODULES),
          description = "The one module the run action belongs to."),
        button = list(
          type = "string",
          enum = as.list(unique(unlist(TS_MCP_RUN_BUTTONS))),
          description = paste0(
            "The run action to fire. OPTIONAL only when the module exposes ",
            "exactly one; with several, omitting it yields ACTION_AMBIGUOUS.")),
        preserve_data = list(type = "boolean"),
        expect = list(
          type = "object",
          description = paste0(
            "REQUIRED. A write must NAME its session: `session_id` (the DERIVED ",
            "id published by transcripto_drive_status) is mandatory and the ",
            "wildcard '*' is never accepted. The raw token is never published."),
          properties = list(
            session_id = list(type = "string"),
            pid = list(type = "integer"),
            started_at = list(type = "string")),
          required = list("session_id"),
          additionalProperties = FALSE)),
      required = list("seq", "module", "expect"),
      additionalProperties = FALSE),
    handler = .ts_tool_run,
    annotations = list(
      title = "Trigger Module Compute Pipeline",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = FALSE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "execution",
      modalities = c("bulk", "sc", "spatial"),
      intents = c("run_analysis_pipeline", "execute_module_action"),
      side_effects = "writes_scenario_json",
      requires_armed = TRUE,
      requires_session = TRUE
    )
  )

  # 9. transcripto_drive_wait (M4)
  .ts_register_tool(
    name = "transcripto_drive_wait",
    description = paste0(
      "Bounded observation of ONE already-authorised run_pipeline seq. Polls ",
      "tools/_drive/result.json until ack_seq == seq reaches a TERMINAL status, ",
      "or timeout_s elapses. An UNCHANGED verdict is classified as stalled, ",
      "never as progress; during a long SYNCHRONOUS job the verdict is static ",
      "and the heartbeat stalls BY DESIGN, which never aborts the wait. ",
      "`timeout` means only that THIS CALL ended: never that the job failed or ",
      "finished. Requires a non-wildcard `expect.session_id`. With ",
      "observe=true, and ONLY after a terminal verdict, it writes exactly ONE ",
      "snapshot scenario and returns the module's published state; it never ",
      "writes while a run is in flight. `business_state.completion_verified` is ",
      "always false: no application-level completion contract exists. Refusals: ",
      "NO_SESSION, INVALID_PROTOCOL, READ_FAILED, SESSION_MISMATCH, ",
      "SESSION_ASSERTION_REQUIRED, SESSION_LOST, SEQ_STALE, SCENARIO_WRITE_FAILED, ",
      "OBSERVE_FAILED, OBSERVE_SKIPPED_NO_TERMINAL."),
    inputSchema = list(
      type = "object",
      properties = list(
        seq = list(type = "integer", minimum = 1L,
                   description = "The seq of the run_pipeline scenario to track."),
        module = list(type = "string", enum = as.list(TS_DRIVE_MODULES),
                      description = "The module the run action belonged to."),
        timeout_s = list(type = "integer", minimum = 1L,
                         maximum = TS_MCP_WAIT_MAX_S,
                         description = "Wall-clock bound for THIS call. Default 120."),
        poll_ms = list(type = "integer", minimum = TS_MCP_WAIT_MIN_MS,
                       maximum = TS_MCP_WAIT_MAX_MS,
                       description = "Poll interval; backs off while stalled. Default 500."),
        observe = list(type = "boolean",
                       description = paste0(
                         "Take exactly ONE fresh snapshot AFTER a terminal verdict and ",
                         "return the module's published state. Never during a running job.")),
        expect = list(
          type = "object",
          description = paste0(
            "REQUIRED. `session_id` (the DERIVED id published by ",
            "transcripto_drive_status) is mandatory; the wildcard '*' is never ",
            "accepted and the raw token is never published."),
          properties = list(
            session_id = list(type = "string"),
            pid = list(type = "integer"),
            started_at = list(type = "string")),
          required = list("session_id"),
          additionalProperties = FALSE)),
      required = list("seq", "module", "expect"),
      additionalProperties = FALSE),
    handler = .ts_tool_wait,
    annotations = list(
      title = "Wait For Running Job Verdict",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("session", "bulk", "sc", "spatial"),
      intents = c("wait_for_job_completion", "poll_protocol_verdict"),
      side_effects = "writes_scenario_json",
      requires_armed = FALSE,
      requires_session = TRUE
    )
  )

  # 10. transcripto_drive_set_armed (M2)
  .ts_register_tool(
    name = "transcripto_drive_set_armed",
    description = paste0(
      "Controlled arm/disarm of the LIVE drive poller. Writes ONLY ",
      "tools/_drive/arm.json, atomically, using the live session's own token. ",
      "Validates protocol, session identity (pid, started_at, session_token), ",
      "heartbeat freshness and selected-session metadata before writing, and ",
      "refuses stale, mismatched, malformed or ambiguous sessions ",
      "(NO_SESSION, STALE_SESSION, INVALID_PROTOCOL, READ_FAILED, ",
      "AMBIGUOUS_SESSION, SESSION_MISMATCH, ARM_WRITE_FAILED). THE ARMING ",
      "BOOTSTRAP: because the poller beats only while ARMED, an unarmed ",
      "session's handshake goes stale within the heartbeat timeout; this is ",
      "the ONE tool that may act on a stale handshake, and only when the ",
      "caller pins the session identity (session_id, or pid + started_at) ",
      "and the pinned pid is alive — reported as rescued_stale = true. A ",
      "wrong pin still fails closed (SESSION_MISMATCH). Never accepts the ",
      "wildcard token, never waits, never mutates Shiny inputs, never runs ",
      "code."),
    inputSchema = list(
      type = "object",
      properties = list(
        armed = list(
          type = "boolean",
          description = "true = arm the poller, false = disarm it. Required."),
        expect = list(
          type = "object",
          description = paste0(
            "Optional pin. Each field provided must match the live session ",
            "EXACTLY, otherwise SESSION_MISMATCH. Use it to arm the session you ",
            "inspected and fail loudly if another has taken over."),
          properties = list(
            session_id = list(type = "string"),
            pid = list(type = "integer"),
            started_at = list(type = "string"),
            session_token = list(type = "string")),
          additionalProperties = FALSE)),
      required = list("armed"),
      additionalProperties = FALSE),
    handler = .ts_tool_set_armed,
    annotations = list(
      title = "Arm Or Disarm Drive Poller",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "session_control",
      modalities = c("session"),
      intents = c("arm_drive_poller", "disarm_drive_poller", "rescue_stale_session"),
      side_effects = "writes_arm_json",
      requires_armed = FALSE,
      requires_session = TRUE
    )
  )

  # 11. transcripto_drive_state (M2)
  .ts_register_tool(
    name = "transcripto_drive_state",
    description = paste0(
      "Read the passive observation channel state digest emitted by the live ",
      "Biomentat session. Returns the latest state.json (session token, active module, ",
      "pipeline status, recent error count, and state hash). Differs from ",
      "transcripto_drive_status in that it provides a lightweight reactive ",
      "fingerprint without triggering an active drive read."),
    inputSchema = list(
      type = "object",
      properties = empty_obj,
      additionalProperties = FALSE),
    handler = .ts_tool_state,
    annotations = list(
      title = "Read Passive State Digest",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("session"),
      intents = c("read_reactive_state_digest", "check_active_module"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = TRUE
    )
  )

  # 12. transcripto_drive_datasets (P2)
  .ts_register_tool(
    name = "transcripto_drive_datasets",
    description = paste0(
      "List the datasets deposited in the Biomentat datasets root ",
      "(biomentat-exchange/v1 drops; PoC dataset directory, fiche 2026-11-02 ",
      "section 3.4). PASSIVE and READ-ONLY, and SESSION-FREE unlike ",
      "transcripto_drive_state: a filesystem listing answers before the app ",
      "is started. The root is resolved by the engine (TRANSCRIPTO_DATASETS_DIR ",
      "-> TRANSCRIPTO_DRIVE_DATA_DIR/datasets -> <project root>/datasets/data_sc) ",
      "and confined by the SAME allowlisted-roots rule as every import path ",
      "(OUTSIDE_ALLOWLIST refusal, never widened). Light listing: manifest ",
      "summary (dataset_id, species, matrix_type), directory and mtime per ",
      "dataset — NO validation verdicts (validate=FALSE); the app-side scan ",
      "(Bulk import > Datasets decouverts) validates and loads."),
    inputSchema = list(
      type = "object",
      properties = empty_obj,
      additionalProperties = FALSE),
    handler = .ts_tool_datasets,
    annotations = list(
      title = "List Discovered Datasets",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "data_ingestion",
      modalities = c("bulk", "sc", "spatial"),
      intents = c("list_available_datasets", "discover_local_drops"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 13. transcripto_drive_abort_inflight (W6.3 / ANTIGRAVITY_PROPOSALS Tool 12)
  .ts_register_tool(
    name = "transcripto_drive_abort_inflight",
    description = paste0(
      "Emergency deadlock recovery: purges an orphaned or stalled scenario.json ",
      "from the drive slot, writes an 'aborted' receipt in result.json when an ",
      "inflight seq for the current session was present, and clears SCENARIO_IN_FLIGHT ",
      "locks so subsequent writes can proceed."),
    inputSchema = list(
      type = "object",
      properties = list(
        expect = list(
          type = "object",
          description = paste0(
            "Optional pin. Each field provided must match the live session ",
            "EXACTLY, otherwise SESSION_MISMATCH."),
          properties = list(
            session_id = list(type = "string"),
            pid = list(type = "integer"),
            started_at = list(type = "string"),
            session_token = list(type = "string")),
          additionalProperties = FALSE)),
      additionalProperties = FALSE),
    handler = .ts_tool_abort_inflight,
    annotations = list(
      title = "Abort In-Flight Scenario",
      readOnlyHint = FALSE,
      destructiveHint = TRUE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "session_control",
      modalities = c("session"),
      intents = c("abort_inflight_scenario", "recover_wedged_drive"),
      side_effects = "clears_scenario_json",
      requires_armed = FALSE,
      requires_session = TRUE
    )
  )

  # 14. transcripto_drive_read_audit (SOTA R3 / audit analysis)
  .ts_register_tool(
    name = "transcripto_drive_read_audit",
    description = paste0(
      "Read and summarize the session agent_audit.jsonl log (total events, ",
      "per-tool and per-status counts, and the most recent audit entries). ",
      "READ-ONLY and SESSION-FREE."),
    inputSchema = list(
      type = "object",
      properties = list(
        max_rows = list(type = "integer", minimum = 1L, maximum = 500L)
      ),
      additionalProperties = FALSE),
    handler = .ts_tool_read_audit,
    annotations = list(
      title = "Read Agent Audit Log",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("session"),
      intents = c("read_audit_log", "inspect_mcp_history"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 15. transcripto_drive_export_audit (SOTA R3 / Quarto audit report)
  .ts_register_tool(
    name = "transcripto_drive_export_audit",
    description = paste0(
      "Export agent_audit.jsonl into a reproducible Quarto (.qmd) or RMarkdown (.rmd) ",
      "audit notebook in tools/_drive/ via ts_drive_export_audit_qmd()."),
    inputSchema = list(
      type = "object",
      properties = list(
        format = list(type = "string", enum = c("qmd", "rmd")),
        title = list(type = "string"),
        audit_path = list(type = "string"),
        out_path = list(type = "string")
      ),
      additionalProperties = FALSE),
    handler = .ts_tool_export_audit,
    annotations = list(
      title = "Export Audit Notebook (.qmd/.rmd)",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "export",
      modalities = c("session"),
      intents = c("export_audit_notebook", "generate_reproducible_report"),
      side_effects = "writes_audit_notebook",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 16. transcripto_analyze_cmap (SOTA R3 / built-in CMap connectivity)
  .ts_register_tool(
    name = "transcripto_analyze_cmap",
    description = paste0(
      "Score up- and down-regulated gene signatures against the built-in Biomentat ",
      "12-perturbagen CMap connectivity pack via score_cmap_connectivity(). ",
      "READ-ONLY and SESSION-FREE."),
    inputSchema = list(
      type = "object",
      properties = list(
        up_genes = list(type = "array", items = list(type = "string")),
        down_genes = list(type = "array", items = list(type = "string")),
        top_n = list(type = "integer", minimum = 1L, maximum = 50L)
      ),
      additionalProperties = FALSE),
    handler = .ts_tool_analyze_cmap,
    annotations = list(
      title = "Analyze CMap Connectivity",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("bulk"),
      intents = c("score_cmap_connectivity", "perturbagen_lookup"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 17. transcripto_capabilities (F-11 typed capability & RAM discovery)
  .ts_register_tool(
    name = "transcripto_capabilities",
    description = paste0(
      "Return the declarative Biomentat capability registry filtered by domain ",
      "with optional matrix RAM estimation. READ-ONLY and SESSION-FREE."),
    inputSchema = list(
      type = "object",
      properties = list(
        domain = list(type = "string", enum = c("all", "bulk", "sc", "spatial", "core")),
        n_genes = list(type = "integer", minimum = 1L, maximum = 1000000L),
        n_cells = list(type = "integer", minimum = 1L, maximum = 10000000L)
      ),
      additionalProperties = FALSE),
    handler = .ts_tool_capabilities,
    annotations = list(
      title = "Discover Capabilities & Estimate RAM",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("bulk", "sc", "spatial", "session"),
      intents = c("discover_capabilities", "estimate_ram"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 18. transcripto_query_s3_store (F-07/F-11 typed DuckDB Parquet S3 store query)
  .ts_register_tool(
    name = "transcripto_query_s3_store",
    description = paste0(
      "Query obs metadata from an S3 store (.parquet, .zarr, or .h5ad) using DuckDB ",
      "column pruning and SQL pushdown. READ-ONLY and SESSION-FREE."),
    inputSchema = list(
      type = "object",
      properties = list(
        path = list(type = "string"),
        columns = list(type = "array", items = list(type = "string")),
        filter_col = list(type = "string"),
        filter_values = list(type = "array", items = list(type = "string")),
        group_by = list(type = "string"),
        limit = list(type = "integer", minimum = 1L, maximum = 500L)
      ),
      required = list("path"),
      additionalProperties = FALSE),
    handler = .ts_tool_query_s3_store,
    annotations = list(
      title = "Query S3 Store Metadata (DuckDB)",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("sc", "spatial"),
      intents = c("inspect_s3_store", "query_parquet_disk"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 19. transcripto_sc_summary (Wave 4 read-only SC summary)
  .ts_register_tool(
    name = "transcripto_sc_summary",
    description = paste0(
      "Return a structured read-only Single-Cell summary (n_cells, n_genes, clusters, ",
      "reductions) from a local .json/.parquet/.zarr/.h5ad file or from drive state. ",
      "READ-ONLY and SESSION-FREE."),
    inputSchema = list(
      type = "object",
      properties = list(
        path = list(type = "string")
      ),
      additionalProperties = FALSE),
    handler = .ts_tool_sc_summary,
    annotations = list(
      title = "Read-Only Single-Cell Summary",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("sc"),
      intents = c("summarize_sc_dataset", "inspect_sc_clusters"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 20. transcripto_cross_omics_summary (Wave 4 read-only cross-omics summary)
  .ts_register_tool(
    name = "transcripto_cross_omics_summary",
    description = paste0(
      "Return a structured read-only Cross-Omics availability summary (Bulk, SC, Spatial, ",
      "concordance readiness, scratchpad genes) from drive state. READ-ONLY and SESSION-FREE."),
    inputSchema = list(
      type = "object",
      properties = empty_obj,
      additionalProperties = FALSE),
    handler = .ts_tool_cross_omics_summary,
    annotations = list(
      title = "Read-Only Cross-Omics Summary",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("bulk", "sc", "spatial", "session"),
      intents = c("summarize_cross_omics", "check_concordance_readiness"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 21. transcripto_router_search_tools (A-AI-06 BioMCP dynamic tool discovery)
  .ts_register_tool(
    name = "transcripto_router_search_tools",
    description = paste0(
      "Dynamic MCP tool discovery (A-AI-06 / BioMCP pattern). Searches registered tools by ",
      "keyword, modality, category, or read_only hint, returning compact descriptors without ",
      "full schemas unless include_schema=true. READ-ONLY and SESSION-FREE."),
    inputSchema = list(
      type = "object",
      properties = list(
        query = list(type = "string", description = "Free-text search tokens."),
        modality = list(type = "string", enum = TS_MCP_SEMANTIC_MODALITIES),
        category = list(type = "string", enum = TS_MCP_SEMANTIC_CATEGORIES),
        read_only = list(type = "boolean"),
        include_schema = list(type = "boolean"),
        limit = list(type = "integer", minimum = 1L, maximum = 50L)
      ),
      additionalProperties = FALSE),
    handler = .ts_tool_router_search,
    annotations = list(
      title = "Dynamic MCP Tool Search (A-AI-06)",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("bulk", "sc", "spatial", "session"),
      intents = c("discover_tools", "search_tools"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 22. transcripto_router_call_tool (A-AI-06 BioMCP dynamic dispatcher)
  .ts_register_tool(
    name = "transcripto_router_call_tool",
    description = paste0(
      "Dynamic MCP tool dispatcher (A-AI-06 / BioMCP pattern). Invokes one allowlisted ",
      "registered tool by name with typed argument validation and anti-recursion protection. ",
      "Always discover targets via transcripto_router_search_tools first."),
    inputSchema = list(
      type = "object",
      properties = list(
        tool_name = list(type = "string", description = "Target registered MCP tool name."),
        arguments = list(type = "object", description = "Arguments object passed to target tool.")
      ),
      required = list("tool_name"),
      additionalProperties = FALSE),
    handler = .ts_tool_router_call_placeholder,
    annotations = list(
      title = "Dynamic MCP Tool Call Router (A-AI-06)",
      readOnlyHint = FALSE,
      destructiveHint = FALSE,
      idempotentHint = FALSE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "session_control",
      modalities = c("bulk", "sc", "spatial", "session"),
      intents = c("call_tool", "route_tool"),
      side_effects = "writes_scenario_json",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  # 23. transcripto_spatial_viewer_state (A-SP-12 odon_mcp live viewer tool)
  .ts_register_tool(
    name = "transcripto_spatial_viewer_state",
    description = paste0(
      "Inspect live Spatial viewer state (active tab, loaded dims, selected gene, viewport, ",
      "ROI count) and optionally validate a preview viewer command (set_gene, set_palette, ",
      "set_opacity, set_zoom_region, toggle_layer, focus_tab, snapshot). READ-ONLY."),
    inputSchema = list(
      type = "object",
      properties = list(
        command_action = list(
          type = "string",
          enum = c("set_gene", "set_palette", "set_opacity", "set_zoom_region",
                   "toggle_layer", "focus_tab", "snapshot")
        ),
        command_params = list(type = "object")
      ),
      additionalProperties = FALSE),
    handler = .ts_tool_spatial_viewer_state,
    annotations = list(
      title = "Spatial Live Viewer State & Command Preview (A-SP-12)",
      readOnlyHint = TRUE,
      destructiveHint = FALSE,
      idempotentHint = TRUE,
      openWorldHint = FALSE
    ),
    semantic = list(
      category = "observation",
      modalities = c("spatial", "session"),
      intents = c("inspect_spatial_viewer", "preview_viewer_command"),
      side_effects = "none",
      requires_armed = FALSE,
      requires_session = FALSE
    )
  )

  invisible(.ts_tool_order)
}

.ts_init_tool_registry()

.ts_tools <- function() {
  lapply(.ts_tool_order, function(nm) {
    spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
    list(
      name = spec$name,
      description = spec$description,
      inputSchema = spec$inputSchema,
      annotations = spec$annotations,
      x_semantic = spec$x_semantic
    )
  })
}

#' Query registered MCP tools by semantic intent, category, modality, or read-only hint
.ts_resolve_semantic_tools <- function(intent = NULL, category = NULL,
                                       modality = NULL, read_only = NULL) {
  out <- list()
  for (nm in .ts_tool_order) {
    spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
    sem <- spec$x_semantic
    if (!is.null(category) && !identical(sem$category, category)) next
    if (!is.null(modality) && !modality %in% unlist(sem$modalities)) next
    if (!is.null(intent) && !intent %in% unlist(sem$intents)) next
    if (!is.null(read_only) && !identical(isTRUE(spec$annotations$readOnlyHint), isTRUE(read_only))) next
    out[[length(out) + 1L]] <- spec
  }
  out
}

#' Audit semantic tool registry completeness and consistency
.ts_mcp_semantic_problems <- function() {
  problems <- character(0L)
  if (length(.ts_tool_order) != 23L) {
    problems <- c(problems, sprintf("expected 23 registered tools, got %d", length(.ts_tool_order)))
  }
  for (nm in .ts_tool_order) {
    if (!exists(nm, envir = .ts_tool_registry, inherits = FALSE)) {
      problems <- c(problems, sprintf("missing registry entry for '%s'", nm))
      next
    }
    spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
    if (!is.function(spec$handler)) {
      problems <- c(problems, sprintf("tool '%s' has non-function handler", nm))
    }
    if (!identical(spec$inputSchema$type, "object")) {
      problems <- c(problems, sprintf("tool '%s' inputSchema$type != 'object'", nm))
    }
    sem <- spec$x_semantic
    if (is.null(sem) || !sem$category %in% TS_MCP_SEMANTIC_CATEGORIES) {
      problems <- c(problems, sprintf("tool '%s' has invalid semantic category", nm))
    }
    if (is.null(sem) || length(sem$intents) == 0L) {
      problems <- c(problems, sprintf("tool '%s' has empty semantic intents", nm))
    }
    ro_hint <- isTRUE(spec$annotations$readOnlyHint)
    no_side <- identical(sem$side_effects, "none")
    if (!identical(ro_hint, no_side)) {
      problems <- c(problems, sprintf("tool '%s' readOnlyHint vs side_effects mismatch", nm))
    }
  }
  problems
}

.ts_supported_versions <- c("2024-11-05", "2025-06-18")
.ts_preferred_version <- "2025-06-18"

.ts_initialize <- function(params) {
  want <- if (is.list(params)) .as_chr(params$protocolVersion) else NA_character_
  ver <- if (!is.na(want) && want %in% .ts_supported_versions) want else .ts_preferred_version
  list(
    protocolVersion = ver,
    capabilities = list(tools = list(listChanged = FALSE)),
    serverInfo = list(name = "biomentat-drive", version = "0.6.0-m4"),
    instructions = paste0(
      "Access to a LIVE Biomentat drive session. Twelve tools: six read-only ",
      "(status, verdict, state digest, passive snapshot, bounded read of the ",
      "exported artefact, dataset directory listing), one controlled import (import, ",
      "action=import_file only), one controlled input write (set_inputs), ",
      "one controlled run (run, action=run_pipeline only), one bounded observation ",
      "(wait), one controlled arm/disarm and one controlled export (export, the ",
      "artefact of one app-declared route). Every write touches ONE file and is ",
      "acknowledged as a WRITE, never as a business outcome; `wait` never claims an ",
      "analysis finished. No code is executed, no session is selected and no ",
      "analysis is computed here.")
  )
}

.ts_mcp_is_dry_run <- function(args = NULL) {
  tolower(trimws(Sys.getenv("BIOMENTAT_MCP_DRY_RUN", ""))) %in% c("1", "true", "yes")
}

.ts_mcp_check_write_approval <- function(tool_name) {
  req_flag <- tolower(trimws(Sys.getenv("BIOMENTAT_MCP_REQUIRE_APPROVAL", "")))
  if (!(req_flag %in% c("1", "true", "yes"))) {
    return(list(ok = TRUE))
  }
  deny <- function(reason) {
    list(
      ok = FALSE,
      message = sprintf(
        "Write approval required for '%s' (%s): provide a valid non-expired tools/_drive/approval.json.",
        tool_name, reason
      )
    )
  }
  app_path <- tryCatch(ts_drive_path("approval.json"), error = function(e) "")
  if (!nzchar(app_path) || !file.exists(app_path) || dir.exists(app_path)) {
    return(deny("approval.json missing"))
  }
  doc <- tryCatch(jsonlite::fromJSON(app_path, simplifyVector = FALSE), error = function(e) NULL)
  if (!is.list(doc) || !isTRUE(doc$approved)) {
    return(deny("approved != true"))
  }
  doc_tool <- as.character(doc$tool %||% "")[1L]
  if (!(identical(doc_tool, tool_name) || identical(doc_tool, "*"))) {
    return(deny(sprintf("tool mismatch ('%s')", doc_tool)))
  }
  if (!is.null(doc$expires_at)) {
    exp_ok <- FALSE
    if (is.numeric(doc$expires_at) && length(doc$expires_at) == 1L && is.finite(doc$expires_at)) {
      exp_ok <- as.numeric(doc$expires_at) > as.numeric(Sys.time())
    } else if (is.character(doc$expires_at) && length(doc$expires_at) == 1L) {
      ts_exp <- suppressWarnings(as.POSIXct(doc$expires_at, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
      if (is.na(ts_exp)) {
        ts_exp <- suppressWarnings(as.POSIXct(doc$expires_at, tz = "UTC"))
      }
      exp_ok <- !is.na(ts_exp) && ts_exp > Sys.time()
    }
    if (!isTRUE(exp_ok)) {
      return(deny("approval expired or invalid expires_at"))
    }
  }
  env_tok <- Sys.getenv("BIOMENTAT_MCP_APPROVAL_TOKEN", "")
  if (nzchar(env_tok)) {
    doc_tok <- as.character(doc$token %||% "")[1L]
    if (!identical(doc_tok, env_tok)) {
      return(deny("token mismatch"))
    }
  }
  list(ok = TRUE)
}

.ts_mcp_write_guard <- function(tool_name, args = list()) {
  entry <- if (exists(tool_name, envir = .ts_tool_registry, inherits = FALSE)) {
    get(tool_name, envir = .ts_tool_registry, inherits = FALSE)
  } else {
    NULL
  }
  if (is.null(entry)) return(NULL)
  if (isTRUE(entry$annotations$readOnlyHint) || identical(entry$x_semantic$side_effects, "none")) {
    return(NULL)
  }
  if (.ts_mcp_is_dry_run(args)) {
    if (exists("ts_drive_append_audit", mode = "function")) {
      tryCatch(
        ts_drive_append_audit(list(
          event = "mcp_dry_run",
          tool = tool_name,
          dry_run = TRUE,
          side_effects = entry$x_semantic$side_effects
        )),
        error = function(e) NULL
      )
    }
    return(list(
      content = list(list(type = "text", text = sprintf(
        "DRY_RUN: '%s' would execute side_effects='%s' (no state modified).",
        tool_name, entry$x_semantic$side_effects
      ))),
      structuredContent = list(
        ok = TRUE,
        dry_run = TRUE,
        executed = FALSE,
        tool = tool_name,
        side_effects = entry$x_semantic$side_effects
      ),
      isError = FALSE
    ))
  }
  chk <- .ts_mcp_check_write_approval(tool_name)
  if (!isTRUE(chk$ok)) {
    return(.ts_tool_err("APPROVAL_REQUIRED", chk$message))
  }
  NULL
}

.ts_dispatch <- function(req) {
  has_id <- "id" %in% names(req)
  id <- if (has_id) req$id else NULL
  method <- .as_chr(req$method)
  if (is.na(method)) {
    if (!has_id) return(NULL)
    return(.ts_error(id, -32600, "Invalid Request: 'method' must be one string."))
  }
  # Notifications never get a reply.
  if (startsWith(method, "notifications/")) return(NULL)

  if (identical(method, "initialize")) return(.ts_result(id, .ts_initialize(req$params)))
  # An MCP result envelope is an OBJECT: `{}`, not jsonlite's `[]` for list().
  if (identical(method, "ping")) return(.ts_result(id, .ts_empty_object()))
  if (identical(method, "tools/list")) return(.ts_result(id, list(tools = .ts_tools())))

  if (identical(method, "tools/call")) {
    params <- req$params
    nm <- if (is.list(params)) .as_chr(params$name) else NA_character_
    if (is.na(nm)) return(.ts_error(id, -32602, "Invalid params: 'name' must be one string."))
    if (exists("ts_otel_with_span", mode = "function")) {
      return(ts_otel_with_span(
        paste0("mcp.tool.", nm),
        attributes = list(mcp.tool = nm),
        .ts_dispatch_tool_call(id, params, nm)
      ))
    }
    return(.ts_dispatch_tool_call(id, params, nm))
  }

  if (!has_id) return(NULL)
  .ts_error(id, -32601, sprintf("Method not found: %s", method))
}

.ts_dispatch_tool_call <- function(id, params, nm) {
    if (identical(nm, "transcripto_drive_status")) return(.ts_result(id, .ts_tool_status()))
    if (identical(nm, "transcripto_drive_state")) return(.ts_result(id, .ts_tool_state()))
    if (identical(nm, "transcripto_drive_datasets")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      return(.ts_result(id, .ts_tool_datasets(modality = args$modality)))
    }
    if (identical(nm, "transcripto_drive_import")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      # PROTOCOL-level shape checks stay here; domain refusals live in the tool.
      sq <- args$seq
      if (!is.numeric(sq) || length(sq) != 1L || is.na(sq)) {
        return(.ts_error(id, -32602, "Invalid params: 'seq' must be one integer."))
      }
      md <- args$module
      if (!is.character(md) || length(md) != 1L || is.na(md)) {
        return(.ts_error(id, -32602, "Invalid params: 'module' must be one string."))
      }
      blk <- args$import
      if (!is.list(blk)) {
        return(.ts_error(id, -32602, "Invalid params: 'import' must be an object."))
      }
      ex <- args$expect
      if (!is.list(ex) || length(ex) == 0L) {
        return(.ts_error(id, -32602,
                         "Invalid params: 'expect' is required and must be a non-empty object."))
      }
      bad <- setdiff(names(ex), .ts_expect_fields)
      if (length(bad)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_import(sq, md, blk, ex)))
    }
    if (identical(nm, "transcripto_drive_read_result")) {
      return(.ts_result(id, .ts_tool_read_result()))
    }
    if (identical(nm, "transcripto_drive_snapshot")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      ex <- args$expect
      if (!is.null(ex)) {
        if (!is.list(ex) || length(ex) == 0L) {
          return(.ts_error(id, -32602, "Invalid params: 'expect' must be a non-empty object."))
        }
        bad <- setdiff(names(ex), "session_id")
        if (length(bad)) {
          return(.ts_error(id, -32602, sprintf(
            "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
        }
      }
      return(.ts_result(id, .ts_tool_snapshot(ex)))
    }
    if (identical(nm, "transcripto_drive_set_inputs")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      # PROTOCOL-level shape checks stay here: a malformed request is NOT a
      # domain error, and the two channels are never conflated.
      sq <- args$seq
      if (!is.numeric(sq) || length(sq) != 1L || is.na(sq)) {
        return(.ts_error(id, -32602, "Invalid params: 'seq' must be one integer."))
      }
      md <- args$module
      if (!is.character(md) || length(md) != 1L || is.na(md)) {
        return(.ts_error(id, -32602, "Invalid params: 'module' must be one string."))
      }
      ins <- args$inputs
      if (!is.list(ins)) {
        return(.ts_error(id, -32602, "Invalid params: 'inputs' must be an object."))
      }
      pd <- if (is.null(args$preserve_data)) TRUE else args$preserve_data
      if (!is.logical(pd) || length(pd) != 1L || is.na(pd)) {
        return(.ts_error(id, -32602, "Invalid params: 'preserve_data' must be true or false."))
      }
      ex <- args$expect
      if (!is.list(ex) || length(ex) == 0L) {
        return(.ts_error(id, -32602,
                         "Invalid params: 'expect' is required and must be a non-empty object."))
      }
      bad <- setdiff(names(ex), .ts_expect_fields)
      if (length(bad)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_set_inputs(sq, md, ins, pd, ex)))
    }
    if (identical(nm, "transcripto_drive_run")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      sq <- args$seq
      if (!is.numeric(sq) || length(sq) != 1L || is.na(sq)) {
        return(.ts_error(id, -32602, "Invalid params: 'seq' must be one integer."))
      }
      md <- args$module
      if (!is.character(md) || length(md) != 1L || is.na(md)) {
        return(.ts_error(id, -32602, "Invalid params: 'module' must be one string."))
      }
      bt <- args$button
      if (!is.null(bt) && (!is.character(bt) || length(bt) != 1L || is.na(bt))) {
        return(.ts_error(id, -32602, "Invalid params: 'button' must be one string."))
      }
      pd <- if (is.null(args$preserve_data)) TRUE else args$preserve_data
      if (!is.logical(pd) || length(pd) != 1L || is.na(pd)) {
        return(.ts_error(id, -32602, "Invalid params: 'preserve_data' must be true or false."))
      }
      ex <- args$expect
      if (!is.list(ex) || length(ex) == 0L) {
        return(.ts_error(id, -32602,
                         "Invalid params: 'expect' is required and must be a non-empty object."))
      }
      bad <- setdiff(names(ex), .ts_expect_fields)
      if (length(bad)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_run(sq, md, bt, pd, ex)))
    }
    if (identical(nm, "transcripto_drive_wait")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      bad <- setdiff(names(args), TS_MCP_WAIT_FIELDS)
      if (length(bad)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown wait field(s): %s", paste(bad, collapse = ", "))))
      }
      sq <- args$seq
      if (!.ts_wait_integer(sq) || sq < 1) {
        return(.ts_error(id, -32602, "Invalid params: 'seq' must be one integer >= 1."))
      }
      md <- args$module
      if (!is.character(md) || length(md) != 1L || is.na(md) || !md %in% TS_DRIVE_MODULES) {
        return(.ts_error(id, -32602, "Invalid params: 'module' must be one allowed drive module."))
      }
      tmo <- if (is.null(args$timeout_s)) TS_MCP_WAIT_DEFAULT_S else args$timeout_s
      if (!.ts_wait_integer(tmo) || tmo < 1 || tmo > TS_MCP_WAIT_MAX_S) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: 'timeout_s' must be an integer in [1, %d].", TS_MCP_WAIT_MAX_S)))
      }
      pms <- if (is.null(args$poll_ms)) TS_MCP_WAIT_DEFAULT_MS else args$poll_ms
      if (!.ts_wait_integer(pms) || pms < TS_MCP_WAIT_MIN_MS || pms > TS_MCP_WAIT_MAX_MS) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: 'poll_ms' must be an integer in [%d, %d].",
          TS_MCP_WAIT_MIN_MS, TS_MCP_WAIT_MAX_MS)))
      }
      ob <- if (is.null(args$observe)) FALSE else args$observe
      if (!is.logical(ob) || length(ob) != 1L || is.na(ob)) {
        return(.ts_error(id, -32602, "Invalid params: 'observe' must be true or false."))
      }
      ex <- args$expect
      if (!is.list(ex) || length(ex) == 0L) {
        return(.ts_error(id, -32602,
                         "Invalid params: 'expect' is required and must be a non-empty object."))
      }
      bad <- setdiff(names(ex), TS_MCP_WAIT_EXPECT_FIELDS)
      if (length(bad)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_wait(as.integer(sq), md, as.integer(tmo),
                                          as.integer(pms), ob, ex)))
    }
    if (identical(nm, "transcripto_drive_set_armed")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      armed <- args$armed
      # Protocol-level validation stays here: a malformed request is NOT a domain error.
      if (is.null(armed) || !is.logical(armed) || length(armed) != 1L || is.na(armed)) {
        return(.ts_error(id, -32602, "Invalid params: 'armed' must be true or false."))
      }
      ex <- args$expect
      if (!is.null(ex)) {
        if (!is.list(ex) || length(ex) == 0L) {
          return(.ts_error(id, -32602, "Invalid params: 'expect' must be a non-empty object."))
        }
        bad <- setdiff(names(ex), .ts_expect_fields)
        if (length(bad)) {
          return(.ts_error(id, -32602, sprintf(
            "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
        }
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_set_armed(isTRUE(armed), ex)))
    }
    # S2/S2b — the export tool. The caller names only WHICH closed route; the
    # route's handler, outputId, destination, filename and format are the APP's
    # choice and are not parameters. `additionalProperties = FALSE` in the schema
    # and this strict field check are the two halves of the same promise, and
    # both are needed: a schema a client ignores is not a boundary.
    if (identical(nm, "transcripto_drive_export")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      md <- args$module
      if (!is.character(md) || length(md) != 1L || is.na(md)) {
        return(.ts_error(id, -32602, "Invalid params: 'module' must be one string."))
      }
      ex <- args$expect
      if (is.null(ex) || !is.list(ex) || length(ex) == 0L) {
        return(.ts_error(id, -32602,
          "Invalid params: 'expect' is required and must be a non-empty object: an export writes to the live session and must name it."))
      }
      bad <- setdiff(names(ex), .ts_expect_fields)
      if (length(bad)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
      }
      unknown <- setdiff(names(args), c("seq", "module", "expect"))
      if (length(unknown)) {
        return(.ts_error(id, -32602, sprintf(
          paste("Invalid params: transcripto_drive_export takes only `seq`, `module` and `expect`;",
                "unknown field(s): %s. The route's destination, the filename and the",
                "format are the APP's choice and are not parameters."),
          paste(unknown, collapse = ", "))))
      }
      sq <- args$seq
      if (is.null(sq) || !is.numeric(sq)) {
        return(.ts_error(id, -32602, "Invalid params: 'seq' must be an integer >= 1."))
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_export(sq, md, ex)))
    }
    # R1 — the bounded read. Protocol-level shape checks stay HERE (-32602:
    # type errors, unknown fields, missing required); domain refusals
    # (bounds, seq staleness, missing export target) are tool results with
    # domain codes. `expect` mirrors the export assertion WITHOUT
    # session_token: the raw token is never a caller-supplied field.
    if (identical(nm, "transcripto_drive_read")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      ex <- args$expect
      if (is.null(ex) || !is.list(ex) || length(ex) == 0L) {
        return(.ts_error(id, -32602,
          "Invalid params: 'expect' is required and must be a non-empty object: a read triggers an app-side action and must name the live session."))
      }
      bad <- setdiff(names(ex), setdiff(.ts_expect_fields, "session_token"))
      if (length(bad)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown 'expect' field(s): %s (a read never takes session_token: the raw token is not a caller-supplied value)",
          paste(bad, collapse = ", "))))
      }
      unknown <- setdiff(names(args), c("seq", "max_rows", "expect"))
      if (length(unknown)) {
        return(.ts_error(id, -32602, sprintf(
          paste("Invalid params: transcripto_drive_read takes only `seq`, `max_rows` and `expect`;",
                "unknown field(s): %s. There is NO route or handle argument: the read",
                "targets the current export verdict, one read per completed export."),
          paste(unknown, collapse = ", "))))
      }
      sq <- args$seq
      if (is.null(sq) || !is.numeric(sq)) {
        return(.ts_error(id, -32602, "Invalid params: 'seq' must be an integer >= 1."))
      }
      mr <- args$max_rows
      if (!is.null(mr) && !is.numeric(mr)) {
        return(.ts_error(id, -32602, "Invalid params: 'max_rows' must be an integer."))
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_read(sq, mr, ex)))
    }
    if (identical(nm, "transcripto_drive_abort_inflight")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      unknown <- setdiff(names(args), "expect")
      if (length(unknown)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown argument(s) for transcripto_drive_abort_inflight: %s",
          paste(unknown, collapse = ", "))))
      }
      ex <- args$expect
      if (!is.null(ex)) {
        if (!is.list(ex) || length(ex) == 0L) {
          return(.ts_error(id, -32602, "Invalid params: 'expect' must be a non-empty object."))
        }
        bad <- setdiff(names(ex), .ts_expect_fields)
        if (length(bad)) {
          return(.ts_error(id, -32602, sprintf(
            "Invalid params: unknown 'expect' field(s): %s", paste(bad, collapse = ", "))))
        }
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_abort_inflight(ex)))
    }
    if (identical(nm, "transcripto_drive_read_audit")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      unknown <- setdiff(names(args), "max_rows")
      if (length(unknown)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown argument(s) for transcripto_drive_read_audit: %s",
          paste(unknown, collapse = ", "))))
      }
      if (!is.null(args$max_rows) && !is.numeric(args$max_rows)) {
        return(.ts_error(id, -32602, "Invalid params: 'max_rows' must be an integer."))
      }
      return(.ts_result(id, .ts_tool_read_audit(max_rows = args$max_rows)))
    }
    if (identical(nm, "transcripto_drive_export_audit")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      unknown <- setdiff(names(args), c("format", "title", "audit_path", "out_path"))
      if (length(unknown)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown argument(s) for transcripto_drive_export_audit: %s",
          paste(unknown, collapse = ", "))))
      }
      if (!is.null(args$format) && (!is.character(args$format) || length(args$format) != 1L || is.na(args$format))) {
        return(.ts_error(id, -32602, "Invalid params: 'format' must be a string ('qmd' or 'rmd')."))
      }
      if (!is.null(args$title) && (!is.character(args$title) || length(args$title) != 1L || is.na(args$title))) {
        return(.ts_error(id, -32602, "Invalid params: 'title' must be a string."))
      }
      if (!is.null(args$audit_path) && (!is.character(args$audit_path) || length(args$audit_path) != 1L || is.na(args$audit_path))) {
        return(.ts_error(id, -32602, "Invalid params: 'audit_path' must be a string."))
      }
      if (!is.null(args$out_path) && (!is.character(args$out_path) || length(args$out_path) != 1L || is.na(args$out_path))) {
        return(.ts_error(id, -32602, "Invalid params: 'out_path' must be a string."))
      }
      guard_res <- .ts_mcp_write_guard(nm, args)
      if (!is.null(guard_res)) return(.ts_result(id, guard_res))
      return(.ts_result(id, .ts_tool_export_audit(
        format = args$format %||% "qmd",
        title = args$title %||% "Biomentat Agent Audit Notebook",
        audit_path = args$audit_path,
        out_path = args$out_path
      )))
    }
    if (identical(nm, "transcripto_analyze_cmap")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      unknown <- setdiff(names(args), c("up_genes", "down_genes", "top_n"))
      if (length(unknown)) {
        return(.ts_error(id, -32602, sprintf(
          "Invalid params: unknown argument(s) for transcripto_analyze_cmap: %s",
          paste(unknown, collapse = ", "))))
      }
      if (!is.null(args$top_n) && !is.numeric(args$top_n)) {
        return(.ts_error(id, -32602, "Invalid params: 'top_n' must be an integer."))
      }
      return(.ts_result(id, .ts_tool_analyze_cmap(
        up_genes = args$up_genes %||% character(0),
        down_genes = args$down_genes %||% character(0),
        top_n = args$top_n %||% 10L
      )))
    }
    if (nm %in% c("transcripto_capabilities", "transcripto_query_s3_store")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
      if (exists("ts_mcp_validate_typed_args", mode = "function")) {
        chk <- ts_mcp_validate_typed_args(args, spec$inputSchema)
        if (!isTRUE(chk$ok)) {
          return(.ts_error(id, -32602, sprintf("Invalid params: %s", paste(chk$errors, collapse = " "))))
        }
      }
      if (identical(nm, "transcripto_capabilities")) {
        return(.ts_result(id, .ts_tool_capabilities(
          domain = args$domain %||% "all",
          n_genes = args$n_genes,
          n_cells = args$n_cells
        )))
      }
      return(.ts_result(id, .ts_tool_query_s3_store(
        path = args$path,
        columns = args$columns,
        filter_col = args$filter_col,
        filter_values = args$filter_values,
        group_by = args$group_by,
        limit = args$limit %||% 100L
      )))
    }
    if (nm %in% c("transcripto_sc_summary", "transcripto_cross_omics_summary")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
      if (exists("ts_mcp_validate_typed_args", mode = "function")) {
        chk <- ts_mcp_validate_typed_args(args, spec$inputSchema)
        if (!isTRUE(chk$ok)) {
          return(.ts_error(id, -32602, sprintf("Invalid params: %s", paste(chk$errors, collapse = " "))))
        }
      }
      if (identical(nm, "transcripto_sc_summary")) {
        return(.ts_result(id, .ts_tool_sc_summary(path = args$path)))
      }
      return(.ts_result(id, .ts_tool_cross_omics_summary()))
    }
    if (identical(nm, "transcripto_router_search_tools")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
      if (exists("ts_mcp_validate_typed_args", mode = "function")) {
        chk <- ts_mcp_validate_typed_args(args, spec$inputSchema)
        if (!isTRUE(chk$ok)) {
          return(.ts_error(id, -32602, sprintf("Invalid params: %s", paste(chk$errors, collapse = " "))))
        }
      }
      return(.ts_result(id, .ts_tool_router_search(
        query = args$query %||% "",
        modality = args$modality,
        category = args$category,
        read_only = args$read_only,
        include_schema = isTRUE(args$include_schema),
        limit = args$limit %||% 15L
      )))
    }
    if (identical(nm, "transcripto_router_call_tool")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
      if (exists("ts_mcp_validate_typed_args", mode = "function")) {
        chk <- ts_mcp_validate_typed_args(args, spec$inputSchema)
        if (!isTRUE(chk$ok)) {
          return(.ts_error(id, -32602, sprintf("Invalid params: %s", paste(chk$errors, collapse = " "))))
        }
      }
      target_nm <- args$tool_name
      target_args <- if (is.null(args$arguments)) list() else args$arguments
      target_spec <- if (is.character(target_nm) && length(target_nm) == 1L && !is.na(target_nm) &&
                         nzchar(trimws(target_nm)) &&
                         exists(trimws(target_nm), envir = .ts_tool_registry, inherits = FALSE)) {
        get(trimws(target_nm), envir = .ts_tool_registry, inherits = FALSE)
      } else {
        NULL
      }
      v <- ts_mcp_router_validate_call(
        tool_name = target_nm,
        arguments = target_args,
        allowed_tools = .ts_tool_order,
        schema = if (is.list(target_spec)) target_spec$inputSchema else NULL
      )
      if (!isTRUE(v$ok)) {
        return(.ts_error(id, -32602, v$error %||% "Invalid router call."))
      }
      if (exists("ts_drive_append_audit", mode = "function")) {
        tryCatch(
          ts_drive_append_audit(list(
            event = "mcp_router_dispatch",
            tool = nm,
            target = v$tool_name,
            read_only = isTRUE(target_spec$annotations$readOnlyHint)
          )),
          error = function(e) NULL
        )
      }
      return(.ts_dispatch(list(
        jsonrpc = "2.0",
        id = id,
        method = "tools/call",
        params = list(name = v$tool_name, arguments = target_args)
      )))
    }
    if (identical(nm, "transcripto_spatial_viewer_state")) {
      args <- if (is.list(params$arguments)) params$arguments else list()
      spec <- get(nm, envir = .ts_tool_registry, inherits = FALSE)
      if (exists("ts_mcp_validate_typed_args", mode = "function")) {
        chk <- ts_mcp_validate_typed_args(args, spec$inputSchema)
        if (!isTRUE(chk$ok)) {
          return(.ts_error(id, -32602, sprintf("Invalid params: %s", paste(chk$errors, collapse = " "))))
        }
      }
      return(.ts_result(id, .ts_tool_spatial_viewer_state(
        command_action = args$command_action,
        command_params = args$command_params
      )))
    }
    return(.ts_error(id, -32602, sprintf("Unknown tool: %s", nm)))
}

# --- 9. Main loop -----------------------------------------------------------

.ts_serve <- function() {
  con <- file("stdin", "rb")
  on.exit(try(close(con), silent = TRUE), add = TRUE)
  repeat {
    msg <- .ts_read_message(con)
    if (is.null(msg)) break                        # clean EOF at a boundary -> exit 0
    if (isTRUE(msg$too_long)) break                # cannot re-frame -> controlled stop
    last <- isTRUE(msg$eof)                        # final line, no trailing LF
    text <- .ts_strip_cr(msg$text)

    # A blank line carries no message: ignore it rather than answer an error.
    if (nzchar(trimws(text))) {
      req <- tryCatch(jsonlite::fromJSON(text, simplifyVector = FALSE),
                      error = function(e) NULL)
      if (is.null(req) || !is.list(req)) {
        # Controlled protocol response, then RECOVER: the loop continues, so one
        # malformed line cannot take the session down.
        .ts_write_message(.ts_json(
          .ts_error(NULL, -32700, "Parse error: not a valid JSON-RPC message.")))
      } else {
        resp <- tryCatch(.ts_dispatch(req), error = function(e) {
          .ts_error(if ("id" %in% names(req)) req$id else NULL, -32603,
                    paste0("Internal error: ", .ts_clean(conditionMessage(e), 200L)))
        })
        if (!is.null(resp)) .ts_write_message(.ts_json(resp))
      }
    }
    if (last) break
  }
  invisible(0L)
}

# --- 1b. `--check`, SECOND phase --------------------------------------------
# Runs HERE, at the END, because it needs the drive files SOURCED (section 2)
# and the value schema DEFINED (section 7e). R defines top to bottom, so calling
# this from section 1 would be a "could not find function" error.
if ("--check" %in% .args) {
  drive_ok <- (file.exists(file.path(.project_root, "R", "core", "drive_watcher.R")) ||
               file.exists(file.path(.project_root, "tools", "pkg_skeleton", "R", "drive_watcher.R"))) &&
              (file.exists(file.path(.project_root, "R", "core", "drive_allowlist.R")) ||
               file.exists(file.path(.project_root, "tools", "pkg_skeleton", "R", "drive_allowlist.R")))
  .ts_stderr("  drive readers: ", if (drive_ok) "present" else "MISSING")
  .ts_schema_problems <- .ts_mcp_schema_problems()
  .ts_run_problems <- .ts_mcp_run_problems()
  .ts_import_problems <- .ts_mcp_import_problems()
  .ts_stderr("  run actions  : ", paste(TS_MCP_RUN_ACTIONS, collapse = ", "),
             " over ", length(TS_MCP_RUN_BUTTONS), " modules / ",
             length(unique(unlist(TS_MCP_RUN_BUTTONS))), " buttons")
  .ts_stderr("  button map   : ",
             paste(sprintf("%s=%s", names(TS_MCP_RUN_BUTTONS),
                           vapply(TS_MCP_RUN_BUTTONS,
                                  function(x) paste(x, collapse = "|"),
                                  character(1))),
                   collapse = ", "))
  .ts_stderr("  run check    : ",
             if (length(.ts_run_problems)) {
               paste0(length(.ts_run_problems), " PROBLEM(S): ",
                      paste(.ts_run_problems, collapse = "; "))
             } else {
               "OK (every button belongs to its module in the app's own table)"
             })
  .ts_stderr("  input schema : ", length(TS_MCP_INPUT_SCHEMA), " exposed, ",
             length(.ts_mcp_not_exposed()), " allowlisted but NOT exposed")
  .ts_stderr("  vocabulary   : ",
             paste(sprintf("%s(%s)", names(TS_DRIVE_VOCABULARY_KEYS),
                           vapply(TS_DRIVE_VOCABULARY_KEYS,
                                  function(k) paste(k, collapse = ", "),
                                  character(1))),
                   collapse = ", "),
             sprintf(" - %d session-derived inputs, addressed by index",
                     length(TS_DRIVE_SESSION_INPUTS)))
  .ts_vocab_problems <- .ts_mcp_vocab_problems()
  .ts_stderr("  vocab check  : ",
             if (length(.ts_vocab_problems)) {
               paste0(length(.ts_vocab_problems), " PROBLEM(S): ",
                      paste(.ts_vocab_problems, collapse = "; "))
             } else {
               "OK (the indexed inputs, the published keys and the schema agree)"
             })
  .ts_stderr("  schema check : ",
             if (length(.ts_schema_problems)) {
               paste0(length(.ts_schema_problems), " PROBLEM(S): ",
                      paste(.ts_schema_problems, collapse = "; "))
             } else {
               "OK (every type matches the app's own widget kind)"
             })
  .ts_stderr("  import schema: ", sum(vapply(TS_MCP_IMPORT_SCHEMA, length, integer(1))),
             " fields over ", length(TS_MCP_IMPORT_SCHEMA), " importers")
  .ts_stderr("  export routes: ",
             paste(sprintf("%s -> %s", names(TS_DRIVE_EXPORT_ROUTES),
                           unlist(TS_DRIVE_EXPORT_ROUTES)), collapse = ", "))
  .ts_export_problems <- .ts_mcp_export_problems()
  .ts_stderr("  export columns: ", .ts_export_contract_text())
  .ts_stderr("  export check : ",
             if (length(.ts_export_problems)) {
               paste0(length(.ts_export_problems), " PROBLEM(S): ",
                      paste(.ts_export_problems, collapse = "; "))
             } else {
               "OK (every column contract matches the app's own declared table)"
             })
  .ts_stderr("  import check : ",
             if (length(.ts_import_problems)) {
               paste0(length(.ts_import_problems), " PROBLEM(S): ",
                      paste(.ts_import_problems, collapse = "; "))
             } else {
               "OK (every key and required flag matches the app's own importer schema)"
             })
  .ts_read_problems <- .ts_mcp_read_problems()
  .ts_stderr("  read keys    : ",
             paste(TS_MCP_READ_KEYS, collapse = ", "))
  .ts_stderr("  read check   : ",
             if (length(.ts_read_problems)) {
               paste0(length(.ts_read_problems), " PROBLEM(S): ",
                      paste(.ts_read_problems, collapse = "; "))
             } else {
               "OK (the read keep-set, markers and bounds match the app's declared table)"
             })
  .ts_semantic_problems <- .ts_mcp_semantic_problems()
  .ts_stderr("  semantic check: ",
             if (length(.ts_semantic_problems)) {
               paste0(length(.ts_semantic_problems), " PROBLEM(S): ",
                      paste(.ts_semantic_problems, collapse = "; "))
             } else {
               sprintf("OK (%d tools registered with annotations + x_semantic metadata)",
                       length(.ts_tool_order))
             })
  quit(status = if (.ts_have_jsonlite && drive_ok && !length(.ts_schema_problems) &&
                    !length(.ts_run_problems) && !length(.ts_import_problems) &&
                    !length(.ts_export_problems) && !length(.ts_read_problems) &&
                    !length(.ts_vocab_problems) && !length(.ts_semantic_problems)) 0L else 1L,
       save = "no")
}

.ts_stderr("mcp_server: serving 18 tools (10 read-only + drive control + audit export + CMap + F-11 typed) (stdio, NDJSON, native JSON-RPC)")
.ts_serve()

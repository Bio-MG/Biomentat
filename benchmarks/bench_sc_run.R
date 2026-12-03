# =============================================================================
# benchmarks/bench_sc_run.R — THROWAWAY benchmark driver (SC timing, 2026-11-21)
# -----------------------------------------------------------------------------
# Mission: launch the BIOMENTAT Shiny app headless (canonical launcher
# tools/launch_dev_drive.R), then time, via the Live Control Protocol
# (tools/_drive, ts-drive/1):
#   1. cold start -> ready (fresh heartbeat)
#   2. dataset ingestion (import_sc importer: 10x v3 triplet dir)
#   3. the SC auto-pipeline (sc-pipeline-run_auto_pipeline, mirai async)
#   4. process RSS (app pid + children) before/after each step + 1 s timeline
# Per-step pipeline timings come from the app's own pipeline log
# (sc_ap_log_*.txt, written by run_sc_auto_pipeline_core in the mirai daemon).
#
# This file is a BENCHMARK ARTIFACT, not app source. No app file is modified.
# Raw artifacts go to the Windows temp dir; only the JSON report lands in
# benchmarks/.
#
# Usage (from repo root, renv active):
#   Rscript benchmarks/bench_sc_run.R --out=benchmarks/bench_sc_2026-11-21.json
#   Rscript benchmarks/bench_sc_run.R --selftest   (no app, no data)
# =============================================================================

.parse_args_bench <- function(args) {
  get1 <- function(flag, default = NULL) {
    hit <- grep(paste0("^--", flag, "="), args, value = TRUE)
    if (length(hit)) sub(paste0("^--", flag, "="), "", hit[[1L]]) else default
  }
  has <- function(flag) length(grep(paste0("^--", flag, "($|=)"), args)) > 0L
  list(
    out        = get1("out", file.path("benchmarks", "bench_sc_2026-11-21.json")),
    port       = as.integer(get1("port", "7689")),
    small_dir  = get1("small-dir", "datasets/data_sc/pbmc_1000cells"),
    large_dir  = get1("large-dir", "datasets/data_sc/GSE96583_merged"),
    timeout_ready    = as.numeric(get1("timeout-ready", 420)),
    timeout_import   = as.numeric(get1("timeout-import", 1500)),
    timeout_pipeline = as.numeric(get1("timeout-pipeline", 3300)),
    selftest   = has("selftest")
  )
}

.bench_tmp <- function() {
  base <- Sys.getenv("TEMP", unset = "C:/Users/marcg/AppData/Local/Temp")
  d <- file.path(base, "bench_sc")
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  # forward slashes only: this path is embedded in generated `-e` expressions,
  # where a backslash before a letter (C:\Users) is an invalid R escape
  gsub("\\\\", "/", d)
}

.blog <- function(msg, log_path = NULL) {
  line <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), msg)
  if (!is.null(log_path)) try(cat(line, "\n", file = log_path, append = TRUE), silent = TRUE)
}

.write_json_atomic <- function(x, dest) {
  tmp <- paste0(dest, ".tmp")
  jsonlite::write_json(x, tmp, auto_unbox = TRUE, pretty = TRUE, null = "null")
  ok <- FALSE
  try({
    if (file.exists(dest)) unlink(dest, force = TRUE)
    ok <- file.rename(tmp, dest)
  }, silent = TRUE)
  ok
}

.read_json_safe <- function(path) {
  tryCatch(jsonlite::fromJSON(path, simplifyVector = FALSE),
           error = function(e) NULL, warning = function(w) NULL)
}

.now_iso <- function() format(as.POSIXlt(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ")

.rss_mb_pid <- function(pid) {
  if (!requireNamespace("ps", quietly = TRUE)) return(NA_real_)
  h <- tryCatch(ps::ps_handle(as.integer(pid)), error = function(e) NULL)
  if (is.null(h)) return(NA_real_)
  v <- tryCatch(ps::ps_memory_info(h), error = function(e) NULL)
  if (is.null(v) || !is.finite(v[["rss"]])) return(NA_real_)
  round(v[["rss"]] / 1024^2, 1)
}
.rss_tree_mb <- function(pid) {
  if (!requireNamespace("ps", quietly = TRUE)) {
    return(list(app = NA_real_, children = NA_real_, n_children = NA_integer_))
  }
  app <- .rss_mb_pid(pid)
  kids <- tryCatch(ps::ps_children(ps::ps_handle(as.integer(pid))), error = function(e) list())
  kid_rss <- vapply(kids, function(k) {
    v <- tryCatch(ps::ps_memory_info(k), error = function(e) c(rss = NA_real_))
    if (is.finite(v[["rss"]])) v[["rss"]] / 1024^2 else NA_real_
  }, numeric(1))
  list(app = app,
       children = if (length(kid_rss)) round(sum(kid_rss, na.rm = TRUE), 1) else 0,
       n_children = length(kids))
}

.drive_dir <- function(root) file.path(root, "tools", "_drive")

.drive_clean <- function(root) {
  dd <- .drive_dir(root)
  for (f in c("arm.json", "scenario.json", "result.json", "state.json",
              "ready.json", "scenario.tmp", "result.tmp")) {
    p <- file.path(dd, f)
    if (file.exists(p)) try(unlink(p, force = TRUE), silent = TRUE)
  }
}

.write_arm <- function(root, token) {
  .write_json_atomic(list(protocol = "ts-drive/1", token = token, armed = TRUE),
                     file.path(.drive_dir(root), "arm.json"))
}

.disarm <- function(root) {
  p <- file.path(.drive_dir(root), "arm.json")
  if (file.exists(p)) try(unlink(p, force = TRUE), silent = TRUE)
}

.ready_json <- function(root) .read_json_safe(file.path(.drive_dir(root), "ready.json"))

.ready_fresh <- function(root, timeout_s = 15) {
  r <- .ready_json(root)
  if (is.null(r)) return(FALSE)
  hb <- tryCatch(as.POSIXct(r$hb_at, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                 error = function(e) NA)
  if (inherits(hb, "POSIXct") && !is.na(hb)) {
    age <- as.numeric(difftime(Sys.time(), hb, units = "secs"))
    n <- suppressWarnings(as.integer(r$hb_n %||% 0L))
    return(is.finite(age) && age >= 0 && age <= timeout_s && n >= 1L)
  }
  FALSE
}

# Write one scenario atomically; poll result.json until a terminal status for
# that seq. `early_ok`: statuses that end the wait without being terminal
# ("running" for a long-job first ack).
.send_scenario <- function(root, scn, timeout_s, allowed_applied = FALSE,
                           early_ok = character(0)) {
  t0 <- Sys.time()
  .write_json_atomic(c(list(protocol = "ts-drive/1"), scn),
                     file.path(.drive_dir(root), "scenario.json"))
  deadline <- t0 + timeout_s
  last_status <- NULL
  while (Sys.time() < deadline) {
    res <- .read_json_safe(file.path(.drive_dir(root), "result.json"))
    if (!is.null(res) && identical(as.integer(res$ack_seq %||% -1L), as.integer(scn$seq))) {
      st <- as.character(res$status %||% "")
      last_status <- st
      if (st %in% c("done", "error", "invalid", "ignored") ||
          (allowed_applied && identical(st, "applied")) ||
          st %in% early_ok) {
        return(list(status = st, result = res,
                    wall_s = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                    timed_out = FALSE))
      }
    }
    Sys.sleep(0.4)
  }
  list(status = if (is.null(last_status)) NA_character_ else last_status,
       result = NULL,
       wall_s = as.numeric(difftime(Sys.time(), t0, units = "secs")), timed_out = TRUE)
}

.send_snapshot <- function(root, seq, timeout_s = 30) {
  .send_scenario(root, list(seq = seq, action = "snapshot"), timeout_s)
}

# ── pipeline log harvest & step parsing ─────────────────────────────────────
.harvest_ap_logs <- function(run_start, run_end) {
  tmp_root <- Sys.getenv("TEMP", unset = "C:/Users/marcg/AppData/Local/Temp")
  dirs <- list.files(tmp_root, pattern = "^Rtmp", full.names = TRUE, include.dirs = TRUE)
  hits <- character(0)
  for (d in dirs) {
    cand <- list.files(d, pattern = "^sc_ap_log_.*\\.txt$", full.names = TRUE)
    for (f in cand) {
      mt <- suppressWarnings(file.info(f)$mtime)
      if (isTRUE(mt >= (run_start - 30) && mt <= (run_end + 60))) hits <- c(hits, f)
    }
  }
  hits
}

.parse_ap_log <- function(path) {
  lines <- tryCatch(readLines(path, warn = FALSE, encoding = "UTF-8"),
                    error = function(e) character(0))
  ev <- data.frame(ts = as.POSIXct(character(0)), tag = character(0), msg = character(0),
                   stringsAsFactors = FALSE)
  pat <- "^\\[(\\d{2}:\\d{2}:\\d{2})\\] (.*)$"
  base_date <- Sys.Date()
  for (ln in lines) {
    m <- regexec(pat, ln, perl = TRUE)[[1]]
    if (length(m) == 3 && m[1] != -1) {
      ts <- as.POSIXct(paste(base_date, substr(ln, m[2], m[2] + 7)), format = "%Y-%m-%d %H:%M:%S")
      msg <- substr(ln, m[3], nchar(ln))
      # strip decoration (check/warning marks, `<U+XXXX>` escapes, punctuation)
      # so matching does not depend on how the mark was written or read back
      msg <- gsub("<U\\+[0-9A-Fa-f]{4,6}>", "", msg, perl = TRUE)
      msg <- gsub("^[^\\p{L}]+\\s*", "", msg, perl = TRUE)
      tag <- NA_character_
      if (grepl("^QC\\.\\.\\.", msg))                          tag <- "qc_start"
      else if (grepl("^QC : ", msg))                           tag <- "qc_end"
      else if (grepl("^Normalisation\\.\\.\\.", msg))          tag <- "norm_start"
      else if (grepl("Normalisation OK", msg))                 tag <- "norm_end"
      else if (grepl("^PCA \\(", msg))                         tag <- "pca_end"
      else if (grepl("clusters \\(res ", msg))                 tag <- "clustering_end"
      else if (grepl("UMAP.*OK", msg))                         tag <- "umap_end"
      else if (grepl("^t-SNE secondaire", msg))                tag <- "tsne_end"
      else if (grepl("^Annotation SingleR", msg))              tag <- "singler_start"
      else if (grepl("^Annot", msg))                           tag <- "singler_end"
      else if (grepl("^FindAllMarkers", msg))                  tag <- "markers_start"
      else if (grepl("marqueurs", msg) || grepl("Aucun marqueur", msg)) tag <- "markers_end"
      else if (grepl("^Pathway ORA", msg))                     tag <- "pathway_start"
      else if (grepl("pathways", msg))                         tag <- "pathway_end"
      else if (grepl("^Trajectoire\\.\\.\\.", msg))            tag <- "trajectory_start"
      else if (grepl("Pseudotemps calcul", msg) || grepl("Trajectoire ignor", msg)) tag <- "trajectory_end"
      else if (grepl("^Corr", msg))                            tag <- "correlation_start"
      if (!is.na(tag)) {
        ev <- rbind(ev, data.frame(ts = ts, tag = tag, msg = msg, stringsAsFactors = FALSE))
      }
    }
  }
  ev <- ev[order(ev$ts), ]
  steps <- list()
  prev <- if (nrow(ev)) ev$ts[1] else NA
  step_of <- c(qc_end = "qc", norm_end = "norm", pca_end = "pca",
               clustering_end = "clusters", umap_end = "umap", tsne_end = "tsne",
               singler_end = "singler", markers_end = "markers",
               pathway_end = "pathway", trajectory_end = "trajectory")
  for (i in seq_len(nrow(ev))) {
    tg <- ev$tag[i]
    if (tg %in% names(step_of)) {
      st <- step_of[[tg]]
      if (tg == "qc_end" && "qc_start" %in% ev$tag) {
        qs <- ev$ts[ev$tag == "qc_start"][1]
        steps[[st]] <- round(as.numeric(difftime(ev$ts[i], qs, units = "secs")), 2)
      } else {
        steps[[st]] <- round(as.numeric(difftime(ev$ts[i], prev, units = "secs")), 2)
      }
    }
    prev <- ev$ts[i]
  }
  total <- if (nrow(ev) >= 2) round(as.numeric(difftime(max(ev$ts), min(ev$ts), units = "secs")), 2) else NA_real_
  list(steps = steps, total_s = total, n_lines = length(lines), n_events = nrow(ev))
}

.dataset_dims <- function(path) {
  mtx <- file.path(path, "matrix.mtx.gz")
  con <- gzfile(mtx, "rt"); on.exit(close(con), add = TRUE)
  ln <- readLines(con, n = 20)
  # dims line = first line that is exactly three integers (skip banner + % comments)
  dims_ln <- ln[grepl("^\\s*\\d+\\s+\\d+\\s+\\d+\\s*$", ln)][1]
  parts <- strsplit(trimws(dims_ln), "\\s+")[[1]]
  n_genes <- suppressWarnings(as.integer(parts[1]))
  n_cells <- suppressWarnings(as.integer(parts[2]))
  n_nz <- suppressWarnings(as.numeric(parts[3]))
  list(path = path,
       n_genes = n_genes, n_cells = n_cells, n_values_nonzero = n_nz,
       file_mb = round(file.info(mtx)$size / 1e6, 1),
       has_metadata = file.exists(file.path(path, "metadata.csv")))
}

.machine_info <- function() {
  mi <- list(os = paste(Sys.info()[c("sysname", "release")], collapse = " "),
             r_version = paste(R.version$major, R.version$minor, sep = "."))
  if (requireNamespace("ps", quietly = TRUE)) {
    v <- tryCatch(ps::ps_system_memory(), error = function(e) NULL)
    if (!is.null(v)) {
      mi$ram_total_mb <- round(v[["total"]] / 1024^2)
      mi$ram_available_mb <- round(v[["avail"]] / 1024^2)
    }
  }
  cpu <- suppressWarnings(system2("powershell", c("-NoProfile", "-Command",
    "(Get-CimInstance Win32_Processor | Select-Object -First 1 | ForEach-Object { $_.Name.Trim() + ' | cores=' + $_.NumberOfCores + ' | logical=' + $_.NumberOfLogicalProcessors })"),
    stdout = TRUE, stderr = FALSE))
  mi$cpu <- paste(trimws(cpu), collapse = " ")
  mi
}

# ── main ────────────────────────────────────────────────────────────────────
run_bench <- function(cfg) {
  root <- normalizePath(getwd(), winslash = "/")
  stopifnot(file.exists(file.path(root, "app.R")))
  tmpd <- .bench_tmp()
  blog_path <- file.path(tmpd, "driver_log.txt")
  try(unlink(blog_path, force = TRUE), silent = TRUE)

  report <- list(
    timestamp = .now_iso(),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    git_head  = tryCatch(trimws(paste(system2("git", c("rev-parse", "--short", "HEAD"),
                                              stdout = TRUE, stderr = FALSE), collapse = "")),
                         error = function(e) NA_character_),
    machine   = .machine_info(),
    app = list(entry = "app.R",
               launch = "Rscript -e options(shiny.port=...); sys.source('tools/launch_dev_drive.R') (headless, drive ON)",
               protocol = "ts-drive/1"),
    datasets = list(),
    startup = list(),
    runs = list(),
    notes = character(0),
    warnings = character(0)
  )

  app_proc <- NULL; ws_proc <- NULL; sampler_proc <- NULL
  cleanup_done <- FALSE
  cleanup <- function() {
    if (cleanup_done) return(invisible(NULL))
    cleanup_done <<- TRUE
    .disarm(root)
    if (!is.null(sampler_proc) && sampler_proc$is_alive()) try(sampler_proc$kill(), silent = TRUE)
    if (!is.null(ws_proc) && ws_proc$is_alive()) try(ws_proc$kill(), silent = TRUE)
    if (!is.null(app_proc)) {
      # Rscript.exe spawns the real R process as a CHILD; kill the whole tree
      # (a bare kill() on the front-end can orphan the listening session)
      try(system2("taskkill", c("/PID", as.character(app_proc$get_pid()), "/T", "/F"),
                  stdout = FALSE, stderr = FALSE), silent = TRUE)
      try(app_proc$kill(), silent = TRUE)
      Sys.sleep(2)
    }
    .blog("cleanup done", blog_path)
  }
  on.exit(cleanup(), add = TRUE)

  # ── static dims ───────────────────────────────────────────────────────────
  for (nm in c("small", "large")) {
    p <- if (nm == "small") cfg$small_dir else cfg$large_dir
    dd <- .dataset_dims(file.path(root, p))
    dd$name <- basename(p)
    report$datasets[[nm]] <- dd
  }
  .blog(sprintf("dims small: %d genes x %d cells, %.0f nz", report$datasets$small$n_genes,
                report$datasets$small$n_cells, report$datasets$small$n_values_nonzero), blog_path)
  .blog(sprintf("dims large: %d genes x %d cells, %.0f nz", report$datasets$large$n_genes,
                report$datasets$large$n_cells, report$datasets$large$n_values_nonzero), blog_path)

  if (cfg$selftest) {
    fake <- file.path(tmpd, "fake_ap_log.txt")
    writeLines(c("[10:00:01] QC...", "[10:00:03] \u2713 QC : 990 cellules (retir\u00e9es: 10)",
                 "[10:00:03] Normalisation...", "[10:00:06] \u2713 Normalisation OK",
                 "[10:00:08] \u2713 PCA (20 dims)", "[10:00:10] \u2713 8 clusters (res 0.5)",
                 "[10:00:13] \u2713 UMAP OK", "[10:00:14] FindAllMarkers...",
                 "[10:00:20] \u2713 342 marqueurs", "[10:00:20] Trajectoire...",
                 "[10:00:23] \u2713 Pseudotemps calcul\u00e9 (exploratoire kNN, racine auto/diam\u00e8tre, r\u00e9duction: UMAP)"),
               fake)
    pp <- .parse_ap_log(fake)
    report$selftest <- pp
    report$notes <- c(report$notes, "selftest: no app launched, no data touched")
    .write_json_atomic(report, cfg$out)
    cleanup()
    return(invisible(report))
  }

  # ── clean runtime drop dir (stale files from dead sessions) ───────────────
  .drive_clean(root)
  .blog("drive drop dir cleaned", blog_path)

  # ── launch app (canonical launcher, fixed port) ───────────────────────────
  port <- cfg$port
  app_out <- file.path(tmpd, "app_stdout.txt"); app_err <- file.path(tmpd, "app_stderr.txt")
  expr <- sprintf(paste0("options(shiny.port=%dL, shiny.host='127.0.0.1'); ",
                         "sys.source('tools/launch_dev_drive.R', envir=new.env(parent=globalenv()))"), port)
  t_spawn <- Sys.time()
  app_proc <- processx::process$new(
    "D:/Data_science/R-4.4.2/bin/Rscript.exe", c("-e", expr),
    wd = root, stdout = app_out, stderr = app_err)
  .blog(sprintf("app process launched pid=%d port=%d", app_proc$get_pid(), port), blog_path)

  # ── background RSS sampler (app pid + children, 1 s cadence) ──────────────
  # A SCRIPT FILE, never `-e`: embedding this code in a command line corrupted
  # its quotes twice on this host (measured: '\U' escape error, then quote
  # mangling). Rscript <file> arg1 arg2 arg3 has no quoting failure mode.
  sampler_stop <- file.path(tmpd, "sampler_stop.txt")
  try(unlink(sampler_stop, force = TRUE), silent = TRUE)
  rss_csv <- file.path(tmpd, "rss_timeline.csv")
  try(unlink(rss_csv, force = TRUE), silent = TRUE)
  sampler_script <- file.path(tmpd, "bench_sampler.R")
  writeLines(c(
    "# bench_sc RSS sampler (generated by benchmarks/bench_sc_run.R)",
    "a <- commandArgs(trailingOnly = TRUE)",
    "pid <- as.integer(a[1]); csv <- a[2]; stopf <- a[3]",
    'if (requireNamespace("ps", quietly = TRUE)) {',
    "  repeat {",
    "    if (file.exists(stopf)) break",
    "    h <- tryCatch(ps::ps_handle(pid), error = function(e) NULL)",
    "    if (is.null(h)) {",
    '      cat(format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), ",app,", pid, ",-1,-1,0\\n",',
    '          sep = "", file = csv, append = TRUE)',
    "      break",
    "    }",
    "    v <- tryCatch(ps::ps_memory_info(h), error = function(e) c(rss = NA_real_))",
    "    kids <- tryCatch(ps::ps_children(h, recursive = TRUE), error = function(e) list())",
    "    ksum <- 0; kn <- 0",
    "    for (k in kids) {",
    '      kv <- tryCatch(ps::ps_memory_info(k), error = function(e) c(rss = NA_real_))',
    '      if (is.finite(kv[["rss"]])) { ksum <- ksum + kv[["rss"]]/1024^2; kn <- kn + 1 }',
    "    }",
    '    cat(format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), ",app,", pid, ",",',
    '        round(v[["rss"]]/1024^2, 1), ",", round(ksum, 1), ",", kn, "\\n",',
    '        sep = "", file = csv, append = TRUE)',
    "    Sys.sleep(1)",
    "  }",
    "}"),
    sampler_script)
  # NOTE: sample the REAL R session. Under Rscript.exe on Windows the pid of
  # the front-end differs from the R process; ready.json publishes the real
  # one, but the sampler must start before that file exists. Sample BOTH: the
  # launcher pid's children include the real R session, and ps follows the tree.
  sampler_proc <- processx::process$new(
    "D:/Data_science/R-4.4.2/bin/Rscript.exe",
    c(sampler_script, as.integer(app_proc$get_pid()), rss_csv, sampler_stop),
    wd = root, stdout = file.path(tmpd, "sampler_stdout.txt"), stderr = file.path(tmpd, "sampler_stderr.txt"))
  .blog("RSS sampler launched (script file)", blog_path)

  # ── wait for "Listening on" (httpuv bound) ────────────────────────────────
  # shiny::runApp announces the URL with message(), i.e. on STDERR; check both
  # streams so a stderr-only announcement cannot burn the whole budget.
  t_listen <- NA
  while (difftime(Sys.time(), t_spawn, units = "secs") < cfg$timeout_ready) {
    txt <- paste(
      tryCatch(paste(readLines(app_out, warn = FALSE), collapse = "\n"), error = function(e) ""),
      tryCatch(paste(readLines(app_err, warn = FALSE), collapse = "\n"), error = function(e) ""),
      collapse = "\n")
    if (grepl("Listening on", txt)) { t_listen <- Sys.time(); break }
    if (!app_proc$is_alive()) break
    Sys.sleep(0.5)
  }
  report$startup$spawn_to_listening_s <-
    if (!is.na(t_listen)) round(as.numeric(difftime(t_listen, t_spawn, units = "secs")), 2) else NA_real_
  .blog(sprintf("listening after %s s", format(report$startup$spawn_to_listening_s)), blog_path)

  # ── ws client (creates + holds the Shiny session, no browser) ─────────────
  node_exe <- Sys.which("node")
  if (!nzchar(node_exe)) {
    report$warnings <- c(report$warnings, "node not found on PATH; cannot hold a headless session")
    .write_json_atomic(report, cfg$out)
    cleanup()
    stop("node not found", call. = FALSE)
  }
  ws_proc <- processx::process$new(node_exe,
    c("tools/ws_drive_client.mjs",
      sprintf("--url=ws://127.0.0.1:%d/websocket/", port),
      "--timeout-s=7200"),
    wd = root, stdout = file.path(tmpd, "ws_stdout.txt"), stderr = file.path(tmpd, "ws_stderr.txt"))
  t_ws <- Sys.time()
  .blog("ws client launched", blog_path)

  # ── wait for ready.json to EXIST (attach-time handshake), then arm at once ─
  # MEASURED protocol fact: the heartbeat (hb_n) only advances while ARMED, so
  # waiting for a fresh heartbeat BEFORE arming can never succeed — an unarmed
  # session freezes hb_n at its attach value (0). The correct agent loop is:
  # see the handshake exist -> arm -> then the heartbeat starts.
  ready <- NULL
  t_ready_wait <- Sys.time()
  while (difftime(Sys.time(), t_ready_wait, units = "secs") < cfg$timeout_ready) {
    r <- .ready_json(root)
    if (!is.null(r) && nzchar(as.character(r$session_token %||% ""))) { ready <- r; break }
    if (!ws_proc$is_alive() && difftime(Sys.time(), t_ws, units = "secs") > 5) break
    Sys.sleep(0.5)
  }
  if (is.null(ready)) {
    report$warnings <- c(report$warnings, "no ready.json within timeout — app did not reach 'ready'")
    .write_json_atomic(report, cfg$out)
    .blog("FAILED: no ready.json", blog_path)
    cleanup()
    return(invisible(report))
  }
  t_readyjson <- Sys.time()
  report$startup$spawn_to_readyjson_s <- round(as.numeric(difftime(t_readyjson, t_spawn, units = "secs")), 2)
  report$app$pid <- ready$pid; report$app$port <- ready$port
  report$app$session_token_chars <- nchar(as.character(ready$session_token))
  report$app$viewer <- ready$viewer
  .blog(sprintf("ready.json: pid=%s port=%s (%s s after spawn)", ready$pid, ready$port,
                report$startup$spawn_to_readyjson_s), blog_path)

  # ── HTTP check ────────────────────────────────────────────────────────────
  http <- list(status_code = NA_integer_, ms = NA_real_)
  if (requireNamespace("curl", quietly = TRUE)) {
    t1 <- proc.time()[["elapsed"]]
    rr <- tryCatch(curl::curl_fetch_memory(sprintf("http://127.0.0.1:%d/", port)),
                   error = function(e) NULL)
    if (!is.null(rr)) {
      http$status_code <- as.integer(rr$status_code)
      http$ms <- round((proc.time()[["elapsed"]] - t1) * 1000, 1)
    }
  } else {
    report$warnings <- c(report$warnings, "curl package unavailable; HTTP 200 check skipped")
  }
  report$startup$http_status <- http$status_code
  report$startup$http_get_ms <- http$ms

  # ── arm immediately, then wait for the heartbeat to advance ───────────────
  # hb_n >= 1 (and armed:true on the wire) = server() finished init and the
  # poller honours scenarios — the repo's own definition of a live session.
  .write_arm(root, as.character(ready$session_token))
  t_arm <- Sys.time()
  armed <- FALSE
  while (difftime(Sys.time(), t_arm, units = "secs") < 240) {
    r <- .ready_json(root)
    if (!is.null(r) && isTRUE(r$armed) &&
        suppressWarnings(as.integer(r$hb_n %||% 0L)) >= 1L) { armed <- TRUE; break }
    if (!ws_proc$is_alive() && difftime(Sys.time(), t_ws, units = "secs") > 5) break
    Sys.sleep(0.5)
  }
  t_ready <- Sys.time()
  report$startup$armed <- armed
  report$startup$spawn_to_ready_fresh_s <-
    round(as.numeric(difftime(t_ready, t_spawn, units = "secs")), 2)
  report$startup$arm_honoured_s <- round(as.numeric(difftime(t_ready, t_arm, units = "secs")), 2)
  .blog(sprintf("armed+heartbeat=%s (%s s after arm)", armed, report$startup$arm_honoured_s), blog_path)
  if (!armed) {
    report$warnings <- c(report$warnings, "arm.json never honoured (hb_n stayed 0) within 240 s")
  }

  seq <- 0L
  .next_seq <- function() { seq <<- seq + 1L; seq }

  snap0 <- .send_snapshot(root, .next_seq())
  report$runs$baseline_snapshot <- list(
    wall_s = round(snap0$wall_s, 3),
    status = snap0$status,
    has_data = tryCatch(snap0$result$snapshot$has_data, error = function(e) NULL))

  run_one <- function(nm) {
    ds <- report$datasets[[nm]]
    out <- list(dataset = list(name = ds$name, n_cells = ds$n_cells,
                               n_genes = ds$n_genes,
                               n_values_nonzero = ds$n_values_nonzero))
    rss0 <- .rss_tree_mb(ready$pid)

    # ── ingestion (import_sc) ───────────────────────────────────────────────
    imp_seq <- .next_seq()
    imp <- .send_scenario(root,
      list(seq = imp_seq, action = "import_file", module = "import_sc",
           session_token = as.character(ready$session_token),
           import = list(dir_path = ds$path, sample_name = ds$name)),
      timeout_s = cfg$timeout_import, allowed_applied = TRUE)
    t_imp_end <- Sys.time()
    snap_imp <- .send_snapshot(root, .next_seq())
    imp_state <- tryCatch(snap_imp$result$snapshot$modules$import_sc, error = function(e) NULL)
    rss1 <- .rss_tree_mb(ready$pid)
    out$import <- list(
      scenario_status = imp$status,
      timed_out = imp$timed_out,
      wall_s = round(imp$wall_s, 2),
      errors = if (!is.null(imp$result)) unlist(imp$result$errors %||% list()) else NULL,
      n_cells = tryCatch(imp_state$n_cells, error = function(e) NULL),
      n_genes = tryCatch(imp_state$n_genes, error = function(e) NULL),
      sample_name = tryCatch(imp_state$sample_name, error = function(e) NULL),
      rss_before_app_mb = rss0$app, rss_after_app_mb = rss1$app,
      rss_children_after_mb = rss1$children)
    .blog(sprintf("[%s] import: status=%s cells=%s in %s s", nm, out$import$scenario_status,
                  out$import$n_cells, out$import$wall_s), blog_path)
    if (!identical(imp$status, "applied") && !identical(imp$status, "done")) {
      report$warnings <<- c(report$warnings, sprintf("import %s: status=%s", nm, imp$status))
      out$pipeline <- list(status = "skipped_import_failed")
      return(out)
    }

    # ── pipeline (run_pipeline on sc_pipeline, long job) ────────────────────
    rssb <- .rss_tree_mb(ready$pid)
    pl_seq <- .next_seq()
    t_pl <- Sys.time()
    pl <- .send_scenario(root,
      list(seq = pl_seq, action = "run_pipeline", module = "sc_pipeline"),
      timeout_s = 60, allowed_applied = TRUE, early_ok = c("running"))
    first_status <- pl$status
    probe_status <- NA_character_; probe_elapsed <- NA_real_; poll_n <- 0L
    deadline <- Sys.time() + cfg$timeout_pipeline
    while (Sys.time() < deadline) {
      Sys.sleep(1.2)
      s <- .send_snapshot(root, .next_seq(), timeout_s = 45)
      poll_n <- poll_n + 1L
      st <- tryCatch(s$result$snapshot$modules$sc_pipeline, error = function(e) NULL)
      if (!is.null(st)) {
        probe_status <- as.character(st$status %||% NA_character_)
        probe_elapsed <- suppressWarnings(as.numeric(st$elapsed_s %||% NA_real_))
        if (probe_status %in% c("done", "error")) break
      }
      if (!is.null(pl$result) &&
          identical(as.integer(pl$result$ack_seq %||% -1L), as.integer(pl_seq))) {
        jst <- as.character(pl$result$status %||% "")
        if (jst %in% c("done", "error")) { probe_status <- jst; break }
        pl$result <- NULL
      }
    }
    t_pl_end <- Sys.time()
    # harvest the pipeline log NOW (the file is truncated by the next run)
    logs <- .harvest_ap_logs(t_pl, t_pl_end)
    parsed <- NULL; log_artifact <- NULL
    if (length(logs)) {
      newest <- logs[order(file.info(logs)$mtime, decreasing = TRUE)][1]
      log_artifact <- file.path(tmpd, sprintf("ap_log_%s.txt", nm))
      try(file.copy(newest, log_artifact, overwrite = TRUE), silent = TRUE)
      parsed <- .parse_ap_log(log_artifact)
    }
    snap_fin <- .send_snapshot(root, .next_seq())
    fin_state <- tryCatch(snap_fin$result$snapshot$modules$sc_pipeline, error = function(e) NULL)
    bs <- tryCatch(snap_fin$result$snapshot$business_state, error = function(e) NULL)
    rss2 <- .rss_tree_mb(ready$pid)
    out$pipeline <- list(
      scenario_status = probe_status,
      first_ack_status = first_status,
      wall_s = round(as.numeric(difftime(t_pl_end, t_pl, units = "secs")), 2),
      probe_elapsed_final_s = if (is.finite(probe_elapsed)) round(probe_elapsed, 2) else NA_real_,
      snapshot_polls = poll_n,
      steps = if (!is.null(parsed)) parsed$steps else NULL,
      steps_parse_total_s = if (!is.null(parsed)) parsed$total_s else NA_real_,
      steps_parse_events = if (!is.null(parsed)) parsed$n_events else NA_integer_,
      steps_final_states = tryCatch(fin_state$steps, error = function(e) NULL),
      n_results = tryCatch(fin_state$n_results, error = function(e) NULL),
      business_state = bs,
      rss_before_app_mb = rssb$app, rss_after_app_mb = rss2$app,
      rss_children_after_mb = rss2$children,
      log_file_found = length(logs) > 0L,
      log_artifact = log_artifact)
    .blog(sprintf("[%s] pipeline: status=%s wall=%s s steps=%s", nm, probe_status,
                  out$pipeline$wall_s,
                  paste(names(parsed$steps), unlist(parsed$steps), sep = "=", collapse = " ")), blog_path)
    out
  }

  report$runs$small <- tryCatch(run_one("small"), error = function(e) {
    list(status = "error", error = conditionMessage(e)) })
  report$runs$large <- tryCatch(run_one("large"), error = function(e) {
    list(status = "error", error = conditionMessage(e)) })

  # ── RSS timeline peak summary ────────────────────────────────────────────
  if (file.exists(rss_csv)) {
    tl <- tryCatch(read.csv(rss_csv, header = FALSE,
                            col.names = c("ts", "kind", "pid", "app_rss", "kids_rss", "n_kids")),
                   error = function(e) NULL)
    if (!is.null(tl) && nrow(tl)) {
      pos <- tl$app_rss[is.finite(tl$app_rss) & tl$app_rss > 0]
      report$rss_timeline <- list(
        file = rss_csv, n_samples = nrow(tl),
        app_peak_mb = if (length(pos)) round(max(pos), 1) else NA_real_,
        app_final_mb = if (length(pos)) round(tail(pos, 1), 1) else NA_real_,
        children_peak_mb = round(max(tl$kids_rss, na.rm = TRUE), 1),
        peak_total_mb = round(max(tl$app_rss + tl$kids_rss, na.rm = TRUE), 1))
    }
  }

  report$notes <- c(report$notes,
    "Startup 'ready' = fresh heartbeat in tools/_drive/ready.json (hb_n >= 1 within hb_timeout_s), the repo's own liveness contract.",
    "Ingestion = drive action import_file on module import_sc (10x v3 triplet dir); wall time measured by the driver (scenario write -> terminal verdict), includes <= 1 poller tick (800 ms).",
    "Pipeline = drive action run_pipeline on module sc_pipeline (button sc-pipeline-run_auto_pipeline), canonical declared drive params (QC 100/8000/20 pct, log-norm, 20 PCA dims, res 0.5, UMAP+t-SNE, markers, trajectory; sketch=max => FULL dataset).",
    "Per-step pipeline timings parsed from the app's own pipeline log (sc_ap_log_*.txt written by run_sc_auto_pipeline_core), timestamp resolution 1 s.",
    "RSS = ps::ps_memory_info (same convention as ts_process_rss_mb), app pid + child processes (mirai daemons), 1 s background timeline.",
    "Plot first-render timing NOT measured: the headless WebSocket client holds the session without a browser DOM, so UI outputs never render. Documented, not skipped silently.")

  .write_json_atomic(report, cfg$out)
  .blog(paste("report written:", cfg$out), blog_path)
  cleanup()
  invisible(report)
}

args <- commandArgs(trailingOnly = TRUE)
cfg <- .parse_args_bench(args)
invisible(run_bench(cfg))

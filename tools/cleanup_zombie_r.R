# =============================================================================
# tools/cleanup_zombie_r.R — Controlled Zombie R Worker Hygiene Utility (W1.4)
# =============================================================================
# Dry-run by default: lists stale orphan R worker processes (workRSOCK,
# mirai::daemon, launch_dev_drive.R) older than --min-age minutes, while
# strictly protecting the current PID, parent PID, and any --keep-pid values.
# Pass --apply to actually terminate candidate PIDs.
# =============================================================================

#' Classify R processes into protected / too_young / non_worker / zombie_candidate
#'
#' @param proc_df data.frame with columns: pid, name, command_line, age_min, rss_mb.
#' @param self_pid Integer scalar PID of the current process.
#' @param parent_pid Integer scalar PID of the parent process (or NA_integer_).
#' @param keep_pids Integer vector of extra PIDs to protect.
#' @param min_age_min Numeric minimum age in minutes (default 30).
#' @return `proc_df` with `is_candidate` (logical) and `reason` (character).
classify_r_processes <- function(proc_df,
                                 self_pid = Sys.getpid(),
                                 parent_pid = NA_integer_,
                                 keep_pids = integer(0L),
                                 min_age_min = 30) {
  req_cols <- c("pid", "name", "command_line", "age_min", "rss_mb")
  if (!is.data.frame(proc_df) || !all(req_cols %in% colnames(proc_df))) {
    stop(errorCondition(
      paste("proc_df must be a data.frame with columns:", paste(req_cols, collapse = ", ")),
      class = "cleanup_zombie_r_error"
    ))
  }
  n <- nrow(proc_df)
  if (n == 0L) {
    proc_df$is_candidate <- logical(0L)
    proc_df$reason <- character(0L)
    return(proc_df)
  }

  protected <- unique(as.integer(c(self_pid, parent_pid, keep_pids)))
  protected <- protected[!is.na(protected)]
  worker_pat <- "workRSOCK|mirai::daemon|parallel:::\\.workRSOCK|launch_dev_drive\\.R"

  pids <- as.integer(proc_df$pid)
  cmds <- as.character(proc_df$command_line)
  cmds[is.na(cmds)] <- ""
  ages <- as.numeric(proc_df$age_min)

  is_prot   <- pids %in% protected
  is_worker <- grepl(worker_pat, cmds, perl = TRUE)
  is_old    <- is.finite(ages) & ages >= as.numeric(min_age_min)

  reason <- ifelse(
    is_prot, "protected_pid",
    ifelse(!is_worker, "non_worker",
           ifelse(!is_old, "too_young", "zombie_candidate"))
  )
  proc_df$is_candidate <- (reason == "zombie_candidate")
  proc_df$reason <- reason
  proc_df
}

#' Read active launcher session PIDs from `session_<pid>.pid` files
#'
#' @param drive_dir Directory containing `session_*.pid` files.
#' @return Integer vector of unique valid positive PIDs.
read_active_session_pids <- function(drive_dir = "tools/_drive") {
  if (!dir.exists(drive_dir)) return(integer(0L))
  files <- list.files(drive_dir, pattern = "^session_[0-9]+\\.pid$", full.names = TRUE)
  if (length(files) == 0L) return(integer(0L))
  pids <- integer(0L)
  for (f in files) {
    l1 <- tryCatch(readLines(f, n = 1L, warn = FALSE), error = function(e) character(0L))
    if (length(l1) == 0L) next
    raw <- sub("^pid=", "", trimws(l1[[1L]]))
    v <- suppressWarnings(as.integer(raw))
    if (length(v) == 1L && !is.na(v) && v > 0L) {
      pids <- c(pids, v)
    }
  }
  unique(pids)
}

.query_windows_r_processes <- function() {
  tf <- tempfile(fileext = ".ps1")
  csv_out <- tempfile(fileext = ".csv")
  on.exit(unlink(c(tf, csv_out)), add = TRUE)
  ps_lines <- c(
    "$now = Get-Date",
    "$rows = Get-CimInstance Win32_Process -Filter \"Name='Rscript.exe' OR Name='Rterm.exe'\" |",
    "ForEach-Object {",
    "  $age = if ($_.CreationDate) { [math]::Round(($now - $_.CreationDate).TotalMinutes, 1) } else { 0 }",
    "  $rss = [math]::Round($_.WorkingSetSize / 1MB, 1)",
    "  [PSCustomObject]@{ pid = $_.ProcessId; name = $_.Name; age_min = $age; rss_mb = $rss; command_line = ($_.CommandLine -replace \"`r|`n\", ' ') }",
    "}",
    sprintf("if ($rows) { $rows | Export-Csv -NoTypeInformation -Encoding UTF8 -Path '%s' }",
            gsub("'", "''", csv_out, fixed = TRUE))
  )
  writeLines(ps_lines, tf, useBytes = TRUE)
  tryCatch(
    system2("powershell", args = c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", tf),
            stdout = TRUE, stderr = TRUE),
    error = function(e) character(0L)
  )
  if (!file.exists(csv_out) || file.info(csv_out)$size == 0L) {
    return(data.frame(
      pid = integer(0L), name = character(0L), command_line = character(0L),
      age_min = numeric(0L), rss_mb = numeric(0L), stringsAsFactors = FALSE
    ))
  }
  parsed <- utils::read.csv(csv_out, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  if (!is.data.frame(parsed) || nrow(parsed) == 0L) {
    return(data.frame(
      pid = integer(0L), name = character(0L), command_line = character(0L),
      age_min = numeric(0L), rss_mb = numeric(0L), stringsAsFactors = FALSE
    ))
  }
  data.frame(
    pid = as.integer(parsed$pid),
    name = as.character(parsed$name),
    command_line = as.character(parsed$command_line),
    age_min = suppressWarnings(as.numeric(sub(",", ".", as.character(parsed$age_min), fixed = TRUE))),
    rss_mb = suppressWarnings(as.numeric(sub(",", ".", as.character(parsed$rss_mb), fixed = TRUE))),
    stringsAsFactors = FALSE
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  apply_kill <- "--apply" %in% args
  ignore_pidfiles <- "--ignore-pidfiles" %in% args
  min_age <- 30
  keep_pids <- if (ignore_pidfiles) integer(0L) else read_active_session_pids()

  for (a in args) {
    if (grepl("^--min-age=", a)) {
      v <- suppressWarnings(as.numeric(sub("^--min-age=", "", a)))
      if (is.finite(v) && v >= 0) min_age <- v
    } else if (grepl("^--keep-pid=", a)) {
      v <- suppressWarnings(as.integer(sub("^--keep-pid=", "", a)))
      if (!is.na(v)) keep_pids <- c(keep_pids, v)
    }
  }

  df <- .query_windows_r_processes()
  res <- classify_r_processes(df, self_pid = Sys.getpid(), keep_pids = keep_pids, min_age_min = min_age)
  cat(sprintf("[cleanup_zombie_r] %d R process(es) inspected (min_age = %g min)\n", nrow(res), min_age))
  if (nrow(res) > 0L) {
    for (i in seq_len(nrow(res))) {
      cat(sprintf("  PID=%d  age=%.1fm  rss=%.1fMB  [%s]  %s\n",
                  res$pid[i], res$age_min[i], res$rss_mb[i], res$reason[i],
                  substr(res$command_line[i], 1L, 100L)))
    }
  }
  cands <- res[res$is_candidate, , drop = FALSE]
  if (nrow(cands) == 0L) {
    cat("[cleanup_zombie_r] 0 zombie candidate(s) found.\n")
  } else if (!apply_kill) {
    cat(sprintf("DRY-RUN: re-run with --apply to terminate %d candidate(s).\n", nrow(cands)))
  } else {
    for (pid_k in cands$pid) {
      rc <- system2("taskkill", args = c("/PID", as.character(pid_k), "/F"))
      cat(sprintf("[cleanup_zombie_r] terminated PID %d (exit=%d)\n", pid_k, rc))
    }
  }
}

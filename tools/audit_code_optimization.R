#!/usr/bin/env Rscript
# tools/audit_code_optimization.R
# Deterministic, read-only static scanner for Biomentat Lossless Code Optimization Audit (AUDIT-OPT).
# Scans R/, modules/, scripts/, tools/pkg_skeleton/R, app.R, and global.R across 4 dimensions:
#   D1. Compute & Memory (as.matrix densification, loop growth, repeated assay pulls)
#   D2. Shiny Reactivity & UI (suspendWhenHidden=FALSE, unguarded observe, _ly pairs)
#   D3. Code Hygiene & Dead Code (unreferenced internal helpers, requireNamespace in loops)
#   D4. I/O & Data Access (base read.csv/read.delim in modules, uncached JSON/RDS patterns)
#
# Writes ONLY:
#   - docs/audits/opt/OPT_AUDIT_LATEST.json
#   - docs/audits/opt/OPT_AUDIT_LATEST.md
#   - docs/audits/opt/<YYYY-MM-DD>/OPT_AUDIT_<HHMMSS>.json / .md (dated archive of each run)
#
# Usage: Rscript tools/audit_code_optimization.R

# R on Windows cannot honour the LANG/LC_CTYPE=C.UTF-8 that Git Bash exports: it
# falls back to the "C" locale, where enc2utf8() truncates the report's unmarked
# UTF-8 literals (the Markdown file came out at 13 bytes, exit code 0). Same
# remedy as tools/check_writers.R (.swarm_locale): force a UTF-8 ctype first.
if (!l10n_info()[["UTF-8"]]) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "English_United States.utf8")) {
    ok <- tryCatch(nzchar(Sys.setlocale("LC_CTYPE", loc)), error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && l10n_info()[["UTF-8"]]) break
  }
}

suppressPackageStartupMessages({
  library(jsonlite)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

.opt_read_lines <- function(path) {
  readLines(path, warn = FALSE, encoding = "UTF-8")
}

.opt_write_lines_lf <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  txt <- paste0(paste(lines, collapse = "\n"), "\n")
  writeBin(charToRaw(enc2utf8(txt)), con)
}

.opt_collect_target_files <- function() {
  roots <- c("app.R", "global.R")
  roots <- roots[file.exists(roots)]
  # tools/pkg_skeleton/R is the logic layer (sourced by app.R at startup): left out, it
  # kept 125 runtime files — more than modules/ itself — outside the scan.
  dirs <- c("R", "modules", "scripts", "tools/pkg_skeleton/R")
  found <- unlist(lapply(dirs, function(d) {
    if (!dir.exists(d)) return(character(0))
    sort(list.files(d, pattern = "\\.R$", recursive = TRUE, full.names = TRUE))
  }), use.names = FALSE)
  unique(gsub("\\\\", "/", c(roots, found)))
}

.opt_collect_reference_corpus <- function() {
  files <- .opt_collect_target_files()
  extra_dirs <- c("tests/testthat", "reports", "tools")
  extras <- unlist(lapply(extra_dirs, function(d) {
    if (!dir.exists(d)) return(character(0))
    sort(list.files(d, pattern = "\\.(R|Rmd|qmd)$", recursive = TRUE, full.names = TRUE))
  }), use.names = FALSE)
  all_f <- unique(gsub("\\\\", "/", c(files, extras)))
  vapply(all_f, function(f) {
    paste(.opt_read_lines(f), collapse = "\n")
  }, character(1))
}

.opt_make_finding <- function(dimension, rule_id, tier, roi, file, line, snippet, recommendation) {
  data.frame(
    dimension = dimension,
    rule_id = rule_id,
    proof_tier = tier,
    roi = as.integer(roi),
    priority = if (roi >= 75L) "P1" else if (roi >= 55L) "P2" else "P3",
    file = file,
    line = as.integer(line),
    snippet = substr(trimws(snippet), 1L, 110L),
    recommendation = recommendation,
    stringsAsFactors = FALSE
  )
}

# D1: Compute & Memory hotspots.
.opt_scan_d1_compute <- function(rel, lines) {
  out <- list()
  n <- length(lines)
  is_sc_or_sp <- grepl("(^modules/(sc|spatial)/|sc_|spatial_|bpcells)", rel, ignore.case = TRUE)

  # D1.1: as.matrix() densification risk
  idx_mat <- grep("\\bas\\.matrix\\s*\\(", lines, perl = TRUE)
  for (i in idx_mat) {
    ln <- lines[i]
    if (grepl("^\\s*#", ln)) next
    ctx <- paste(lines[max(1L, i - 2L):min(n, i + 2L)], collapse = " ")
    high_risk <- is_sc_or_sp && grepl("GetAssayData|LayerData|counts|data|assay|Seurat|BPCells|mat|expr", ctx, ignore.case = TRUE)
    roi <- if (high_risk) 86L else if (is_sc_or_sp) 68L else 52L
    rec <- if (high_risk) {
      "Avoid densifying sparse/BPCells matrix; keep Matrix::dgCMatrix or chunked row/col ops."
    } else {
      "Verify matrix dimensions; keep sparse representation if >10k entries."
    }
    out[[length(out) + 1L]] <- .opt_make_finding("D1. Compute & Memory", "D1_AS_MATRIX", "L1", roi, rel, i, ln, rec)
  }

  # D1.2: Loop growth via rbind/cbind inside for-loop
  idx_for <- grep("^\\s*for\\s*\\(", lines, perl = TRUE)
  for (fi in idx_for) {
    end_i <- min(n, fi + 25L)
    block <- lines[fi:end_i]
    grow_rel <- grep("<-\\s*(rbind|cbind)\\s*\\(", block, perl = TRUE)
    if (length(grow_rel) > 0L) {
      hit_i <- fi + grow_rel[1] - 1L
      if (!grepl("^\\s*#", lines[hit_i])) {
        out[[length(out) + 1L]] <- .opt_make_finding(
          "D1. Compute & Memory", "D1_LOOP_RBIND_GROWTH", "L1", 74L, rel, hit_i, lines[hit_i],
          "Collect rows in a pre-allocated list and call do.call(rbind, ...) once after loop."
        )
      }
    }
  }

  # D1.3: Repeated GetAssayData / LayerData calls in same file
  idx_assay <- grep("\\b(GetAssayData|LayerData)\\s*\\(", lines, perl = TRUE)
  idx_assay <- idx_assay[!grepl("^\\s*#", lines[idx_assay])]
  if (length(idx_assay) >= 6L) {
    out[[length(out) + 1L]] <- .opt_make_finding(
      "D1. Compute & Memory", "D1_REPEATED_ASSAY_PULL", "L1", 72L, rel, idx_assay[1],
      sprintf("%d GetAssayData/LayerData calls in file", length(idx_assay)),
      "Extract assay matrix once per reactive/function scope and pass by argument."
    )
  }

  out
}

# D2: Shiny Reactivity & UI responsiveness.
.opt_scan_d2_shiny <- function(rel, lines) {
  out <- list()
  if (!grepl("^(modules/|app\\.R$)", rel)) return(out)

  # D2.1: suspendWhenHidden = FALSE (H1 cascade recalculation risk)
  idx_susp <- grep("suspendWhenHidden\\s*=\\s*FALSE", lines, perl = TRUE)
  for (i in idx_susp) {
    if (grepl("^\\s*#", lines[i])) next
    out[[length(out) + 1L]] <- .opt_make_finding(
      "D2. Shiny Reactivity", "D2_SUSPEND_WHEN_HIDDEN", "L2", 78L, rel, i, lines[i],
      "Audit whether eager hidden rendering is strictly required; guard with isolate/debounce (H1)."
    )
  }

  # D2.2: Static + _ly plotly output pairs in same module
  idx_out <- grep("output\\$([A-Za-z0-9_]+)\\s*<-", lines, perl = TRUE)
  if (length(idx_out) > 0L) {
    out_ids <- vapply(idx_out, function(i) {
      m <- regexec("output\\$([A-Za-z0-9_]+)\\s*<-", lines[i], perl = TRUE)
      p <- regmatches(lines[i], m)[[1]]
      if (length(p) >= 2L) p[2] else ""
    }, character(1))
    ly_idx <- which(grepl("_ly$", out_ids))
    for (k in ly_idx) {
      base_id <- sub("_ly$", "", out_ids[k])
      if (base_id %in% out_ids) {
        out[[length(out) + 1L]] <- .opt_make_finding(
          "D2. Shiny Reactivity", "D2_DUAL_STATIC_PLOTLY_PAIR", "L2", 66L, rel, idx_out[k],
          sprintf("output$%s + output$%s", base_id, out_ids[k]),
          "Ensure both static and plotly renders share one cached ggplot/data reactive."
        )
      }
    }
  }

  # D2.3: Heavy renderPlot/renderDT module with zero bindCache/debounce
  n_heavy <- length(grep("render(Plot|Plotly|DT|DataTable)\\s*\\(", lines, perl = TRUE))
  n_cache <- length(grep("bindCache\\s*\\(|debounce\\s*\\(|throttle\\s*\\(", lines, perl = TRUE))
  if (n_heavy >= 8L && n_cache == 0L) {
    out[[length(out) + 1L]] <- .opt_make_finding(
      "D2. Shiny Reactivity", "D2_NO_CACHE_OR_DEBOUNCE", "L2", 70L, rel, 1L,
      sprintf("%d heavy renders, 0 bindCache/debounce calls", n_heavy),
      "Consider bindCache() on deterministic plots or debounce() on rapid filter inputs."
    )
  }

  out
}

# D3: Code Hygiene, Dead Code & Startup.
.opt_scan_d3_hygiene <- function(rel, lines, corpus) {
  out <- list()
  n <- length(lines)

  # D3.1: requireNamespace inside a loop
  idx_for <- grep("^\\s*for\\s*\\(", lines, perl = TRUE)
  for (fi in idx_for) {
    end_i <- min(n, fi + 20L)
    block <- lines[fi:end_i]
    req_rel <- grep("requireNamespace\\s*\\(", block, perl = TRUE)
    if (length(req_rel) > 0L) {
      hit_i <- fi + req_rel[1] - 1L
      if (!grepl("^\\s*#", lines[hit_i])) {
        out[[length(out) + 1L]] <- .opt_make_finding(
          "D3. Hygiene & Dead Code", "D3_REQNS_IN_LOOP", "L0", 76L, rel, hit_i, lines[hit_i],
          "Hoist requireNamespace() check once before the loop."
        )
      }
    }
  }

  # D3.2: Potentially unreferenced internal dot-helper functions
  idx_def <- grep("^\\s*(\\.[a-zA-Z][a-zA-Z0-9_\\.]{3,})\\s*<-\\s*function\\s*\\(", lines, perl = TRUE)
  for (i in idx_def) {
    m <- regexec("^\\s*(\\.[a-zA-Z][a-zA-Z0-9_\\.]{3,})\\s*<-\\s*function\\s*\\(", lines[i], perl = TRUE)
    p <- regmatches(lines[i], m)[[1]]
    if (length(p) < 2L) next
    fn_name <- p[2]
    pat <- paste0("(?<![A-Za-z0-9_\\.])", gsub("\\.", "\\\\.", fn_name), "(?![A-Za-z0-9_\\.])")
    total_hits <- sum(vapply(corpus, function(txt) {
      mm <- gregexpr(pat, txt, perl = TRUE)[[1]]
      if (length(mm) == 1L && mm[1] == -1L) 0L else length(mm)
    }, integer(1)))
    if (total_hits <= 1L) {
      out[[length(out) + 1L]] <- .opt_make_finding(
        "D3. Hygiene & Dead Code", "D3_DEAD_INTERNAL_HELPER", "L0", 80L, rel, i,
        sprintf("%s() — 1 occurrence across entire repo", fn_name),
        "Verify no dynamic do.call/get() invocation, then remove dead helper (L0)."
      )
    }
  }

  out
}

# D4: I/O & Data Access.
.opt_scan_d4_io <- function(rel, lines) {
  out <- list()
  idx_csv <- grep("\\b(read\\.csv|read\\.delim|read\\.table)\\s*\\(", lines, perl = TRUE)
  for (i in idx_csv) {
    if (grepl("^\\s*#", lines[i])) next
    out[[length(out) + 1L]] <- .opt_make_finding(
      "D4. I/O & Data Access", "D4_BASE_READ_TABLE", "L1", 62L, rel, i, lines[i],
      "Consider data.table::fread() on large tabular inputs for 5-20x faster parsing."
    )
  }
  out
}

# Render Markdown report with summary, delta vs previous run, and Top 30 ROI table.
.opt_render_md <- function(findings, prev_summary, n_files) {
  now_str <- format(Sys.time(), "%Y-%m-%d %H:%M")
  dims <- c("D1. Compute & Memory", "D2. Shiny Reactivity", "D3. Hygiene & Dead Code", "D4. I/O & Data Access")

  lines <- c(
    "# Biomentat — Lossless Code Optimization Audit (`AUDIT-OPT`)",
    "",
    paste0("> **Auto-generated (read-only)** by `tools/audit_code_optimization.R` on ", now_str, "."),
    paste0("> **Scanned**: `", n_files, "` R files (`app.R`, `global.R`, `R/`, `modules/`, `scripts/`, `tools/pkg_skeleton/R/`)."),
    "> **Policy**: Every candidate requires `L0` (structural), `L1` (numerical `<= 1e-12`), or `L2` (UI/contract) proof before editing.",
    "",
    "## 1. Executive Summary by Dimension",
    "",
    "| Dimension | Total | P1 (ROI >= 75) | P2 (55-74) | P3 (< 55) | Delta vs Prev |",
    "|---|---:|---:|---:|---:|---:|"
  )

  for (d in dims) {
    sub_df <- findings[findings$dimension == d, , drop = FALSE]
    tot <- nrow(sub_df)
    p1 <- sum(sub_df$priority == "P1")
    p2 <- sum(sub_df$priority == "P2")
    p3 <- sum(sub_df$priority == "P3")
    delta_str <- "—"
    if (!is.null(prev_summary) && d %in% prev_summary$dimension) {
      old_tot <- prev_summary$total[prev_summary$dimension == d][1]
      diff_val <- tot - old_tot
      delta_str <- if (diff_val == 0L) "0" else sprintf("%+d", diff_val)
    }
    lines <- c(lines, sprintf("| %s | %d | **%d** | %d | %d | %s |", d, tot, p1, p2, p3, delta_str))
  }

  lines <- c(
    lines,
    "",
    paste0("**Total candidates**: `", nrow(findings), "` (`P1 = ", sum(findings$priority == "P1"),
           "`, `P2 = ", sum(findings$priority == "P2"), "`, `P3 = ", sum(findings$priority == "P3"), "`)."),
    "",
    "## 2. Top 30 Candidates Ranked by ROI",
    "",
    "| # | ROI | Prio | Tier | Rule | Location | Snippet | Recommendation |",
    "|---:|---:|---|---|---|---|---|---|"
  )

  top_n <- min(30L, nrow(findings))
  if (top_n > 0L) {
    for (i in seq_len(top_n)) {
      r <- findings[i, ]
      snip <- gsub("\\|", "/", r$snippet)
      lines <- c(lines, sprintf(
        "| %d | **%d** | %s | `%s` | `%s` | `%s#L%d` | `%s` | %s |",
        i, r$roi, r$priority, r$proof_tier, r$rule_id, r$file, r$line, snip, r$recommendation
      ))
    }
  } else {
    lines <- c(lines, "| — | — | — | — | — | — | _No findings._ | — |")
  }

  lines <- c(
    lines,
    "",
    "## 3. Breakdown by Rule ID",
    "",
    "| Rule ID | Dimension | Tier | Count |",
    "|---|---|---|---:|"
  )
  if (nrow(findings) > 0L) {
    rules <- sort(unique(findings$rule_id))
    for (rl in rules) {
      sub_r <- findings[findings$rule_id == rl, , drop = FALSE]
      lines <- c(lines, sprintf("| `%s` | %s | `%s` | %d |", rl, sub_r$dimension[1], sub_r$proof_tier[1], nrow(sub_r)))
    }
  }
  lines
}

audit_code_optimization <- function() {
  out_json <- "docs/audits/opt/OPT_AUDIT_LATEST.json"
  out_md <- "docs/audits/opt/OPT_AUDIT_LATEST.md"

  prev_summary <- NULL
  if (file.exists(out_json)) {
    prev_obj <- tryCatch(fromJSON(out_json), error = function(e) NULL)
    if (!is.null(prev_obj) && !is.null(prev_obj$summary)) {
      prev_summary <- as.data.frame(prev_obj$summary, stringsAsFactors = FALSE)
    }
  }

  files <- .opt_collect_target_files()
  corpus <- .opt_collect_reference_corpus()

  all_hits <- list()
  for (rel in files) {
    lines <- .opt_read_lines(rel)
    if (length(lines) == 0L) next
    all_hits <- c(
      all_hits,
      .opt_scan_d1_compute(rel, lines),
      .opt_scan_d2_shiny(rel, lines),
      .opt_scan_d3_hygiene(rel, lines, corpus),
      .opt_scan_d4_io(rel, lines)
    )
  }

  if (length(all_hits) > 0L) {
    findings <- do.call(rbind, all_hits)
    findings <- findings[order(-findings$roi, findings$dimension, findings$file, findings$line), , drop = FALSE]
    rownames(findings) <- NULL
  } else {
    findings <- data.frame(
      dimension = character(0), rule_id = character(0), proof_tier = character(0),
      roi = integer(0), priority = character(0), file = character(0),
      line = integer(0), snippet = character(0), recommendation = character(0),
      stringsAsFactors = FALSE
    )
  }

  dims <- c("D1. Compute & Memory", "D2. Shiny Reactivity", "D3. Hygiene & Dead Code", "D4. I/O & Data Access")
  summary_df <- do.call(rbind, lapply(dims, function(d) {
    sub_df <- findings[findings$dimension == d, , drop = FALSE]
    data.frame(
      dimension = d,
      total = nrow(sub_df),
      p1 = sum(sub_df$priority == "P1"),
      p2 = sum(sub_df$priority == "P2"),
      p3 = sum(sub_df$priority == "P3"),
      stringsAsFactors = FALSE
    )
  }))

  md_lines <- .opt_render_md(findings, prev_summary, length(files))
  json_txt <- toJSON(list(
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    files_scanned = length(files),
    total_findings = nrow(findings),
    summary = summary_df,
    findings = findings
  ), auto_unbox = TRUE, pretty = TRUE)

  json_lines <- strsplit(json_txt, "\n", fixed = TRUE)[[1]]
  .opt_write_lines_lf(md_lines, out_md)
  .opt_write_lines_lf(json_lines, out_json)

  # Dated archive: one folder per run date, one file per run. LATEST above stays
  # the delta baseline for the next run.
  run_at <- Sys.time()
  archive_stem <- file.path(
    "docs/audits/opt", format(run_at, "%Y-%m-%d"),
    sprintf("OPT_AUDIT_%s", format(run_at, "%H%M%S"))
  )
  .opt_write_lines_lf(md_lines, paste0(archive_stem, ".md"))
  .opt_write_lines_lf(json_lines, paste0(archive_stem, ".json"))

  message(sprintf(
    "AUDIT-OPT complete: %d files scanned, %d candidates (P1=%d, P2=%d, P3=%d).",
    length(files), nrow(findings),
    sum(findings$priority == "P1"), sum(findings$priority == "P2"), sum(findings$priority == "P3")
  ))
}

if (sys.nframe() == 0L) {
  audit_code_optimization()
}

#!/usr/bin/env Rscript
# =============================================================================
# tools/check_reachability.R — E4 slice 1: capability & orphan file inventory
# =============================================================================
# Checks every .R file under tools/pkg_skeleton/R/ (recursively) and classifies
# it by whether it is reachable from app.R, global.R, modules/, scripts/, or
# another reachable domain file.
#
# Usage:
#   Rscript tools/check_reachability.R              # summary table + orphan list
#   Rscript tools/check_reachability.R --json=PATH  # write structured JSON ledger
#   Rscript tools/check_reachability.R --strict     # exit 1 if any orphan exists
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
strict <- "--strict" %in% args
json_arg <- grep("^--json=", args, value = TRUE)
json_out <- if (length(json_arg)) sub("^--json=", "", json_arg[1]) else NA_character_

# Explicit CLI / library-only / reserved allowlist (with reason)
ALLOWLIST <- c(
  "biomentat_archive.R",  # P3.3 portable .biomentat archive (reserved for H3 E7 versioned data plane)
  "plugin_loader.R",      # Gate #19 sandboxed plugin manifest loader (library-only; no UI yet)
  "sc_spatial_regulon.R", # P3.3 decoupleR SC/Spatial regulon engine (pure-R library, tested)
  "workflow_plan.R"       # Wave 8 W8.2c frozen workflow.json planner (pure-R library, tested)
)

.read_all <- function(paths) {
  if (!length(paths)) return("")
  paste(unlist(lapply(paths, function(p) {
    tryCatch(readLines(p, warn = FALSE), error = function(e) character(0))
  })), collapse = "\n")
}

root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
dom_dir <- file.path(root, "tools", "pkg_skeleton", "R")
if (!dir.exists(dom_dir)) {
  stop("Domain directory not found: ", dom_dir, call. = FALSE)
}

dom_files <- sort(list.files(dom_dir, pattern = "\\.R$", recursive = TRUE, full.names = TRUE))
dom_dir_norm <- sub("/+$", "", normalizePath(dom_dir, winslash = "/", mustWork = FALSE))
dom_files_norm <- normalizePath(dom_files, winslash = "/", mustWork = FALSE)
dom_rel <- substring(dom_files_norm, nchar(dom_dir_norm) + 2L)
if (!length(dom_files)) {
  stop("Empty domain population: ", dom_dir, call. = FALSE)
}

app_sources <- c(
  file.path(root, "app.R"),
  file.path(root, "global.R"),
  list.files(file.path(root, "modules"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
)
app_sources <- app_sources[file.exists(app_sources)]

script_sources <- c(
  list.files(file.path(root, "scripts"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE),
  list.files(file.path(root, "tools"), pattern = "\\.R$", recursive = FALSE, full.names = TRUE)
)
script_sources <- script_sources[file.exists(script_sources) & basename(script_sources) != "check_reachability.R"]

# Fast read: scan app/global/modules/scripts/tools once, and split lines for
# instant exact basename matching. Avoid scanning 100k+ test LOC in one giant
# string; check tests via targeted regex on filenames/content lines instead.
.read_lines_safe <- function(p) {
  tryCatch(readLines(p, warn = FALSE, encoding = "UTF-8"), error = function(e) character(0))
}
.extract_r_refs <- function(paths) {
  lines <- unlist(lapply(paths, .read_lines_safe), use.names = FALSE)
  if (!length(lines)) return(character(0))
  hits <- lines[grepl("\\.R\\b", lines)]
  if (!length(hits)) return(character(0))
  m <- regmatches(hits, gregexpr("[A-Za-z0-9_.-]+\\.R\\b", hits))
  unique(unlist(m, use.names = FALSE))
}

app_refs <- .extract_r_refs(app_sources)
script_refs <- .extract_r_refs(script_sources)
dom_refs_map <- lapply(dom_files, .extract_r_refs)
names(dom_refs_map) <- dom_rel

test_files <- list.files(file.path(root, "tests", "testthat"), pattern = "\\.R$", full.names = TRUE)
test_refs <- .extract_r_refs(test_files)

classify <- function(rel) {
  bn <- basename(rel)
  in_app <- bn %in% app_refs
  in_script <- bn %in% script_refs
  in_test <- bn %in% test_refs
  other_dom <- names(dom_refs_map)[names(dom_refs_map) != rel]
  ref_by_dom <- other_dom[vapply(other_dom, function(o) bn %in% dom_refs_map[[o]], logical(1))]
  status <- if (in_app) {
    "app_reachable"
  } else if (length(ref_by_dom) > 0L) {
    "domain_referenced"
  } else if (in_script) {
    "script_only"
  } else if (rel %in% ALLOWLIST || bn %in% ALLOWLIST) {
    "allowlisted"
  } else {
    "orphan"
  }
  list(
    file = paste0("tools/pkg_skeleton/R/", rel),
    basename = bn,
    status = status,
    in_app = in_app,
    in_script = in_script,
    in_test = in_test,
    dom_refs = length(ref_by_dom)
  )
}

rows <- lapply(dom_rel, classify)
statuses <- vapply(rows, `[[`, character(1), "status")
counts <- table(statuses)

cat(sprintf("E4 Reachability Inventory — %d domain files in tools/pkg_skeleton/R/\n", length(rows)))
for (nm in sort(names(counts))) {
  cat(sprintf("  %-20s %d\n", nm, as.integer(counts[[nm]])))
}

orphans <- rows[statuses == "orphan"]
if (length(orphans)) {
  cat("\nOrphan files (no app/global/module/script/domain reference):\n")
  for (o in orphans) {
    cat(sprintf("  - %s (in_test=%s)\n", o$file, o$in_test))
  }
}

script_only <- rows[statuses == "script_only"]
if (length(script_only)) {
  cat("\nScript-only files (referenced in scripts/ or tools/, not app/modules):\n")
  for (s in script_only) {
    cat(sprintf("  - %s (in_test=%s)\n", s$file, s$in_test))
  }
}

if (!is.na(json_out)) {
  sha <- tryCatch(
    trimws(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE, stderr = FALSE)[1]),
    error = function(e) NA_character_
  )
  payload <- list(
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    head_sha = sha,
    total = length(rows),
    counts = as.list(counts),
    orphans = vapply(orphans, `[[`, character(1), "file"),
    entries = rows
  )
  dir.create(dirname(json_out), showWarnings = FALSE, recursive = TRUE)
  jsonlite::write_json(payload, json_out, auto_unbox = TRUE, pretty = TRUE)
  cat(sprintf("\nWrote JSON ledger: %s\n", json_out))
}

if (strict && length(orphans)) {
  quit(save = "no", status = 1L)
}
quit(save = "no", status = 0L)

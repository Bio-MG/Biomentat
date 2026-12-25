#!/usr/bin/env Rscript
# ==============================================================================
# tools/biomentat_batch.R
# BK-13 : Headless Pure-R CLI Runner for `biomentat-batch/v1` manifests.
# Invariant C2 : ZERO shiny:: dependency.
#
# Usage:
#   Rscript tools/biomentat_batch.R --manifest=path/to/biomentat_manifest.json
#   Rscript tools/biomentat_batch.R --manifest=path.json --out=out_dir --dry-run
#   Rscript tools/biomentat_batch.R --manifest=path.json --validate-only
#   Rscript tools/biomentat_batch.R --init-template=biomentat_manifest.json
# ==============================================================================

.parse_cli_args <- function(args) {
  out <- list(
    manifest = NULL,
    out_dir = NULL,
    dry_run = FALSE,
    validate_only = FALSE,
    init_template = NULL,
    help = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) {
      out$help <- TRUE
    } else if (identical(a, "--dry-run")) {
      out$dry_run <- TRUE
    } else if (identical(a, "--validate-only")) {
      out$validate_only <- TRUE
    } else if (grepl("^--manifest=", a)) {
      out$manifest <- sub("^--manifest=", "", a)
    } else if (identical(a, "--manifest") && i < length(args)) {
      i <- i + 1L
      out$manifest <- args[i]
    } else if (grepl("^--out=", a)) {
      out$out_dir <- sub("^--out=", "", a)
    } else if (identical(a, "--out") && i < length(args)) {
      i <- i + 1L
      out$out_dir <- args[i]
    } else if (grepl("^--init-template=", a)) {
      out$init_template <- sub("^--init-template=", "", a)
    } else if (identical(a, "--init-template") && i < length(args)) {
      i <- i + 1L
      out$init_template <- args[i]
    }
    i <- i + 1L
  }
  out
}

.locate_repo_root <- function() {
  cargs <- commandArgs(trailingOnly = FALSE)
  farg <- grep("^--file=", cargs, value = TRUE)
  if (length(farg) > 0L) {
    script_path <- normalizePath(sub("^--file=", "", farg[1L]), mustWork = FALSE)
    return(normalizePath(file.path(dirname(script_path), ".."), mustWork = FALSE))
  }
  getwd()
}

main <- function() {
  opts <- .parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (isTRUE(opts$help) || (is.null(opts$manifest) && is.null(opts$init_template))) {
    cat(
      "Biomentat Headless Batch CLI (BK-13, schema biomentat-batch/v1)\n",
      "Usage:\n",
      "  Rscript tools/biomentat_batch.R --manifest=<file.json> [--out=<dir>] [--dry-run] [--validate-only]\n",
      "  Rscript tools/biomentat_batch.R --init-template=<file.json>\n",
      "  Rscript tools/biomentat_batch.R --help\n",
      sep = ""
    )
    quit(status = if (isTRUE(opts$help)) 0L else 1L, save = "no")
  }

  repo_root <- .locate_repo_root()
  helper_dir <- file.path(repo_root, "tools", "pkg_skeleton", "R")
  source(file.path(helper_dir, "batch_manifest.R"), local = FALSE)

  if (!is.null(opts$init_template)) {
    p <- ts_write_batch_manifest_template(opts$init_template)
    cat(sprintf("[BK-13] Template written: %s\n", p))
    quit(status = 0L, save = "no")
  }

  val <- ts_read_batch_manifest(opts$manifest)
  if (!isTRUE(val$ok)) {
    cat("[BK-13] INVALID manifest:\n", sep = "")
    for (e in val$errors) cat("  - ", e, "\n", sep = "")
    quit(status = 1L, save = "no")
  }

  if (isTRUE(opts$validate_only)) {
    cat(sprintf("[BK-13] OK: %s (%d step(s))\n", val$normalized$run_id, length(val$normalized$steps)))
    quit(status = 0L, save = "no")
  }

  base_dir <- dirname(normalizePath(opts$manifest, mustWork = TRUE))
  rep <- ts_run_batch_manifest(
    manifest_or_path = opts$manifest,
    out_dir = opts$out_dir,
    dry_run = opts$dry_run,
    base_dir = base_dir,
    helper_dir = helper_dir
  )
  if (isTRUE(opts$dry_run)) {
    cat(sprintf("[BK-13] DRY-RUN OK: %s (%d step(s)) -> %s\n",
                rep$run_id, length(rep$steps), rep$output_dir))
    quit(status = if (isTRUE(rep$ok)) 0L else 1L, save = "no")
  }

  status_lbl <- if (isTRUE(rep$ok)) "OK" else "FAILED"
  cat(sprintf("[BK-13] %s: %s -> %s (%.3fs)\n",
              status_lbl, rep$run_id, rep$report_path, rep$elapsed_sec))
  quit(status = if (isTRUE(rep$ok)) 0L else 1L, save = "no")
}

if (sys.nframe() == 0L) {
  main()
}

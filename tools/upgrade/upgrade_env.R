#!/usr/bin/env Rscript
# =============================================================================
# tools/upgrade/upgrade_env.R — Safe backup, sandbox, upgrade, verify, rollback
# =============================================================================
# Implements the non-destructive R / Bioconductor / renv upgrade workflow
# specified in docs/proposals/PROPOSAL_RENV_R_UPGRADE_2026-11-23.md §5.
#
# Subcommands:
#   backup   [--root <dir>]
#   sandbox  [--sandbox <dir>] [--force]
#   upgrade  [--new-r <Rscript>] [--bioc <ver>] [--sandbox <dir>]
#   verify   [--new-r <Rscript>] [--sandbox <dir>] [--filter <regex>]
#   promote  [--sandbox <dir>] [--approve]
#   rollback [--bundle <id>] [--full] [--confirm]
# =============================================================================

.args <- commandArgs(trailingOnly = TRUE)

.parse_flag <- function(args, flag, default = NULL) {
  idx <- which(args == flag)
  if (!length(idx)) return(default)
  pos <- idx[1L]
  if (pos >= length(args)) stop("Missing value for ", flag, call. = FALSE)
  args[pos + 1L]
}

.has_flag <- function(args, flag) flag %in% args

.ROOT <- normalizePath(.parse_flag(.args, "--root", "."), winslash = "/", mustWork = TRUE)
.BACKDIR <- file.path(.ROOT, "tools", "upgrade", "backups")
.STATEDIR <- file.path(.ROOT, "tools", "upgrade", "state")
.SANDBOX <- normalizePath(
  .parse_flag(.args, "--sandbox", Sys.getenv("BIOMENTAT_SANDBOX_DIR", file.path(dirname(.ROOT), "biomentat_r462_sandbox"))),
  winslash = "/", mustWork = FALSE
)
.ENV_FILES <- c(".Rprofile", "renv.lock", "renv/settings.json", "renv/activate.R", "scripts/renv_bootstrap.R")
.LOG <- NULL

.ts_now <- function() format(Sys.time(), "%Y%m%d_%H%M%S")

.ensure_dir <- function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  invisible(p)
}

.log_line <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste(..., collapse = " "))
  cat(msg, "\n")
  if (!is.null(.LOG)) {
    .ensure_dir(dirname(.LOG))
    cat(msg, "\n", file = .LOG, append = TRUE)
  }
  invisible(msg)
}

.abort_up <- function(...) {
  msg <- paste(..., collapse = " ")
  .log_line("ABORT:", msg)
  stop(msg, call. = FALSE)
}

.run_capture <- function(cmd, args, out_file) {
  .ensure_dir(dirname(out_file))
  res <- suppressWarnings(system2(cmd, args, stdout = out_file, stderr = paste0(out_file, ".stderr")))
  invisible(res)
}

.all_files <- function(root) {
  if (!dir.exists(root)) return(character(0))
  fs <- list.files(root, all.files = TRUE, recursive = TRUE, full.names = TRUE, include.dirs = FALSE)
  fs[!basename(fs) %in% c(".", "..")]
}

.copy_tree <- function(src, dst, skip_patterns = character(0)) {
  src_norm <- normalizePath(src, winslash = "/", mustWork = TRUE)
  files <- .all_files(src_norm)
  rel <- substring(normalizePath(files, winslash = "/", mustWork = FALSE), nchar(src_norm) + 2L)
  if (length(skip_patterns)) {
    keep <- !vapply(rel, function(r) any(vapply(skip_patterns, function(p) grepl(p, paste0("/", r), perl = TRUE), logical(1))), logical(1))
    files <- files[keep]
    rel <- rel[keep]
  }
  .ensure_dir(dst)
  dirs <- unique(dirname(file.path(dst, rel)))
  for (d in dirs) .ensure_dir(d)
  ok <- file.copy(files, file.path(dst, rel), overwrite = TRUE, copy.date = TRUE)
  if (!all(ok)) warning("Failed to copy ", sum(!ok), " file(s) from ", src_norm, call. = FALSE)
  sum(ok)
}

.make_manifest <- function(root) {
  root_norm <- normalizePath(root, winslash = "/", mustWork = TRUE)
  files <- .all_files(root_norm)
  rel <- substring(normalizePath(files, winslash = "/", mustWork = FALSE), nchar(root_norm) + 2L)
  keep <- !rel %in% c("MANIFEST.csv", "UPGRADE_LOG.txt")
  files <- files[keep]
  rel <- rel[keep]
  info <- file.info(files)
  md5 <- unname(tools::md5sum(files))
  data.frame(
    rel = rel,
    size = as.numeric(info$size),
    md5 = as.character(md5),
    stringsAsFactors = FALSE
  )
}

.verify_manifest <- function(root, manifest) {
  manifest <- manifest[!manifest$rel %in% c("MANIFEST.csv", "UPGRADE_LOG.txt"), , drop = FALSE]
  root_norm <- normalizePath(root, winslash = "/", mustWork = TRUE)
  bad <- character(0)
  paths <- file.path(root_norm, manifest$rel)
  exists_vec <- file.exists(paths)
  if (any(!exists_vec)) {
    bad <- c(bad, paste0("missing:", manifest$rel[!exists_vec]))
  }
  idx <- which(exists_vec)
  if (length(idx)) {
    cur_md5 <- unname(tools::md5sum(paths[idx]))
    mismatch <- idx[is.na(cur_md5) | cur_md5 != manifest$md5[idx]]
    if (length(mismatch)) {
      bad <- c(bad, paste0("md5:", manifest$rel[mismatch]))
    }
  }
  bad
}

.read_bundle <- function(bundle = NULL) {
  if (!is.null(bundle)) {
    b <- file.path(.BACKDIR, bundle)
  } else {
    cur_file <- file.path(.STATEDIR, "current_bundle.txt")
    if (!file.exists(cur_file)) .abort_up("No current_bundle.txt found. Run 'backup' first.")
    id <- trimws(readLines(cur_file, n = 1L, warn = FALSE))
    b <- file.path(.BACKDIR, id)
  }
  if (!dir.exists(b)) .abort_up("Backup bundle not found:", b)
  b
}

cmd_backup <- function() {
  .ensure_dir(.BACKDIR); .ensure_dir(.STATEDIR)
  id <- .ts_now()
  bundle <- file.path(.BACKDIR, id)
  if (dir.exists(bundle)) .abort_up("Bundle already exists:", bundle)
  .ensure_dir(bundle)
  .LOG <<- file.path(bundle, "UPGRADE_LOG.txt")
  .log_line("=== BACKUP", id, "===")

  gd <- file.path(bundle, "git"); .ensure_dir(gd)
  .run_capture("git", c("rev-parse", "HEAD"), file.path(gd, "HEAD.txt"))
  .run_capture("git", c("status", "--porcelain"), file.path(gd, "status.txt"))
  .run_capture("git", c("diff", "--binary"), file.path(gd, "tracked.patch"))
  .run_capture("git", c("diff", "--cached", "--binary"), file.path(gd, "staged.patch"))
  .run_capture("git", c("ls-files", "--others", "--exclude-standard"), file.path(gd, "untracked.txt"))

  ed <- file.path(bundle, "env"); .ensure_dir(ed)
  for (f in .ENV_FILES) {
    src <- file.path(.ROOT, f)
    if (file.exists(src)) {
      dest <- file.path(ed, f); .ensure_dir(dirname(dest))
      file.copy(src, dest, overwrite = TRUE)
      .log_line("ENV", f)
    } else {
      .log_line("ENV missing (skipped)", f)
    }
  }

  skip_pats <- c(
    "^/\\.git/",
    "^/renv/library/",
    "^/renv/staging/",
    "^/renv/python/",
    "^/tools/upgrade/backups/",
    "^/tools/upgrade/state/",
    "^/tools/upgrade/sandbox/"
  )
  n <- .copy_tree(.ROOT, file.path(bundle, "tree"), skip_patterns = skip_pats)
  .log_line("TREE copied files =", n)

  m <- .make_manifest(bundle)
  utils::write.csv(m, file.path(bundle, "MANIFEST.csv"), row.names = FALSE)
  writeLines(id, file.path(.STATEDIR, "current_bundle.txt"))

  bad <- .verify_manifest(bundle, m)
  if (length(bad)) .abort_up("BACKUP INTEGRITY FAILED:", paste(utils::head(bad, 5L), collapse = "; "))
  .log_line("BACKUP OK files =", nrow(m), "MB =", round(sum(m$size) / 1e6, 1))
  .log_line("ROLLBACK TARGET =", bundle)
  invisible(bundle)
}

cmd_sandbox <- function(force = FALSE) {
  b <- .read_bundle()
  .LOG <<- file.path(b, "UPGRADE_LOG.txt")
  m <- utils::read.csv(file.path(b, "MANIFEST.csv"), stringsAsFactors = FALSE)
  bad <- .verify_manifest(b, m)
  if (length(bad)) .abort_up("Refusing: backup failed verification:", paste(utils::head(bad, 3L), collapse = "; "))
  src <- file.path(b, "tree")
  if (!dir.exists(src)) .abort_up("Backup tree missing:", src)
  if (dir.exists(.SANDBOX)) {
    if (!isTRUE(force)) .abort_up("Sandbox already exists at ", .SANDBOX, ". Pass --force to replace.")
    unlink(.SANDBOX, recursive = TRUE, force = TRUE)
  }
  n <- .copy_tree(src, .SANDBOX)
  .log_line("SANDBOX OK at", .SANDBOX, "files =", n)
  invisible(.SANDBOX)
}

cmd_upgrade <- function(new_r, bioc = "3.24", seed_lib = NULL) {
  b <- .read_bundle()
  .LOG <<- file.path(b, "UPGRADE_LOG.txt")
  m <- utils::read.csv(file.path(b, "MANIFEST.csv"), stringsAsFactors = FALSE)
  if (length(.verify_manifest(b, m))) .abort_up("Backup failed verification. Stop.")
  if (!dir.exists(.SANDBOX)) .abort_up("Run sandbox first.")
  if (!file.exists(new_r)) .abort_up("New Rscript not found:", new_r)
  .log_line("=== UPGRADE (sandbox only) new_r =", new_r, "bioc =", bioc, "sandbox =", .SANDBOX, "===")

  .ensure_dir(.STATEDIR)
  ts <- .ts_now()
  inner <- file.path(.STATEDIR, paste0("upgrade_inner_", ts, ".R"))
  out <- file.path(.STATEDIR, paste0("upgrade_stdout_", ts, ".txt"))

  seed_line <- if (!is.null(seed_lib) && dir.exists(seed_lib)) {
    sprintf("seed_lib <- '%s'", normalizePath(seed_lib, winslash = "/"))
  } else {
    "seed_lib <- NULL"
  }

  writeLines(c(
    "# generated by upgrade_env.R - runs with the NEW R, cwd = sandbox",
    "options(renv.config.synchronized.check = FALSE, pkgType = 'both', timeout = 600)",
    "r_ver <- paste0(R.version$major, '.', strsplit(R.version$minor, '\\\\.')[[1]][1])",
    "lib_dir <- file.path(getwd(), 'renv', 'library', 'windows', paste0('R-', r_ver), R.version$platform)",
    "dir.create(lib_dir, recursive = TRUE, showWarnings = FALSE)",
    ".libPaths(c(lib_dir, .Library))",
    seed_line,
    "if (!is.null(seed_lib) && dir.exists(seed_lib)) {",
    "  existing <- list.dirs(seed_lib, full.names = TRUE, recursive = FALSE)",
    "  copied <- 0L",
    "  for (d in existing) {",
    "    dst <- file.path(lib_dir, basename(d))",
    "    if (!dir.exists(dst)) {",
    "      if (file.copy(d, lib_dir, recursive = TRUE)) copied <- copied + 1L",
    "    }",
    "  }",
    "  cat('Seeded pre-built packages from scratch sandbox:', copied, '\\n')",
    "}",
    "cran_repo <- 'https://packagemanager.posit.co/cran/latest'",
    "options(repos = c(CRAN = cran_repo))",
    "if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv', lib = lib_dir, repos = cran_repo)",
    "if (!requireNamespace('BiocManager', quietly = TRUE)) install.packages('BiocManager', lib = lib_dir, repos = cran_repo)",
    "if (!requireNamespace('jsonlite', quietly = TRUE)) install.packages('jsonlite', lib = lib_dir, repos = cran_repo)",
    "if (!requireNamespace('remotes', quietly = TRUE)) install.packages('remotes', lib = lib_dir, repos = cran_repo)",
    sprintf("bioc_repos <- BiocManager::repositories(version = '%s')", bioc),
    "bioc_repos['CRAN'] <- cran_repo",
    "options(repos = bioc_repos)",
    "cat('Repos configured:\\n'); print(getOption('repos'))",
    "lk <- jsonlite::fromJSON('renv.lock', simplifyVector = FALSE)",
    "pkgs <- lk$Packages",
    "gh_specs <- vapply(names(pkgs), function(nm) {",
    "  p <- pkgs[[nm]]",
    "  if (identical(tolower(p$Source %||% ''), 'github') || identical(tolower(p$RemoteType %||% ''), 'github')) {",
    "    ref <- p$RemoteSha %||% p$RemoteRef %||% 'HEAD'",
    "    paste0(p$RemoteUsername, '/', p$RemoteRepo, '@', ref)",
    "  } else NA_character_",
    "}, character(1))",
    "gh_pkgs <- names(gh_specs)[!is.na(gh_specs)]",
    "repo_pkgs <- setdiff(names(pkgs), c(gh_pkgs, 'renv', 'BiocManager'))",
    "installed_now <- rownames(installed.packages(lib.loc = lib_dir))",
    "todo_repo <- setdiff(repo_pkgs, installed_now)",
    "cat('Repo packages to install:', length(todo_repo), 'of', length(repo_pkgs), '\\n')",
    "if (length(todo_repo)) {",
    "  install.packages(todo_repo, lib = lib_dir, repos = bioc_repos, Ncpus = 4L)",
    "}",
    "installed_now <- rownames(installed.packages(lib.loc = lib_dir))",
    "missing_repo <- setdiff(repo_pkgs, installed_now)",
    "if (length(missing_repo)) {",
    "  cat('Retrying', length(missing_repo), 'missing repo packages individually...\\n')",
    "  for (p in missing_repo) {",
    "    tryCatch(install.packages(p, lib = lib_dir, repos = bioc_repos, type = 'source', Ncpus = 2L),",
    "             error = function(e) cat('REPO_FAIL:', p, '->', conditionMessage(e), '\\n'))",
    "  }",
    "}",
    "installed_now <- rownames(installed.packages(lib.loc = lib_dir))",
    "todo_gh <- gh_pkgs[!gh_pkgs %in% installed_now]",
    "cat('GitHub packages to install:', length(todo_gh), 'of', length(gh_pkgs), '\\n')",
    "for (p in todo_gh) {",
    "  spec <- gh_specs[[p]]",
    "  cat('Installing GitHub:', p, '(', spec, ')\\n')",
    "  tryCatch(remotes::install_github(spec, lib = lib_dir, dependencies = FALSE, upgrade = 'never'),",
    "           error = function(e) cat('GH_FAIL:', p, '->', conditionMessage(e), '\\n'))",
    "}",
    "installed_final <- rownames(installed.packages(lib.loc = lib_dir))",
    "still_missing <- setdiff(names(pkgs), installed_final)",
    "cat('=== INSTALL SUMMARY ===\\n')",
    "cat('Lock total   :', length(pkgs), '\\n')",
    "cat('Installed    :', length(intersect(names(pkgs), installed_final)), '\\n')",
    "cat('Still missing:', length(still_missing), paste(still_missing, collapse = ', '), '\\n')",
    "if (!length(still_missing)) {",
    "  renv::snapshot(lockfile = 'renv.lock', library = lib_dir, type = 'all', prompt = FALSE)",
    "  cat('Snapshot written to sandbox renv.lock\\n')",
    "}",
    "quit(status = if (length(still_missing)) 2L else 0L)"
  ), inner)

  old_wd <- setwd(.SANDBOX); on.exit(setwd(old_wd), add = TRUE)
  lib_dir <- file.path(.SANDBOX, "renv", "library", "windows", "R-4.6", "x86_64-w64-mingw32")
  old_path <- Sys.getenv("PATH")
  old_rtools <- Sys.getenv("RTOOLS45_HOME", unset = NA_character_)
  old_rlibs <- Sys.getenv("R_LIBS_USER", unset = NA_character_)
  on.exit({
    Sys.setenv(PATH = old_path)
    if (is.na(old_rtools)) Sys.unsetenv("RTOOLS45_HOME") else Sys.setenv(RTOOLS45_HOME = old_rtools)
    if (is.na(old_rlibs)) Sys.unsetenv("R_LIBS_USER") else Sys.setenv(R_LIBS_USER = old_rlibs)
  }, add = TRUE)
  rtools_home <- Sys.getenv("RTOOLS45_HOME", Sys.getenv("RTOOLS46_HOME", ""))
  if (nzchar(rtools_home) && dir.exists(rtools_home)) {
    rtools_norm <- normalizePath(rtools_home, winslash = "\\", mustWork = FALSE)
    new_path <- paste(
      file.path(rtools_norm, "x86_64-w64-mingw32.static.posix", "bin", fsep = "\\"),
      file.path(rtools_norm, "usr", "bin", fsep = "\\"),
      old_path, sep = ";"
    )
    Sys.setenv(
      RTOOLS45_HOME = normalizePath(rtools_home, winslash = "/", mustWork = FALSE),
      PATH = new_path,
      R_LIBS_USER = lib_dir
    )
  } else {
    Sys.setenv(R_LIBS_USER = lib_dir)
  }
  s <- suppressWarnings(system2(
    new_r, c("--vanilla", shQuote(inner)),
    stdout = out, stderr = paste0(out, ".stderr")
  ))
  .log_line("UPGRADE process status =", s)
  .log_line("UPGRADE stdout =", out)
  if (s != 0L) .abort_up("Upgrade process exited with status ", s, ". Check log: ", out)
  invisible(out)
}

cmd_verify <- function(new_r, filter = NULL) {
  if (!dir.exists(.SANDBOX)) .abort_up("Run sandbox + upgrade first.")
  if (!file.exists(new_r)) .abort_up("New Rscript not found:", new_r)
  .ensure_dir(.STATEDIR)
  ts <- .ts_now()
  .log_line("=== VERIFY (sandbox) new_r =", new_r, "===")

  old_wd <- setwd(.SANDBOX); on.exit(setwd(old_wd), add = TRUE)
  lib_dir <- file.path(.SANDBOX, "renv", "library", "windows", "R-4.6", "x86_64-w64-mingw32")
  old_rlibs <- Sys.getenv("R_LIBS_USER", unset = NA_character_)
  on.exit({
    if (is.na(old_rlibs)) Sys.unsetenv("R_LIBS_USER") else Sys.setenv(R_LIBS_USER = old_rlibs)
  }, add = TRUE)
  Sys.setenv(R_LIBS_USER = lib_dir)

  out_conv <- file.path(.STATEDIR, paste0("verify_conventions_", ts, ".txt"))
  s_conv <- suppressWarnings(system2(new_r, c("--vanilla", "tools/check_conventions.R"),
                                     stdout = out_conv, stderr = paste0(out_conv, ".stderr")))
  .log_line("GATE conventions status =", s_conv, "report =", out_conv)

  test_expr <- if (!is.null(filter) && nzchar(filter)) {
    sprintf("res <- testthat::test_dir('tests/testthat', filter = '%s', stop_on_failure = FALSE); df <- as.data.frame(res); if (sum(df$failed) > 0L || any(df$error)) quit(status = 1L)", filter)
  } else {
    "res <- testthat::test_dir('tests/testthat', stop_on_failure = FALSE); df <- as.data.frame(res); if (sum(df$failed) > 0L || any(df$error)) quit(status = 1L)"
  }
  out_tt <- file.path(.STATEDIR, paste0("verify_testthat_", ts, ".txt"))
  s_tt <- suppressWarnings(system2(new_r, c("--vanilla", "-e", shQuote(test_expr)),
                                   stdout = out_tt, stderr = paste0(out_tt, ".stderr")))
  .log_line("GATE testthat status =", s_tt, "report =", out_tt)
  invisible(list(conventions = s_conv, testthat = s_tt, report = out_tt))
}

cmd_promote <- function(approved = FALSE) {
  b <- .read_bundle()
  .LOG <<- file.path(b, "UPGRADE_LOG.txt")
  m <- utils::read.csv(file.path(b, "MANIFEST.csv"), stringsAsFactors = FALSE)
  if (length(.verify_manifest(b, m))) .abort_up("Backup failed verification. Stop.")
  if (!dir.exists(.SANDBOX)) .abort_up("Sandbox missing.")
  if (!isTRUE(approved)) .abort_up("Dry-run only. Re-run with --approve to write the live tree.")

  .log_line("=== PROMOTE (approved) ===")
  changed <- character(0)
  for (f in .ENV_FILES) {
    src <- file.path(.SANDBOX, f)
    if (!file.exists(src)) next
    dst <- file.path(.ROOT, f)
    if (file.exists(dst) && identical(unname(tools::md5sum(src)), unname(tools::md5sum(dst)))) next
    .ensure_dir(dirname(dst))
    file.copy(src, dst, overwrite = TRUE)
    changed <- c(changed, f)
    .log_line("PROMOTED", f)
  }
  .log_line("PROMOTE OK. Files changed =", length(changed), ". NO GIT COMMIT PERFORMED.")
  invisible(changed)
}

cmd_rollback <- function(bundle = NULL, full = FALSE, confirm = FALSE) {
  b <- .read_bundle(bundle)
  .LOG <<- file.path(b, "UPGRADE_LOG.txt")
  m <- utils::read.csv(file.path(b, "MANIFEST.csv"), stringsAsFactors = FALSE)
  bad <- .verify_manifest(b, m)
  if (length(bad)) .abort_up("BACKUP IS CORRUPT - refusing rollback:", paste(utils::head(bad, 5L), collapse = "; "))
  .log_line("=== ROLLBACK target =", b, "full =", full, "===")
  if (!isTRUE(confirm)) {
    .log_line("DRY RUN. Nothing restored. Re-run with --confirm.")
    return(invisible(FALSE))
  }
  if (isTRUE(full)) {
    n <- .copy_tree(file.path(b, "tree"), .ROOT)
    .log_line("FULL tree restored, files =", n)
  } else {
    for (f in .ENV_FILES) {
      src <- file.path(b, "env", f)
      if (!file.exists(src)) next
      dst <- file.path(.ROOT, f); .ensure_dir(dirname(dst))
      file.copy(src, dst, overwrite = TRUE)
      .log_line("RESTORED", f)
    }
  }
  invisible(TRUE)
}

subcmd <- if (length(.args)) .args[1L] else "help"
switch(
  subcmd,
  backup = cmd_backup(),
  sandbox = cmd_sandbox(force = .has_flag(.args, "--force")),
  default_r <- Sys.getenv(
    "BIOMENTAT_R_RSCRIPT",
    file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  )
  upgrade = cmd_upgrade(
    new_r = .parse_flag(.args, "--new-r", default_r),
    bioc = .parse_flag(.args, "--bioc", "3.24"),
    seed_lib = .parse_flag(.args, "--seed-lib", NULL)
  ),
  verify = cmd_verify(
    new_r = .parse_flag(.args, "--new-r", default_r),
    filter = .parse_flag(.args, "--filter", NULL)
  ),
  promote = cmd_promote(approved = .has_flag(.args, "--approve")),
  rollback = cmd_rollback(
    bundle = .parse_flag(.args, "--bundle", NULL),
    full = .has_flag(.args, "--full"),
    confirm = .has_flag(.args, "--confirm")
  ),
  cat("Usage: Rscript tools/upgrade/upgrade_env.R <backup|sandbox|upgrade|verify|promote|rollback> [flags]\n")
)

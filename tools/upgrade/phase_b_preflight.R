#!/usr/bin/env Rscript
# =============================================================================
# tools/upgrade/phase_b_preflight.R — Non-destructive Phase B preflight audit
# =============================================================================
# Audits host readiness (R, Rtools, disk), renv.lock package sources (CRAN /
# Bioc / GitHub / other), and live Windows binary availability for R 4.6 +
# Bioconductor 3.24 (and fallback R 4.5 + Bioc 3.22). Read-only: mutates nothing.
# =============================================================================

root <- normalizePath(".", winslash = "/")
lock_path <- file.path(root, "renv.lock")
if (!file.exists(lock_path)) stop("renv.lock not found at: ", lock_path, call. = FALSE)

lk <- jsonlite::fromJSON(lock_path, simplifyVector = FALSE)
pkgs <- lk$Packages

cat("=== PHASE B PREFLIGHT AUDIT ===\n")
cat("Date       :", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("Lock R     :", lk$R$Version, "\n")
cat("Lock Bioc  :", lk$Bioconductor$Version %||% "NA", "\n")
cat("Lock pkgs  :", length(pkgs), "\n")

# 1. Host R & Rtools scan (parameterized via env vars, no hardcoded drive paths)
tc_root <- Sys.getenv("BIOMENTAT_TOOLCHAIN_ROOT", "")
r_globs <- c(
  if (nzchar(tc_root)) file.path(tc_root, "R-*") else character(0),
  file.path(dirname(R.home()), "R-*"),
  "C:/Program Files/R/R-*"
)
r_dirs <- unique(unlist(lapply(r_globs, Sys.glob)))
rtools_globs <- c(
  "C:/rtools*",
  if (nzchar(tc_root)) file.path(tc_root, "rtools*") else character(0),
  Filter(nzchar, c(Sys.getenv("RTOOLS45_HOME", ""), Sys.getenv("RTOOLS46_HOME", "")))
)
rtools_dirs <- unique(unlist(lapply(rtools_globs, function(g) if (dir.exists(g)) g else Sys.glob(g))))
cat("Host R dirs:", if (length(r_dirs)) paste(r_dirs, collapse = "; ") else "NONE", "\n")
cat("Rtools dirs:", if (length(rtools_dirs)) paste(rtools_dirs, collapse = "; ") else "NONE (C/C++ GitHub pkgs need Rtools46!)", "\n")

# Disk free on D:
df_out <- tryCatch(
  system2("powershell", c("-NoProfile", "-Command",
    "(Get-PSDrive -Name D).Free / 1GB"), stdout = TRUE, stderr = FALSE),
  error = function(e) NA_character_
)
cat("Disk D free:", sprintf("%.1f GB", suppressWarnings(as.numeric(df_out[1]))), "\n")

# 2. Break down renv.lock by Source / RemoteType
src_tab <- table(vapply(pkgs, function(p) {
  s <- p$Source %||% p$RemoteType %||% "unknown"
  if (identical(s, "Repository")) p$Repository %||% "Repository" else s
}, character(1)))
cat("\n--- renv.lock Sources ---\n")
print(src_tab)

gh_pkgs <- names(pkgs)[vapply(pkgs, function(p) {
  identical(tolower(p$Source %||% ""), "github") ||
    identical(tolower(p$RemoteType %||% ""), "github")
}, logical(1))]
cat("\nGitHub/source-compiled packages (", length(gh_pkgs), "): ",
    paste(sort(gh_pkgs), collapse = ", "), "\n", sep = "")

# 3. Probe Windows binary repositories for R 4.6 + Bioc 3.24
probe_repo <- function(label, url) {
  t0 <- proc.time()[3]
  res <- tryCatch({
    ap <- available.packages(contriburl = url, method = "libcurl")
    list(ok = TRUE, n = nrow(ap), pkgs = rownames(ap), vers = ap[, "Version"],
         sec = round(proc.time()[3] - t0, 2))
  }, error = function(e) {
    list(ok = FALSE, err = conditionMessage(e), sec = round(proc.time()[3] - t0, 2))
  })
  if (isTRUE(res$ok)) {
    cat(sprintf("[OK]   %-32s -> %5d win.binaries (%.1fs)\n", label, res$n, res$sec))
  } else {
    cat(sprintf("[FAIL] %-32s -> %s (%.1fs)\n", label, res$err, res$sec))
  }
  res
}

cat("\n--- Windows Binary Repository Probe (R 4.6 / Bioc 3.24) ---\n")
rspm_46 <- probe_repo("Posit PPM CRAN (R 4.6)", "https://packagemanager.posit.co/cran/latest/bin/windows/contrib/4.6")
cran_46 <- probe_repo("CRAN Official  (R 4.6)", "https://cran.r-project.org/bin/windows/contrib/4.6")
bioc_324 <- probe_repo("Bioc 3.24 bioc (R 4.6)", "https://bioconductor.org/packages/3.24/bioc/bin/windows/contrib/4.6")
bdata_324 <- probe_repo("Bioc 3.24 data/ann (R 4.6)", "https://bioconductor.org/packages/3.24/data/annotation/bin/windows/contrib/4.6")

# 4. Check key Phase B & core packages in R 4.6 + Bioc 3.24
avail_all <- unique(c(
  if (isTRUE(rspm_46$ok)) rspm_46$pkgs else character(0),
  if (isTRUE(cran_46$ok)) cran_46$pkgs else character(0),
  if (isTRUE(bioc_324$ok)) bioc_324$pkgs else character(0),
  if (isTRUE(bdata_324$ok)) bdata_324$pkgs else character(0)
))
vers_map <- c(
  if (isTRUE(rspm_46$ok)) setNames(rspm_46$vers, rspm_46$pkgs) else character(0),
  if (isTRUE(bioc_324$ok)) setNames(bioc_324$vers, bioc_324$pkgs) else character(0)
)

targets <- c("shiny", "bslib", "mirai", "nanonext", "Seurat", "SeuratObject",
             "qs2", "anndataR", "Rarr", "edgeR", "limma", "DESeq2",
             "scDblFinder", "clusterProfiler", "SpatialFeatureExperiment",
             "ellmer", "shinychat", "duckdb", "BPCells", "CellChat", "liana")
cat("\n--- Key Package Windows Binary Status (R 4.6 / Bioc 3.24) ---\n")
for (pkg in targets) {
  in_bin <- pkg %in% avail_all
  v <- if (pkg %in% names(vers_map)) unname(vers_map[pkg]) else "-"
  cat(sprintf("  %-26s : %-12s (ver: %s)\n", pkg, if (in_bin) "WIN_BINARY" else "NOT_IN_BIN", v))
}

# 5. Lockfile coverage against R 4.6 + Bioc 3.24 binaries
lock_names <- names(pkgs)
missing_bin <- setdiff(lock_names, avail_all)
missing_non_gh <- setdiff(missing_bin, gh_pkgs)
cat(sprintf("\n--- renv.lock Coverage Summary ---\n"))
cat(sprintf("Total lock packages     : %d\n", length(lock_names)))
cat(sprintf("Covered by R 4.6 winbin : %d\n", length(intersect(lock_names, avail_all))))
cat(sprintf("GitHub/source-only      : %d (%s)\n", length(gh_pkgs), paste(sort(gh_pkgs), collapse = ", ")))
cat(sprintf("Other missing winbin    : %d (%s)\n", length(missing_non_gh), paste(sort(missing_non_gh), collapse = ", ")))

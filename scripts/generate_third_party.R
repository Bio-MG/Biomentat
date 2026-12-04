#!/usr/bin/env Rscript
# =============================================================================
# scripts/generate_third_party.R — Generate THIRD_PARTY.md from renv.lock (BK-85)
# =============================================================================

lock_path <- "renv.lock"
out_path <- "THIRD_PARTY.md"

if (!file.exists(lock_path)) {
  stop("renv.lock not found in current working directory.", call. = FALSE)
}

lock <- jsonlite::fromJSON(lock_path, simplifyVector = FALSE)
r_version <- as.character(lock$R$Version %||% paste0(R.version$major, ".", R.version$minor))
pkgs_map <- lock$Packages %||% list()
pkg_names <- sort(names(pkgs_map))

format_source <- function(entry) {
  src <- as.character(entry$Source %||% "Unknown")[1L]
  if (identical(src, "Repository") && !is.null(entry$Repository)) {
    return(sprintf("%s (%s)", src, as.character(entry$Repository)[1L]))
  }
  if (identical(src, "GitHub") && !is.null(entry$RemoteUsername) && !is.null(entry$RemoteRepo)) {
    return(sprintf("GitHub (%s/%s)", as.character(entry$RemoteUsername)[1L], as.character(entry$RemoteRepo)[1L]))
  }
  src
}

lookup_license <- function(pkg) {
  lic <- tryCatch(
    suppressWarnings(utils::packageDescription(pkg, fields = "License")),
    error = function(e) NA_character_
  )
  if (length(lic) == 0L || is.na(lic) || !nzchar(trimws(as.character(lic)))) {
    return("See upstream package metadata")
  }
  lic_clean <- gsub("[\r\n]+", " ", as.character(lic)[1L])
  lic_clean <- gsub("\\|", "/", lic_clean)
  trimws(lic_clean)
}

rows <- lapply(pkg_names, function(pkg) {
  entry <- pkgs_map[[pkg]]
  list(
    package = pkg,
    version = as.character(entry$Version %||% "unknown")[1L],
    source = format_source(entry),
    license = lookup_license(pkg)
  )
})

sources_vec <- vapply(rows, `[[`, character(1L), "source")
licenses_vec <- vapply(rows, `[[`, character(1L), "license")

src_tab <- sort(table(sources_vec), decreasing = TRUE)
lic_tab <- sort(table(licenses_vec), decreasing = TRUE)
top_lic <- head(lic_tab, 10L)

lines <- c(
  "# Third-Party Licenses & Dependencies (`THIRD_PARTY.md`)",
  "",
  sprintf("- **Generated**: %s", format(Sys.Date(), "%Y-%m-%d")),
  sprintf("- **Source lockfile**: `renv.lock` (R `%s`)", r_version),
  sprintf("- **Total R / Bioconductor packages**: `%d`", length(rows)),
  "",
  "## Summary by Source",
  "",
  "| Source | Count |",
  "|---|---:|",
  vapply(names(src_tab), function(k) sprintf("| %s | %d |", k, as.integer(src_tab[[k]])), character(1L)),
  "",
  "## Top 10 Licenses",
  "",
  "| License | Count |",
  "|---|---:|",
  vapply(names(top_lic), function(k) sprintf("| %s | %d |", k, as.integer(top_lic[[k]])), character(1L)),
  "",
  "## Vendored Frontend Assets",
  "",
  "| Asset | Version | Path | License |",
  "|---|---|---|---|",
  "| OpenSeadragon | 5.0.1 | `www/vendor/openseadragon/openseadragon.min.js` | BSD-3-Clause |",
  "",
  "## R & Bioconductor Packages",
  "",
  "| Package | Version | Source | License |",
  "|---|---|---|---|",
  vapply(rows, function(r) {
    sprintf("| `%s` | %s | %s | %s |", r$package, r$version, r$source, r$license)
  }, character(1L))
)

writeLines(lines, out_path, useBytes = TRUE)
cat(sprintf("Wrote %s (%d packages)\n", out_path, length(rows)))

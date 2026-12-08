#!/usr/bin/env Rscript
# =============================================================================
# tools/generate_palette_pack.R — PK-4 §7.3 Palette Pack Generator
# =============================================================================
# Generates a validated Biomentat palette pack under datasets/packs/<id>/
# from an installed R catalogue (paletteer, RColorBrewer, HCL), Coolors URL,
# hex list, or JSON file.
#
# Usage:
#   Rscript tools/generate_palette_pack.R --source brewer::Paired --id paired_pack --name "Paired"
#   Rscript tools/generate_palette_pack.R --source paletteer::ggsci::nrc_npg --id npg_pack
#   Rscript tools/generate_palette_pack.R --source "https://coolors.co/264653-2a9d8f-e9c46a" --id coolors_teal
# =============================================================================

source("tools/pkg_skeleton/R/io_helpers.R")
source("tools/pkg_skeleton/R/packs.R")
source("tools/pkg_skeleton/R/palettes.R")

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) args[idx + 1L] else default
}

src <- get_arg("--source")
if (is.null(src) || !nzchar(src)) {
  stop("Usage: Rscript tools/generate_palette_pack.R --source <brewer::X|paletteer::pkg::pal|hcl::X|hex|url|file> [--id <id>] [--name <name>]")
}

pack_id <- get_arg("--id")
pack_name <- get_arg("--name")
attrib <- get_arg("--attribution")
lic <- get_arg("--license")
out_dir <- get_arg("--dir")

if (grepl("^(brewer|hcl|paletteer)::", src)) {
  res <- ts_resolve_catalogue_palette(src)
  pals <- stats::setNames(list(res$hex), pack_name %||% res$name)
  pack_id <- pack_id %||% paste0("cat_", res$name)
  pack_name <- pack_name %||% res$name
  attrib <- attrib %||% res$attribution
  lic <- lic %||% res$license
} else {
  txt <- if (file.exists(src)) paste(readLines(src, warn = FALSE, encoding = "UTF-8"), collapse = "\n") else src
  pals <- ts_parse_hex_palette(txt)
  if (!is.null(pack_name) && length(pals) == 1L) names(pals) <- pack_name
  pack_id <- pack_id %||% paste0("ext_", names(pals)[1L])
  pack_name <- pack_name %||% names(pals)[1L]
  attrib <- attrib %||% "External Palette"
  lic <- lic %||% "CC0-1.0"
}

m_path <- ts_save_palette_pack(
  pack_id = pack_id,
  name = pack_name,
  palettes = pals,
  attribution = attrib,
  license = lic,
  source = src,
  dir = out_dir
)
cat(sprintf("Palette pack written: %s\n", m_path))

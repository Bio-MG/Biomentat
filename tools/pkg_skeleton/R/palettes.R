# R/palettes.R
# Shared palette helpers for TranscriptoShiny — single source of truth for
# discrete/continuous/diverging color palettes, used by SC (mod_sc_viz.R,
# mod_sc_annotation.R, mod_sc_trajectory.R, mod_sc_pathways.R, helpers_sc.R),
# Bulk (helpers_bulk.R, mod_bulk_pathways.R) and Spatial (mod_spatial_*).
# Sourced LAST in app.R -> always the canonical copy.

# `%||%` — re-import du socle io_helpers.R (unification D2-M3 ; M5 lot 1 :
# le socle vit dans le même arbre tools/pkg_skeleton/R/) : cette
# définition doit rester IDENTIQUE au socle — sémantique canonical (NULL ou
# longueur 0 -> repli ; NA et "" passent au travers). Garde :
# test-pipe-or-null-unification.R.
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# Okabe-Ito colorblind-safe palette & curated biomedical/editorial presets
.sc_okabe <- c("#E69F00","#56B4E9","#009E73","#F0E442",
               "#0072B2","#D55E00","#CC79A7","#999999")

.ts_extra_palettes <- list(
  salmon_coral   = c("#FA8072", "#2A9D8F", "#264653", "#E9C46A",
                     "#E76F51", "#457B9D", "#A8DADC", "#F4A261"),
  wes_zissou     = c("#3B9AB2", "#78B7C5", "#EBCC2A", "#E1AF00",
                     "#F21A00", "#5BBCD6", "#FF0000", "#00A08A"),
  wes_darjeeling = c("#FF0000", "#00A08A", "#F2AD00", "#F98400",
                     "#5BBCD6", "#ECCBAE", "#046C9A", "#D69C4E"),
  npg            = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488",
                     "#F39B7F", "#8491B4", "#91D1C2", "#DC0000",
                     "#7E6148", "#B09C85"),
  nejm           = c("#BC3C29", "#0072B5", "#E18727", "#20854E",
                     "#7876B1", "#6F99AD", "#FFDC91", "#EE4C97"),
  lancet         = c("#00468B", "#ED0000", "#42B540", "#0099B4",
                     "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6"),
  aaas           = c("#3B4992", "#EE0000", "#008B45", "#631879",
                     "#008280", "#BB0021", "#5F559B", "#A20056"),
  jama           = c("#374E55", "#DF8F44", "#00A1D5", "#B24745",
                     "#79AF97", "#6A6599", "#80796B"),
  jco            = c("#0073C2", "#EFC000", "#868686", "#CD534C",
                     "#7AA6DC", "#003C67", "#8F7700", "#3B3B3B"),
  plasma         = c("#0D0887", "#5302A3", "#8B0AA5", "#B83289",
                     "#DB5C68", "#F48849", "#FEBD2A", "#F0F921"),
  cividis        = c("#00204D", "#253E6C", "#575C6D", "#7D7C78",
                     "#A69D75", "#D2C060", "#FFEA46"),
  magma          = c("#000004", "#2C115F", "#721F81", "#B73779",
                     "#F1605D", "#FEAF77", "#FCFDBF"),
  inferno        = c("#000004", "#320A5E", "#781C6D", "#BB3754",
                     "#ED6925", "#FCB519", "#FCFFA4"),
  turbo          = c("#30123B", "#4662D7", "#36AAF9", "#1AE4B6",
                     "#72FE5E", "#C8EF34", "#FABA39", "#F66B19",
                     "#CA2A04", "#7A0403"),
  rdbu           = c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7",
                     "#FDDBC7", "#EF8A62", "#B2182B"),
  spectral       = c("#5E4FA2", "#3288BD", "#66C2A5", "#ABDDA4",
                     "#E6F598", "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F"),
  ylorrd         = c("#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C",
                     "#FC4E2A", "#E31A1C", "#B10026"),
  blues          = c("#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1",
                     "#6BAED6", "#4292C6", "#2171B5", "#084594"),
  # LIT-41 : Crameri / scico scientific perceptually uniform palettes
  batlow         = c("#011959", "#134361", "#33675E", "#647E4D",
                     "#A1913E", "#DF9E4C", "#FCAE87", "#FACCFA"),
  vik            = c("#001260", "#024A87", "#488AB5", "#B5CFE2",
                     "#E7D3C5", "#C77D52", "#9A341C", "#590007"),
  roma           = c("#7E1700", "#A64B00", "#CE903A", "#C4D77B",
                     "#6BC4A3", "#2A83B1", "#1A3399"),
  lipari         = c("#031326", "#1F3B5C", "#4E5C75", "#8B696E",
                     "#C7755E", "#E69F6E", "#F8D7A8", "#FDF5DC"),
  bam            = c("#65014B", "#A73B87", "#DA8BC4", "#F2E2ED",
                     "#C8E0BC", "#72A85D", "#336D28", "#0C3B0C")
)

.ts_expand_pal <- function(cols, n) {
  if (n <= 0L) return(character(0))
  if (n <= length(cols)) cols[seq_len(n)] else grDevices::colorRampPalette(cols)(n)
}

ts_palette_choices <- function(tr = function(x) x, include_manual = TRUE) {
  ids <- c("default", "okabeito", "viridis", "plasma", "magma", "inferno",
           "cividis", "turbo", "batlow", "vik", "roma", "lipari", "bam",
           "rdbu", "spectral", "ylorrd", "blues",
           "set2", "npg", "nejm", "lancet", "aaas", "jama", "jco",
           "salmon_coral", "wes_zissou", "wes_darjeeling")
  lbls <- c(
    tr("Défaut (Seurat/ggplot)"),
    tr("Okabe-Ito (daltonien)"),
    "Viridis",
    tr("Plasma (daltonien)"),
    "Magma",
    "Inferno",
    tr("Cividis (daltonien)"),
    "Turbo",
    "Batlow (scico)",
    "Vik (scico div.)",
    "Roma (scico div.)",
    "Lipari (scico)",
    "Bam (scico div.)",
    "RdBu (Divergent)",
    "Spectral",
    "YlOrRd (Chaleur)",
    "Blues (Séquentiel)",
    "Set2 (ColorBrewer)",
    "Nature (NPG)",
    "NEJM",
    "Lancet",
    "Science (AAAS)",
    "JAMA",
    "JCO",
    "Salmon & Teal",
    "Zissou1",
    "Darjeeling1"
  )
  if (isTRUE(include_manual)) {
    ids  <- c("manual", ids)
    lbls <- c(tr("Manuel"), lbls)
  }
  stats::setNames(ids, lbls)
}

.default_manual_colors <- function(n) {
  base <- c("#E69F00","#56B4E9","#009E73","#F0E442",
            "#0072B2","#D55E00","#CC79A7","#999999")
  rep_len(base, n)
}

manual_color_picker_ui <- function(ns, ids, labels, defaults) {
  tagList(
    div(
      style = "display:flex;flex-wrap:wrap;gap:14px;align-items:center;padding:8px 0;",
      lapply(seq_along(ids), function(i) {
        full_id <- ns(ids[i])
        div(
          style = "display:flex;align-items:center;gap:6px;",
          tags$input(
            type = "color", id = full_id, value = defaults[i],
            style = "width:34px;height:28px;border:1px solid #ccc;border-radius:4px;padding:0;cursor:pointer;",
            onchange = sprintf("Shiny.setInputValue('%s', this.value)", full_id)
          ),
          tags$span(labels[i], style = "font-size:0.85em;")
        )
      })
    )
  )
}

# ---------------------------------------------------------------------------
# Raw hex resolvers (single source of truth for BOTH ggplot scales AND
# ComplexHeatmap/leaflet ramps, which cannot accept a ggplot scale object).
# ---------------------------------------------------------------------------

#' Diverging low/mid/high hex triplet for a given palette preset
diverging_ramp_colors <- function(palette = "default", manual_colors = NULL) {
  if (identical(palette, "manual") && !is.null(manual_colors)) {
    return(list(low  = manual_colors$low  %||% "#2166AC",
                mid  = manual_colors$mid  %||% "white",
                high = manual_colors$high %||% "#B2182B"))
  }
  switch(palette %||% "default",
    okabeito = list(low = "#0072B2", mid = "white", high = "#D55E00"),
    viridis  = if (requireNamespace("viridisLite", quietly = TRUE)) {
      v <- viridisLite::viridis(3); list(low = v[1], mid = "white", high = v[3])
    } else list(low = "#2166AC", mid = "white", high = "#B2182B"),
    set2     = if (requireNamespace("RColorBrewer", quietly = TRUE)) {
      s <- RColorBrewer::brewer.pal(3, "Set2"); list(low = s[2], mid = "white", high = s[1])
    } else list(low = "#2166AC", mid = "white", high = "#B2182B"),
    list(low = "#2166AC", mid = "white", high = "#B2182B")   # default / manual-no-override / unknown
  )
}

#' Sequential low/high hex pair (correlation-style heatmaps)
sequential_ramp_colors <- function(palette = "default", manual_colors = NULL) {
  if (identical(palette, "manual") && !is.null(manual_colors)) {
    return(list(low = manual_colors$low %||% "#FFFFFF", high = manual_colors$high %||% "#2C3E50"))
  }
  switch(palette %||% "default",
    okabeito = list(low = "#FFFFFF", high = "#D55E00"),
    viridis  = if (requireNamespace("viridisLite", quietly = TRUE)) {
      v <- viridisLite::viridis(2); list(low = v[1], high = v[2])
    } else list(low = "#FFFFFF", high = "#2C3E50"),
    set2     = if (requireNamespace("RColorBrewer", quietly = TRUE)) {
      s <- RColorBrewer::brewer.pal(3, "Set2"); list(low = "#FFFFFF", high = s[1])
    } else list(low = "#FFFFFF", high = "#2C3E50"),
    list(low = "#FFFFFF", high = "#2C3E50")
  )
}

# ---------------------------------------------------------------------------
# Generic ggplot scales (discrete / continuous / diverging) — engine reused
# by SC, Bulk and Spatial resolvers below.
# ---------------------------------------------------------------------------

sc_discrete_scale <- function(palette = "default", manual_colors = NULL, aesthetic = "color") {
  # NB: scale_color_viridis_d/_c sont des exports ggplot2 (>= 3.0), PAS du
  # package viridis -- l'ancien `viridis::scale_color_viridis_d` plantait
  # ("n'est pas un objet exporte") avec viridis >= 0.6.x.
  fn_m <- if (aesthetic == "color") ggplot2::scale_color_manual else ggplot2::scale_fill_manual
  fn_v <- if (aesthetic == "color") ggplot2::scale_color_viridis_d else ggplot2::scale_fill_viridis_d
  fn_b <- if (aesthetic == "color") ggplot2::scale_color_brewer   else ggplot2::scale_fill_brewer

  # PK-4 (palettes de packs) : un choix « <pack_id>::<palette> » résout via le
  # registre TS_PACKS_REGISTRY — repli honnête « default » (warning, jamais
  # d'erreur) si le registre est absent ou le choix inconnu. Les presets
  # legacy (sans `::`) ne touchent JAMAIS au registre.
  if (.packs_is_pack_palette(palette)) {
    hex <- .packs_palette_lookup(palette)
    if (!is.null(hex)) return(fn_m(values = hex))
    palette <- "default"
  }

  if (identical(palette, "manual") && length(manual_colors) > 0)
    return(fn_m(values = manual_colors))

  if (palette %in% names(.ts_extra_palettes)) {
    pal_cols <- .ts_extra_palettes[[palette]]
    return(ggplot2::discrete_scale(
      aesthetics = aesthetic,
      palette = function(n) .ts_expand_pal(pal_cols, n)
    ))
  }

  switch(palette %||% "default",
    okabeito = ggplot2::discrete_scale(
      aesthetics = aesthetic,
      palette = function(n) .ts_expand_pal(.sc_okabe, n)
    ),
    viridis  = fn_v(option = "viridis"),
    set2     = fn_b(palette = "Set2"),
    NULL)
}

#' Continuous scale — "viridis"-family default (FeaturePlot/DotPlot/spatial maps)
sc_continuous_scale <- function(palette = "default", aesthetic = "color", gradient = NULL,
                                limits = NULL, na.value = "grey50") {
  fn_g <- if (aesthetic == "color") ggplot2::scale_color_gradient else ggplot2::scale_fill_gradient
  fn_v <- if (aesthetic == "color") ggplot2::scale_color_viridis_c else ggplot2::scale_fill_viridis_c

  if (identical(palette, "manual") && !is.null(gradient))
    return(fn_g(low = gradient$low %||% "#2166AC", high = gradient$high %||% "#B2182B",
               limits = limits, na.value = na.value))

  if ((palette %||% "default") %in% c("rdbu", "spectral", "ylorrd", "blues", "turbo",
                                      "batlow", "vik", "roma", "lipari", "bam")) {
    cols <- .ts_extra_palettes[[palette]]
    fn_gn <- if (aesthetic == "color") ggplot2::scale_color_gradientn else ggplot2::scale_fill_gradientn
    return(fn_gn(colours = cols, limits = limits, na.value = na.value))
  }

  opt <- switch(palette %||% "default",
    okabeito = "plasma", viridis = "viridis", plasma = "plasma",
    magma = "magma", inferno = "inferno", cividis = "cividis",
    turbo = "turbo", set2 = "viridis", "viridis")
  fn_v(option = opt, limits = limits, na.value = na.value)
}

#' Continuous scale — "plasma"-family default (pathway enrichment, pseudotime,
#' 2D expression density). Kept SEPARATE from sc_continuous_scale() so the
#' historical default look of these plots (plasma) is never silently swapped
#' to viridis for users who never touch the palette selector.
expression_continuous_scale <- function(palette = "default", aesthetic = "color", gradient = NULL,
                                        base_option = "plasma", direction = 1, na.value = "grey50") {
  fn_g <- if (aesthetic == "color") ggplot2::scale_color_gradient else ggplot2::scale_fill_gradient
  fn_v <- if (aesthetic == "color") ggplot2::scale_color_viridis_c else ggplot2::scale_fill_viridis_c

  if (identical(palette, "manual") && !is.null(gradient))
    return(fn_g(low = gradient$low %||% "#2166AC", high = gradient$high %||% "#B2182B", na.value = na.value))

  switch(palette %||% "default",
    okabeito = fn_g(low = "#FFFFFF", high = "#D55E00", na.value = na.value),
    set2     = fn_v(option = "viridis", direction = direction, na.value = na.value),
    fn_v(option = base_option, direction = direction, na.value = na.value)   # default/viridis: unchanged
  )
}

#' Diverging scale — returns NULL for "default" so callers keep their own
#' historical hardcoded fallback (Heatmap/correlation matrix blue-white-red).
sc_diverging_scale <- function(palette = "default", aesthetic = "fill", gradient = NULL,
                               na.value = "grey50", limits = NULL) {
  if (identical(palette %||% "default", "default")) return(NULL)
  fn_g2 <- if (aesthetic == "color") ggplot2::scale_color_gradient2 else ggplot2::scale_fill_gradient2
  cc <- diverging_ramp_colors(palette, gradient)
  fn_g2(low = cc$low, mid = cc$mid, high = cc$high, midpoint = 0, na.value = na.value, limits = limits)
}

sc_discrete_colors <- function(levels, palette = "default", manual_colors = NULL) {
  n <- length(levels)
  if (n == 0) return(NULL)
  if (identical(palette, "manual")) {
    # Manual mode: keep the Dark-3 base for levels without an explicit
    # override instead of flattening every untouched level to #999999
    # as soon as one color is customized.
    base <- grDevices::hcl.colors(n, palette = "Dark 3")
    if (length(manual_colors) > 0) {
      hit <- levels %in% names(manual_colors)
      base[hit] <- unname(manual_colors[levels[hit]])
    }
    return(stats::setNames(base, levels))
  }
  # PK-4 (palettes de packs) : choix « <pack_id>::<palette> » → hex du pack
  # répétés à n (motif okabeito), nommés par niveaux. Repli honnête « default »
  # (warning, jamais d'erreur) si le registre TS_PACKS_REGISTRY est absent ou
  # le choix inconnu ; les presets legacy ne touchent JAMAIS au registre.
  if (.packs_is_pack_palette(palette)) {
    hex <- .packs_palette_lookup(palette)
    if (!is.null(hex)) return(stats::setNames(rep(hex, length.out = n), levels))
    palette <- "default"
  }
  if ((palette %||% "default") %in% names(.ts_extra_palettes)) {
    return(.ts_expand_pal(.ts_extra_palettes[[palette]], n))
  }
  switch(palette %||% "default",
    okabeito = .ts_expand_pal(.sc_okabe, n),
    viridis  = {
      if (requireNamespace("viridis", quietly = TRUE)) viridis::viridis(n, option = "viridis")
      else if (requireNamespace("viridisLite", quietly = TRUE)) viridisLite::viridis(n)
      else .ts_expand_pal(.sc_okabe, n)
    },
    set2     = {
      if (requireNamespace("scales", quietly = TRUE) && requireNamespace("RColorBrewer", quietly = TRUE))
        scales::brewer_pal(palette = "Set2")(n)
      else .ts_expand_pal(.sc_okabe, n)
    },
    grDevices::hcl.colors(n, palette = "Dark 3"))
}

# ---------------------------------------------------------------------------
# Bulk palette helpers
# ---------------------------------------------------------------------------

bulk_color_scale <- function(palette = "default", manual_colors = NULL) {
  # PK-4 (palettes de packs) : choix « <pack_id>::<palette> » → échelle manual
  # sur le vecteur hex du pack (motif du cas « manual »). Repli honnête
  # « default » (warning, jamais d'erreur) si le registre TS_PACKS_REGISTRY
  # est absent ou le choix inconnu ; les presets legacy ne touchent JAMAIS au
  # registre.
  if (.packs_is_pack_palette(palette)) {
    hex <- .packs_palette_lookup(palette)
    if (!is.null(hex)) return(ggplot2::scale_color_manual(values = hex))
    palette <- "default"
  }
  if (identical(palette, "manual") && !is.null(manual_colors) && length(manual_colors) > 0)
    return(ggplot2::scale_color_manual(values = manual_colors))
  if ((palette %||% "default") %in% names(.ts_extra_palettes)) {
    return(ggplot2::scale_color_manual(values = .ts_extra_palettes[[palette]]))
  }
  switch(palette %||% "default",
    okabeito = ggplot2::scale_color_manual(values = .default_manual_colors(8)),
    viridis  = ggplot2::scale_color_viridis_d(),
    set2     = ggplot2::scale_color_brewer(palette = "Set2"),
    NULL
  )
}

bulk_annotation_colors <- function(levels, palette = "default", manual_colors = NULL) {
  palette <- palette %||% "default"
  if (identical(palette, "default")) return(NULL)
  levels <- unique(as.character(levels))
  n <- length(levels)
  if (n == 0) return(NULL)
  if (identical(palette, "manual")) {
    defaults <- .default_manual_colors(n)
    vals <- vapply(seq_along(levels), function(i) {
      v <- if (levels[i] %in% names(manual_colors)) manual_colors[[levels[i]]] else NA_character_
      if (is.null(v) || is.na(v) || !nzchar(v)) defaults[i] else v
    }, character(1))
    return(setNames(vals, levels))
  }
  if (palette %in% names(.ts_extra_palettes)) {
    cols <- .ts_expand_pal(.ts_extra_palettes[[palette]], n)
    return(setNames(cols, levels))
  }
  cols <- switch(palette,
    okabeito = .default_manual_colors(n),
    viridis  = if (requireNamespace("viridisLite", quietly = TRUE)) viridisLite::viridis(n) else .default_manual_colors(n),
    set2     = if (requireNamespace("RColorBrewer", quietly = TRUE)) RColorBrewer::brewer.pal(max(3, n), "Set2")[seq_len(n)] else .default_manual_colors(n),
    .default_manual_colors(n)
  )
  setNames(cols, levels)
}

#' Semantic 3-level role colors (Up/Down/NS) — the canonical engine reused
#' by Bulk volcano/MA/Up-Down, SC volcano, and (via role_colors_generic())
#' Spatial hotspots/Ripley's K.
bulk_role_colors <- function(palette = "default", manual_colors = NULL) {
  # PK-4bis (palettes de packs) : un choix « <pack_id>::<palette> » résout via
  # le registre TS_PACKS_REGISTRY — hex du pack répétés sur les 3 rôles
  # (motif okabeito des helpers à n niveaux). Repli honnête : registre absent
  # ou choix inconnu = warning + preset « default », JAMAIS une erreur. Les
  # presets legacy ne touchent JAMAIS au registre (zéro changement visuel).
  if (.packs_is_pack_palette(palette)) {
    hex <- .packs_palette_lookup(palette)
    if (!is.null(hex))
      return(stats::setNames(rep(hex, length.out = 3L), c("Up", "Down", "NS")))
    palette <- "default"
  }
  presets <- list(
    default  = c(Up = "#E74C3C", Down = "#2980B9", NS = "#BDC3C7"),
    okabeito = c(Up = "#D55E00", Down = "#0072B2", NS = "#999999"),
    viridis  = if (requireNamespace("viridisLite", quietly = TRUE)) {
      v <- viridisLite::viridis(3); c(Up = v[3], Down = v[1], NS = "#BDC3C7")
    } else c(Up = "#E74C3C", Down = "#2980B9", NS = "#BDC3C7"),
    set2     = if (requireNamespace("RColorBrewer", quietly = TRUE)) {
      s <- RColorBrewer::brewer.pal(3, "Set2"); c(Up = s[1], Down = s[2], NS = "#BDC3C7")
    } else c(Up = "#E74C3C", Down = "#2980B9", NS = "#BDC3C7")
  )
  base <- presets[[palette %||% "default"]] %||% presets$default
  if (identical(palette, "manual") && !is.null(manual_colors)) {
    for (role in intersect(names(manual_colors), names(base))) {
      v <- manual_colors[[role]]
      if (!is.null(v) && nzchar(v)) base[[role]] <- v
    }
  }
  base
}

#' Generic re-labeled wrapper around bulk_role_colors() for any OTHER
#' domain whose 3-way semantic split uses different display labels
#' (Spatial hotspots: Hotspot/Coldspot/NS ; Ripley's K: Agregation/Dispersion/NS).
role_colors_generic <- function(pos_label, neg_label, neutral_label,
                                palette = "default", manual_colors = NULL) {
  manual_ud <- NULL
  if (identical(palette, "manual") && !is.null(manual_colors) && length(manual_colors) >= 3) {
    manual_ud <- stats::setNames(unname(manual_colors)[1:3], c("Up", "Down", "NS"))
  }
  base <- bulk_role_colors(palette, manual_ud)
  stats::setNames(c(base[["Up"]], base[["Down"]], base[["NS"]]),
                  c(pos_label, neg_label, neutral_label))
}

# ---------------------------------------------------------------------------
# ComplexHeatmap ramps (circlize::colorRamp2) — domain-agnostic despite the
# "bulk_" prefix (historical naming); reused by SC's build_sc_hierarchical_heatmap().
# ---------------------------------------------------------------------------

bulk_sequential_ramp <- function(domain, palette = "default", manual_colors = NULL) {
  if (!requireNamespace("circlize", quietly = TRUE)) return(NULL)
  cc <- sequential_ramp_colors(palette, manual_colors)
  lo <- suppressWarnings(min(domain, na.rm = TRUE)); hi <- suppressWarnings(max(domain, na.rm = TRUE))
  if (!is.finite(lo) || !is.finite(hi) || lo == hi) { lo <- 0; hi <- 1 }
  circlize::colorRamp2(c(lo, hi), c(cc$low, cc$high))
}

bulk_diverging_ramp <- function(domain, palette = "default", manual_colors = NULL, midpoint = 0) {
  if (!requireNamespace("circlize", quietly = TRUE)) return(NULL)
  cc <- diverging_ramp_colors(palette, manual_colors)
  lo <- suppressWarnings(min(domain, na.rm = TRUE)); hi <- suppressWarnings(max(domain, na.rm = TRUE))
  if (!is.finite(lo) || !is.finite(hi) || lo == hi) { lo <- midpoint - 1; hi <- midpoint + 1 }
  circlize::colorRamp2(c(lo, midpoint, hi), c(cc$low, cc$mid, cc$high))
}

# ---------------------------------------------------------------------------
# Spatial-wide palette resolvers (shared_rv$color_palette / manual_gradient /
# manual_discrete, set centrally by mod_spatial_viz.R).
# ---------------------------------------------------------------------------

spatial_discrete_colors <- function(levels, shared_rv, kind = "cluster") {
  levels <- sort(unique(stats::na.omit(as.character(levels))))
  if (length(levels) == 0) return(NULL)
  pal <- state_get(shared_rv, "color_palette") %||% "default"
  md <- state_get(shared_rv, "manual_discrete")
  manual <- if (is.list(md)) md[[kind]] else md
  cols <- sc_discrete_colors(levels, palette = pal, manual_colors = manual)
  if (is.null(cols)) cols <- grDevices::hcl.colors(length(levels), palette = "Dark 3")
  stats::setNames(cols, levels)
}

spatial_continuous_scale <- function(shared_rv, aesthetic = "color", limits = NULL, na.value = "grey50") {
  sc_continuous_scale(palette = state_get(shared_rv, "color_palette") %||% "default", aesthetic = aesthetic,
                      gradient = state_get(shared_rv, "manual_gradient"), limits = limits, na.value = na.value)
}

spatial_diverging_scale <- function(shared_rv, aesthetic = "fill", na.value = "grey50", limits = NULL) {
  sc <- sc_diverging_scale(palette = state_get(shared_rv, "color_palette") %||% "default", aesthetic = aesthetic,
                           gradient = state_get(shared_rv, "manual_gradient"), na.value = na.value, limits = limits)
  if (!is.null(sc)) return(sc)
  fn <- if (aesthetic == "color") ggplot2::scale_color_gradient2 else ggplot2::scale_fill_gradient2
  fn(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = na.value, limits = limits)
}

#' 256-stop hex ramp for leaflet::colorNumeric() — factors out logic
#' previously duplicated between mod_spatial_viz.R and mod_spatial_multi.R.
spatial_color_ramp_hex <- function(shared_rv) {
  pal  <- state_get(shared_rv, "color_palette") %||% "default"
  grad <- state_get(shared_rv, "manual_gradient")
  # PK-4bis (palettes de packs) : un choix « <pack_id>::<palette> » résout via
  # le registre TS_PACKS_REGISTRY — rampe continue 256 stops sur les hex du
  # pack (motif du cas « manual »). Repli honnête : registre absent ou choix
  # inconnu = warning + rampe « viridis » (comportement default du switch),
  # JAMAIS une erreur. Les presets legacy ne touchent JAMAIS au registre.
  if (.packs_is_pack_palette(pal)) {
    hex <- .packs_palette_lookup(pal)
    if (!is.null(hex)) return(grDevices::colorRampPalette(hex)(256))
    pal <- "default"
  }
  if ((pal %||% "default") %in% names(.ts_extra_palettes)) {
    return(grDevices::colorRampPalette(.ts_extra_palettes[[pal]])(256))
  }
  switch(pal,
    manual   = grDevices::colorRampPalette(c(grad$low %||% "#2166AC", grad$high %||% "#B2182B"))(256),
    okabeito = grDevices::colorRampPalette(c("#FFFFFF", "#D55E00"))(256),
    set2     = if (requireNamespace("RColorBrewer", quietly = TRUE))
                 grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(256) else "viridis",
    "viridis"
  )
}

.apply_role_overrides <- function(cols, ov) {
  if (!is.null(ov) && length(ov) > 0L) {
    ov_vec <- unlist(ov)
    for (nm in intersect(names(ov_vec), names(cols))) {
      v <- as.character(ov_vec[[nm]])
      if (nzchar(v) && grepl("^#[0-9A-Fa-f]{6}$", v)) cols[[nm]] <- v
    }
  }
  cols
}

spatial_hotspot_colors <- function(shared_rv) {
  cols <- role_colors_generic("Hotspot (chaud)", "Coldspot (froid)", "NS",
                              palette = state_get(shared_rv, "color_palette") %||% "default")
  .apply_role_overrides(cols, state_get(shared_rv, "manual_hotspot"))
}

spatial_ripley_colors <- function(shared_rv) {
  cols <- role_colors_generic("Agregation", "Dispersion", "NS",
                              palette = state_get(shared_rv, "color_palette") %||% "default")
  .apply_role_overrides(cols, state_get(shared_rv, "manual_ripley"))
}

dynamic_manual_color_picker_ui <- function(ns, kind, levels, current_colors = NULL, defaults = NULL) {
  if (length(levels) == 0) return(NULL)
  if (is.null(defaults)) defaults <- stats::setNames(grDevices::hcl.colors(length(levels), palette = "Dark 3"), levels)
  input_id <- paste0("manual_discrete_", kind)
  div(style = "display:flex;flex-wrap:wrap;gap:10px;align-items:center;padding:6px 0;max-height:220px;overflow-y:auto;",
      lapply(levels, function(lv) {
        full_id <- ns(paste0(input_id, "__", gsub("[^A-Za-z0-9]+", "_", lv)))
        # Named-vector [[ ]] raises "subscript out of bounds" on missing
        # levels (e.g. new cluster set), so look up by name explicitly.
        .pick <- function(x) if (!is.null(x) && lv %in% names(x)) x[[lv]] else NULL
        val <- .pick(current_colors) %||% .pick(defaults) %||% "#999999"
        div(style = "display:flex;align-items:center;gap:5px;",
            tags$input(type = "color", id = full_id, value = val,
                       style = "width:30px;height:24px;border:1px solid #ccc;border-radius:4px;padding:0;cursor:pointer;",
                       onchange = sprintf(
                         "Shiny.setInputValue('%s', {level: '%s', color: this.value, ts: Date.now()}, {priority:'event'})",
                         ns(paste0(input_id, "_change")), gsub("'", "\\\\'", lv)
                       )),
            tags$span(lv, style = "font-size:0.78em;"))
      })
  )
}

# ═════════════════════════════════════════════════════════════════════════════
# PACKS — palettes de packs dans les resolvers (PK-4, pilier 5)
# fiche docs/proposals/PROPOSAL_PACKS_ECOSYSTEM_2026-11-09.md §3 jalon PK-4 ·
# détail docs/ideation/PACKS_ECOSYSTEM_ENRICHR_PALETTES.md §7.
#
# Les palettes de packs sont des vecteurs HEX validés au scan (PK-1 — le type
# « palette » exige attribution + license, fiche §9). Choix = chaîne
# « <pack_id>::<palette> » : les resolvers (sc_discrete_scale /
# sc_discrete_colors / bulk_color_scale) consultent le registre
# options("TS_PACKS_REGISTRY") — posé au boot app.R à côté du scan PK-1 —
# SEULEMENT pour ces chaînes ; les 5 presets legacy ne touchent JAMAIS au
# registre (zéro changement visuel, philosophie theme.R).
# Registre = options() : arbitrage O6 (1 utilisateur / 1 processus, severité
# des options() globaux re-arbitrée 2026-10-18 — docs/STATUS.md en-tête).
# Repli honnête : registre absent ou choix inconnu = warning + comportement
# « default », JAMAIS une erreur — un mauvais selectInput ne doit pas blanchir
# tous les plots d'un module.
# ═════════════════════════════════════════════════════════════════════════════

#' Choix de palettes disponibles dans le registre des packs
#'
#' @param packs Registre session (named list de biomentat_pack — scan PK-1) ;
#'   NULL/vide tolérés. Les packs dont le type n'est pas « palette » sont
#'   ignorés (les librairies GMT ne sont pas des palettes).
#' @return named character : valeur = « <pack_id>::<palette_name> » (le motif
#'   `::` est le déclencheur de résolution côté resolvers), label =
#'   « <pack_name> — <palette_name> ». Vecteur vide quand aucun pack.
packs_palette_choices <- function(packs) {
  if (is.null(packs) || !is.list(packs) || length(packs) == 0L) return(character(0))
  vals <- character(0)
  for (e in packs) {
    if (!is.list(e) || !identical(e$type, "palette")) next
    pals <- e$palettes
    if (!is.list(pals) || length(pals) == 0L) next
    pid <- if (is.character(e$id) && length(e$id) == 1L && nzchar(e$id)) e$id else "pack"
    pname <- e$name %||% pid
    for (pal_nm in names(pals)) {
      if (!is.character(pal_nm) || length(pal_nm) != 1L || !nzchar(pal_nm)) next
      vals[[paste0(pid, "::", pal_nm)]] <- sprintf("%s — %s", pname, pal_nm)
    }
  }
  vals
}

#' Vecteur hex d'une palette de pack (verbatim, tel que validé au scan PK-1)
#'
#' @param packs Registre session (cf. packs_palette_choices).
#' @param choice Chaîne « <pack_id>::<palette_name> ».
#' @return Character vector hex (#RRGGBB ou #RRGGBBAA) — jamais réordonné.
#' @refusals pathway_error : choix malformé (sans `::`), pack inconnu,
#'   palette absente du pack.
packs_palette_hex <- function(packs, choice) {
  if (missing(choice) || !is.character(choice) || length(choice) != 1L ||
      is.na(choice) || !grepl("::", choice)) {
    stop(errorCondition(
      "Packs : choix de palette attendu sous la forme « <pack_id>::<palette_name> ».",
      class = "pathway_error"))
  }
  pid <- sub("::.*$", "", choice)
  pal_nm <- sub("^.*::", "", choice)
  e <- NULL
  for (cand in packs) {
    if (is.list(cand) && identical(cand$id, pid)) { e <- cand; break }
  }
  if (is.null(e)) {
    stop(errorCondition(sprintf(
      "Packs : le pack « %s » est introuvable dans le registre — ré-ouvrez le sélecteur (le registre a peut-être changé).",
      pid), class = "pathway_error"))
  }
  pals <- e$palettes
  if (!is.list(pals) || is.null(pals[[pal_nm]])) {
    stop(errorCondition(sprintf(
      "Packs : la palette « %s » est absente du pack « %s ».",
      pal_nm, pid), class = "pathway_error"))
  }
  hex <- pals[[pal_nm]]
  if (!is.character(hex) || length(hex) == 0L) {
    stop(errorCondition(sprintf(
      "Packs : la palette « %s » du pack « %s » est malformée (vecteur hex attendu).",
      pal_nm, pid), class = "pathway_error"))
  }
  hex
}

#' Attribution + license d'une palette de pack (fiche §9 — surfacée, pas
#' seulement stockée : un hex redistribué doit rester attribué là où on le voit)
#'
#' @return Chaîne « attribution — license » (ou attribution seule si la
#'   license est absente — possible pour les types non palette, mais le type
#'   palette l'exige dès le scan PK-1).
#' @refusals pathway_error : pack/palette inconnus (cf. packs_palette_hex).
packs_palette_attribution <- function(packs, choice) {
  if (missing(choice) || !is.character(choice) || length(choice) != 1L ||
      is.na(choice) || !grepl("::", choice)) {
    stop(errorCondition(
      "Packs : choix de palette attendu sous la forme « <pack_id>::<palette_name> ».",
      class = "pathway_error"))
  }
  pid <- sub("::.*$", "", choice)
  pal_nm <- sub("^.*::", "", choice)
  e <- NULL
  for (cand in packs) {
    if (is.list(cand) && identical(cand$id, pid)) { e <- cand; break }
  }
  if (is.null(e)) {
    stop(errorCondition(sprintf(
      "Packs : le pack « %s » est introuvable dans le registre.", pid),
      class = "pathway_error"))
  }
  pals <- e$palettes
  if (!is.list(pals) || is.null(pals[[pal_nm]])) {
    stop(errorCondition(sprintf(
      "Packs : la palette « %s » est absente du pack « %s ».", pal_nm, pid),
      class = "pathway_error"))
  }
  att <- if (is.character(e$attribution) && length(e$attribution) == 1L) e$attribution else ""
  lic <- if (is.character(e$license) && length(e$license) == 1L) e$license else ""
  if (nzchar(att) && nzchar(lic)) sprintf("%s — %s", att, lic)
  else if (nzchar(att)) att
  else if (nzchar(lic)) lic
  else "(attribution non renseignée)"
}

# -- résolution côté resolvers (usage interne) --------------------------------

#' Un choix de pack ? (motif `::` — les presets legacy ne le contiennent jamais)
.packs_is_pack_palette <- function(palette) {
  is.character(palette) && length(palette) == 1L && !is.na(palette) &&
    grepl("::", palette)
}

#' Résolution registre via options("TS_PACKS_REGISTRY") — repli honnête.
#' @return vecteur hex, ou NULL + warning (registre absent, pack ou palette
#'   inconnu) : l'appelant replie vers « default », jamais d'erreur.
.packs_palette_lookup <- function(choice) {
  reg <- getOption("TS_PACKS_REGISTRY")
  if (is.null(reg) || !is.list(reg)) {
    warning("Palettes de packs : registre TS_PACKS_REGISTRY absent du boot — repli sur la palette par défaut (le sélecteur a peut-être été rempli avant le scan).")
    return(NULL)
  }
  tryCatch(packs_palette_hex(reg, choice), error = function(e) {
    warning(sprintf("Palettes de packs : %s — repli sur la palette par défaut.",
                    conditionMessage(e)))
    NULL
  })
}

#' BK-04 : bornes de couleurs par quantiles (1er / 99e centile par défaut)
#'
#' @param x Vecteur numérique (valeurs finies conservées).
#' @param probs Paire de probabilités `(low, high)` dans `[0, 1]`.
#' @return Vecteur numérique `c(low, high)` ou `NULL` si insuffisant / dégénéré.
ts_clip_quantile_limits <- function(x, probs = c(0.01, 0.99)) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NULL)
  q <- as.numeric(stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE))
  if (length(q) != 2L || !all(is.finite(q)) || q[1L] >= q[2L]) return(NULL)
  q
}

# ---------------------------------------------------------------------------
# External Palette & Catalogue Importer (PK-4 / §7.3-7.4)
# ---------------------------------------------------------------------------

#' Fetch palette hex codes from a GitHub or raw HTTP(S) URL
#'
#' @param url HTTP(S) URL (auto-converts `github.com/.../blob/...` to `raw.githubusercontent.com`).
#' @return Named list of validated `#RRGGBB` character vectors.
ts_fetch_url_palette <- function(url) {
  if (!is.character(url) || length(url) != 1L || !grepl("^https?://", url, ignore.case = TRUE)) {
    stop(errorCondition("URL HTTP(S) valide requise.", class = "pathway_error"))
  }
  raw_url <- trimws(url)
  if (grepl("^https?://github\\.com/[^/]+/[^/]+/blob/", raw_url, ignore.case = TRUE)) {
    raw_url <- sub("^https?://github\\.com/([^/]+/[^/]+)/blob/", "https://raw.githubusercontent.com/\\1/", raw_url, ignore.case = TRUE)
  }
  old_to <- getOption("timeout")
  options(timeout = 8)
  on.exit(options(timeout = old_to), add = TRUE)
  lines <- tryCatch({
    con <- base::url(raw_url, open = "r")
    on.exit(try(close(con), silent = TRUE), add = TRUE)
    readLines(con, warn = FALSE, encoding = "UTF-8")
  }, error = function(e) {
    stop(errorCondition(sprintf("Impossible de lire l'URL (%s) : %s", raw_url, conditionMessage(e)), class = "pathway_error"))
  })
  body <- paste(lines, collapse = "\n")
  if (!nzchar(trimws(body))) {
    stop(errorCondition("Contenu vide reçu depuis l'URL.", class = "pathway_error"))
  }
  ts_parse_hex_palette(body)
}

#' Parse hex color strings from raw text, R console output, Coolors/GitHub URLs, or JSON
#'
#' @param text Character scalar containing hex codes, R vectors (`## [1] "#cd3122" ...`),
#'   a `coolors.co/...` or GitHub URL, or a JSON array/object of hex codes.
#' @return Named list of validated `#RRGGBB` character vectors.
ts_parse_hex_palette <- function(text) {
  if (!is.character(text) || length(text) != 1L || !nzchar(trimws(text))) {
    stop(errorCondition("Entrée palette vide.", class = "pathway_error"))
  }
  txt <- trimws(text)
  if (grepl("coolors\\.co/", txt, ignore.case = TRUE)) {
    slug <- sub("^.*coolors\\.co/(?:palette/)?", "", txt, ignore.case = TRUE)
    slug <- sub("[?#].*$", "", slug)
    parts <- unlist(strsplit(slug, "-", fixed = TRUE))
    parts <- toupper(trimws(parts))
    parts <- parts[grepl("^[0-9A-F]{6}$", parts)]
    if (length(parts) >= 2L) return(list(Imported = paste0("#", parts)))
  }
  if (grepl("^https?://", txt, ignore.case = TRUE)) {
    return(ts_fetch_url_palette(txt))
  }
  if (grepl("^\\s*[\\{\\[]", txt)) {
    parsed <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = TRUE), error = function(e) NULL)
    if (is.list(parsed) && !is.null(names(parsed))) {
      if (!is.null(parsed$palettes) && is.list(parsed$palettes)) {
        parsed <- parsed$palettes
      }
      out <- list()
      for (nm in names(parsed)) {
        hx <- toupper(as.character(unlist(parsed[[nm]])))
        hx <- ifelse(grepl("^[0-9A-F]{6}$", hx), paste0("#", hx), hx)
        hx <- hx[grepl("^#[0-9A-F]{6}([0-9A-F]{2})?$", hx)]
        if (length(hx) >= 2L) out[[nm]] <- substr(hx, 1L, 7L)
      }
      if (length(out) > 0L) return(out)
    } else if (is.character(parsed) || is.atomic(parsed)) {
      hx <- toupper(as.character(parsed))
      hx <- ifelse(grepl("^[0-9A-F]{6}$", hx), paste0("#", hx), hx)
      hx <- hx[grepl("^#[0-9A-F]{6}([0-9A-F]{2})?$", hx)]
      if (length(hx) >= 2L) return(list(Imported = substr(hx, 1L, 7L)))
    }
  }
  # Strip R console prefixes (## [1]), c(...), and quotes
  cleaned <- gsub("##\\s*\\[[0-9]+\\]|\\[[0-9]+\\]|\\bc\\s*\\(|\\)", " ", txt)
  cleaned <- gsub("[\"']", " ", cleaned)
  tokens <- unlist(strsplit(cleaned, "[,;[:space:]]+"))
  tokens <- toupper(trimws(tokens))
  tokens <- tokens[nzchar(tokens)]
  tokens <- ifelse(grepl("^[0-9A-F]{6}$", tokens), paste0("#", tokens), tokens)
  hex <- tokens[grepl("^#[0-9A-F]{6}([0-9A-F]{2})?$", tokens)]
  if (length(hex) < 2L) {
    # Fallback regex scan across arbitrary R/text/HTML/GitHub file bodies
    m <- regmatches(txt, gregexpr("#[0-9A-Fa-f]{6}", txt))[[1L]]
    hex <- unique(toupper(m))
  }
  if (length(hex) < 2L) {
    stop(errorCondition("Au moins 2 codes hex valides (#RRGGBB) sont requis.", class = "pathway_error"))
  }
  list(Imported = substr(hex, 1L, 7L))
}

#' List available external catalogue palettes (RColorBrewer, HCL, optional paletteer)
#'
#' @param tr Optional translation function.
#' @return Named character vector `c("Label" = "source::name")`.
ts_catalogue_palette_choices <- function(tr = function(x) x) {
  vals <- character(0)
  lbls <- character(0)
  if (requireNamespace("RColorBrewer", quietly = TRUE)) {
    br <- rownames(RColorBrewer::brewer.pal.info)
    vals <- c(vals, paste0("brewer::", br))
    lbls <- c(lbls, paste0("RColorBrewer — ", br))
  }
  hcl_curated <- c("Temps", "Zissou 1", "Roma", "Tropic", "Batlow", "Berlin", "SunsetDark", "Dark 3", "Pastel 1")
  hcl_avail <- intersect(hcl_curated, grDevices::hcl.pals())
  if (length(hcl_avail) > 0L) {
    vals <- c(vals, paste0("hcl::", hcl_avail))
    lbls <- c(lbls, paste0("HCL — ", hcl_avail))
  }
  if (requireNamespace("paletteer", quietly = TRUE)) {
    df_p <- tryCatch(paletteer::palettes_d_names, error = function(e) NULL)
    if (is.data.frame(df_p) && nrow(df_p) > 0L) {
      top_p <- utils::head(df_p, 120L)
      vals <- c(vals, paste0("paletteer::", top_p$package, "::", top_p$palette))
      lbls <- c(lbls, paste0("paletteer — ", top_p$package, "::", top_p$palette, " (", top_p$length, ")"))
    }
  }
  stats::setNames(vals, lbls)
}

#' Resolve hex vector and provenance from a catalogue palette specifier
#'
#' @param spec Specifier such as `"brewer::Paired"`, `"hcl::Temps"`, or
#'   `"paletteer::ggsci::nrc_npg"`.
#' @param n Number of colors to extract (default `8L`).
#' @return list(name, hex, attribution, license, source)
ts_resolve_catalogue_palette <- function(spec, n = 8L) {
  if (!is.character(spec) || length(spec) != 1L || !nzchar(spec)) {
    stop(errorCondition("Identifiant de palette catalogue invalide.", class = "pathway_error"))
  }
  parts <- strsplit(spec, "::", fixed = TRUE)[[1L]]
  kind <- parts[1L]
  if (identical(kind, "brewer") && length(parts) >= 2L &&
      requireNamespace("RColorBrewer", quietly = TRUE)) {
    pal_name <- parts[2L]
    info <- RColorBrewer::brewer.pal.info
    if (!pal_name %in% rownames(info)) {
      stop(errorCondition(sprintf("Palette RColorBrewer inconnue : %s", pal_name), class = "pathway_error"))
    }
    max_n <- as.integer(info[pal_name, "maxcolors"])
    hex <- RColorBrewer::brewer.pal(max_n, pal_name)
    return(list(name = pal_name, hex = hex,
                attribution = "RColorBrewer (Cynthia Brewer)",
                license = "Apache-2.0", source = spec))
  }
  if (identical(kind, "hcl") && length(parts) >= 2L) {
    pal_name <- parts[2L]
    if (!pal_name %in% grDevices::hcl.pals()) {
      stop(errorCondition(sprintf("Palette HCL inconnue : %s", pal_name), class = "pathway_error"))
    }
    hex <- substr(grDevices::hcl.colors(as.integer(n), palette = pal_name), 1L, 7L)
    return(list(name = pal_name, hex = hex,
                attribution = "grDevices::hcl.colors (colorspace)",
                license = "GPL-2 | GPL-3", source = spec))
  }
  if (identical(kind, "paletteer") && length(parts) >= 3L) {
    if (!requireNamespace("paletteer", quietly = TRUE)) {
      stop(errorCondition("Le package optionnel 'paletteer' n'est pas installé dans cette session R.", class = "pathway_error"))
    }
    pkg_pal <- paste0(parts[2L], "::", parts[3L])
    hex <- substr(as.character(paletteer::paletteer_d(pkg_pal)), 1L, 7L)
    return(list(name = parts[3L], hex = hex,
                attribution = sprintf("paletteer (%s)", parts[2L]),
                license = "Package upstream license", source = spec))
  }
  stop(errorCondition(sprintf("Source catalogue non reconnue : %s", spec), class = "pathway_error"))
}

#' Save a validated palette pack manifest under datasets/packs/<pack_id>/
#'
#' @param pack_id Pack directory & manifest ID (sanitized to `[a-z0-9_-]`).
#' @param name Display name of the pack.
#' @param palettes Named list of `#RRGGBB` character vectors.
#' @param attribution Attribution string (required by PK-1).
#' @param license License string (required by PK-1).
#' @param source Optional source URL or package specifier.
#' @param dir Optional packs root directory (defaults to `packs_dir()`).
#' @return Path to the written `manifest.json`.
ts_save_palette_pack <- function(pack_id, name, palettes,
                                 attribution = "External / User Palette",
                                 license = "CC0-1.0",
                                 source = NULL, dir = NULL) {
  slug <- tolower(gsub("[^a-zA-Z0-9_-]+", "_", trimws(pack_id %||% "custom_palette")))
  slug <- sub("^_+|_+$", "", slug)
  if (!nzchar(slug)) slug <- paste0("palette_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  if (!is.list(palettes) || length(palettes) == 0L) {
    stop(errorCondition("Aucune palette valide à enregistrer.", class = "pathway_error"))
  }
  root <- if (!is.null(dir)) dir else if (exists("packs_dir", mode = "function")) packs_dir() else file.path("datasets", "packs")
  pack_dir <- file.path(root, slug)
  dir.create(pack_dir, recursive = TRUE, showWarnings = FALSE)
  manifest <- list(
    type = "palette",
    id = slug,
    name = if (nzchar(trimws(name %||% ""))) trimws(name) else slug,
    version = "1.0.0",
    attribution = attribution %||% "External / User Palette",
    license = license %||% "CC0-1.0",
    downloaded = format(Sys.Date(), "%Y-%m-%d"),
    palettes = palettes
  )
  if (!is.null(source) && nzchar(trimws(source))) manifest$source <- trimws(source)
  m_path <- file.path(pack_dir, "manifest.json")
  jsonlite::write_json(manifest, m_path, auto_unbox = TRUE, pretty = TRUE)
  normalizePath(m_path, winslash = "/", mustWork = FALSE)
}

#' Rescan packs directory and refresh TS_PACKS_REGISTRY option
#'
#' @param dir Optional packs directory (defaults to `packs_dir()`).
#' @return List of scanned pack objects, or `NULL` if scanner unavailable.
ts_rescan_packs <- function(dir = NULL) {
  if (!exists("pack_scan_directory", mode = "function")) return(NULL)
  root <- if (!is.null(dir)) dir else if (exists("packs_dir", mode = "function")) packs_dir() else file.path("datasets", "packs")
  scan_res <- tryCatch(pack_scan_directory(root), error = function(e) NULL)
  if (!is.null(scan_res) && is.list(scan_res$packs)) {
    options(TS_PACKS_REGISTRY = scan_res$packs)
    return(scan_res$packs)
  }
  NULL
}

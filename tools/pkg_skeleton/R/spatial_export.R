# =============================================================================
# tools/pkg_skeleton/R/spatial_export.R — Spatial "paquet complet" (zip) + script R reproductible
# =============================================================================
# v2 (vague 5 — Phase 6 stats + "exporter tout ce qui est en memoire") :
#    build_spatial_export_bundle() gagne 3 nouvelles sections, memes
#    conventions que les sections existantes (CSV + ligne README, controlee
#    par `sections`) :
#      - "enrichment" : results$enrichment_result$enrichment (data.frame
#        from/to/observed/z_score, B1, mod_spatial_niche.R).
#      - "hotspots"   : results$hotspot_result (data.frame id/value/gi_star/
#        p_value/hotspot, B4, mod_spatial_qc.R).
#      - "ripley"     : results$ripley_result$curve (data.frame r/k_observed/
#        k_perm_mean/k_perm_lo/k_perm_hi/signif, B6, mod_spatial_niche.R).
#    Toutes trois NULL-safe (section simplement omise si le calcul
#    correspondant n'a jamais ete lance) -- meme philosophie "LE MAXIMUM
#    D'EXPORT, meme si non affiche, juste calcule" que le reste de ce
#    fichier. mod_spatial_export.R expose maintenant aussi un lien "Tout
#    selectionner" sur la liste de sections, pour repondre directement au
#    besoin "un moyen d'exporter tous les fichiers/plots deja calcules en
#    memoire" sans devoir cocher chaque section une par une.
#
# Companion to modules/spatial/mod_spatial_export.R (moyen terme, voir
# handoff_spatial_bio-mg.md, points a/b). Pure functions only (no Shiny
# reactivity) so they stay testable/callable outside the app -- same
# convention as tools/pkg_skeleton/R/spatial_multi.R / tools/pkg_skeleton/R/spatial_niche.R. Unlike
# those two, these are NEVER called from inside a mirai daemon (export only
# reads results ALREADY computed and sitting in shared_rv -- no new heavy
# computation happens here), so they do NOT need to be added to
# tools/pkg_skeleton/R/spatial_async.R's daemon preload list.
#
# Mirrors the existing Bulk report/script pattern
# (modules/bulk/mod_bulk_report.R's .bulk_r_script_text()): a reproducible
# script is generated as plain R text (paste0()/sprintf()), bundled in a
# .zip alongside whatever small companion data it needs to run standalone
# (zip::zip(mode="cherry-pick"), already a project dependency). The one
# structural difference from Bulk: Spatial's primary data (BPCells counts)
# lives on DISK, not an in-memory matrix small enough to bundle (see app.R's
# own session-save warning about this) -- so the generated script
# references `bpcells_dir` as a PATH the user must keep available
# (documented explicitly in the script header), and only the small `coords`
# data.frame travels inside the bundle (context.rds), exactly like every
# mirai task in this app already does (never the live Seurat/BPCells object).
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' Minimal, histology-free static spatial map (PNG-safe, no Shiny/Plotly)
#'
#' Deliberately simpler than mod_spatial_viz.R's build_raster_plot(): no
#' histology overlay (that logic is tightly coupled to the viz module's own
#' reactive helpers) -- point-only maps are enough for an export bundle's
#' "quick look" plots; the interactive/histology-backed view remains the
#' app itself (onglet "4. Visualisation").
#'
#' @param df data.frame(x, y, value).
#' @param title Character, plot title.
#' @param palette "default"|"okabeito"|"viridis"|"set2"|"manual" (Tier 5 :
#'   suit la palette globale de l'onglet Visualisation quand elle est passee
#'   par l'appelant ; "default" preserve le rendu historique a l'identique).
#' @param manual_gradient Optional list(low=, high=), palette=="manual".
#' @param manual_discrete Optional named vector (level -> hex), palette=="manual".
#' @param histology Optional histology overlay list (bounds, rgba).
#' @param clip_quantiles Logical (default `FALSE`); when `TRUE` and `df$value`
#'   is numeric, clamps values to the 1st/99th percentile (BK-04).
#' @param z_order_col Optional column name in `df` controlling point draw order
#'   (A-SP-06; `NULL` preserves original row order).
#' @param z_order_dir `"asc"` (default: highest on top) or `"desc"`.
#' @param scale_bar Optional `ts_spatial_scale_bar` object (A-SP-16) or `TRUE`
#'   to auto-compute a default scale bar over the plotted range.
#' @return A ggplot object.
render_spatial_static_map <- function(df, title = NULL, palette = "default",
                                      manual_gradient = NULL, manual_discrete = NULL,
                                      histology = NULL, clip_quantiles = FALSE,
                                      z_order_col = NULL, z_order_dir = "asc",
                                      scale_bar = NULL) {
  df <- df[stats::complete.cases(df[, c("x", "y")]), , drop = FALSE]
  if (!is.null(z_order_col) && nzchar(as.character(z_order_col)[1L]) &&
      !identical(as.character(z_order_col)[1L], "none") &&
      exists("ts_spatial_order_points", mode = "function")) {
    df <- ts_spatial_order_points(df, z_col = z_order_col, direction = z_order_dir)
  }
  if (isTRUE(clip_quantiles) && is.numeric(df$value) &&
      exists("spatial_clip_quantile_values", mode = "function")) {
    df$value <- spatial_clip_quantile_values(df$value, clip_quantiles = TRUE)
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = -y, color = value))
  # Optional tissue background (report/export parity with the app views).
  .hist_bounds <- NULL
  .ras <- NULL
  if (!is.null(histology) && !is.null(histology$bounds) &&
      !is.null(histology$rgba)) {
    .rgba <- histology$rgba
    .d3 <- dim(.rgba)
    .npix <- if (length(.d3) >= 2L) as.double(.d3[1L]) * as.double(.d3[2L]) else NA_real_
    if (length(.d3) == 3L && !is.na(.npix) && .npix > 0 && .npix <= 25000000) {
      .ras <- tryCatch({
        .alpha <- if (.d3[3L] >= 4L) as.vector(pmin(1, pmax(0, .rgba[, , 4L])))
                  else rep(1, .d3[1L] * .d3[2L])
        matrix(grDevices::as.raster(grDevices::rgb(
          red   = as.vector(pmin(1, pmax(0, .rgba[, , 1L]))),
          green = as.vector(pmin(1, pmax(0, .rgba[, , 2L]))),
          blue  = as.vector(pmin(1, pmax(0, .rgba[, , 3L]))),
          alpha = .alpha
        )), nrow = .d3[1L], ncol = .d3[2L])
      }, error = ts_swallow("spatial_export.histologie_raster"))
      if (!is.null(.ras)) .hist_bounds <- histology$bounds
    }
  }
  if (!is.null(.ras)) {
    p <- p + ggplot2::annotation_raster(
      raster = .ras,
      xmin = .hist_bounds$x[1L], xmax = .hist_bounds$x[2L],
      ymin = -.hist_bounds$y[2L], ymax = -.hist_bounds$y[1L],
      interpolate = TRUE
    )
  }
  p <- if (requireNamespace("scattermore", quietly = TRUE)) {
    p + scattermore::geom_scattermore(pointsize = 3, alpha = 0.85)
  } else {
    p + ggplot2::geom_point(size = 0.6, alpha = 0.85)
  }
  .xlim <- if (!is.null(.hist_bounds)) range(c(range(df$x), .hist_bounds$x)) else NULL
  .ylim <- if (!is.null(.hist_bounds)) range(c(range(-df$y), -.hist_bounds$y)) else NULL
  p <- p + ggplot2::coord_fixed(xlim = .xlim, ylim = .ylim) + ts_theme("void", 12) +
    ggplot2::labs(title = title, color = NULL)
  if (!is.null(scale_bar) && exists("ts_spatial_scale_bar_ggplot", mode = "function")) {
    sb_spec <- if (inherits(scale_bar, "ts_spatial_scale_bar")) {
      scale_bar
    } else if (isTRUE(scale_bar) && exists("ts_spatial_scale_bar_spec", mode = "function")) {
      xr_sb <- if (!is.null(.xlim)) .xlim else range(df$x, na.rm = TRUE)
      yr_sb <- if (!is.null(.ylim)) .ylim else range(-df$y, na.rm = TRUE)
      tryCatch(ts_spatial_scale_bar_spec(xr_sb, yr_sb), error = function(e) NULL)
    } else {
      NULL
    }
    if (!is.null(sb_spec)) {
      p <- p + ts_spatial_scale_bar_ggplot(sb_spec)
    }
  }
  if (is.numeric(df$value)) {
    p + sc_continuous_scale(palette = palette, aesthetic = "color", gradient = manual_gradient, na.value = "#CCCCCC")
  } else {
    lv  <- sort(unique(stats::na.omit(as.character(df$value))))
    pal <- sc_discrete_colors(lv, palette = palette, manual_colors = manual_discrete)
    if (is.null(pal)) pal <- stats::setNames(grDevices::hcl.colors(max(length(lv), 1), palette = "Dark 3"), lv)
    p + ggplot2::scale_color_manual(values = pal, na.value = "#CCCCCC")
  }
}

#' Format a parameter list as a short human-readable string (internal)
#' @param params A named list, or NULL.
#' @return Character scalar.
.spatial_params_to_text <- function(params) {
  if (is.null(params) || length(params) == 0) return("parametres non enregistres")
  paste(sprintf("%s=%s", names(params),
                vapply(params, function(x) paste(x %||% "-", collapse = "/"), character(1))),
        collapse = ", ")
}

#' Build a complete export bundle (CSVs + PNG maps + README) for one dataset
#'
#' @param spatial_obj The active `global_data$spatial_obj` list (coords,
#'   sketch, project, technology, n_total, bpcells_dir).
#' @param results A plain list SNAPSHOT of the relevant shared_rv fields --
#'   qc_metrics, qc_pass_idx, qc_params, cluster_labels, cluster_params,
#'   cluster_markers, deconv_props, deconv_params, moran_results,
#'   moran_params, niche_labels, niche_composition, niche_params,
#'   enrichment_result, enrichment_params, hotspot_result, hotspot_params,
#'   ripley_result, ripley_params. Passed as a plain list (NOT the
#'   reactiveValues object itself) so this function has zero Shiny
#'   dependency and stays unit-testable.
#' @param sections Character vector, subset of c("qc","cluster","deconv",
#'   "niche","moran","maps","custom_viz","enrichment","hotspots","ripley")
#'   to include.
#' @param out_dir Character path to an existing, EMPTY directory to write
#'   files into.
#' @return Character vector of file paths written (for the caller to zip).
build_spatial_export_bundle <- function(spatial_obj, results, sections, out_dir, multi_integration = NULL) {
  written <- character(0)
  add <- function(path) written <<- c(written, path)
  plots_dir <- file.path(out_dir, "graphiques_png")
  .ensure_plots_dir <- function() { if (!dir.exists(plots_dir)) dir.create(plots_dir, showWarnings = FALSE); plots_dir }
  .save_plot <- function(p, name) {
    if (is.null(p)) return(invisible(NULL))
    dir <- .ensure_plots_dir()
    path <- file.path(dir, sprintf("%s.png", name))
    ok <- tryCatch({ ts_export_plot(path, p, width = 8, height = 6, dpi = 300, bg = "white"); TRUE }, error = function(e) FALSE)
    if (isTRUE(ok) && file.exists(path)) add(path)
  }
  
  coords <- spatial_obj$coords
  sk_ids <- if (!is.null(spatial_obj$sketch)) colnames(spatial_obj$sketch) else NULL
  
  readme_lines <- c(
    "Biomentat -- Export Spatial (paquet complet)",
    sprintf("Echantillon     : %s", spatial_obj$project %||% "?"),
    sprintf("Technologie     : %s", spatial_obj$technology %||% "?"),
    sprintf("Genere le       : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("Elements (total): %s", format(spatial_obj$n_total %||% NA, big.mark = ",")),
    "", "Contenu :"
  )
  
  if ("qc" %in% sections && !is.null(results$qc_metrics)) {
    p <- file.path(out_dir, "qc_metrics.csv"); utils::write.csv(results$qc_metrics, p, row.names = FALSE); add(p)
    readme_lines <- c(readme_lines, sprintf(
      "  - qc_metrics.csv : nCount/nFeature/%%MT/%%ribo par element (%d lignes).%s",
      nrow(results$qc_metrics),
      if (!is.null(results$qc_pass_idx)) sprintf(" %d/%d passent les seuils (%s).", length(results$qc_pass_idx),
                                                 nrow(results$qc_metrics), .spatial_params_to_text(results$qc_params)) else ""))
    df <- results$qc_metrics
    p1 <- ggplot2::ggplot(df, ggplot2::aes(x = nCount)) + ggplot2::geom_histogram(bins = 50, fill = "#2C3E50") + ts_theme("minimal") + ggplot2::labs(title = "nCount")
    p2 <- ggplot2::ggplot(df, ggplot2::aes(x = nFeature)) + ggplot2::geom_histogram(bins = 50, fill = "#18BC9C") + ts_theme("minimal") + ggplot2::labs(title = "nFeature")
    p3 <- ggplot2::ggplot(df, ggplot2::aes(x = pct_mt)) + ggplot2::geom_histogram(bins = 50, fill = "#E74C3C") + ts_theme("minimal") + ggplot2::labs(title = "%MT")
    .save_plot(tryCatch(patchwork::wrap_plots(p1, p2, p3, ncol = 3), error = ts_swallow("spatial_export.qc_histogrammes")), "qc_histogrammes")
    .save_plot(tryCatch(ggplot2::ggplot(df, ggplot2::aes(x = nCount, y = nFeature, color = pct_mt)) +
                          ggplot2::geom_point(alpha = 0.5, size = 1) + ggplot2::scale_color_viridis_c(option = "inferno", direction = -1) +
                          ts_theme("minimal") + ggplot2::labs(title = "nCount vs nFeature"), error = ts_swallow("spatial_export.qc_scatter")), "qc_scatter")
  }
  
  if ("cluster" %in% sections && !is.null(results$cluster_labels)) {
    p <- file.path(out_dir, "cluster_labels.csv")
    utils::write.csv(data.frame(id = names(results$cluster_labels), cluster = unname(results$cluster_labels)), p, row.names = FALSE); add(p)
    readme_lines <- c(readme_lines, sprintf("  - cluster_labels.csv : %d elements, %d clusters (%s).",
                                            length(results$cluster_labels), length(unique(results$cluster_labels)), .spatial_params_to_text(results$cluster_params)))
    if (!is.null(results$cluster_markers) && nrow(results$cluster_markers) > 0) {
      p2 <- file.path(out_dir, "cluster_markers.csv"); utils::write.csv(results$cluster_markers, p2, row.names = FALSE); add(p2)
      readme_lines <- c(readme_lines, sprintf("  - cluster_markers.csv : %d lignes.", nrow(results$cluster_markers)))
    }
  }
  
  if ("deconv" %in% sections && !is.null(results$deconv_props)) {
    p <- file.path(out_dir, "deconv_proportions.csv"); utils::write.csv(results$deconv_props, p, row.names = FALSE); add(p)
    readme_lines <- c(readme_lines, sprintf("  - deconv_proportions.csv : %d elements x %d types (%s).",
                                            nrow(results$deconv_props), ncol(results$deconv_props) - 1, .spatial_params_to_text(results$deconv_params)))
    long <- reshape2::melt(results$deconv_props, id.vars = "id", variable.name = "cell_type", value.name = "proportion")
    ids_show <- utils::head(unique(long$id), 60)
    .save_plot(tryCatch(ggplot2::ggplot(long[long$id %in% ids_show, ], ggplot2::aes(x = id, y = proportion, fill = cell_type)) +
                          ggplot2::geom_col() + ts_theme("minimal") + ggplot2::theme(axis.text.x = ggplot2::element_blank()) +
                          ggplot2::labs(title = "Proportions par type (60 premiers)"), error = ts_swallow("spatial_export.deconv_proportions")), "deconv_proportions")
    cts <- setdiff(colnames(results$deconv_props), "id")
    if (length(cts) >= 2) {
      cor_mat <- stats::cor(results$deconv_props[, cts, drop = FALSE], use = "pairwise.complete.obs")
      long_c <- reshape2::melt(cor_mat, varnames = c("Type1", "Type2"), value.name = "correlation")
      .save_plot(tryCatch(ggplot2::ggplot(long_c, ggplot2::aes(x = Type1, y = Type2, fill = correlation)) + ggplot2::geom_tile() +
                            ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1)) +
                            ts_theme("minimal") + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
                            ggplot2::labs(title = "Colocalisation"), error = ts_swallow("spatial_export.deconv_colocalisation")), "deconv_colocalisation")
    }
  }
  
  if ("moran" %in% sections && !is.null(results$moran_results)) {
    p <- file.path(out_dir, "moran_svg.csv"); utils::write.csv(results$moran_results, p, row.names = FALSE); add(p)
    readme_lines <- c(readme_lines, sprintf("  - moran_svg.csv : %d genes (%s).",
                                            nrow(results$moran_results), .spatial_params_to_text(results$moran_params)))
  }
  
  if ("niche" %in% sections && !is.null(results$niche_labels)) {
    p <- file.path(out_dir, "niche_labels.csv")
    utils::write.csv(data.frame(id = names(results$niche_labels), niche = unname(results$niche_labels)), p, row.names = FALSE); add(p)
    if (!is.null(results$niche_composition)) {
      p2 <- file.path(out_dir, "niche_composition.csv"); utils::write.csv(results$niche_composition, p2, row.names = FALSE); add(p2)
      long <- reshape2::melt(results$niche_composition, id.vars = "niche", variable.name = "groupe", value.name = "proportion")
      .save_plot(tryCatch(ggplot2::ggplot(long, ggplot2::aes(x = groupe, y = niche, fill = proportion)) + ggplot2::geom_tile() +
                            ggplot2::scale_fill_viridis_c(option = "magma", limits = c(0, 1)) + ts_theme("minimal") +
                            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) + ggplot2::labs(title = "Composition par niche"),
                          error = ts_swallow("spatial_export.niche_composition")), "niche_composition")
    }
    readme_lines <- c(readme_lines, sprintf("  - niche_labels.csv / niche_composition.csv : %d niches (%s).",
                                            length(unique(results$niche_labels)), .spatial_params_to_text(results$niche_params)))
  }
  
  if ("enrichment" %in% sections && !is.null(results$enrichment_result)) {
    p <- file.path(out_dir, "enrichment_zscore.csv"); utils::write.csv(results$enrichment_result$enrichment, p, row.names = FALSE); add(p)
    df <- results$enrichment_result$enrichment
    .save_plot(tryCatch(ggplot2::ggplot(df, ggplot2::aes(x = to, y = from, fill = z_score)) + ggplot2::geom_tile() +
                          ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", z_score)), size = 3) +
                          ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
                          ts_theme("minimal") + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
                          ggplot2::labs(title = "Enrichissement de voisinage"), error = ts_swallow("spatial_export.enrichment_heatmap")), "enrichment_heatmap")
    readme_lines <- c(readme_lines, sprintf("  - enrichment_zscore.csv : %d niveaux (%s).",
                                            length(results$enrichment_result$levels), .spatial_params_to_text(results$enrichment_params)))
  }
  
  if ("hotspots" %in% sections && !is.null(results$hotspot_result)) {
    p <- file.path(out_dir, "hotspots_gi.csv"); utils::write.csv(results$hotspot_result, p, row.names = FALSE); add(p)
    n_hot <- sum(results$hotspot_result$hotspot == "Hotspot (chaud)")
    n_cold <- sum(results$hotspot_result$hotspot == "Coldspot (froid)")
    .save_plot(tryCatch(ggplot2::ggplot(results$hotspot_result, ggplot2::aes(x = gi_star, fill = hotspot)) +
                          ggplot2::geom_histogram(bins = 50) +
                          ggplot2::scale_fill_manual(values = c("Hotspot (chaud)" = "#D55E00", "Coldspot (froid)" = "#0072B2", "NS" = "#CCCCCC")) +
                          ts_theme("minimal") + ggplot2::labs(title = "Distribution du Gi*"), error = ts_swallow("spatial_export.hotspots_distribution")), "hotspots_distribution")
    readme_lines <- c(readme_lines, sprintf("  - hotspots_gi.csv : %d hotspots, %d coldspots sur %d (%s).",
                                            n_hot, n_cold, nrow(results$hotspot_result), .spatial_params_to_text(results$hotspot_params)))
  }
  
  if ("ripley" %in% sections && !is.null(results$ripley_result)) {
    p <- file.path(out_dir, "ripley_k_curve.csv"); utils::write.csv(results$ripley_result$curve, p, row.names = FALSE); add(p)
    df <- results$ripley_result$curve
    .save_plot(tryCatch(ggplot2::ggplot(df, ggplot2::aes(x = r)) +
                          ggplot2::geom_ribbon(ggplot2::aes(ymin = k_perm_lo, ymax = k_perm_hi), fill = "grey80", alpha = 0.6) +
                          ggplot2::geom_line(ggplot2::aes(y = k_observed), color = "#D55E00", linewidth = 1) + ts_theme("minimal") +
                          ggplot2::labs(title = sprintf("Ripley's K -- '%s'", results$ripley_result$target_level)), error = ts_swallow("spatial_export.ripley_k")), "ripley_k")
    readme_lines <- c(readme_lines, sprintf("  - ripley_k_curve.csv : cible '%s' (%s, %s).",
                                            results$ripley_result$target_level, if (isTRUE(results$ripley_result$subsampled)) "sous-echantillonne" else "complet",
                                            .spatial_params_to_text(results$ripley_params)))
  }
  
  if ("maps" %in% sections && !is.null(coords) && !is.null(sk_ids)) {
    maps_dir <- file.path(out_dir, "cartes_png"); dir.create(maps_dir, showWarnings = FALSE)
    base_df <- coords[match(sk_ids, coords$id), c("id", "x", "y")]
    map_specs <- list()
    if (!is.null(results$qc_metrics)) { m <- match(base_df$id, results$qc_metrics$id); map_specs[["nCount"]] <- results$qc_metrics$nCount[m] }
    if (!is.null(results$cluster_labels)) map_specs[["cluster"]] <- as.character(results$cluster_labels[base_df$id])
    if (!is.null(results$niche_labels))   map_specs[["niche"]]   <- as.character(results$niche_labels[base_df$id])
    if (!is.null(results$hotspot_result)) { m <- match(base_df$id, results$hotspot_result$id); map_specs[["hotspot"]] <- results$hotspot_result$hotspot[m] }
    for (nm in names(map_specs)) {
      df_map <- data.frame(x = base_df$x, y = base_df$y, value = map_specs[[nm]])
      if (all(is.na(df_map$value))) next
      png_path <- file.path(maps_dir, sprintf("carte_%s.png", nm))
      p_gg <- tryCatch(render_spatial_static_map(df_map, title = nm), error = ts_swallow("spatial_export.carte_statique"))
      if (!is.null(p_gg)) {
        tryCatch(ts_export_plot(png_path, p_gg, width = 7, height = 7, dpi = 300, bg = "white"), error = ts_swallow("spatial_export.carte_png"))
        if (file.exists(png_path)) add(png_path)
      }
    }
    if (length(map_specs) > 0) readme_lines <- c(readme_lines, sprintf("  - cartes_png/ : %s.", paste(names(map_specs), collapse = ", ")))
  }
  
  if ("custom_viz" %in% sections && !is.null(coords) && length(results$saved_viz_list %||% list()) > 0) {
    maps_dir <- file.path(out_dir, "cartes_png"); dir.create(maps_dir, showWarnings = FALSE)
    n_saved <- 0L
    for (nm in names(results$saved_viz_list)) {
      cfg <- results$saved_viz_list[[nm]]
      df_v <- tryCatch(build_saved_viz_df(spatial_obj$sketch, coords, cfg, results), error = ts_swallow("spatial_export.vue_valeurs"))
      if (is.null(df_v)) next
      png_path <- file.path(maps_dir, sprintf("vue_%s.png", gsub("[^A-Za-z0-9_-]+", "_", nm)))
      p_gg <- tryCatch(render_spatial_static_map(df_v, title = nm), error = ts_swallow("spatial_export.vue_carte"))
      if (!is.null(p_gg)) {
        tryCatch(ts_export_plot(png_path, p_gg, width = 7, height = 7, dpi = 300, bg = "white"), error = ts_swallow("spatial_export.vue_png"))
        if (file.exists(png_path)) { add(png_path); n_saved <- n_saved + 1L }
      }
    }
    if (n_saved > 0) readme_lines <- c(readme_lines, sprintf("  - cartes_png/vue_*.png : %d vue(s) sauvegardee(s).", n_saved))
  }
  
  if ("multi" %in% sections && !is.null(multi_integration)) {
    p <- file.path(out_dir, "multi_embeddings.csv"); utils::write.csv(multi_integration$embeddings, p, row.names = FALSE); add(p)
    .save_plot(tryCatch(ggplot2::ggplot(multi_integration$embeddings, ggplot2::aes(x = dim1, y = dim2, color = dataset)) +
                          ggplot2::geom_point(size = 0.7, alpha = 0.7) + ts_theme("minimal") + ggplot2::labs(title = "UMAP conjoint -- par echantillon"),
                        error = ts_swallow("spatial_export.multi_umap_dataset")), "multi_umap_by_dataset")
    .save_plot(tryCatch(ggplot2::ggplot(multi_integration$embeddings, ggplot2::aes(x = dim1, y = dim2, color = cluster)) +
                          ggplot2::geom_point(size = 0.7, alpha = 0.7) + ts_theme("minimal") + ggplot2::labs(title = "UMAP conjoint -- par cluster"),
                        error = ts_swallow("spatial_export.multi_umap_cluster")), "multi_umap_by_cluster")
    readme_lines <- c(readme_lines, sprintf("  - multi_embeddings.csv : %s, %d elements, echantillons : %s.",
                                            multi_integration$reduction_used %||% "?", nrow(multi_integration$embeddings),
                                            paste(multi_integration$datasets %||% character(0), collapse = ", ")))
    
    diffcomp <- tryCatch(compute_composition_differential(multi_integration$embeddings), error = ts_swallow("spatial_export.multi_diffcomp"))
    if (!is.null(diffcomp)) {
      p3 <- file.path(out_dir, "multi_composition_differentielle.csv"); utils::write.csv(diffcomp$residuals, p3, row.names = FALSE); add(p3)
      .save_plot(tryCatch(ggplot2::ggplot(diffcomp$residuals, ggplot2::aes(x = cluster, y = dataset, fill = std_resid)) + ggplot2::geom_tile() +
                            ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", std_resid)), size = 3) +
                            ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) + ts_theme("minimal") +
                            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) + ggplot2::labs(title = "Composition differentielle"),
                          error = ts_swallow("spatial_export.multi_composition")), "multi_composition_differentielle")
      readme_lines <- c(readme_lines, sprintf("  - multi_composition_differentielle.csv : Chi2 = %.1f, p = %.4g (%s).",
                                              diffcomp$chisq$statistic, diffcomp$chisq$p_value, diffcomp$chisq$method))
    }
  }
  
  readme_lines <- c(readme_lines, "", "Note : cet export reflete l'etat des onglets au moment du clic.")
  readme_path <- file.path(out_dir, "README.txt"); writeLines(readme_lines, readme_path); add(readme_path)
  written
}
#' Rebuild one saved custom view's (x, y, value) data.frame
#'
#' Companion to mod_spatial_viz.R's "Ajouter au rapport" button: that button
#' saves only a small CONFIG (color_by + the relevant sub-selection), never
#' an image -- this function re-derives the actual (x, y, value) points from
#' whatever results are CURRENTLY cached for the dataset, mirroring
#' mod_spatial_viz.R's own plot_df() logic (histology-free, matching every
#' other report/export plot -- see render_spatial_static_map()'s header).
#' Returns NULL (not an error) when the underlying data no longer exists
#' (e.g. the config references a gene, but the sketch doesn't have it, or
#' references deconvolution but it was never computed for this dataset) --
#' the caller shows a one-line "unavailable" note instead of failing the
#' whole report.
#'
#' @param sketch A Seurat object (this dataset's RAM sketch) or NULL.
#' @param coords data.frame(id, x, y, ...) or NULL.
#' @param cfg One entry of shared_rv$saved_viz_list -- list(color_by=,
#'   qc_metric=, gene=, deconv_celltype=, show_cluster_labels=).
#' @param results The dataset's results snapshot (same shape as elsewhere
#'   in this file) -- qc_metrics, cluster_labels, deconv_props, niche_labels.
#' @return data.frame(id, x, y, value) or NULL.
build_saved_viz_df <- function(sketch, coords, cfg, results = list()) {
  if (is.null(sketch) || is.null(coords) || is.null(cfg)) return(NULL)
  sk_ids <- tryCatch(colnames(sketch), error = function(e) character(0))
  if (length(sk_ids) == 0) return(NULL)
  df <- coords[match(sk_ids, coords$id), c("id", "x", "y")]

  value <- tryCatch(switch(cfg$color_by %||% "qc",
    "cluster" = {
      if (is.null(results$cluster_labels)) return(NULL)
      as.character(results$cluster_labels[df$id])
    },
    "niche" = {
      if (is.null(results$niche_labels)) return(NULL)
      as.character(results$niche_labels[df$id])
    },
    "deconv" = {
      if (is.null(results$deconv_props) || is.null(cfg$deconv_celltype) ||
          !cfg$deconv_celltype %in% colnames(results$deconv_props)) return(NULL)
      m <- match(df$id, results$deconv_props$id)
      results$deconv_props[[cfg$deconv_celltype]][m]
    },
    "qc" = {
      if (is.null(results$qc_metrics)) return(NULL)
      metric <- cfg$qc_metric %||% "nCount"
      if (!metric %in% colnames(results$qc_metrics)) return(NULL)
      m <- match(df$id, results$qc_metrics$id)
      results$qc_metrics[[metric]][m]
    },
    "gene" = {
      g <- cfg$gene
      if (is.null(g) || !nzchar(g) || !g %in% rownames(sketch)) return(NULL)
      sk <- sketch
      if (!"data" %in% SeuratObject::Layers(sk)) sk <- Seurat::NormalizeData(sk, verbose = FALSE)
      as.numeric(SeuratObject::LayerData(sk, layer = "data")[g, df$id])
    },
    NULL
  ), error = ts_swallow("spatial_export.vue_valeur"))

  if (is.null(value)) return(NULL)
  df$value <- value
  df <- df[stats::complete.cases(df[, c("x", "y")]), ]
  if (nrow(df) == 0) return(NULL)
  df
}

#' Mirrors modules/bulk/mod_bulk_report.R's `.bulk_r_script_text()` pattern:
#' plain R code assembled via paste0()/sprintf(), meant to run OUTSIDE Shiny
#' via `Rscript` or `source()`. Only steps ALREADY run in the app (i.e. with
#' a non-NULL `*_params` entry) are included -- everything else is written
#' as a clearly-commented, skipped section rather than guessed at.
#'
#' @param spatial_obj Active spatial_obj list (bpcells_dir, project, technology, n_total).
#' @param params list(qc=, cluster=, deconv=, niche=) -- each either NULL
#'   (step omitted from the script) or the matching *_params list captured
#'   at click time (see shared_rv$qc_params / cluster_params / deconv_params
#'   / niche_params, mirrored by each tab's own observeEvent).
#' @return Character scalar, the full R script text.
generate_spatial_pipeline_script <- function(spatial_obj, params) {
  date    <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  qc      <- params$qc
  cluster <- params$cluster
  deconv  <- params$deconv
  niche   <- params$niche

  qc_block <- if (!is.null(qc)) sprintf('
# -- 1. QC ---------------------------------------------------------------------
qc_metrics <- compute_qc_metrics_fast(bpcells_dir)
pass <- with(qc_metrics, nCount >= %s & nFeature >= %s & (is.na(pct_mt) | pct_mt <= %s))
pass_idx <- which(pass)
cat(sprintf("QC : %%d/%%d elements conserves.\\n", length(pass_idx), nrow(qc_metrics)))
', qc$min_count %||% 100, qc$min_features %||% 200, qc$max_pct_mt %||% 20) else '
# -- 1. QC ---------------------------------------------------------------------
# Aucun seuil QC applique dans l\'app au moment de l\'export -- tous les
# elements sont conserves ici (pass_idx = NULL).
qc_metrics <- compute_qc_metrics_fast(bpcells_dir)
pass_idx <- NULL
'

  cluster_block <- if (!is.null(cluster)) sprintf('
# -- 2. Clustering spatial (BANKSY-lite) ----------------------------------------
# Reimplementation directe (pas de dependance Banksy/SeuratWrappers) -- voir
# modules/spatial/mod_spatial_cluster.R du projet pour la version commentee
# en detail.
run_banksy_lite <- function(bpcells_dir, pass_idx, coords, lambda, k_geom, npcs, resolution) {
  mat <- BPCells::open_matrix_dir(bpcells_dir)
  if (!is.null(pass_idx)) mat <- mat[, pass_idx, drop = FALSE]
  obj <- Seurat::CreateSeuratObject(counts = mat)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, verbose = FALSE)
  var_feat <- Seurat::VariableFeatures(obj)
  coords_df <- coords[match(colnames(obj), coords$id), c("x", "y")]; rownames(coords_df) <- colnames(obj)
  keep <- stats::complete.cases(coords_df); obj <- obj[, keep]
  coords_mat <- as.matrix(coords_df[keep, , drop = FALSE])
  nn <- RANN::nn2(coords_mat, k = min(k_geom + 1, nrow(coords_mat)))
  neighbor_idx <- nn$nn.idx[, -1, drop = FALSE]
  own_mat <- t(as.matrix(SeuratObject::LayerData(obj, layer = "data")[var_feat, , drop = FALSE]))
  n <- nrow(own_mat); kk <- ncol(neighbor_idx)
  W <- Matrix::sparseMatrix(i = rep(seq_len(n), each = kk), j = as.vector(t(neighbor_idx)), x = 1 / kk, dims = c(n, n))
  nbr_mat <- as.matrix(W %%*%% own_mat); dimnames(nbr_mat) <- dimnames(own_mat)
  own_s <- scale(own_mat); own_s[!is.finite(own_s)] <- 0
  nbr_s <- scale(nbr_mat); nbr_s[!is.finite(nbr_s)] <- 0
  augmented <- cbind(sqrt(1 - lambda) * own_s, sqrt(lambda) * nbr_s)
  n_pc <- max(2, min(npcs, ncol(augmented) - 1, nrow(augmented) - 1))
  pca <- if (requireNamespace("irlba", quietly = TRUE)) {
    irlba::prcomp_irlba(augmented, n = n_pc, center = FALSE, scale. = FALSE)
  } else stats::prcomp(augmented, rank. = n_pc, center = FALSE, scale. = FALSE)
  emb <- pca$x; rownames(emb) <- colnames(obj); colnames(emb) <- paste0("BANKSYPCA_", seq_len(ncol(emb)))
  obj[["BANKSY_PCA"]] <- Seurat::CreateDimReducObject(embeddings = emb, key = "BANKSYPCA_", assay = Seurat::DefaultAssay(obj))
  obj <- Seurat::FindNeighbors(obj, reduction = "BANKSY_PCA", dims = seq_len(n_pc), verbose = FALSE)
  obj <- tryCatch(Seurat::FindClusters(obj, resolution = resolution, algorithm = 4, verbose = FALSE),
                  error = function(e) Seurat::FindClusters(obj, resolution = resolution, algorithm = 1, verbose = FALSE))
  setNames(as.character(obj$seurat_clusters), colnames(obj))
}
cluster_labels <- run_banksy_lite(bpcells_dir, pass_idx, coords, lambda = %s, k_geom = %s, npcs = %s, resolution = %s)
cat(sprintf("Clustering : %%d clusters.\\n", length(unique(cluster_labels))))
', cluster$lambda %||% 0.8, cluster$k_geom %||% 18, cluster$npcs %||% 30, cluster$resolution %||% 0.8) else '
# -- 2. Clustering spatial -------------------------------------------------------
# Non calcule dans l\'app au moment de l\'export -- section omise.
cluster_labels <- NULL
'

  deconv_block <- if (!is.null(deconv) && identical(deconv$mode, "rctd") && !is.null(deconv$ref_path)) sprintf('
# -- 3. Deconvolution (RCTD) ------------------------------------------------------
# Necessite l\'artefact de reference prepare par l\'app (tools/pkg_skeleton/R/spatial_reference.R
# ::prepare_reference_artifact()) -- le chemin ci-dessous n\'est valide que sur
# la machine/session d\'origine (%s) ; re-preparez la reference si besoin.
ref_manifest_path <- "%s"
if (file.exists(ref_manifest_path)) {
  manifest <- readRDS(ref_manifest_path)
  ref_counts <- if (identical(manifest$backend, "bpcells")) {
    methods::as(BPCells::open_matrix_dir(manifest$counts_path), "dgCMatrix")
  } else readRDS(manifest$counts_path)
  mat <- BPCells::open_matrix_dir(bpcells_dir)
  if (!is.null(pass_idx)) mat <- mat[, pass_idx, drop = FALSE]
  coords_df <- coords[match(colnames(mat), coords$id), c("x", "y")]; rownames(coords_df) <- colnames(mat)
  keep <- stats::complete.cases(coords_df); mat <- mat[, keep, drop = FALSE]; coords_df <- coords_df[keep, , drop = FALSE]
  reference <- spacexr::Reference(counts = ref_counts, cell_types = manifest$cell_types)
  puck <- spacexr::SpatialRNA(coords = coords_df, counts = methods::as(mat, "dgCMatrix"))
  rctd <- spacexr::create.RCTD(puck, reference, max_cores = 1)
  rctd <- spacexr::run.RCTD(rctd, doublet_mode = "full")
  w <- as.matrix(rctd@results$weights); w <- sweep(w, 1, rowSums(w), "/")
  deconv_props <- data.frame(id = rownames(w), w, row.names = NULL, check.names = FALSE)
  write.csv(deconv_props, "deconv_proportions.csv", row.names = FALSE)
  cat("Deconvolution (RCTD) terminee -- deconv_proportions.csv ecrit.\\n")
} else {
  message("Reference introuvable a : ", ref_manifest_path, " -- etape deconvolution ignoree.")
  deconv_props <- NULL
}
', deconv$ref_source_label %||% "reference locale", deconv$ref_path) else '
# -- 3. Deconvolution --------------------------------------------------------------
# Non calculee (ou methode != RCTD -- voir modules/spatial/mod_spatial_deconv.R
# pour Label Transfer / STdeconvolve) dans l\'app au moment de l\'export.
deconv_props <- NULL
'

  niche_block <- if (!is.null(niche) && !is.null(cluster)) sprintf('
# -- 4. Niches spatiales -------------------------------------------------------------
niche_res <- compute_spatial_niches(coords = coords, group_labels = cluster_labels,
                                     k_neighbors = %s, n_niches = %s)
write.csv(niche_res$assignments, "niche_labels.csv", row.names = FALSE)
write.csv(niche_res$niche_composition, "niche_composition.csv", row.names = FALSE)
cat(sprintf("Niches : %%d niches.\\n", length(unique(niche_res$assignments$niche))))
', niche$k_neighbors %||% 30, niche$n_niches %||% 5) else '
# -- 4. Niches spatiales ---------------------------------------------------------------
# Non calculees dans l\'app au moment de l\'export (necessite un clustering) --
# section omise.
niche_res <- NULL
'

  paste0(
'# =============================================================================
# Script R Reproductible -- Biomentat (module Spatial)
# Genere le : ', date, '
# Echantillon : ', spatial_obj$project %||% "?", ' (', spatial_obj$technology %||% "?", ')
# =============================================================================
#
# PREREQUIS :
#   - Memes packages R que l\'application (Seurat v5, BPCells, RANN, irlba,
#     Matrix, et spacexr si la section Deconvolution est presente).
#   - Le dossier BPCells sur DISQUE, au meme chemin que dans l\'app (adaptez
#     `bpcells_dir` ci-dessous sinon) -- ce script ne le reconstruit pas.
#   - Le fichier "context.rds" fourni A COTE de ce script dans l\'archive
#     (coordonnees spatiales completes).
#
# Sourcez tools/pkg_skeleton/R/spatial_io.R et tools/pkg_skeleton/R/spatial_niche.R du projet AVANT ce
# script pour disposer de compute_qc_metrics_fast() / compute_spatial_niches().
# Sourcez aussi tools/pkg_skeleton/R/spatial_stats.R si vous voulez reproduire manuellement
# l\'enrichissement de voisinage / les hotspots / Ripley\'s K (non inclus dans
# ce script auto-genere -- voir enrichment_zscore.csv / hotspots_gi.csv /
# ripley_k_curve.csv dans le paquet .zip pour les resultats DEJA calcules).

suppressPackageStartupMessages({
  library(Seurat); library(BPCells); library(Matrix); library(RANN)
})

# -- 0. Contexte -------------------------------------------------------------------
bpcells_dir <- "', spatial_obj$bpcells_dir %||% "<CHEMIN_BPCELLS_A_COMPLETER>", '"   # ADAPTEZ SI DEPLACE
context <- readRDS("context.rds")
coords  <- context$coords
', qc_block, '
', cluster_block, '
', deconv_block, '
', niche_block, '
# -- 5. Sauvegarde -------------------------------------------------------------------
saveRDS(list(qc_metrics = qc_metrics, pass_idx = pass_idx, cluster_labels = cluster_labels,
             deconv_props = deconv_props, niche = niche_res),
        file = "resultats_pipeline_spatial.rds")
cat("Termine -- resultats dans \'resultats_pipeline_spatial.rds\'.\\n")
'
  )
}

# =============================================================================
# ==== H-22 : SpatialData OME-NGFF Zarr + DuckDB Roundtrip ====
# =============================================================================
# Pure R functions (zero Shiny dependency, zero Python dependency) producing
# and reading a Zarr v2 directory conforming to the scverse/spatialdata +
# OME-NGFF v0.4 layout using Rarr, anndataR, arrow, duckdb, DBI, and jsonlite.
# =============================================================================

.ts_sdata_stop <- function(msg, class = "biomentat_spatialdata_error") {
  stop(errorCondition(msg, class = c(class, "error")))
}

.ts_sdata_quote_ident <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    .ts_sdata_stop("Identifiant SQL SpatialData invalide.")
  }
  paste0('"', gsub('"', '""', x, fixed = TRUE), '"')
}

.ts_sdata_quote_str <- function(x) {
  if (is.na(x)) return("NULL")
  paste0("'", gsub("'", "''", as.character(x), fixed = TRUE), "'")
}

.ts_sdata_norm_path <- function(path) {
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

.ts_sdata_write_json <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(obj, path, auto_unbox = TRUE, pretty = TRUE)
  invisible(path)
}

.ts_sdata_read_json <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(e) NULL)
}

.ts_sdata_write_zgroup <- function(dir_path) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  .ts_sdata_write_json(list(zarr_format = 2L), file.path(dir_path, ".zgroup"))
}

.ts_sdata_sanitize_obs <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (col in colnames(df)) {
    v <- df[[col]]
    if (is.list(v) || (!is.atomic(v) && !is.factor(v))) {
      df[[col]] <- vapply(v, function(el) paste(as.character(el), collapse = ";"), character(1L))
    } else if (is.factor(v)) {
      df[[col]] <- as.character(v)
    }
  }
  df
}

.ts_sdata_prepare_seurat <- function(obj, assay = NULL) {
  if (!inherits(obj, "Seurat")) return(NULL)
  work <- obj
  if (is.null(assay) || !nzchar(assay)) {
    assay <- SeuratObject::DefaultAssay(work)
  }
  if (!(assay %in% SeuratObject::Assays(work))) {
    .ts_sdata_stop(sprintf("Assay '%s' absent de l'objet Seurat.", assay))
  }
  SeuratObject::DefaultAssay(work) <- assay
  assay_obj <- work[[assay]]
  layer_names <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))
  for (lyr in layer_names) {
    mat <- tryCatch(SeuratObject::LayerData(assay_obj, layer = lyr), error = function(e) NULL)
    if (!is.null(mat) && inherits(mat, "IterableMatrix")) {
      SeuratObject::LayerData(assay_obj, layer = lyr) <- methods::as(mat, "dgCMatrix")
    }
  }
  work[[assay]] <- assay_obj
  work
}

.ts_sdata_extract_coords <- function(spatial_obj) {
  coords <- NULL
  if (is.list(spatial_obj) && !is.null(spatial_obj$coords) && is.data.frame(spatial_obj$coords)) {
    coords <- spatial_obj$coords
  } else if (inherits(spatial_obj, "Seurat")) {
    coords <- tryCatch(SeuratObject::GetTissueCoordinates(spatial_obj), error = function(e) NULL)
    if (is.null(coords) && all(c("coord_x", "coord_y") %in% colnames(spatial_obj@meta.data))) {
      coords <- data.frame(
        id = rownames(spatial_obj@meta.data),
        x = as.numeric(spatial_obj@meta.data$coord_x),
        y = as.numeric(spatial_obj@meta.data$coord_y),
        stringsAsFactors = FALSE
      )
    }
  }
  if (is.null(coords) || !is.data.frame(coords) || nrow(coords) == 0L) {
    .ts_sdata_stop("Coordonnees spatiales introuvables dans spatial_obj.")
  }
  cn <- colnames(coords)
  x_col <- if ("x" %in% cn) "x" else if ("imagecol" %in% cn) "imagecol" else if ("imagerow" %in% cn) "imagerow" else cn[1L]
  y_col <- if ("y" %in% cn) "y" else if ("imagerow" %in% cn && x_col != "imagerow") "imagerow" else if ("imagecol" %in% cn && x_col != "imagecol") "imagecol" else if (length(cn) >= 2L) cn[2L] else cn[1L]
  ids <- if ("instance_id" %in% cn) {
    as.character(coords$instance_id)
  } else if ("id" %in% cn) {
    as.character(coords$id)
  } else if ("cell" %in% cn) {
    as.character(coords$cell)
  } else if (!is.null(rownames(coords)) && all(nzchar(rownames(coords)))) {
    as.character(rownames(coords))
  } else {
    paste0("cell_", seq_len(nrow(coords)))
  }
  data.frame(
    instance_id = ids,
    x = as.numeric(coords[[x_col]]),
    y = as.numeric(coords[[y_col]]),
    stringsAsFactors = FALSE
  )
}

.ts_sdata_extract_image_cyx <- function(spatial_obj) {
  arr <- NULL
  if (is.list(spatial_obj)) {
    if (!is.null(spatial_obj$histology) && is.list(spatial_obj$histology) &&
        !is.null(spatial_obj$histology$rgba) && is.array(spatial_obj$histology$rgba)) {
      arr <- spatial_obj$histology$rgba
    } else if (!is.null(spatial_obj$image_array) && is.array(spatial_obj$image_array)) {
      arr <- spatial_obj$image_array
    }
  }
  if (is.null(arr) || length(dim(arr)) != 3L) return(NULL)
  d <- dim(arr)
  if (any(d < 1L)) return(NULL)
  cyx <- aperm(arr, c(3L, 1L, 2L))
  storage.mode(cyx) <- "double"
  cyx
}

.ts_sdata_build_obs_df <- function(coords_df, seurat_obj = NULL, results = NULL) {
  obs_df <- data.frame(
    instance_id = coords_df$instance_id,
    region = rep("cells", nrow(coords_df)),
    x = coords_df$x,
    y = coords_df$y,
    stringsAsFactors = FALSE
  )

  if (!is.null(seurat_obj) && inherits(seurat_obj, "Seurat")) {
    meta <- .ts_sdata_sanitize_obs(seurat_obj@meta.data)
    meta$instance_id <- rownames(seurat_obj@meta.data)
    idx <- match(obs_df$instance_id, meta$instance_id)
    new_cols <- setdiff(colnames(meta), colnames(obs_df))
    for (col in new_cols) {
      obs_df[[col]] <- meta[[col]][idx]
    }
  }

  if (is.list(results)) {
    if (!is.null(results$cluster_labels) && length(results$cluster_labels) > 0L) {
      cl_vec <- as.character(results$cluster_labels)
      names(cl_vec) <- names(results$cluster_labels)
      if (!is.null(names(cl_vec)) && any(nzchar(names(cl_vec)))) {
        obs_df$cluster <- unname(cl_vec[obs_df$instance_id])
      } else if (length(cl_vec) == nrow(obs_df)) {
        obs_df$cluster <- cl_vec
      }
    }
    if (!is.null(results$niche_labels) && length(results$niche_labels) > 0L) {
      ni_vec <- as.character(results$niche_labels)
      names(ni_vec) <- names(results$niche_labels)
      if (!is.null(names(ni_vec)) && any(nzchar(names(ni_vec)))) {
        obs_df$niche <- unname(ni_vec[obs_df$instance_id])
      } else if (length(ni_vec) == nrow(obs_df)) {
        obs_df$niche <- ni_vec
      }
    }
    if (!is.null(results$qc_metrics) && is.data.frame(results$qc_metrics)) {
      qc <- .ts_sdata_sanitize_obs(results$qc_metrics)
      qc_ids <- if ("id" %in% colnames(qc)) as.character(qc$id) else rownames(qc)
      idx <- match(obs_df$instance_id, qc_ids)
      qc_cols <- setdiff(colnames(qc), c("id", "instance_id", colnames(obs_df)))
      for (col in qc_cols) {
        obs_df[[col]] <- qc[[col]][idx]
      }
    }
    if (!is.null(results$hotspot_result) && is.data.frame(results$hotspot_result)) {
      hs <- .ts_sdata_sanitize_obs(results$hotspot_result)
      hs_ids <- if ("id" %in% colnames(hs)) as.character(hs$id) else rownames(hs)
      idx <- match(obs_df$instance_id, hs_ids)
      if ("gi_star" %in% colnames(hs)) obs_df$gi_star <- as.numeric(hs$gi_star[idx])
      if ("hotspot" %in% colnames(hs)) obs_df$hotspot <- as.character(hs$hotspot[idx])
    }
  }

  .ts_sdata_sanitize_obs(obs_df)
}

#' Export a Biomentat spatial_obj (or Seurat object) to a SpatialData OME-NGFF v0.4 Zarr v2 store
#'
#' @param spatial_obj Biomentat spatial_obj list or Seurat object.
#' @param out_dir Output `.zarr` directory path.
#' @param results Optional list of computed results (cluster_labels, niche_labels,
#'   qc_metrics, hotspot_result).
#' @param include_image Logical; write OME-NGFF v0.4 multi-scale image pyramid if present.
#' @param assay Optional Seurat assay name (defaults to `DefaultAssay`).
#' @return Named list describing the exported SpatialData Zarr store.
ts_export_spatialdata_zarr <- function(spatial_obj,
                                       out_dir = tempfile("biomentat_sdata_", fileext = ".zarr"),
                                       results = NULL,
                                       include_image = TRUE,
                                       assay = NULL) {
  if (is.null(spatial_obj)) {
    .ts_sdata_stop("spatial_obj ne peut pas etre NULL.")
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    .ts_sdata_stop("Le paquet 'jsonlite' est requis pour ts_export_spatialdata_zarr().")
  }
  if (!requireNamespace("arrow", quietly = TRUE)) {
    .ts_sdata_stop("Le paquet 'arrow' est requis pour ts_export_spatialdata_zarr().")
  }

  coords_df <- .ts_sdata_extract_coords(spatial_obj)
  seurat_raw <- if (inherits(spatial_obj, "Seurat")) {
    spatial_obj
  } else if (is.list(spatial_obj) && inherits(spatial_obj$sketch, "Seurat")) {
    spatial_obj$sketch
  } else {
    NULL
  }
  seurat_obj <- if (!is.null(seurat_raw)) .ts_sdata_prepare_seurat(seurat_raw, assay = assay) else NULL
  assay_used <- if (!is.null(seurat_obj)) SeuratObject::DefaultAssay(seurat_obj) else NA_character_
  project_name <- if (is.list(spatial_obj) && !is.null(spatial_obj$project)) as.character(spatial_obj$project) else "spatial"
  tech_name <- if (is.list(spatial_obj) && !is.null(spatial_obj$technology)) as.character(spatial_obj$technology) else "unknown"

  if (dir.exists(out_dir)) {
    unlink(out_dir, recursive = TRUE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- .ts_sdata_norm_path(out_dir)

  .ts_sdata_write_zgroup(out_dir)
  .ts_sdata_write_json(
    list(
      spatialdata_attrs = list(
        version = "0.1",
        spatialdata_software_version = "biomentat-h22/1.0"
      ),
      biomentat_contract = "biomentat-spatialdata-zarr/v1",
      project = project_name,
      technology = tech_name,
      coordinate_systems = list("global")
    ),
    file.path(out_dir, ".zattrs")
  )

  obs_df <- .ts_sdata_build_obs_df(coords_df, seurat_obj = seurat_obj, results = results)
  n_obs <- as.integer(nrow(obs_df))
  n_vars <- if (!is.null(seurat_obj)) as.integer(nrow(seurat_obj[[assay_used]])) else 0L
  elements <- character(0)

  # ---- tables/table/ ----
  tables_dir <- file.path(out_dir, "tables")
  table_dir <- file.path(tables_dir, "table")
  .ts_sdata_write_zgroup(tables_dir)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  has_anndata <- FALSE
  if (!is.null(seurat_obj) && requireNamespace("anndataR", quietly = TRUE)) {
    avail_layers <- tryCatch(SeuratObject::Layers(seurat_obj[[assay_used]]), error = function(e) character(0))
    x_layer <- if ("data" %in% avail_layers) {
      "data"
    } else if ("counts" %in% avail_layers) {
      "counts"
    } else if (length(avail_layers) > 0L) {
      avail_layers[1L]
    } else {
      NULL
    }
    ad <- anndataR::as_AnnData(seurat_obj, x_mapping = x_layer, assay_name = assay_used)
    anndataR::write_zarr(ad, table_dir, mode = "w")
    has_anndata <- TRUE
  } else {
    .ts_sdata_write_zgroup(table_dir)
  }

  table_zarr_json_path <- file.path(table_dir, "zarr.json")
  table_zattrs_path <- file.path(table_dir, ".zattrs")
  sdata_table_attrs <- list(
    `encoding-type` = "anndata",
    `encoding-version` = "0.1.0",
    `spatialdata-encoding-type` = "ngff:table",
    region = "cells",
    region_key = "region",
    instance_key = "instance_id",
    spatialdata_attrs = list(
      region = "cells",
      region_key = "region",
      instance_key = "instance_id"
    )
  )
  if (file.exists(table_zarr_json_path)) {
    # anndataR >= 1.4 writes Zarr v3 (zarr.json): never mix .zattrs (v2) with zarr.json (v3)
    zj <- .ts_sdata_read_json(table_zarr_json_path)
    if (!is.list(zj)) zj <- list()
    if (!is.list(zj$attributes)) zj$attributes <- list()
    for (nm in names(sdata_table_attrs)) {
      zj$attributes[[nm]] <- sdata_table_attrs[[nm]]
    }
    .ts_sdata_write_json(zj, table_zarr_json_path)
  } else {
    existing_attrs <- .ts_sdata_read_json(table_zattrs_path)
    if (!is.list(existing_attrs)) existing_attrs <- list()
    for (nm in names(sdata_table_attrs)) {
      existing_attrs[[nm]] <- sdata_table_attrs[[nm]]
    }
    .ts_sdata_write_json(existing_attrs, table_zattrs_path)
  }

  obs_parquet <- file.path(table_dir, "obs.parquet")
  arrow::write_parquet(obs_df, obs_parquet)
  elements <- c(elements, "tables/table")

  # ---- points/cells/ ----
  points_root <- file.path(out_dir, "points")
  points_dir <- file.path(points_root, "cells")
  .ts_sdata_write_zgroup(points_root)
  .ts_sdata_write_zgroup(points_dir)
  pts_cols <- intersect(c("instance_id", "x", "y", "cluster", "niche"), colnames(obs_df))
  pts_df <- obs_df[, pts_cols, drop = FALSE]
  points_parquet <- file.path(points_dir, "points.parquet")
  arrow::write_parquet(pts_df, points_parquet)
  .ts_sdata_write_json(
    list(
      spatialdata_attrs = list(
        `encoding-type` = "ngff:points",
        version = "0.1",
        instance_key = "instance_id"
      ),
      coordinateTransformations = list(
        list(type = "identity", input = "xy", output = "global")
      )
    ),
    file.path(points_dir, ".zattrs")
  )
  elements <- c(elements, "points/cells")

  # ---- shapes/cells/ ----
  shapes_root <- file.path(out_dir, "shapes")
  shapes_dir <- file.path(shapes_root, "cells")
  .ts_sdata_write_zgroup(shapes_root)
  .ts_sdata_write_zgroup(shapes_dir)
  shapes_df <- data.frame(
    instance_id = obs_df$instance_id,
    x = obs_df$x,
    y = obs_df$y,
    radius = rep(1.0, n_obs),
    geometry_wkt = sprintf("POINT (%.6f %.6f)", obs_df$x, obs_df$y),
    stringsAsFactors = FALSE
  )
  shapes_parquet <- file.path(shapes_dir, "shapes.parquet")
  arrow::write_parquet(shapes_df, shapes_parquet)
  .ts_sdata_write_json(
    list(
      spatialdata_attrs = list(
        `encoding-type` = "ngff:shapes",
        version = "0.2"
      ),
      coordinateTransformations = list(
        list(type = "identity", input = "xy", output = "global")
      )
    ),
    file.path(shapes_dir, ".zattrs")
  )
  elements <- c(elements, "shapes/cells")

  # ---- images/histology/ (OME-NGFF v0.4 multi-scale pyramid) ----
  has_image_pyramid <- FALSE
  image_levels <- integer(0)
  img_cyx <- if (isTRUE(include_image)) .ts_sdata_extract_image_cyx(spatial_obj) else NULL
  if (!is.null(img_cyx) && requireNamespace("Rarr", quietly = TRUE)) {
    images_root <- file.path(out_dir, "images")
    img_dir <- file.path(images_root, "histology")
    .ts_sdata_write_zgroup(images_root)
    .ts_sdata_write_zgroup(img_dir)

    d_cyx <- dim(img_cyx)
    c_dim <- d_cyx[1L]
    y_dim <- d_cyx[2L]
    x_dim <- d_cyx[3L]
    chunk0 <- c(min(c_dim, 4L), min(y_dim, 128L), min(x_dim, 128L))
    Rarr::write_zarr_array(
      x = img_cyx,
      zarr_array_path = file.path(img_dir, "0"),
      chunk_dim = chunk0,
      zarr_version = 2L
    )
    image_levels <- c(image_levels, 0L)
    datasets_meta <- list(
      list(
        path = "0",
        coordinateTransformations = list(
          list(type = "scale", scale = list(1.0, 1.0, 1.0))
        )
      )
    )

    if (y_dim >= 16L && x_dim >= 16L) {
      y_idx <- seq(1L, y_dim, by = 2L)
      x_idx <- seq(1L, x_dim, by = 2L)
      img_l1 <- img_cyx[, y_idx, x_idx, drop = FALSE]
      d1 <- dim(img_l1)
      chunk1 <- c(min(d1[1L], 4L), min(d1[2L], 128L), min(d1[3L], 128L))
      Rarr::write_zarr_array(
        x = img_l1,
        zarr_array_path = file.path(img_dir, "1"),
        chunk_dim = chunk1,
        zarr_version = 2L
      )
      image_levels <- c(image_levels, 1L)
      datasets_meta[[2L]] <- list(
        path = "1",
        coordinateTransformations = list(
          list(type = "scale", scale = list(1.0, y_dim / d1[2L], x_dim / d1[3L]))
        )
      )
    }

    .ts_sdata_write_json(
      list(
        multiscales = list(
          list(
            version = "0.4",
            name = "histology",
            axes = list(
              list(name = "c", type = "channel"),
              list(name = "y", type = "space"),
              list(name = "x", type = "space")
            ),
            datasets = datasets_meta,
            coordinateTransformations = list(
              list(type = "identity")
            )
          )
        )
      ),
      file.path(img_dir, ".zattrs")
    )
    has_image_pyramid <- TRUE
    elements <- c(elements, "images/histology")
  }

  manifest <- list(
    contract = "biomentat-spatialdata-zarr/v1",
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    project = project_name,
    technology = tech_name,
    assay = if (is.na(assay_used)) NULL else assay_used,
    n_obs = n_obs,
    n_vars = n_vars,
    elements = as.list(elements),
    has_anndata = isTRUE(has_anndata),
    has_image_pyramid = isTRUE(has_image_pyramid),
    image_levels = as.list(image_levels),
    obs_parquet = "tables/table/obs.parquet",
    points_parquet = "points/cells/points.parquet",
    shapes_parquet = "shapes/cells/shapes.parquet"
  )
  manifest_path <- file.path(out_dir, "spatialdata_manifest.json")
  .ts_sdata_write_json(manifest, manifest_path)

  list(
    ok = TRUE,
    zarr_dir = out_dir,
    n_obs = n_obs,
    n_vars = n_vars,
    elements = elements,
    has_anndata = isTRUE(has_anndata),
    has_image_pyramid = isTRUE(has_image_pyramid),
    image_levels = image_levels,
    obs_parquet = obs_parquet,
    points_parquet = points_parquet,
    shapes_parquet = shapes_parquet,
    manifest_path = manifest_path
  )
}

#' Inspect a SpatialData OME-NGFF Zarr store without loading X or image pixel arrays
#'
#' @param zarr_dir Path to the `.zarr` directory.
#' @return Named list of store metadata and element summaries.
ts_inspect_spatialdata_zarr <- function(zarr_dir) {
  if (!is.character(zarr_dir) || length(zarr_dir) != 1L || !nzchar(zarr_dir) || !dir.exists(zarr_dir)) {
    return(list(ok = FALSE, error = paste0("Dossier SpatialData Zarr introuvable : ", as.character(zarr_dir)[1L])))
  }
  zarr_dir <- .ts_sdata_norm_path(zarr_dir)
  root_attrs <- .ts_sdata_read_json(file.path(zarr_dir, ".zattrs"))
  manifest <- .ts_sdata_read_json(file.path(zarr_dir, "spatialdata_manifest.json"))

  elements <- character(0)
  if (dir.exists(file.path(zarr_dir, "tables", "table"))) elements <- c(elements, "tables/table")
  if (dir.exists(file.path(zarr_dir, "points", "cells"))) elements <- c(elements, "points/cells")
  if (dir.exists(file.path(zarr_dir, "shapes", "cells"))) elements <- c(elements, "shapes/cells")
  if (dir.exists(file.path(zarr_dir, "images", "histology"))) elements <- c(elements, "images/histology")

  img_attrs <- .ts_sdata_read_json(file.path(zarr_dir, "images", "histology", ".zattrs"))
  image_levels <- integer(0)
  if (is.list(img_attrs) && !is.null(img_attrs$multiscales) && length(img_attrs$multiscales) > 0L) {
    ds <- img_attrs$multiscales[[1L]]$datasets
    if (is.list(ds)) {
      image_levels <- suppressWarnings(as.integer(vapply(ds, function(el) as.character(el$path %||% ""), character(1L))))
      image_levels <- image_levels[!is.na(image_levels)]
    }
  }
  has_image_pyramid <- length(image_levels) > 0L

  has_anndata <- dir.exists(file.path(zarr_dir, "tables", "table", "X")) ||
    dir.exists(file.path(zarr_dir, "tables", "table", "layers"))

  obs_pq <- file.path(zarr_dir, "tables", "table", "obs.parquet")
  n_obs <- if (!is.null(manifest$n_obs)) as.integer(manifest$n_obs) else NA_integer_
  n_vars <- if (!is.null(manifest$n_vars)) as.integer(manifest$n_vars) else NA_integer_
  obs_columns <- character(0)
  backend <- "manifest"

  if (file.exists(obs_pq) && requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)) {
    pq_norm <- .ts_sdata_norm_path(obs_pq)
    con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
    on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
    desc <- DBI::dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM read_parquet(%s)", .ts_sdata_quote_str(pq_norm)))
    obs_columns <- as.character(desc$column_name)
    cnt <- DBI::dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM read_parquet(%s)", .ts_sdata_quote_str(pq_norm)))
    n_obs <- as.integer(cnt$n[1L])
    backend <- "duckdb"
  } else if (file.exists(obs_pq) && requireNamespace("arrow", quietly = TRUE)) {
    df <- as.data.frame(arrow::read_parquet(obs_pq))
    obs_columns <- colnames(df)
    n_obs <- as.integer(nrow(df))
    backend <- "arrow"
  }

  sdata_attrs <- if (is.list(root_attrs)) root_attrs$spatialdata_attrs else NULL
  coord_sys <- if (is.list(root_attrs) && !is.null(root_attrs$coordinate_systems)) {
    as.character(unlist(root_attrs$coordinate_systems))
  } else {
    character(0)
  }

  list(
    ok = TRUE,
    zarr_dir = zarr_dir,
    version = if (is.list(sdata_attrs)) as.character(sdata_attrs$version %||% "0.1") else "0.1",
    project = if (is.list(root_attrs)) as.character(root_attrs$project %||% NA_character_) else NA_character_,
    technology = if (is.list(root_attrs)) as.character(root_attrs$technology %||% NA_character_) else NA_character_,
    coordinate_systems = coord_sys,
    elements = elements,
    n_obs = n_obs,
    n_vars = n_vars,
    obs_columns = obs_columns,
    image_levels = image_levels,
    has_anndata = isTRUE(has_anndata),
    has_image_pyramid = isTRUE(has_image_pyramid),
    backend = backend
  )
}

#' Query SpatialData Parquet elements on disk via DuckDB with spatial bbox pushdown
#'
#' @param zarr_dir Path to the SpatialData `.zarr` directory.
#' @param element One of `"obs"`, `"points"`, `"shapes"`.
#' @param columns Optional character vector of columns to project (`NULL` = all).
#' @param bbox Optional length-4 numeric vector `c(xmin, xmax, ymin, ymax)`.
#' @param where_col Optional column name to filter with `IN (...)`.
#' @param where_values Optional vector of values for `where_col`.
#' @param group_by Optional categorical column to aggregate (`COUNT(*) AS n_cells`).
#' @param limit Optional positive integer row limit.
#' @return A `data.frame`.
ts_duckdb_query_spatialdata <- function(zarr_dir,
                                        element = c("obs", "points", "shapes"),
                                        columns = NULL,
                                        bbox = NULL,
                                        where_col = NULL,
                                        where_values = NULL,
                                        group_by = NULL,
                                        limit = NULL) {
  element <- match.arg(element)
  if (!is.character(zarr_dir) || length(zarr_dir) != 1L || !nzchar(zarr_dir) || !dir.exists(zarr_dir)) {
    .ts_sdata_stop(sprintf("Dossier SpatialData Zarr introuvable : %s", as.character(zarr_dir)[1L]))
  }
  if (!requireNamespace("duckdb", quietly = TRUE) || !requireNamespace("DBI", quietly = TRUE)) {
    .ts_sdata_stop("Les paquets 'duckdb' et 'DBI' sont requis pour ts_duckdb_query_spatialdata().")
  }

  rel_pq <- switch(
    element,
    obs = file.path("tables", "table", "obs.parquet"),
    points = file.path("points", "cells", "points.parquet"),
    shapes = file.path("shapes", "cells", "shapes.parquet")
  )
  pq_path <- file.path(zarr_dir, rel_pq)
  if (!file.exists(pq_path)) {
    .ts_sdata_stop(sprintf("Element Parquet introuvable dans le store SpatialData : %s", rel_pq))
  }
  pq_norm <- .ts_sdata_norm_path(pq_path)

  con <- DBI::dbConnect(duckdb::duckdb(dbdir = ":memory:", shared_home = FALSE))
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  desc <- DBI::dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM read_parquet(%s)", .ts_sdata_quote_str(pq_norm)))
  avail_cols <- as.character(desc$column_name)

  where_parts <- character(0)
  if (!is.null(bbox)) {
    if (!is.numeric(bbox) || length(bbox) != 4L || any(!is.finite(bbox))) {
      .ts_sdata_stop("Le parametre 'bbox' doit etre un vecteur numerique fini c(xmin, xmax, ymin, ymax).")
    }
    if (bbox[1L] > bbox[2L] || bbox[3L] > bbox[4L]) {
      .ts_sdata_stop("Bounding box invalide : xmin <= xmax et ymin <= ymax requis.")
    }
    if (!all(c("x", "y") %in% avail_cols)) {
      .ts_sdata_stop("Colonnes 'x' et 'y' absentes pour le filtrage spatial bbox.")
    }
    where_parts <- c(
      where_parts,
      sprintf("CAST(\"x\" AS DOUBLE) >= %.17g AND CAST(\"x\" AS DOUBLE) <= %.17g AND CAST(\"y\" AS DOUBLE) >= %.17g AND CAST(\"y\" AS DOUBLE) <= %.17g",
              as.double(bbox[1L]), as.double(bbox[2L]), as.double(bbox[3L]), as.double(bbox[4L]))
    )
  }

  if (!is.null(where_col) && nzchar(where_col)) {
    if (!(where_col %in% avail_cols)) {
      .ts_sdata_stop(sprintf("Colonne WHERE introuvable : '%s'.", where_col))
    }
    if (!is.null(where_values) && length(where_values) > 0L) {
      vals <- as.character(where_values)
      vals <- vals[!is.na(vals)]
      if (length(vals) > 0L) {
        in_list <- paste(vapply(vals, .ts_sdata_quote_str, character(1L)), collapse = ", ")
        where_parts <- c(where_parts, sprintf("CAST(%s AS VARCHAR) IN (%s)",
                                              .ts_sdata_quote_ident(where_col), in_list))
      }
    }
  }

  where_sql <- if (length(where_parts) > 0L) {
    paste0(" WHERE ", paste(where_parts, collapse = " AND "))
  } else {
    ""
  }

  if (!is.null(group_by) && nzchar(group_by)) {
    if (!(group_by %in% avail_cols)) {
      .ts_sdata_stop(sprintf("Colonne GROUP BY introuvable : '%s'.", group_by))
    }
    g_ident <- .ts_sdata_quote_ident(group_by)
    select_sql <- sprintf("SELECT %s, COUNT(*) AS n_cells FROM read_parquet(%s)%s GROUP BY %s ORDER BY n_cells DESC",
                          g_ident, .ts_sdata_quote_str(pq_norm), where_sql, g_ident)
  } else {
    sel_cols <- if (is.null(columns) || length(columns) == 0L) {
      avail_cols
    } else {
      bad <- setdiff(as.character(columns), avail_cols)
      if (length(bad) > 0L) {
        .ts_sdata_stop(sprintf("Colonne(s) introuvable(s) : %s", paste(bad, collapse = ", ")))
      }
      unique(as.character(columns))
    }
    proj <- paste(vapply(sel_cols, .ts_sdata_quote_ident, character(1L)), collapse = ", ")
    select_sql <- sprintf("SELECT %s FROM read_parquet(%s)%s",
                          proj, .ts_sdata_quote_str(pq_norm), where_sql)
  }

  if (!is.null(limit)) {
    lim <- suppressWarnings(as.integer(limit[1L]))
    if (is.na(lim) || lim < 1L) {
      .ts_sdata_stop("Le parametre 'limit' doit etre un entier positif.")
    }
    select_sql <- paste0(select_sql, sprintf(" LIMIT %d", lim))
  }

  res <- DBI::dbGetQuery(con, select_sql)
  as.data.frame(res, stringsAsFactors = FALSE)
}

#' Read a SpatialData OME-NGFF Zarr v2 store back into a Biomentat spatial_obj list
#'
#' @param zarr_dir Path to the SpatialData `.zarr` directory.
#' @param load_expression Logical; load AnnData Zarr table into a Seurat sketch.
#' @param load_image Logical; load OME-NGFF pyramid level into `histology$rgba`.
#' @param image_level Integer pyramid level to load (default `0L`).
#' @return A Biomentat-compatible `spatial_obj` list.
ts_read_spatialdata_zarr <- function(zarr_dir,
                                     load_expression = TRUE,
                                     load_image = TRUE,
                                     image_level = 0L) {
  if (!is.character(zarr_dir) || length(zarr_dir) != 1L || !nzchar(zarr_dir) || !dir.exists(zarr_dir)) {
    .ts_sdata_stop(sprintf("Dossier SpatialData Zarr introuvable : %s", as.character(zarr_dir)[1L]))
  }
  if (!requireNamespace("arrow", quietly = TRUE)) {
    .ts_sdata_stop("Le paquet 'arrow' est requis pour ts_read_spatialdata_zarr().")
  }
  zarr_dir <- .ts_sdata_norm_path(zarr_dir)
  root_attrs <- .ts_sdata_read_json(file.path(zarr_dir, ".zattrs"))
  manifest <- .ts_sdata_read_json(file.path(zarr_dir, "spatialdata_manifest.json"))

  obs_pq <- file.path(zarr_dir, "tables", "table", "obs.parquet")
  pts_pq <- file.path(zarr_dir, "points", "cells", "points.parquet")
  obs_df <- if (file.exists(obs_pq)) as.data.frame(arrow::read_parquet(obs_pq)) else NULL
  pts_df <- if (file.exists(pts_pq)) as.data.frame(arrow::read_parquet(pts_pq)) else obs_df
  if (is.null(pts_df) || nrow(pts_df) == 0L) {
    .ts_sdata_stop("Ni points/cells/points.parquet ni tables/table/obs.parquet trouve.")
  }

  coords <- data.frame(
    id = as.character(pts_df$instance_id),
    x = as.numeric(pts_df$x),
    y = as.numeric(pts_df$y),
    stringsAsFactors = FALSE
  )
  rownames(coords) <- coords$id

  sketch <- NULL
  table_dir <- file.path(zarr_dir, "tables", "table")
  if (isTRUE(load_expression) && dir.exists(file.path(table_dir, "X")) &&
      requireNamespace("anndataR", quietly = TRUE)) {
    ad <- anndataR::read_zarr(table_dir)
    sketch <- ad$as_Seurat()
    if (!is.null(obs_df) && "instance_id" %in% colnames(obs_df)) {
      idx <- match(colnames(sketch), as.character(obs_df$instance_id))
      meta_cols <- setdiff(colnames(obs_df), c("instance_id", colnames(sketch@meta.data)))
      for (col in meta_cols) {
        sketch@meta.data[[col]] <- obs_df[[col]][idx]
      }
    }
  }

  histology <- NULL
  lvl_dir <- file.path(zarr_dir, "images", "histology", as.character(as.integer(image_level[1L])))
  if (isTRUE(load_image) && dir.exists(lvl_dir) && requireNamespace("Rarr", quietly = TRUE)) {
    arr_cyx <- Rarr::read_zarr_array(lvl_dir)
    histology <- list(
      rgba = aperm(arr_cyx, c(2L, 3L, 1L)),
      level = as.integer(image_level[1L]),
      dims = dim(arr_cyx)
    )
  }

  list(
    project = if (is.list(root_attrs)) as.character(root_attrs$project %||% "spatial") else "spatial",
    technology = if (is.list(root_attrs)) as.character(root_attrs$technology %||% "unknown") else "unknown",
    coords = coords,
    obs = obs_df,
    sketch = sketch,
    histology = histology,
    n_total = as.integer(nrow(coords)),
    spatialdata_meta = list(
      contract = if (is.list(manifest)) manifest$contract else "biomentat-spatialdata-zarr/v1",
      zarr_dir = zarr_dir,
      version = if (is.list(root_attrs) && is.list(root_attrs$spatialdata_attrs)) root_attrs$spatialdata_attrs$version else "0.1"
    )
  )
}

#' Run a full SpatialData OME-NGFF Zarr + DuckDB roundtrip verification
#'
#' @param spatial_obj Biomentat spatial_obj list or Seurat object.
#' @param results Optional results list passed to `ts_export_spatialdata_zarr()`.
#' @param out_dir Output `.zarr` directory path.
#' @return Named list of roundtrip accuracy and timing metrics.
ts_spatialdata_roundtrip_check <- function(spatial_obj,
                                           results = NULL,
                                           out_dir = tempfile("biomentat_sdata_rt_", fileext = ".zarr")) {
  t0 <- proc.time()[["elapsed"]]
  exp_res <- ts_export_spatialdata_zarr(spatial_obj, out_dir = out_dir, results = results)
  ins_res <- ts_inspect_spatialdata_zarr(exp_res$zarr_dir)

  coords_in <- .ts_sdata_extract_coords(spatial_obj)
  xr <- range(coords_in$x, na.rm = TRUE)
  yr <- range(coords_in$y, na.rm = TRUE)
  bbox <- c(
    xr[1L] + 0.25 * diff(xr),
    xr[2L] - 0.25 * diff(xr),
    yr[1L] + 0.25 * diff(yr),
    yr[2L] - 0.25 * diff(yr)
  )
  duck_res <- ts_duckdb_query_spatialdata(exp_res$zarr_dir, element = "points", bbox = bbox)
  expected_n <- sum(coords_in$x >= bbox[1L] & coords_in$x <= bbox[2L] &
                      coords_in$y >= bbox[3L] & coords_in$y <= bbox[4L], na.rm = TRUE)
  duckdb_bbox_match <- identical(as.integer(nrow(duck_res)), as.integer(expected_n))

  read_res <- ts_read_spatialdata_zarr(exp_res$zarr_dir, load_expression = TRUE, load_image = TRUE, image_level = 0L)
  idx <- match(coords_in$instance_id, read_res$coords$id)
  coord_max_err <- if (any(is.na(idx))) {
    Inf
  } else {
    max(abs(coords_in$x - read_res$coords$x[idx]), abs(coords_in$y - read_res$coords$y[idx]), na.rm = TRUE)
  }

  n_obs_match <- identical(as.integer(ins_res$n_obs), as.integer(nrow(coords_in))) &&
    identical(as.integer(nrow(read_res$coords)), as.integer(nrow(coords_in)))

  seurat_in <- if (inherits(spatial_obj, "Seurat")) {
    spatial_obj
  } else if (is.list(spatial_obj) && inherits(spatial_obj$sketch, "Seurat")) {
    spatial_obj$sketch
  } else {
    NULL
  }

  n_vars_match <- TRUE
  expr_max_err <- NA_real_
  if (!is.null(seurat_in) && !is.null(read_res$sketch)) {
    assay_in <- SeuratObject::DefaultAssay(seurat_in)
    assay_rt <- SeuratObject::DefaultAssay(read_res$sketch)
    n_vars_match <- identical(as.integer(nrow(seurat_in[[assay_in]])), as.integer(nrow(read_res$sketch[[assay_rt]])))
    layers_in <- tryCatch(SeuratObject::Layers(seurat_in[[assay_in]]), error = function(e) character(0))
    lyr <- if ("data" %in% layers_in) "data" else if ("counts" %in% layers_in) "counts" else layers_in[1L]
    m_in <- as.matrix(SeuratObject::LayerData(seurat_in[[assay_in]], layer = lyr))
    layers_rt <- tryCatch(SeuratObject::Layers(read_res$sketch[[assay_rt]]), error = function(e) character(0))
    lyr_rt <- if (lyr %in% layers_rt) lyr else if ("counts" %in% layers_rt) "counts" else layers_rt[1L]
    m_rt <- as.matrix(SeuratObject::LayerData(read_res$sketch[[assay_rt]], layer = lyr_rt))
    common_g <- intersect(rownames(m_in), rownames(m_rt))
    common_c <- intersect(colnames(m_in), colnames(m_rt))
    if (length(common_g) > 0L && length(common_c) > 0L) {
      expr_max_err <- max(abs(m_in[common_g, common_c, drop = FALSE] - m_rt[common_g, common_c, drop = FALSE]), na.rm = TRUE)
    }
  } else if (!is.null(seurat_in) && is.null(read_res$sketch)) {
    n_vars_match <- FALSE
  }

  img_in <- .ts_sdata_extract_image_cyx(spatial_obj)
  image_match <- TRUE
  if (!is.null(img_in)) {
    if (is.null(read_res$histology) || is.null(read_res$histology$rgba)) {
      image_match <- FALSE
    } else {
      img_rt <- aperm(read_res$histology$rgba, c(3L, 1L, 2L))
      image_match <- identical(dim(img_in), dim(img_rt)) && max(abs(img_in - img_rt), na.rm = TRUE) < 1e-9
    }
  }

  elapsed_ms <- round((proc.time()[["elapsed"]] - t0) * 1000, 1)
  ok <- isTRUE(exp_res$ok) && isTRUE(ins_res$ok) && isTRUE(n_obs_match) &&
    isTRUE(n_vars_match) && isTRUE(image_match) && isTRUE(duckdb_bbox_match) &&
    is.finite(coord_max_err) && coord_max_err < 1e-9 &&
    (is.na(expr_max_err) || expr_max_err < 1e-6)

  list(
    ok = ok,
    coord_max_err = coord_max_err,
    n_obs_match = n_obs_match,
    n_vars_match = n_vars_match,
    expr_max_err = expr_max_err,
    image_match = image_match,
    duckdb_bbox_match = duckdb_bbox_match,
    duckdb_bbox_rows = as.integer(nrow(duck_res)),
    elapsed_ms = elapsed_ms,
    zarr_dir = exp_res$zarr_dir
  )
}


# =============================================================================
# test-spatial-plotting.R — les helpers PURS de tools/pkg_skeleton/R/spatial_plotting.R
# =============================================================================
# 42ᵉ incrément (§2db). Premier lot C9 choisi sur la MESURE de COUVERTURE, et
# non sur la liste des fichiers signalés.
#
# 🔴 MESURE DU 2026-09-20 : les **10** fonctions de ce fichier n'étaient citées
# dans **AUCUN** fichier de `tests/` (vérifié fonction par fonction). C'est le
# plus gros trou de couverture du dépôt : `tools/pkg_skeleton/R/spatial_plotting.R` est le
# seul fichier de `R/` signalé par C9 dont **aucune** fonction n'est exercée —
# les 15 autres fichiers signalés sont, eux, **sourcés** par au moins un test
# (§2da.5). ⇒ Écrire un test éponyme pour ceux-là serait bureaucratique ;
# écrire celui-ci bouche un VRAI trou.
#
# Le fichier est en revanche très testable : **10 fonctions pures**, aucun
# `stop()`, aucune réactivité Shiny, aucune dépendance hors `grDevices` (le
# `plotly`/`ggplot2` annoncé en tête n'est utilisé par AUCUNE de ces 10
# fonctions — elles fabriquent des listes et des chaînes). Aucun mock requis.
#
# Les attentes ci-dessous sont MESURÉES avant d'être écrites (sonde hors dépôt),
# jamais déduites du code.
# =============================================================================
source_project_file("tools/pkg_skeleton/R/spatial_plotting.R")

# Overlay histologique VALIDE, réutilisé par plusieurs directions.
.hist_ok <- function() {
  list(
    rgba = array(0.5, c(3, 4, 4)),
    bounds = list(x = c(10, 30), y = c(5, 25))
  )
}

# =============================================================================
# 1. get_available_resolutions — quatre branches, dans un ORDRE qui compte
# =============================================================================
test_that("get_available_resolutions couvre ses quatre branches dans l'ordre", {
  expect_identical(get_available_resolutions(NULL), character(0))

  # Cas 1 — une liste `images` : ses NOMS. ⚠️ Elle PRIME sur le cas 3.
  h <- list(images = list(lowres = 1, hires = 2), lowres = 99)
  expect_identical(get_available_resolutions(h), c("lowres", "hires"))

  # Cas 2 — éléments de premier niveau portant un raster ou un rgba.
  expect_identical(
    get_available_resolutions(list(A = list(raster = 1), B = list(rgba = 2), C = 3)),
    c("A", "B")
  )

  # Cas 3 — noms connus, en dernier recours seulement.
  expect_identical(get_available_resolutions(list(lowres = 1, autre = 2)), "lowres")

  # Aucune branche : vecteur VIDE, jamais NULL ni erreur.
  expect_identical(get_available_resolutions(list(foo = 1)), character(0))
  expect_identical(get_available_resolutions(list(images = "pas une liste")), character(0))
})

# =============================================================================
# 2. make_plotly_histology_image — quatre gardes, puis le MIROIR en y
# =============================================================================
test_that("make_plotly_histology_image rend NULL sur chacune de ses gardes", {
  b <- list(x = c(10, 30), y = c(5, 25))
  expect_null(make_plotly_histology_image(NULL))
  expect_null(make_plotly_histology_image(list(bounds = b)))                 # pas de data_uri
  expect_null(make_plotly_histology_image(list(data_uri = "", bounds = b)))  # data_uri vide
  expect_null(make_plotly_histology_image(list(data_uri = "data:x")))        # pas de bounds
})

test_that("make_plotly_histology_image applique le miroir en y (points traces en -y)", {
  b <- list(x = c(10, 30), y = c(5, 25))
  im <- make_plotly_histology_image(list(data_uri = "data:image/png;base64,AA", bounds = b))
  expect_type(im, "list")
  expect_identical(im$source, "data:image/png;base64,AA")
  expect_identical(im$xref, "x")
  expect_identical(im$yref, "y")
  expect_identical(im$x, 10)
  # ⚠️ Le bord INFÉRIEUR de l'image vaut -ymax : les points sont tracés en -y.
  expect_identical(im$y, -25)
  expect_identical(im$sizex, 20)
  expect_identical(im$sizey, 20)
  expect_identical(im$xanchor, "left")
  expect_identical(im$yanchor, "bottom")
  expect_identical(im$sizing, "stretch")
  expect_identical(im$layer, "below")
  expect_identical(im$opacity, 0.7)
  # L'opacité est un ARGUMENT, pas une constante.
  im2 <- make_plotly_histology_image(list(data_uri = "d", bounds = b), opacity = 0.3)
  expect_identical(im2$opacity, 0.3)
})

# =============================================================================
# 3. compute_spatial_ranges — fenêtre des points, étendue par l'histologie
# =============================================================================
test_that("compute_spatial_ranges trace en -y et n'etend PAS la fenetre par defaut", {
  df <- data.frame(x = c(1, 5), y = c(2, 8))
  r <- compute_spatial_ranges(df)
  expect_identical(r$x, c(1, 5))
  expect_identical(r$y, c(-8, -2))
  # show_hist = FALSE : l'overlay est présent mais n'étend PAS la fenêtre.
  ov <- list(bounds = list(x = c(10, 30), y = c(5, 25)))
  expect_identical(compute_spatial_ranges(df, ov, show_hist = FALSE)$x, c(1, 5))
  expect_identical(compute_spatial_ranges(df, ov, show_hist = FALSE)$y, c(-8, -2))
})

test_that("compute_spatial_ranges etend la fenetre quand l'histologie est DEMANDEE", {
  df <- data.frame(x = c(1, 5), y = c(2, 8))
  ov <- list(bounds = list(x = c(10, 30), y = c(5, 25)))
  r <- compute_spatial_ranges(df, ov, show_hist = TRUE)
  expect_identical(r$x, c(1, 30))
  expect_identical(r$y, c(-25, -2))
})

test_that("compute_spatial_ranges IGNORE des bornes degenerees (correctif d'audit 3.12)", {
  df <- data.frame(x = c(1, 5), y = c(2, 8))
  # Un changement de résolution produit transitoirement des bornes de largeur
  # nulle ; les injecter dans coord_fixed() faisait planter l'aperçu PNG
  # statique (graphics::plot.new). On les ignore pour cette image-là.
  ov_deg <- list(bounds = list(x = c(7, 7), y = c(3, 3)))
  expect_identical(compute_spatial_ranges(df, ov_deg, show_hist = TRUE)$x, c(1, 5))
  expect_identical(compute_spatial_ranges(df, ov_deg, show_hist = TRUE)$y, c(-8, -2))
  # Bornes non finies : même repli.
  ov_nan <- list(bounds = list(x = c(NaN, 3), y = c(1, 2)))
  expect_identical(compute_spatial_ranges(df, ov_nan, show_hist = TRUE)$x, c(1, 5))
  # Pas de bounds du tout : même repli.
  expect_identical(compute_spatial_ranges(df, list(), show_hist = TRUE)$x, c(1, 5))
})

# =============================================================================
# 4. is_valid_histology_overlay — CHAQUE condition de rejet
# =============================================================================
test_that("is_valid_histology_overlay rejette chacune de ses conditions", {
  rgba <- array(1, c(2, 2, 4))
  b <- list(x = c(0, 1), y = c(0, 1))
  expect_false(is_valid_histology_overlay(NULL))
  expect_false(is_valid_histology_overlay(list(rgba = rgba)))                              # pas de bounds
  expect_false(is_valid_histology_overlay(list(bounds = b)))                               # pas de rgba
  expect_false(is_valid_histology_overlay(list(rgba = array(1, c(2, 2)), bounds = b)))     # 2 dimensions
  expect_false(is_valid_histology_overlay(list(rgba = array(1, c(2, 2, 2)), bounds = b)))  # < 3 canaux
  expect_false(is_valid_histology_overlay(list(rgba = array(1, c(0, 2, 4)), bounds = b)))  # 0 ligne
  expect_false(is_valid_histology_overlay(list(rgba = rgba, bounds = list(x = c(0, 1, 2), y = c(0, 1)))))
  expect_false(is_valid_histology_overlay(list(rgba = rgba, bounds = list(x = c(1, 1), y = c(0, 1)))))
  expect_false(is_valid_histology_overlay(list(rgba = rgba, bounds = list(x = c(0, 1), y = c(NaN, 1)))))
  expect_true(is_valid_histology_overlay(list(rgba = rgba, bounds = b)))
})

# =============================================================================
# 5. safe_static_histology_raster — plafond mémoire et canaux
# =============================================================================
test_that("safe_static_histology_raster garde la taille memoire et fabrique l'alpha", {
  r <- safe_static_histology_raster(.hist_ok())
  expect_false(is.null(r))
  expect_identical(dim(r), c(3L, 4L))
  # Le plafond de pixels est un ARGUMENT : au-delà, on rend NULL (jamais une
  # allocation géante, jamais une erreur).
  expect_null(safe_static_histology_raster(.hist_ok(), max_pixels = 1L))
  # Overlay invalide : NULL, jamais une erreur.
  expect_null(safe_static_histology_raster(list()))
  expect_null(safe_static_histology_raster(NULL))
  # 3 canaux (pas d'alpha) : l'alpha est FABRIQUÉ à 1, et la forme est gardée.
  r3 <- safe_static_histology_raster(list(rgba = array(0.5, c(2, 2, 3)),
                                          bounds = list(x = c(0, 1), y = c(0, 1))))
  expect_identical(dim(r3), c(2L, 2L))
})

# =============================================================================
# 6. safe_plot_range — une fenêtre TOUJOURS exploitable
# =============================================================================
test_that("safe_plot_range rend une fenetre utilisable meme degeneree", {
  expect_identical(safe_plot_range(c(3, 1, 9)), c(1, 9))
  # Valeur constante : la fenêtre est ÉLARGIE (sinon coord_fixed() échoue).
  expect_identical(safe_plot_range(c(5, 5)), c(4, 6))
  expect_identical(safe_plot_range(c(0, 0)), c(-1, 1))
  # Le plancher de 1 domine ; au-delà, c'est 2 % de la valeur.
  expect_identical(safe_plot_range(c(-100, -100)), c(-102, -98))
  # Les non finis sont ÉCARTÉS avant le range.
  expect_identical(safe_plot_range(c(Inf, 1, -Inf, 5)), c(1, 5))
  # Rien d'exploitable : repli DÉCLARÉ, jamais NaN.
  expect_identical(safe_plot_range(c(NA_real_, NA_real_)), c(0, 1))
  expect_identical(safe_plot_range(numeric(0)), c(0, 1))
  expect_identical(safe_plot_range(numeric(0), fallback = c(-2, 2)), c(-2, 2))
})

# =============================================================================
# 7. build_histology_debug_text — la queue n'existe QUE si `diag` existe
# =============================================================================
test_that("build_histology_debug_text assemble un diagnostic lisible", {
  expect_identical(build_histology_debug_text(NULL), "Histology overlay = NULL")

  ov <- list(data_uri = "d", raster_obj = array(1, c(2, 3, 4)),
             bounds = list(x = c(0, 1.5), y = c(2, 3)))
  t <- build_histology_debug_text(ov)
  expect_true(grepl("data_uri: TRUE", t, fixed = TRUE))
  expect_true(grepl("raster dims: 2 x 3 x 4", t, fixed = TRUE))
  expect_true(grepl("x=[0, 1.5]", t, fixed = TRUE))
  expect_true(grepl("y=[2, 3]", t, fixed = TRUE))
  # Sans `diag`, la queue est ABSENTE — pas « NA ».
  expect_false(grepl("pct_near_white", t, fixed = TRUE))

  ov$diag <- list(pct_near_white = 12.34, n_unique_colors = 7L, mean_rgb = c(0.1, 0.2, 0.3))
  t2 <- build_histology_debug_text(ov)
  expect_true(grepl("pct_near_white=12.3%", t2, fixed = TRUE))
  expect_true(grepl("n_unique_colors=7", t2, fixed = TRUE))
  expect_true(grepl("mean_rgb=[0.1,0.2,0.3]", t2, fixed = TRUE))
})

# =============================================================================
# 8. .esc_js et scale_alpha_by_value
# =============================================================================
test_that(".esc_js echappe les apostrophes pour un litteral JS", {
  expect_identical(.esc_js("a'b'c"), "a\\'b\\'c")
  expect_identical(.esc_js("sans apostrophe"), "sans apostrophe")
})

test_that("scale_alpha_by_value normalise dans alpha_range sans jamais diviser par zero", {
  # Valeur constante : tout au MAXIMUM (pas de division par zéro).
  expect_identical(scale_alpha_by_value(c(4, 4, 4)), c(1, 1, 1))
  expect_equal(scale_alpha_by_value(c(0, 5, 10)), c(0.15, 0.575, 1), tolerance = 1e-12)
  expect_equal(scale_alpha_by_value(c(0, 10), alpha_range = c(0, 1)), c(0, 1), tolerance = 1e-12)
  # Un NA n'est ni propagé ni rejeté : il tombe sur le BAS de la plage.
  expect_equal(scale_alpha_by_value(c(0, NA, 10)), c(0.15, 0.15, 1), tolerance = 1e-12)
})

# =============================================================================
# 9. sort_cluster_labels — tri NUMERIQUE des libellés de clusters
# =============================================================================
test_that("sort_cluster_labels trie numeriquement, pas lexicographiquement", {
  # « 10 » doit SUIVRE « 9 » ; un tri lexicographique le placerait AVANT.
  expect_identical(sort_cluster_labels(c("10", "9", "2")), c("2", "9", "10"))
  expect_identical(sort_cluster_labels(c("beta", "alpha")), c("alpha", "beta"))
  # Dès qu'un libellé n'est pas numérique, on retombe sur le tri lexicographique.
  expect_identical(sort_cluster_labels(c("2", "a")), c("2", "a"))
  # NA écarté, doublons repliés.
  expect_identical(sort_cluster_labels(c("2", NA, "2", "1")), c("1", "2"))
  expect_identical(sort_cluster_labels(character(0)), character(0))
  # Entrée non-character : convertie.
  expect_identical(sort_cluster_labels(c(3L, 1L)), c("1", "3"))
})

# =============================================================================
# 10. Garde structurelle : les 10 helpers sont présents
# =============================================================================
test_that("les 10 helpers du fichier sont presents et sont des fonctions", {
  fns <- c("get_available_resolutions", "make_plotly_histology_image",
           "compute_spatial_ranges", "is_valid_histology_overlay",
           "safe_static_histology_raster", "safe_plot_range",
           "build_histology_debug_text", "scale_alpha_by_value",
           "sort_cluster_labels", "spatial_clip_quantile_values")
  for (f in fns) expect_true(is.function(get(f, envir = globalenv())), info = f)
  # `.esc_js` est PRIVÉ (point initial) : il vit dans le même fichier.
  expect_true(is.function(.esc_js))
})

# =============================================================================
# 11. spatial_clip_quantile_values — BK-04 bornage q1-q99 (opt-in)
# =============================================================================
test_that("spatial_clip_quantile_values est inactif par defaut et borne les outliers quand active", {
  x <- c(0, seq(1, 10, length.out = 98), 1000, NA_real_)
  expect_identical(spatial_clip_quantile_values(x), x)
  expect_identical(spatial_clip_quantile_values(x, clip_quantiles = FALSE), x)

  clipped <- spatial_clip_quantile_values(x, clip_quantiles = TRUE)
  expect_length(clipped, length(x))
  expect_true(is.na(clipped[length(clipped)]))
  expect_lt(max(clipped, na.rm = TRUE), 1000)
  expect_gt(min(clipped, na.rm = TRUE), 0)

  # Entrees non numeriques ou constantes : renvoyees telles quelles
  expect_identical(spatial_clip_quantile_values(c("a", "b"), clip_quantiles = TRUE), c("a", "b"))
  expect_identical(spatial_clip_quantile_values(c(5, 5, 5), clip_quantiles = TRUE), c(5, 5, 5))
})

# =============================================================================
# 12. A-SP-06 — ts_spatial_order_points (Point Z-order by table column)
# =============================================================================
test_that("A-SP-06 ts_spatial_order_points orders numeric & categorical columns deterministically", {
  df <- data.frame(
    id    = c("s1", "s2", "s3", "s4", "s5"),
    x     = 1:5,
    y     = 5:1,
    expr  = c(5.2, NA_real_, 1.1, 9.8, Inf),
    cl    = c("10", "2", NA_character_, "1", "9"),
    stringsAsFactors = FALSE
  )

  # Default / none returns df untouched
  expect_identical(ts_spatial_order_points(df), df)
  expect_identical(ts_spatial_order_points(df, z_col = "none"), df)

  # Numeric ascending: NAs/Inf drawn first (back), highest value drawn last (top)
  asc <- ts_spatial_order_points(df, z_col = "expr", direction = "asc", na_position = "back")
  expect_identical(asc$id, c("s2", "s5", "s3", "s1", "s4"))
  expect_identical(attr(asc, "z_order_col"), "expr")
  expect_identical(attr(asc, "z_order_dir"), "asc")

  # Numeric descending with NAs at front (drawn last)
  desc <- ts_spatial_order_points(df, z_col = "expr", direction = "desc", na_position = "front")
  expect_identical(desc$id, c("s4", "s1", "s3", "s2", "s5"))

  # Numeric-aware categorical order ("1", "2", "9", "10", not lexicographic "1", "10", "2", "9")
  cl_asc <- ts_spatial_order_points(df, z_col = "cl", direction = "asc", na_position = "back")
  expect_identical(cl_asc$id, c("s3", "s4", "s2", "s5", "s1"))

  # Invalid inputs raise typed spatial_plotting_error
  expect_error(ts_spatial_order_points(list(a = 1), z_col = "a"), class = "spatial_plotting_error")
  expect_error(ts_spatial_order_points(df, z_col = "missing_col"), class = "spatial_plotting_error")
})

# =============================================================================
# 13. A-SP-16 — Transform-aware dynamic scale bar (SpatialData.js)
# =============================================================================
test_that("A-SP-16 scale bar computes rotation-invariant transform scales & Plotly/ggplot specs", {
  # Identity, scalar, 3x3 affine (scale + 90-deg rotation + translation), and coordsys registry
  expect_equal(ts_spatial_transform_scale_factor(NULL), 1.0)
  expect_equal(ts_spatial_transform_scale_factor(0.5), 0.5)

  m_rot_scale <- matrix(c(0, 0.5, 0, -0.5, 0, 0, 120, -45, 1), nrow = 3L, ncol = 3L)
  expect_equal(ts_spatial_transform_scale_factor(m_rot_scale, axis = "x"), 0.5, tolerance = 1e-12)
  expect_equal(ts_spatial_transform_scale_factor(m_rot_scale, axis = "y"), 0.5, tolerance = 1e-12)
  expect_equal(ts_spatial_transform_scale_factor(m_rot_scale, axis = "mean"), 0.5, tolerance = 1e-12)

  # Raw pixel coords (0.5 um/px) over [0, 2000] px -> physical span = 1000 um -> 200 um bar (= 400 px)
  sb_raw <- ts_spatial_scale_bar_spec(c(0, 2000), c(-2000, 0), units_per_coord = 0.5, unit = "um")
  expect_s3_class(sb_raw, "ts_spatial_scale_bar")
  expect_identical(sb_raw$label, "200 \u00b5m")
  expect_equal(sb_raw$bar_coords, 400, tolerance = 1e-9)

  # Same tissue transformed to um via scale=0.5 + 90-deg rotation: displayed span = [0, 1000] -> IDENTICAL 200 um bar (= 200 disp units)
  sb_tr <- ts_spatial_scale_bar_spec(
    c(0, 1000), c(-1000, 0),
    units_per_coord = 0.5, unit = "um", transform = m_rot_scale, position = "topleft"
  )
  expect_identical(sb_tr$label, "200 \u00b5m")
  expect_equal(sb_tr$bar_coords, 200, tolerance = 1e-9)
  expect_equal(sb_tr$linear_scale, 0.5, tolerance = 1e-12)

  # 10x zoom dynamically shrinks bar to 20 um; wide FOV promotes >= 1000 um to mm
  sb_zoom <- ts_spatial_scale_bar_spec(c(400, 600), c(-600, -400), units_per_coord = 0.5, unit = "um")
  expect_identical(sb_zoom$label, "20 \u00b5m")
  sb_mm <- ts_spatial_scale_bar_spec(c(0, 10000), c(0, 10000), units_per_coord = 1.0, unit = "um")
  expect_identical(sb_mm$label, "2 mm")

  # Registry integration
  e_reg <- new.env(parent = globalenv())
  sys.source(file.path(ts_project_root(), "tools/pkg_skeleton/R/spatial_stier_wave1b.R"), envir = e_reg)
  reg <- e_reg$ts_spatial_coordsys_registry(list(
    raw = diag(3),
    um_scaled = list(scale_x = 0.5, scale_y = 0.5),
    rotated_90 = list(rotation = pi / 2, scale_x = 0.5, scale_y = 0.5)
  ))
  sb_reg <- ts_spatial_scale_bar_spec(c(0, 1000), c(0, 1000), units_per_coord = 0.5,
                                      transform = reg, target_sys = "rotated_90")
  expect_identical(sb_reg$label, "200 \u00b5m")

  # Plotly & ggplot builders
  pl <- ts_spatial_scale_bar_plotly(sb_raw)
  expect_named(pl, c("shapes", "annotations"))
  expect_equal(length(pl$shapes), 2L)
  expect_equal(length(pl$annotations), 1L)
  expect_match(pl$annotations[[1L]]$text, "200", fixed = TRUE)

  skip_if_not_installed("ggplot2")
  gg_layers <- ts_spatial_scale_bar_ggplot(sb_raw)
  expect_equal(length(gg_layers), 3L)
  p_sb <- ggplot2::ggplot(data.frame(x = c(0, 2000), y = c(-2000, 0)), ggplot2::aes(x, y)) +
    ggplot2::geom_point() + gg_layers
  expect_s3_class(p_sb, "ggplot")
  expect_equal(length(p_sb$layers), 4L)

  # Error guards & internal helpers
  expect_s3_class(.sp_plot_stop("boom"), "spatial_plotting_error")
  expect_s3_class(.sp_plot_theme("minimal", 11), "theme")
  expect_equal(.sp_nice_scale_length(180), 200)
  expect_equal(.sp_nice_scale_length(NA_real_), 1.0)
  expect_identical(.sp_format_scale_unit(2000, "nm")$label, "2 \u00b5m")
  expect_identical(.sp_format_scale_unit(0.5, "mm")$label, "500 \u00b5m")
  expect_error(ts_spatial_transform_scale_factor(0), class = "spatial_plotting_error")
  expect_error(ts_spatial_transform_scale_factor(matrix(0, 3, 3)), class = "spatial_plotting_error")
  expect_error(ts_spatial_scale_bar_spec(c(5, 5), c(0, 10)), class = "spatial_plotting_error")
  expect_error(ts_spatial_scale_bar_spec(c(0, 10), c(0, 10), units_per_coord = -1), class = "spatial_plotting_error")
  expect_error(ts_spatial_scale_bar_plotly(list()), class = "spatial_plotting_error")
  expect_error(ts_spatial_scale_bar_ggplot(list()), class = "spatial_plotting_error")
})

# =============================================================================
# 14. A-SP-17 — Normalized vs Z-scored Leiden cluster heatmap + UI wiring
# =============================================================================
test_that("A-SP-17 ts_spatial_cluster_heatmap_matrix toggles normalized vs Z-score cleanly", {
  skip_if_not_installed("ggplot2")
  set.seed(7)
  genes <- paste0("G", 1:6)
  cells <- paste0("C", 1:12)
  mat <- matrix(
    c(
      5, 5, 5, 5,  1, 1, 1, 1,  0, 0, 0, 0,
      4, 4, 4, 4,  0, 0, 0, 0,  1, 1, 1, 1,
      0, 0, 0, 0,  6, 6, 6, 6,  1, 1, 1, 1,
      1, 1, 1, 1,  5, 5, 5, 5,  0, 0, 0, 0,
      0, 0, 0, 0,  1, 1, 1, 1,  7, 7, 7, 7,
      2, 2, 2, 2,  2, 2, 2, 2,  2, 2, 2, 2   # constant row -> safe 0 Z-score
    ),
    nrow = 6L, ncol = 12L, byrow = TRUE,
    dimnames = list(genes, cells)
  )
  cl <- stats::setNames(rep(c("0", "1", "2"), each = 4L), cells)
  mk <- data.frame(
    cluster = c("0", "1", "2"),
    gene = c("G1", "G3", "G5"),
    avg_log2FC = c(2.5, 3.1, 3.4),
    stringsAsFactors = FALSE
  )

  hm_norm <- ts_spatial_cluster_heatmap_matrix(mat, cl, genes = genes, mode = "normalized")
  hm_z    <- ts_spatial_cluster_heatmap_matrix(mat, cl, genes = genes, mode = "zscore", z_clip = 2.0)
  hm_mk   <- ts_spatial_cluster_heatmap_matrix(mat, cl, markers_df = mk, top_n_per_cluster = 1L, mode = "zscore")

  expect_s3_class(hm_norm, "ts_spatial_cluster_heatmap")
  expect_identical(hm_norm$mode, "normalized")
  expect_identical(hm_z$mode, "zscore")
  expect_identical(hm_mk$gene_source, "markers")
  expect_equal(hm_mk$n_genes, 3L)

  # Normalized preserves exact cluster means; Z-score centers rows & keeps constant row G6 at 0 (no NaN)
  expect_equal(unname(hm_norm$normalized_matrix["G1", "0"]), 5.0, tolerance = 1e-12)
  expect_equal(unname(hm_norm$matrix["G1", "0"]), 5.0, tolerance = 1e-12)
  expect_true(all(is.finite(hm_z$zscore_matrix)))
  expect_equal(unname(hm_z$zscore_matrix["G6", ]), c(0, 0, 0), tolerance = 1e-12)
  expect_true(all(abs(hm_z$zscore_matrix) <= 2.0 + 1e-12))

  p_norm <- ts_plot_spatial_cluster_heatmap(hm_norm, show_values = TRUE)
  p_z    <- ts_plot_spatial_cluster_heatmap(hm_z, show_values = FALSE)
  expect_s3_class(p_norm, "ggplot")
  expect_s3_class(p_z, "ggplot")
  expect_equal(length(p_norm$layers), 2L)
  expect_equal(length(p_z$layers), 1L)

  # Error guards
  expect_error(ts_spatial_cluster_heatmap_matrix(NULL, cl), class = "spatial_plotting_error")
  expect_error(ts_spatial_cluster_heatmap_matrix(mat, stats::setNames("0", "NO_MATCH")),
               class = "spatial_plotting_error")
  expect_error(ts_plot_spatial_cluster_heatmap(list()), class = "spatial_plotting_error")

  # Module UI & server wiring checks (A-SP-06, A-SP-16, A-SP-17)
  viz_src <- paste(readLines(file.path(ts_project_root(), "modules", "spatial", "mod_spatial_viz.R"), warn = FALSE), collapse = "\n")
  cl_src  <- paste(readLines(file.path(ts_project_root(), "modules", "spatial", "mod_spatial_cluster.R"), warn = FALSE), collapse = "\n")
  expect_match(viz_src, "point_z_order_col", fixed = TRUE)
  expect_match(viz_src, "ts_spatial_order_points", fixed = TRUE)
  expect_match(viz_src, "show_scale_bar", fixed = TRUE)
  expect_match(viz_src, "ts_spatial_scale_bar_spec", fixed = TRUE)
  expect_match(viz_src, "ts_spatial_scale_bar_plotly", fixed = TRUE)
  expect_match(viz_src, "ts_spatial_scale_bar_ggplot", fixed = TRUE)
  expect_match(cl_src, "cluster_hm_mode", fixed = TRUE)
  expect_match(cl_src, "ts_spatial_cluster_heatmap_matrix", fixed = TRUE)
  expect_match(cl_src, "ts_plot_spatial_cluster_heatmap", fixed = TRUE)
})

test_that("render_spatial_static_map supports optional z_order_col and scale_bar without breaking default", {
  skip_if_not_installed("ggplot2")
  e <- new.env(parent = globalenv())
  root <- ts_project_root()
  for (f in c("tools/pkg_skeleton/R/palettes.R",
              "tools/pkg_skeleton/R/theme.R",
              "tools/pkg_skeleton/R/spatial_plotting.R",
              "tools/pkg_skeleton/R/spatial_export.R")) {
    sys.source(file.path(root, f), envir = e)
  }
  df <- data.frame(
    x = c(0, 100, 200, 300),
    y = c(0, 100, 200, 300),
    value = c(5, 1, 9, 2)
  )
  p_def <- e$render_spatial_static_map(df)
  p_opt <- e$render_spatial_static_map(df, z_order_col = "value", z_order_dir = "asc", scale_bar = TRUE)
  expect_s3_class(p_def, "ggplot")
  expect_s3_class(p_opt, "ggplot")
  expect_identical(p_def$data$value, c(5, 1, 9, 2))
  expect_identical(p_opt$data$value, c(1, 2, 5, 9))
  expect_equal(length(p_opt$layers), length(p_def$layers) + 3L)
})

# =============================================================================
# 16. A-SP-01 — Spot Inspector (Raw Patch Crop & Channel Trace)
# =============================================================================
test_that("A-SP-01 ts_spatial_spot_patch, ts_spatial_spot_inspector_data, and ts_plot_spatial_spot_inspector work end-to-end", {
  skip_if_not_installed("ggplot2")
  coords <- data.frame(
    id = c("S1", "S2", "S3", "S4"),
    x = c(10, 15, 25, 80),
    y = c(10, 12, 20, 80),
    stringsAsFactors = FALSE
  )
  expr <- matrix(
    c(10, 2, 1, 0,
       1, 8, 2, 1,
       6, 3, 2, 2),
    nrow = 3L, ncol = 4L, byrow = TRUE,
    dimnames = list(c("CD3D", "EPCAM", "ACTB"), coords$id)
  )
  qc <- data.frame(id = coords$id, nCount = c(500, 300, 200, 100), stringsAsFactors = FALSE)
  cl <- stats::setNames(c("0", "0", "1", "1"), coords$id)
  hist_ov <- list(
    rgba = array(0.6, dim = c(20, 20, 4)),
    bounds = list(x = c(0, 100), y = c(0, 100))
  )

  # Direct patch crop + invalid fallback
  patch <- ts_spatial_spot_patch(hist_ov, 15, 15, radius_coords = 10)
  expect_type(patch, "list")
  expect_true(is.matrix(patch$raster))
  expect_null(ts_spatial_spot_patch(NULL, 15, 15))

  insp <- ts_spatial_spot_inspector_data(
    spot_id = "S1", coords = coords, expr_mat = expr, qc_df = qc,
    cluster_labels = cl, hist_ov = hist_ov, top_n_genes = 3L, patch_radius = 20
  )
  expect_s3_class(insp, "ts_spatial_spot_inspector")
  expect_identical(insp$spot_id, "S1")
  expect_identical(insp$cluster, "0")
  expect_equal(insp$qc$nCount, 500)
  expect_false(is.null(insp$patch))
  expect_identical(insp$channel_df$channel[1L], "CD3D")
  expect_equal(insp$channel_df$spot_value[1L], 10)

  p <- ts_plot_spatial_spot_inspector(insp)
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))

  expect_error(ts_spatial_spot_inspector_data("MISSING", coords), class = "spatial_plotting_error")
  expect_error(ts_plot_spatial_spot_inspector(list()), class = "spatial_plotting_error")
})

# =============================================================================
# 17. A-SP-04 — Feature Space 2D/3D <-> Tissue Linked Brushing
# =============================================================================
test_that("A-SP-04 Feature Space 2D/3D resolves features, brushes spots, and builds Plotly widgets", {
  skip_if_not_installed("plotly")
  coords <- data.frame(
    id = paste0("S", 1:6),
    x = c(0, 10, 20, 30, 40, 50),
    y = c(0, 5, 10, 15, 20, 25),
    stringsAsFactors = FALSE
  )
  expr <- matrix(
    c(0.1, 0.2, 5.0, 6.0, 0.3, 0.4,
      4.5, 5.2, 0.1, 0.2, 3.8, 4.1),
    nrow = 2L, ncol = 6L, byrow = TRUE,
    dimnames = list(c("CD3D", "EPCAM"), coords$id)
  )
  qc <- data.frame(id = coords$id, nCount = c(100, 200, 800, 900, 150, 250), stringsAsFactors = FALSE)
  cl <- stats::setNames(c("0", "0", "1", "1", "2", "2"), coords$id)

  expect_equal(.sp_resolve_feature_vec("gene:CD3D", coords$id, expr_mat = expr), unname(expr["CD3D", ]))
  expect_equal(.sp_resolve_feature_vec("qc:nCount", coords$id, qc_df = qc), qc$nCount)

  # 2D mode
  fs2 <- ts_spatial_feature_space_df(coords, expr_mat = expr, qc_df = qc, cluster_labels = cl,
                                     x_feat = "gene:CD3D", y_feat = "gene:EPCAM",
                                     selected_ids = c("S3", "S4"))
  expect_s3_class(fs2, "ts_spatial_feature_space")
  expect_false(fs2$is_3d)
  expect_equal(fs2$n_selected, 2L)
  p2 <- ts_plot_spatial_feature_space_plotly(fs2)
  expect_s3_class(p2, "plotly")

  # 3D mode + 3D box brush
  fs3 <- ts_spatial_feature_space_df(coords, expr_mat = expr, qc_df = qc, cluster_labels = cl,
                                     x_feat = "gene:CD3D", y_feat = "gene:EPCAM", z_feat = "qc:nCount")
  expect_true(fs3$is_3d)
  br <- ts_spatial_feature_space_brush(fs3, x_range = c(4, 7), y_range = c(0, 1), z_range = c(700, 1000))
  expect_identical(br, c("S3", "S4"))
  p3 <- ts_plot_spatial_feature_space_plotly(fs3)
  expect_s3_class(p3, "plotly")

  expect_error(ts_spatial_feature_space_df(coords, x_feat = "NO_SUCH", y_feat = "qc:nCount", qc_df = qc),
               class = "spatial_plotting_error")
  expect_error(ts_spatial_feature_space_brush(list()), class = "spatial_plotting_error")
  expect_error(ts_plot_spatial_feature_space_plotly(list()), class = "spatial_plotting_error")

  # UI & server wiring check in mod_spatial_viz.R (A-SP-01, A-SP-04, A-SP-05)
  viz_txt <- paste(readLines(file.path(ts_project_root(), "modules", "spatial", "mod_spatial_viz.R"), warn = FALSE), collapse = "\n")
  expect_match(viz_txt, "spot_inspector_plot", fixed = TRUE)
  expect_match(viz_txt, "plotly_click", fixed = TRUE)
  expect_match(viz_txt, "sp_fs_plot", fixed = TRUE)
  expect_match(viz_txt, "sp_fs_tissue_plot", fixed = TRUE)
  expect_match(viz_txt, "sp_w1b_dl_geojson", fixed = TRUE)
  expect_match(viz_txt, "sp_w1b_upload_geojson", fixed = TRUE)
})

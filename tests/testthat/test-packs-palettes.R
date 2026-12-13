# =============================================================================
# test-packs-palettes.R — PK-4 (pilier 5, fiche PROPOSAL_PACKS_ECOSYSTEM §3
# jalon PK-4 ; détail idéation §7) : palettes de packs (hex embarqués) dans
# les resolvers de palettes + sélecteurs Thème existants.
#
# Créé AVANT l'implémentation (règle maison : test d'abord, rouge d'abord).
#
# Contrat : les palettes de packs sont des vecteurs HEX validés au scan (PK-1
# — attribution + license obligatoires pour le type « palette »). Résolution :
# les choix de pack sont des chaînes « <pack_id>::<palette> » ; les resolvers
# (sc_discrete_scale / sc_discrete_colors / bulk_color_scale) consultent le
# registre TS_PACKS_REGISTRY (options() — arbitrage O6 : 1 utilisateur /
# 1 processus, sévérité re-arbitrée 2026-10-18) SEULEMENT pour ces chaînes ;
# les 5 presets legacy ne touchent JAMAIS au registre (zéro changement visuel,
# philosophie theme.R). Repli honnête : registre absent ou choix inconnu =
# warning + comportement « default », JAMAIS une erreur (un mauvais
# selectInput ne doit pas blanchir tous les plots d'un module).
# =============================================================================

# HYGIÈNE GLOBALENV (fix flake in-suite mesuré 2026-11-11) : ce test source
# palettes.R en GLOBALENV (convention M5 pour les tests hors domaine plotting)
# — mais palettes.R porte bulk_diverging_ramp/bulk_sequential_ramp que le
# garde D2-M4 épingle « source unique = paquet, PAS globalenv »
# (test-plotting-pkg-pilot.R:295-296). Sans nettoyage, le flake pkg-pilot ×2
# des runs #11/#12/#13 apparaît dès que ce fichier passe AVANT lui (ordre
# alphabétique packs < plotting ; vert standalone ×5, rouge en-suite ×3 —
# reproduit et capturé 2026-11-11 sur la span packs→plot→pkg). Motif du
# nettoyage : le propre bloc « contraste » du pilote fait pareil
# (« On constate, puis on NETTOIE », test-plotting-pkg-pilot.R:56-58).
.pp_gv_before <- ls(envir = globalenv())
source_project_file("tools/pkg_skeleton/R/palettes.R")
on.exit(rm(list = setdiff(ls(envir = globalenv()), .pp_gv_before),
           envir = globalenv()), add = TRUE)

# -- fixture ------------------------------------------------------------------

.pack_reg <- function() {
  structure(list(
    structure(list(id = "wes_packs", type = "palette", name = "Wes",
                   version = "1.0", attribution = "Wes Anderson palettes",
                   source = NULL, downloaded = NULL,
                   license = "CC-BY-4.0", files = character(0),
                   palettes = list(
                     GrandBudapest = c("#F1BB7B", "#FD5E53", "#5B7254"),
                     Second = c("#111111", "#EEEEEE")),
                   dir = tempdir(),
                   manifest = file.path(tempdir(), "manifest.json")),
              class = "biomentat_pack"),
    structure(list(id = "chem_packs", type = "libraries", name = "Chem",
                   version = "1.0", attribution = "chem", source = NULL,
                   downloaded = NULL, license = NULL,
                   files = c("libA.gmt"), palettes = NULL,
                   dir = tempdir(),
                   manifest = file.path(tempdir(), "manifest.json")),
              class = "biomentat_pack")
  ))
}

# -- packs_palette_choices / hex / attribution --------------------------------

test_that("packs_palette_choices liste les palettes des packs « palette » uniquement", {
  ch <- packs_palette_choices(.pack_reg())
  expect_setequal(names(ch), c("wes_packs::GrandBudapest", "wes_packs::Second"))
  expect_match(ch[["wes_packs::GrandBudapest"]], "Wes", fixed = TRUE)
  expect_match(ch[["wes_packs::GrandBudapest"]], "GrandBudapest", fixed = TRUE)
  expect_identical(packs_palette_choices(list()), character(0))
  expect_identical(packs_palette_choices(NULL), character(0))
})

test_that("packs_palette_hex rend le vecteur hex verbatim et refuse honnêtement", {
  hex <- packs_palette_hex(.pack_reg(), "wes_packs::GrandBudapest")
  expect_identical(hex, c("#F1BB7B", "#FD5E53", "#5B7254"))
  expect_error(packs_palette_hex(.pack_reg(), "ghost::X"), class = "pathway_error")
  expect_error(packs_palette_hex(.pack_reg(), "wes_packs::Inconnu"),
               class = "pathway_error")
  expect_error(packs_palette_hex(.pack_reg(), "default"), class = "pathway_error")
})

test_that("packs_palette_attribution porte attribution + license (fiche §9)", {
  att <- packs_palette_attribution(.pack_reg(), "wes_packs::GrandBudapest")
  expect_match(att, "Wes Anderson palettes", fixed = TRUE)
  expect_match(att, "CC-BY-4.0", fixed = TRUE)
  expect_error(packs_palette_attribution(.pack_reg(), "ghost::X"),
               class = "pathway_error")
})

# -- intégration resolvers (registre options TS_PACKS_REGISTRY) ---------------

test_that("sc_discrete_colors résout un choix de pack (hex répétés à n, nommés par niveaux)", {
  old <- options(TS_PACKS_REGISTRY = .pack_reg()); on.exit(options(old), add = TRUE)
  out <- sc_discrete_colors(c("A", "B", "C", "D", "E"), "wes_packs::GrandBudapest")
  expect_identical(unname(out),
                   c("#F1BB7B", "#FD5E53", "#5B7254", "#F1BB7B", "#FD5E53"))
  expect_identical(names(out), c("A", "B", "C", "D", "E"))
})

test_that("sc_discrete_scale / bulk_color_scale rendent une échelle manual pour un choix de pack", {
  old <- options(TS_PACKS_REGISTRY = .pack_reg()); on.exit(options(old), add = TRUE)
  s <- sc_discrete_scale("wes_packs::GrandBudapest", aesthetic = "color")
  expect_true(all(c("ScaleDiscrete", "Scale") %in% class(s)))
  b <- bulk_color_scale("wes_packs::GrandBudapest")
  expect_true(all(c("ScaleDiscrete", "Scale") %in% class(b)))
})

test_that("repli honnête : registre absent ou choix inconnu = warning + comportement default (jamais erreur)", {
  options(TS_PACKS_REGISTRY = NULL)
  expect_warning(out <- sc_discrete_colors(c("A", "B"), "wes_packs::GrandBudapest"),
                 "pack")
  # repli = chemin « default » inchangé (Dark 3, zéro changement visuel)
  expect_identical(unname(out),
                   unname(sc_discrete_colors(c("A", "B"), "default")))
  # les presets legacy ne consultent JAMAIS le registre (aucun warning)
  expect_silent(sc_discrete_colors(c("A", "B"), "okabeito"))
  old <- options(TS_PACKS_REGISTRY = .pack_reg())
  on.exit(options(old), add = TRUE)
  expect_silent(sc_discrete_colors(c("A", "B"), "okabeito"))
  # registre posé mais choix de pack inconnu → warning + repli default
  expect_warning(out2 <- sc_discrete_colors(c("A", "B"), "wes_packs::Inconnu"),
                 "pack")
  expect_identical(unname(out2), unname(sc_discrete_colors(c("A", "B"), "default")))
})

# -- PK-4bis : le sélecteur Spatial (color_palette) résout les packs ----------

test_that("spatial_color_ramp_hex résout un choix de pack (rampe 256 stops, bornes = hex du pack)", {
  old <- options(TS_PACKS_REGISTRY = .pack_reg())
  on.exit(options(old), add = TRUE)
  ramp <- spatial_color_ramp_hex(list(color_palette = "wes_packs::GrandBudapest"))
  expect_length(ramp, 256)
  # bornes de la rampe = première/dernière couleur du pack (colorRampPalette)
  expect_identical(ramp[1], "#F1BB7B")
  expect_identical(ramp[256], "#5B7254")
})

test_that("spatial_color_ramp_hex : repli honnête pack inconnu = warning + rampe viridis", {
  old <- options(TS_PACKS_REGISTRY = .pack_reg())
  on.exit(options(old), add = TRUE)
  expect_warning(ramp <- spatial_color_ramp_hex(list(color_palette = "wes_packs::Inconnu")),
                 "pack")
  expect_identical(ramp, "viridis")
})

test_that("bulk_role_colors résout un choix de pack (hex répétés sur Up/Down/NS)", {
  old <- options(TS_PACKS_REGISTRY = .pack_reg())
  on.exit(options(old), add = TRUE)
  cols <- bulk_role_colors("wes_packs::GrandBudapest")
  expect_identical(names(cols), c("Up", "Down", "NS"))
  expect_identical(unname(cols), c("#F1BB7B", "#FD5E53", "#5B7254"))
})

test_that("bulk_role_colors : repli honnête pack inconnu = warning + preset default", {
  old <- options(TS_PACKS_REGISTRY = .pack_reg())
  on.exit(options(old), add = TRUE)
  expect_warning(cols <- bulk_role_colors("wes_packs::Inconnu"), "pack")
  expect_identical(unname(cols), unname(bulk_role_colors("default")))
})

# -- câblage (assertions source-level, style freeze tests) --------------------

test_that("boot + les trois sélecteurs référencés portent les palettes de packs", {
  .src <- function(p) paste(readLines(file.path(ts_project_root(), p), warn = FALSE), collapse = "\n")
  app_src <- .src("app.R")
  expect_match(app_src, "TS_PACKS_REGISTRY", fixed = TRUE,
               info = "app.R ne pose pas le registre TS_PACKS_REGISTRY au boot")
  for (m in c("modules/bulk/mod_bulk_filter.R", "modules/sc/mod_sc_viz.R",
              "modules/spatial/mod_spatial_viz.R")) {
    src <- .src(m)
    expect_match(src, "packs_palette_choices(", fixed = TRUE,
                 info = paste(m, "— choix de packs absents du sélecteur"))
  }
  pip_src <- .src("modules/session/mod_palette_pip.R")
  expect_match(paste(app_src, pip_src, sep = "\n"), "spatial-viz-color_palette", fixed = TRUE,
               info = "app.R / mod_palette_pip.R PiP global palette must also sync spatial-viz-color_palette")
})

test_that("Curated scientific palettes (nejm, lancet, aaas, jama, jco, plasma, cividis) resolve across SC, Bulk, and Spatial", {
  ch <- ts_palette_choices()
  new_pals <- c("nejm", "lancet", "aaas", "jama", "jco", "plasma", "cividis")
  expect_true(all(new_pals %in% unname(ch)))
  for (p in new_pals) {
    cols <- sc_discrete_colors(c("A", "B", "C"), palette = p)
    expect_length(cols, 3L)
    expect_true(all(grepl("^#[0-9A-Fa-f]{6}", cols)))
    expect_s3_class(sc_discrete_scale(p), "ScaleDiscrete")
    expect_s3_class(bulk_color_scale(p), "ScaleDiscrete")
    ann <- bulk_annotation_colors(c("Ctrl", "Treat"), palette = p)
    expect_identical(names(ann), c("Ctrl", "Treat"))
    ramp <- spatial_color_ramp_hex(list(color_palette = p))
    expect_length(ramp, 256L)
  }
})

test_that("External palette importer parses Coolors/hex/JSON, resolves RColorBrewer/HCL, and saves valid PK-1 pack", {
  p_cool <- ts_parse_hex_palette("https://coolors.co/264653-2a9d8f-e9c46a-f4a261-e76f51")
  expect_identical(p_cool$Imported, c("#264653", "#2A9D8F", "#E9C46A", "#F4A261", "#E76F51"))

  p_hex <- ts_parse_hex_palette("#e64b35, 4DBBD5 00a087")
  expect_identical(p_hex$Imported, c("#E64B35", "#4DBBD5", "#00A087"))

  p_rvec <- ts_parse_hex_palette('## [1] "#cd3122" "#f4c623" "#bee183" "#6c905e" "#2f533c" "#b8c9dc" "#2f7ab9"')
  expect_identical(p_rvec$Imported, c("#CD3122", "#F4C623", "#BEE183", "#6C905E", "#2F533C", "#B8C9DC", "#2F7AB9"))

  p_json <- ts_parse_hex_palette('{"CustomA": ["#112233", "#445566"]}')
  expect_identical(p_json$CustomA, c("#112233", "#445566"))

  cat_choices <- ts_catalogue_palette_choices()
  expect_true("brewer::Paired" %in% unname(cat_choices))
  br <- ts_resolve_catalogue_palette("brewer::Paired")
  expect_true(length(br$hex) >= 8L)
  expect_match(br$attribution, "RColorBrewer")

  tmp_packs <- tempfile("packs_ext_")
  dir.create(tmp_packs, recursive = TRUE)
  on.exit(unlink(tmp_packs, recursive = TRUE), add = TRUE)
  m_path <- ts_save_palette_pack(
    pack_id = "coolors_test",
    name = "Coolors Test",
    palettes = list(TealCoral = p_cool$Imported),
    attribution = "Coolors",
    license = "CC0-1.0",
    dir = tmp_packs
  )
  expect_true(file.exists(m_path))
  parsed_manifest <- jsonlite::fromJSON(m_path, simplifyVector = TRUE)
  expect_identical(parsed_manifest$type, "palette")
  expect_identical(parsed_manifest$id, "coolors_test")
  expect_identical(parsed_manifest$palettes$TealCoral, p_cool$Imported)

  app_src <- paste(
    c(
      readLines(file.path(ts_project_root(), "app.R"), warn = FALSE),
      readLines(file.path(ts_project_root(), "modules/session/mod_palette_pip.R"), warn = FALSE)
    ),
    collapse = "\n"
  )
  expect_match(app_src, "pip_import_palette_btn", fixed = TRUE)
  expect_match(app_src, "ts_catalogue_palette_choices", fixed = TRUE)
  expect_match(app_src, "spatial_shared_rv", fixed = TRUE)
  expect_match(app_src, "__tsPopoutPalette", fixed = TRUE)
  expect_match(app_src, "apply_global_plot_params", fixed = TRUE)
})

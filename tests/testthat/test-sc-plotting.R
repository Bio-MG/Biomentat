# =============================================================================
# test-sc-plotting.R — R/sc/sc_plotting.R
# =============================================================================
# 14ᵉ incrément de la dette de conventions : classer les `stop()` du fichier
# avec `errorCondition(<msg>, class = "sc_plotting_error")`.
#
# Portée : les 17 sites C10 de `R/sc/sc_plotting.R`. Le fichier n'expose
# QU'UNE fonction publique (`build_sc_viz_plot`), un **dispatcheur sur `type`** —
# pure (C2 interdit Shiny dans `R/`), donc appelable en R pur ⇒ la **classe est
# observable**, sans `testServer()`.
#
# ⚠️ Ce fichier est exigé par **C9** (aucun test éponyme n'existait) : il paie
# donc **deux fois** — C9 −1 et C10 −17.
#
# 🟢 **16 sites sur 17 sont joignables** — le meilleur ratio du chantier
# (§2bq 44 %, §2bw 50 %, §2bx 71 %). Seul le **201** ne l'est pas : il exige
# que `FindMarkers()` **réussisse** et rende **0 ligne**, ce qu'un objet
# dégénéré ne produit pas.
#
# ⚠️ ANTI-TRONCATURE (§2bn, §2bx.3) : **5** sites sont multi-arguments
# (63, 194, 200, 278, 284) ⇒ `paste0()` obligatoire. Les assertions portent sur
# le message **ENTIER**, pas sur un préfixe — une assertion-préfixe passerait
# même tronqué. Cas **200** : la queue du message est **interne à Seurat** donc
# volatile ; on assère le préfixe **et** une longueur strictement supérieure à
# celle du préfixe nu, ce qui **suffit** à détecter la troncature.
# =============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")     # %||%
# D2 M4 (2026-10-25) : R/plotting vit desormais dans l'arbre du paquet
# (tools/pkg_skeleton/R/) — charge via load_project_pkg() (cf. helper-source.R).
load_project_pkg()
source_project_file("tools/pkg_skeleton/R/sc_plotting.R")

skip_if_not_installed("Seurat")
# ⚠️ suppressWarnings() aussi : sinon « package … was built under R version
# 4.4.3 » (bruit d'environnement) compterait comme un WARN du test.
suppressWarnings(suppressPackageStartupMessages(library(Seurat)))

.viz_catch <- function(expr) {
  tryCatch({ expr; NULL },
           error = function(e) list(msg = conditionMessage(e), class = class(e)))
}

# Objet Seurat minimal : 3 gènes x n cellules, `seurat_clusters` + `orig.ident`.
# ⚠️ dgCMatrix directe : CreateSeuratObject() prévient sinon (« coercing to
# dgCMatrix ») à chaque appel et polluerait la sortie.
.viz_obj <- function(n = 6L, clusters = c("0", "1"), idents = "A") {
  skip_if_not_installed("Matrix")
  cnt <- Matrix::Matrix(matrix(1L, nrow = 3L, ncol = n,
                               dimnames = list(c("G1", "G2", "G3"),
                                               paste0("c", seq_len(n)))),
                        sparse = TRUE)
  md <- data.frame(row.names = paste0("c", seq_len(n)),
                   seurat_clusters = factor(rep(clusters, length.out = n)),
                   orig.ident      = rep(idents, length.out = n))
  SeuratObject::CreateSeuratObject(counts = cnt, meta.data = md)
}

.viz_expect <- function(e, msg) {
  expect_identical(e$msg, msg)
  expect_true("sc_plotting_error" %in% e$class)
}

# ---------------------------------------------------------------------------
# Verrou source : le fichier ne doit plus contribuer UN SEUL signalement C10.
# La détection est celle de la garde elle-même (jamais réimplémentée).
# ---------------------------------------------------------------------------
test_that("sc_plotting.R ne contribue aucun signalement C10 (verrou source)", {
  e <- new.env(parent = globalenv())
  sys.source(file.path(ts_project_root(), "tools/check_conventions.R"), envir = e)
  before <- length(e$.REPORT$warns)
  e$check_c10_error_style(file.path(ts_project_root(), "tools/pkg_skeleton/R/sc_plotting.R"))
  w <- e$.REPORT$warns
  n <- length(w) - before
  if (n > 0L) {
    lignes <- vapply(w[(before + 1L):length(w)], function(x) x$line, integer(1))
    cat("Sites C10 restants dans sc_plotting.R :",
        paste(sort(lignes), collapse = ", "), "\n")
  }
  expect_equal(n, 0L)
})

# ---------------------------------------------------------------------------
# « Aucun gène valide » — 6 branches partagent le même garde (73, 96, 111,
# 123, 131, 150) : un type différent, le même message entier.
# ---------------------------------------------------------------------------
test_that("branches à gènes : aucun gène valide (73, 96, 111, 123, 131, 150)", {
  obj <- .viz_obj()
  for (tp in c("feature", "violin", "stacked_violin", "ridge", "dot", "heatmap")) {
    e <- .viz_catch(build_sc_viz_plot(obj, list(type = tp, feat_sel = "NOPE")))
    .viz_expect(e, "Aucun gène valide")
  }
})

test_that("heatmap_hier : aucun gène valide sélectionné (258)", {
  obj <- .viz_obj()
  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "heatmap_hier", feat_sel = "NOPE")))
  .viz_expect(e, "Aucun gène valide sélectionné pour la heatmap")
})

test_that("correlation_matrix : au moins 2 gènes requis (172)", {
  obj <- .viz_obj()
  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "correlation_matrix",
                                              feat_sel = "G1")))   # 1 seul gène
  .viz_expect(e, "Au moins 2 gènes requis")
})

# ---------------------------------------------------------------------------
# Réductions — 63 et 278 : même message, deux branches ⚠️ MULTI-ARGUMENTS
# (le nom de la réduction est un 2ᵉ argument) ⇒ la queue « umap » est
# exactement ce que la troncature supprimerait.
# ---------------------------------------------------------------------------
test_that("dim / density_2d : réduction non calculée, message ENTIER (63, 278)", {
  obj <- .viz_obj()   # aucune réduction calculée ⇒ "umap" absent
  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "dim")))
  .viz_expect(e, "Réduction non calculée : umap")

  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "density_2d",
                                              density_gene = "G1")))
  .viz_expect(e, "Réduction non calculée : umap")
})

test_that("density_2d : aucun gène sélectionné (276)", {
  obj <- .viz_obj()
  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "density_2d")))
  .viz_expect(e, "Aucun gène sélectionné pour la densité")
})

# ---------------------------------------------------------------------------
# multi_sample (180)
# ---------------------------------------------------------------------------
test_that("multi_sample : au moins 2 échantillons requis (180)", {
  obj1 <- .viz_obj(n = 3L, clusters = "0")   # une seule orig.ident
  e <- .viz_catch(build_sc_viz_plot(obj1, list(type = "multi_sample")))
  .viz_expect(e, "Au moins 2 échantillons requis")
})

# ---------------------------------------------------------------------------
# Volcano — 189, 194, 200 ⚠️ 194 et 200 sont MULTI-ARGUMENTS
# ---------------------------------------------------------------------------
test_that("volcano : colonne de groupe introuvable (189)", {
  obj <- .viz_obj()
  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "volcano", group_by = "nope")))
  .viz_expect(e, "Colonne de groupe introuvable")
})

test_that("volcano : groupe 1 invalide, message ENTIER (194)", {
  obj <- .viz_obj()
  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "volcano",
                                              group_by = "seurat_clusters",
                                              volcano_group1 = "XX")))
  .viz_expect(e, "Groupe 1 invalide: XX")
})

test_that("volcano : échec de FindMarkers, message NON TRONQUÉ (200)", {
  obj <- .viz_obj()
  # ⚠️ La queue du message est INTERNE À SEURAT (volatile d'une version à
  # l'autre) ⇒ on n'assère pas sa valeur. En revanche la LONGUEUR, elle,
  # trahit la troncature : sans `paste0()`, `errorCondition()` ne garderait
  # que « FindMarkers: » (13 caractères), et rien de plus.
  e <- suppressWarnings(.viz_catch(
    build_sc_viz_plot(obj, list(type = "volcano", group_by = "seurat_clusters",
                                volcano_group1 = "0"))))
  expect_match(e$msg, "^FindMarkers: ")
  expect_gt(nchar(e$msg), nchar("FindMarkers: "))
  expect_true("sc_plotting_error" %in% e$class)
})

# ---------------------------------------------------------------------------
# 284 — le défaut du dispatcheur ⚠️ MULTI-ARGUMENTS
# ---------------------------------------------------------------------------
test_that("type inconnu : non supporté, message ENTIER (284)", {
  obj <- .viz_obj()
  e <- .viz_catch(build_sc_viz_plot(obj, list(type = "bogus")))
  .viz_expect(e, "Type de visualisation non supporté: bogus")
})

# ---------------------------------------------------------------------------
# Témoin nominal : la conversion ne doit pas casser le chemin heureux.
# ---------------------------------------------------------------------------
test_that("build_sc_viz_plot rend un ggplot sur le chemin nominal (dim)", {
  skip_if_not_installed("ggplot2")
  # `sc_plotting.R` appelle `ggtitle()`/`theme_*()` SANS préfixe (comme l'app,
  # qui attache ggplot2 dans global.R) ⇒ l'attacher ici aussi.
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))
  obj <- .viz_obj(n = 8L)
  # une réduction « umap » minimale, sinon la garde 63 légitimement l'erreur
  emb <- matrix(rnorm(16), nrow = 8L,
                dimnames = list(paste0("c", 1:8), c("umap_1", "umap_2")))
  obj[["umap"]] <- suppressWarnings(
    SeuratObject::CreateDimReducObject(embeddings = emb, key = "umap_"))
  p <- build_sc_viz_plot(obj, list(type = "dim", group_by = "seurat_clusters"))
  expect_s3_class(p, "ggplot")
})

test_that("BK-04 : ts_clip_quantile_limits() et clip_quantiles = TRUE dans FeaturePlot", {
  skip_if_not_installed("ggplot2")
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))
  x <- c(1:99, 10000)
  lim <- ts_clip_quantile_limits(x)
  expect_length(lim, 2L)
  expect_lt(lim[2L], 10000)
  expect_null(ts_clip_quantile_limits(c(5, 5, 5)))

  obj <- .viz_obj(n = 12L)
  obj <- suppressWarnings(Seurat::NormalizeData(obj, verbose = FALSE))
  emb <- matrix(rnorm(24), nrow = 12L,
                dimnames = list(colnames(obj), c("umap_1", "umap_2")))
  obj[["umap"]] <- suppressWarnings(
    SeuratObject::CreateDimReducObject(embeddings = emb, key = "umap_"))
  p <- suppressWarnings(build_sc_viz_plot(
    obj,
    list(type = "feature", feat_sel = rownames(obj)[1L], clip_quantiles = TRUE)
  ))
  expect_s3_class(p, "ggplot")
})

test_that("H-02 : sc_plot_raincloud() et build_sc_viz_plot(type = 'raincloud') avec ggridges + ggpubr", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggridges")
  skip_if_not_installed("ggpubr")
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))

  mat <- Matrix::Matrix(
    c(
      rpois(10, 1), rpois(10, 6), rpois(10, 14),
      rpois(10, 5), rpois(10, 5), rpois(10, 5)
    ),
    nrow = 2L, ncol = 30L, byrow = TRUE, sparse = TRUE
  )
  rownames(mat) <- c("G1", "G2")
  colnames(mat) <- paste0("C", seq_len(30L))
  obj <- SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(mat, sparse = TRUE))
  obj$seurat_clusters <- factor(rep(c("0", "1", "2"), each = 10L))
  obj <- suppressWarnings(Seurat::NormalizeData(obj, verbose = FALSE))

  p3 <- sc_plot_raincloud(obj, "G1", group.by = "seurat_clusters", show_stats = TRUE)
  expect_s3_class(p3, "ggplot")
  expect_no_error(suppressMessages(ggplot2::ggplot_build(p3)))

  p_nostat <- sc_plot_raincloud(obj, "G1", group.by = "seurat_clusters", show_stats = FALSE)
  expect_s3_class(p_nostat, "ggplot")
  expect_no_error(suppressMessages(ggplot2::ggplot_build(p_nostat)))

  obj2 <- obj[, obj$seurat_clusters %in% c("0", "2")]
  p2 <- sc_plot_raincloud(obj2, "G1", group.by = "seurat_clusters", show_stats = TRUE)
  expect_no_error(suppressMessages(ggplot2::ggplot_build(p2)))

  p_dispatch <- build_sc_viz_plot(
    obj,
    list(type = "raincloud", feat_sel = c("G1", "G2"), group_by = "seurat_clusters", raincloud_stats = TRUE)
  )
  expect_true(inherits(p_dispatch, "ggplot") || inherits(p_dispatch, "patchwork"))
})

test_that("H-09 : sc_prop_de_edger_binql() et sc_prop_de_plot() via edgeR::binQLFit", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("ggplot2")
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))

  # 6 samples (3 Ctrl, 3 Treat), T_cell strongly enriched in Treat, B_cell depleted
  mk <- function(s, cond, n_t, n_b, n_m) {
    data.frame(
      sample_id = rep(s, n_t + n_b + n_m),
      condition = rep(cond, n_t + n_b + n_m),
      cell_type = c(rep("T_cell", n_t), rep("B_cell", n_b), rep("Mono", n_m)),
      stringsAsFactors = FALSE
    )
  }
  meta_df <- rbind(
    mk("S1", "Ctrl", 20, 60, 20),
    mk("S2", "Ctrl", 22, 58, 20),
    mk("S3", "Ctrl", 18, 62, 20),
    mk("S4", "Treat", 65, 20, 15),
    mk("S5", "Treat", 62, 22, 16),
    mk("S6", "Treat", 68, 18, 14)
  )

  res <- sc_prop_de_edger_binql(
    meta_df = meta_df,
    sample_col = "sample_id",
    condition_col = "condition",
    cluster_col = "cell_type",
    target_cond = "Treat",
    ref_cond = "Ctrl"
  )
  expect_identical(res$engine, "edgeR::binQLFit/binQLFTest")
  expect_identical(res$n_samples, 6L)
  expect_true(all(c("cluster", "logOR", "OR", "F", "PValue", "FDR", "significant") %in% colnames(res$table)))
  t_row <- res$table[res$table$cluster == "T_cell", , drop = FALSE]
  b_row <- res$table[res$table$cluster == "B_cell", , drop = FALSE]
  expect_gt(t_row$logOR, 0.5)
  expect_lt(t_row$FDR, 0.05)
  expect_lt(b_row$logOR, -0.5)
  expect_lt(b_row$FDR, 0.05)

  p <- sc_prop_de_plot(res)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))

  expect_error(
    sc_prop_de_edger_binql(
      meta_df = meta_df[meta_df$sample_id %in% c("S1", "S4"), ],
      sample_col = "sample_id", condition_col = "condition", cluster_col = "cell_type",
      target_cond = "Treat", ref_cond = "Ctrl"
    ),
    class = "sc_prop_de_error"
  )
})

test_that("H-05 sc_plot_annotated_heatmap et build_sc_viz_plot heatmap_annotated fonctionnent", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")

  set.seed(123)
  mat <- matrix(rpois(120, lambda = 4), nrow = 6, ncol = 20,
                dimnames = list(paste0("G", 1:6), paste0("C", 1:20)))
  obj <- SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(mat, sparse = TRUE))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj$seurat_clusters <- factor(rep(c("0", "1"), each = 10))
  obj$condition <- rep(c("Ctrl", "Treat"), 10)

  ht <- sc_plot_annotated_heatmap(
    obj,
    features = paste0("G", 1:4),
    sort_by = "seurat_clusters",
    anno_vars = c("seurat_clusters", "condition"),
    max_cells = 16L
  )
  expect_s4_class(ht, "Heatmap")

  ht_drawn <- build_sc_viz_plot(
    obj,
    cfg = list(
      type = "heatmap_annotated",
      feat_sel = paste0("G", 1:4),
      group_by = "seurat_clusters",
      anno_hm_vars = c("seurat_clusters", "condition"),
      anno_hm_max_cells = 16L,
      anno_hm_cluster_rows = FALSE
    ),
    sc_palette = "default"
  )
  expect_s4_class(ht_drawn, "HeatmapList")

  expect_error(sc_plot_annotated_heatmap(list()), class = "sc_plotting_error")
})

test_that("H-04 sc_plot_nebulosa_density et build_sc_viz_plot nebulosa_kde fonctionnent", {
  skip_if_not_installed("Nebulosa")
  skip_if_not_installed("SeuratObject")

  pbmc <- SeuratObject::pbmc_small
  p1 <- sc_plot_nebulosa_density(pbmc, features = "MS4A1", reduction = "tsne", method = "wkde")
  expect_true(inherits(p1, "ggplot"))

  p2 <- build_sc_viz_plot(
    pbmc,
    cfg = list(
      type = "nebulosa_kde",
      feat_sel = c("MS4A1", "CD79A"),
      reduction = "tsne",
      nebulosa_joint = TRUE,
      nebulosa_method = "wkde",
      nebulosa_adjust = 1.0
    ),
    sc_palette = "viridis"
  )
  expect_true(inherits(p2, "ggplot") || inherits(p2, "patchwork"))

  p3 <- sc_plot_nebulosa_density(
    pbmc,
    features = c("MS4A1", "CD79A"),
    reduction = "tsne",
    palette = "manual",
    manual_gradient = list(low = "#30123B", mid = "#62FC6B", high = "#7A0403")
  )
  expect_true(inherits(p3, "patchwork") || inherits(p3, "ggplot"))

  expect_error(sc_plot_nebulosa_density(pbmc, features = "NO_SUCH_GENE"), class = "sc_plotting_error")
  expect_error(sc_plot_nebulosa_density(list(), features = "MS4A1"), class = "sc_plotting_error")
})

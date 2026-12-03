# =============================================================================
# tools/pkg_skeleton/R/bulk_signatures.R — Scores de SIGNATURES CELLULAIRES (MSigDB Hallmark,
# PROGENy, DoRothEA, RDS local) — roadmap Bulk V2, Milestone 3 (chantier Flux E).
# =============================================================================
# PRINCIPE : score des signatures par échantillon (réutilisation maximale du
# moteur M2 `compute_pathway_scores()` — ssgsea/gsva/zscore) ou decoupleR
# (ulm) s'il est installé. Les ressources sont LOCALES : msigdbr embarque ses
# données dans le package ; decoupleR::get_progeny()/get_dorothea() lisent les
# packages locaux du même écosystème ; RDS local = fichier fourni par
# l'utilisateur. AUCUN appel réseau à l'exécution (local-first).
#
# GARDE ABSOLU (mission §M3) : les scores de signatures sont RELATIFS —
# estimation d'abondance relative ne remplaçant PAS une quantification
# cytométrique. L'avertissement est porté par :
#   - le résultat (champ `disclaimer`, non effaçable),
#   - CHAQUE export (colonne `disclaimer`),
#   - l'UI (alerte permanente du module).
#
# Erreurs classées `bulk_signatures_error` (français, errorCondition, state).
# =============================================================================

#' Avertissement contractuel porté par le résultat, les figures et les exports
BULK_SIGNATURES_DISCLAIMER <- paste0(
  "Scores de signatures relatifs : estimation d'abondance relative ",
  "ne rempla\u00e7ant pas une quantification cytom\u00e9trique.")

#' Surface publique figée du domaine signatures (gel par test de freeze)
bulk_signatures_public_api <- function() {
  c("bulk_signatures_public_api",
    "bulk_signature_resources",
    "bulk_load_signatures",
    "bulk_score_signatures",
    "build_signature_scores_export",
    "score_cmap_connectivity")
}

#' Ressources de signatures disponibles (détection locale, jamais réseau)
#'
#' @return data.frame(resource, label, available, requires, description) —
#'   `available` reflète uniquement les packages LOCALEMENT installés.
bulk_signature_resources <- function() {
  has_msigdbr <- requireNamespace("msigdbr", quietly = TRUE)
  has_decoupler <- requireNamespace("decoupleR", quietly = TRUE)
  has_progeny <- has_decoupler && requireNamespace("progeny", quietly = TRUE)
  has_dorothea <- has_decoupler && requireNamespace("dorothea", quietly = TRUE)
  data.frame(
    resource   = c("hallmark", "progeny", "dorothea", "rds_local"),
    label      = c("MSigDB Hallmark", "PROGENy", "DoRothEA", "RDS local"),
    available  = c(has_msigdbr, has_progeny, has_dorothea, TRUE),
    requires   = c("msigdbr", "decoupleR + progeny", "decoupleR + dorothea", ""),
    description = c(
      "50 ensembles de gènes « hallmark » MSigDB (embarqués dans msigdbr).",
      "Pangénome d'activités de voies (14 voies).",
      "Réseau régulateur transcriptionnel (interactions TF -> cibles).",
      "Liste nommée de vecteurs de gènes, ou data.frame (colonnes signature, gene)."
    ),
    stringsAsFactors = FALSE
  )
}

#' Charger une ressource de signatures (LOCAL — assertion réseau sortant = 0)
#'
#' @param resource Une de bulk_signature_resources()$resource. Pour
#'   `rds_local`, voir `rds_path`.
#' @param organism "human" ou "mouse" (hallmark / progeny / dorothea).
#' @param rds_path Chemin d'un .rds local (resource = "rds_local") : liste
#'   nommée de vecteurs de gènes OU data.frame avec colonnes `signature`/`gene`.
#' @return Liste nommée (signature -> vecteur de gènes) — celle de DoRothEA est
#'   réduite aux interactions de confiance >= C (graded) par défaut.
bulk_load_signatures <- function(resource = "hallmark", organism = "human",
                                 rds_path = NULL) {
  res <- bulk_signature_resources()
  if (!resource %in% res$resource) {
    stop(errorCondition(sprintf(
      "bulk_load_signatures() : ressource '%s' inconnue (disponibles : %s).",
      resource, paste(res$resource, collapse = ", ")),
      class = "bulk_signatures_error", state = "invalid_input"))
  }
  avail <- res$available[res$resource == resource]
  if (!isTRUE(avail) && resource != "rds_local") {
    req_pkgs <- res$requires[res$resource == resource]
    stop(errorCondition(paste0(
      "bulk_load_signatures() : la ressource '", resource,
      "' n'est pas disponible localement (requis : ", req_pkgs,
      "). Installez le(s) package(s) — aucun t\u00e9l\u00e9chargement n'est effectu\u00e9."),
      class = "bulk_signatures_error", state = "missing_dependency"))
  }

  sets <- switch(resource,
    hallmark = {
      # Chargement MSigDB DELEGUE a bulk_gene_sets.R : `msigdbr::msigdbr()` n'est
      # appele qu'a UN SEUL endroit du depot (regle 3 — etendre, ne pas
      # dupliquer). Le catalogue y gere aussi les collections autres que
      # Hallmark, la traduction d'organisme et la normalisation NA -> NULL des
      # sous-collections. L'echec est retraduit dans la classe de CE domaine :
      # les appelants de bulk_load_signatures() n'ont rien a changer.
      tryCatch(
        bulk_load_gene_sets("msigdb_hallmark", organism),
        error = function(e) stop(errorCondition(paste0(
          "bulk_load_signatures() : msigdbr a \u00e9chou\u00e9 — ", conditionMessage(e)),
          class = "bulk_signatures_error", state = "compute_failed")))
    },
    progeny = {
      # PLOT-S6b — lecture LOCALE via bulk_gene_sets.R. `decoupleR::get_progeny()`
      # passe par OmnipathR (réseau) depuis decoupleR 2.12.0 et échoue sans lui :
      # mesuré le 2026-09-15 (« there is no package called 'OmnipathR' »). Le
      # modèle embarqué du paquet `progeny` est lu directement.
      tryCatch(
        bulk_load_gene_sets("progeny", organism),
        error = function(e) stop(errorCondition(paste0(
          "bulk_load_signatures() : PROGENy a \u00e9chou\u00e9 — ", conditionMessage(e)),
          class = "bulk_signatures_error", state = "compute_failed")))
    },
    dorothea = {
      # Idem : `dorothea::dorothea_hs` (local) plutôt que decoupleR/OmnipathR.
      tryCatch(
        bulk_load_gene_sets("dorothea", organism),
        error = function(e) stop(errorCondition(paste0(
          "bulk_load_signatures() : DoRothEA a \u00e9chou\u00e9 — ", conditionMessage(e)),
          class = "bulk_signatures_error", state = "compute_failed")))
    },
    rds_local = {
      if (is.null(rds_path) || !file.exists(rds_path)) {
        stop(errorCondition(
          "bulk_load_signatures() : fichier .rds local introuvable.",
          class = "bulk_signatures_error", state = "invalid_input"))
      }
      obj <- tryCatch(readRDS(rds_path), error = function(e) NULL)
      if (is.null(obj)) {
        stop(errorCondition("bulk_load_signatures() : lecture du .rds impossible.",
                            class = "bulk_signatures_error", state = "invalid_input"))
      }
      if (is.list(obj) && !is.data.frame(obj)) {
        out <- obj
      } else if (is.data.frame(obj) && all(c("signature", "gene") %in% colnames(obj))) {
        out <- split(as.character(obj$gene), as.character(obj$signature))
      } else {
        stop(errorCondition(paste0(
          "bulk_load_signatures() : le .rds doit \u00eatre une liste nomm\u00e9e de vecteurs ",
          "de g\u00e8nes ou un data.frame (colonnes signature, gene)."),
          class = "bulk_signatures_error", state = "invalid_input"))
      }
      out <- lapply(out, function(g) unique(as.character(g)))
      out[vapply(out, function(g) length(g) > 0L, logical(1))]
    }
  )

  if (length(sets) == 0L) {
    stop(errorCondition("bulk_load_signatures() : aucune signature charg\u00e9e.",
                        class = "bulk_signatures_error", state = "no_gene_sets"))
  }
  sets
}

#' Score des signatures par échantillon (avertissement relatif embarqué)
#'
#' Réutilise `compute_pathway_scores()` (moteur M2 : ssgsea / gsva / zscore,
#`  mêmes gardes — matrice transformée, identifiants nettoyés, porte de
#' recouvrement, BPPARAM discipliné) ou decoupleR::run_ulm si demandé et
#' installé. Le champ `disclaimer` est TOUJOURS présent dans le résultat.
#'
#' @param expr_matrix Matrice transformée (gènes x échantillons).
#' @param gene_sets Liste nommée de signatures (bulk_load_signatures()).
#' @param method "ssgsea", "gsva", "zscore" (moteur M2) ou "ulm_decoupleR".
#' @param ... Passé à compute_pathway_scores() (min_size, max_size,
#'   overlap_min, workers).
#' @return list(type = "bulk_signature_scores", status, analysis_id, method,
#'   resource (via attr), scores, gene_sets, qc, warnings, disclaimer,
#'   provenance, timestamp_utc) — même architecture que le contrat M2.
bulk_score_signatures <- function(expr_matrix, gene_sets, method = "ssgsea", ...) {
  if (!method %in% c("ssgsea", "gsva", "zscore", "ulm_decoupleR")) {
    stop(errorCondition(sprintf(
      "bulk_score_signatures() : méthode '%s' inconnue (ssgsea, gsva, zscore, ulm_decoupleR).",
      method),
      class = "bulk_signatures_error", state = "invalid_input"))
  }
  if (!is.list(gene_sets) || length(gene_sets) == 0L) {
    stop(errorCondition("bulk_score_signatures() : liste de signatures vide.",
                        class = "bulk_signatures_error", state = "invalid_input"))
  }

  if (identical(method, "ulm_decoupleR")) {
    if (!requireNamespace("decoupleR", quietly = TRUE)) {
      stop(errorCondition(paste0(
        "bulk_score_signatures() : le package 'decoupleR' est requis pour la méthode ulm ",
        "(BiocManager::install('decoupleR')) — sinon utilisez ssgsea/gsva/zscore."),
        class = "bulk_signatures_error", state = "missing_dependency"))
    }
    bulk_assert_transformed_matrix(expr_matrix, context = "scores de signatures")
    filt <- bulk_filter_gene_sets(
      gene_sets, rownames(expr_matrix),
      min_size = if (exists("TS_BULK_GSVA_MIN_SIZE", inherits = TRUE)) TS_BULK_GSVA_MIN_SIZE else 10L,
      max_size = if (exists("TS_BULK_GSVA_MAX_SIZE", inherits = TRUE)) TS_BULK_GSVA_MAX_SIZE else 500L,
      overlap_min = if (exists("TS_BULK_GSVA_OVERLAP_MIN", inherits = TRUE)) TS_BULK_GSVA_OVERLAP_MIN else 0.20)
    warnings <- character(0)
    if (nrow(filt$dropped) > 0L) {
      warnings <- c(warnings, sprintf(
        "%d signature(s) rejet\u00e9e(s) (recouvrement/taille) — voir qc$dropped.",
        nrow(filt$dropped)))
    }
    if (length(filt$sets) == 0L) {
      stop(errorCondition("bulk_score_signatures() : aucune signature ne survit aux filtres.",
                          class = "bulk_signatures_error", state = "no_gene_sets"))
    }
    net <- data.frame(
      source = rep(names(filt$sets), vapply(filt$sets, length, integer(1))),
      target = unlist(filt$sets, use.names = FALSE),
      weight = 1,
      stringsAsFactors = FALSE
    )
    # decoupleR convention (vérifiée dans intersect_regulons) : les FEATURES
    # (gènes) sont en ROWS de mat — on passe expr_matrix SANS transposition.
    scores_df <- tryCatch(
      decoupleR::run_ulm(mat = expr_matrix, net = net, .source = "source"),
      error = function(e) stop(errorCondition(paste0(
        "bulk_score_signatures() : decoupleR a échoué — ", conditionMessage(e)),
        class = "bulk_signatures_error", state = "compute_failed")))
    # run_ulm -> tibble (statistic, source, condition, score) : pivot en matrice
    if (is.null(scores_df) || !all(c("source", "condition", "score") %in% colnames(scores_df))) {
      stop(errorCondition("bulk_score_signatures() : format decoupleR inattendu.",
                          class = "bulk_signatures_error", state = "compute_failed"))
    }
    scores_wide <- reshape2::dcast(as.data.frame(scores_df), source ~ condition,
                                   value.var = "score", fun.aggregate = mean)
    if (nrow(scores_wide) == 0L || !all(colnames(expr_matrix) %in% colnames(scores_wide))) {
      stop(errorCondition("bulk_score_signatures() : format decoupleR inattendu.",
                          class = "bulk_signatures_error", state = "compute_failed"))
    }
    scores <- as.matrix(scores_wide[, -1, drop = FALSE])
    rownames(scores) <- as.character(scores_wide$source)
    scores <- scores[sort(rownames(scores)), colnames(expr_matrix), drop = FALSE]
    n_genes_matched <- length(unique(net$target))
    prov_method <- "decoupleR::run_ulm"
    filt_sets <- filt$sets
    dropped <- data.frame(set = character(0), n_genes = integer(0),
                          n_matched = integer(0), matched_fraction = numeric(0),
                          reason = character(0), stringsAsFactors = FALSE)
    qc <- list(n_input_sets = length(gene_sets), n_used_sets = length(filt$sets),
               dropped = dropped, n_genes_input = nrow(expr_matrix),
               n_genes_matched = n_genes_matched, n_samples = ncol(expr_matrix))
  } else {
    # Le moteur M2 relève des erreurs classées bulk_gsva_error — re-classées
    # dans CE domaine (même message, même state) pour un catch unique côté UI.
    engine_result <- tryCatch(
      compute_pathway_scores(expr_matrix, gene_sets, method = method, ...),
      error = function(e) {
        stop(errorCondition(conditionMessage(e),
                            class = "bulk_signatures_error",
                            state = e$state %||% "invalid_input"))
      })
    scores <- engine_result$scores
    warnings <- engine_result$warnings
    prov_method <- engine_result$provenance$method
    filt_sets <- engine_result$gene_sets
    qc <- engine_result$qc
  }

  provenance <- new_provenance_entry(
    analysis_id = "bulk-signature-scores",
    method      = prov_method,
    parameters  = list(method = method, n_signatures = nrow(scores),
                       disclaimer = BULK_SIGNATURES_DISCLAIMER),
    dataset     = expr_matrix,
    warnings    = warnings
  )

  list(
    type          = "bulk_signature_scores",
    status        = "valid",
    analysis_id   = "bulk-signature-scores",
    method        = method,
    scores        = scores,
    gene_sets     = filt_sets,
    qc            = qc,
    warnings      = warnings,
    disclaimer    = BULK_SIGNATURES_DISCLAIMER,
    provenance    = provenance,
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
}

#' Export plat des scores de signatures (une ligne par signature x échantillon)
#'
#' Comme le contrat M2, PLUS la colonne `disclaimer` portée par CHAQUE ligne
#' (garde §M3 — l'avertissement voyage avec les données exportées).
#'
#' @param result Résultat bulk_score_signatures().
#' @return data.frame(signature, sample, score, method, analysis_id, disclaimer).
build_signature_scores_export <- function(result) {
  if (!is.list(result) || !identical(result$type, "bulk_signature_scores")) {
    stop(errorCondition("build_signature_scores_export() : résultat de signatures invalide.",
                        class = "bulk_signatures_error", state = "invalid_input"))
  }
  s <- result$scores
  grid <- expand.grid(signature = rownames(s), sample = colnames(s),
                      stringsAsFactors = FALSE)
  grid$score    <- as.vector(s[cbind(match(grid$signature, rownames(s)),
                                     match(grid$sample, colnames(s)))])
  grid$method   <- result$method
  grid$analysis_id <- result$analysis_id
  grid$disclaimer <- result$disclaimer %||% BULK_SIGNATURES_DISCLAIMER
  grid[order(grid$signature, grid$sample), ]
}

#' Scoreur offline de connectivité CMAP / LINCS L1000 (BK-02)
#'
#' Calcule un score de connectivité basé sur les rangs (type Lamb et al. 2006 /
#' L1000 CMap) entre un profil différentiel observé et un pack hors-ligne de
#' signatures perturbateurs (`up` / `down`). Zéro appel réseau.
#'
#' @param de_stats Vecteur numérique nommé (noms = gènes, valeurs = stat/logFC
#'   triables) OU `data.frame` avec colonnes `gene` (ou rownames) et `logFC` / `stat`.
#' @param signatures_pack Liste de perturbateurs (`list(id, target, moa, up, down)`)
#'   OU `data.frame` avec colonnes `id`, `direction` (`"up"`/`"down"`), `gene`.
#' @param top_k Nombre maximal de gènes `up` et `down` de la signature requête
#'   retenus si `de_stats` dépasse `2 * top_k` (défaut 150, `NULL` = tout).
#' @return Liste `cmap_offline_result` (`table`, `qc`, `provenance`).
#' @export
score_cmap_connectivity <- function(de_stats, signatures_pack, top_k = 150L) {
  if (is.data.frame(de_stats)) {
    genes <- if ("gene" %in% colnames(de_stats)) {
      as.character(de_stats$gene)
    } else if ("feature" %in% colnames(de_stats)) {
      as.character(de_stats$feature)
    } else {
      rownames(de_stats)
    }
    val_col <- intersect(c("stat", "t", "logFC", "score"), colnames(de_stats))[1L]
    if (is.na(val_col) || is.null(genes)) {
      stop(errorCondition("score_cmap_connectivity() : de_stats doit contenir gene/rownames et stat/logFC.",
                          class = "bulk_signatures_error", state = "invalid_input"))
    }
    vec <- suppressWarnings(as.numeric(de_stats[[val_col]]))
    names(vec) <- genes
  } else if (is.numeric(de_stats) && !is.null(names(de_stats))) {
    vec <- de_stats
  } else {
    stop(errorCondition("score_cmap_connectivity() : de_stats doit être un vecteur nommé ou un data.frame.",
                        class = "bulk_signatures_error", state = "invalid_input"))
  }

  vec <- vec[is.finite(vec) & !is.na(names(vec)) & nzchar(names(vec))]
  vec <- vec[!duplicated(names(vec))]
  if (length(vec) < 4L) {
    stop(errorCondition("score_cmap_connectivity() : au moins 4 gènes finis requis dans de_stats.",
                        class = "bulk_signatures_error", state = "invalid_input"))
  }
  vec <- sort(vec, decreasing = TRUE)
  ranked_genes <- names(vec)
  n_total <- length(ranked_genes)

  if (is.data.frame(signatures_pack)) {
    req_cols <- c("id", "direction", "gene")
    if (!all(req_cols %in% colnames(signatures_pack))) {
      stop(errorCondition("score_cmap_connectivity() : signatures_pack data.frame requiert id, direction, gene.",
                          class = "bulk_signatures_error", state = "invalid_input"))
    }
    ids <- unique(as.character(signatures_pack$id))
    signatures_pack <- lapply(ids, function(pid) {
      sub <- signatures_pack[signatures_pack$id == pid, , drop = FALSE]
      dir_low <- tolower(as.character(sub$direction))
      list(
        id = pid,
        target = if ("target" %in% colnames(sub)) as.character(sub$target[1L]) else NA_character_,
        moa = if ("moa" %in% colnames(sub)) as.character(sub$moa[1L]) else NA_character_,
        up = unique(as.character(sub$gene[dir_low == "up"])),
        down = unique(as.character(sub$gene[dir_low == "down"]))
      )
    })
  }
  if (!is.list(signatures_pack) || length(signatures_pack) == 0L) {
    stop(errorCondition("score_cmap_connectivity() : signatures_pack non vide requis.",
                        class = "bulk_signatures_error", state = "no_gene_sets"))
  }

  .ks_es <- function(hit_ranks, n) {
    t_len <- length(hit_ranks)
    if (t_len == 0L || t_len >= n) return(0)
    r_sorted <- sort(hit_ranks)
    j <- seq_len(t_len)
    a <- max(j / t_len - r_sorted / n)
    b <- max(r_sorted / n - (j - 1) / t_len)
    if (a > b) a else -b
  }

  rows <- lapply(signatures_pack, function(sig) {
    pid <- as.character(sig$id %||% "unknown")
    up_g <- intersect(as.character(sig$up %||% character(0)), ranked_genes)
    dn_g <- intersect(as.character(sig$down %||% character(0)), ranked_genes)
    if (!is.null(top_k) && is.finite(top_k) && top_k > 0L) {
      up_g <- utils::head(up_g, as.integer(top_k))
      dn_g <- utils::head(dn_g, as.integer(top_k))
    }
    r_up <- match(up_g, ranked_genes)
    r_dn <- match(dn_g, ranked_genes)
    es_up <- .ks_es(r_up, n_total)
    es_dn <- .ks_es(r_dn, n_total)
    # Connectivité signée : +1 si up en haut & down en bas (mimic),
    # -1 si up en bas & down en haut (reversal).
    raw_conn <- if (sign(es_up) == sign(es_dn) && es_up != 0) 0 else (es_up - es_dn) / 2
    raw_conn <- max(-1, min(1, raw_conn))
    direction <- if (raw_conn <= -0.1) "reverses" else if (raw_conn >= 0.1) "mimics" else "neutral"
    data.frame(
      id = pid,
      target = as.character(sig$target %||% NA_character_),
      moa = as.character(sig$moa %||% NA_character_),
      n_up_overlap = length(up_g),
      n_down_overlap = length(dn_g),
      es_up = es_up,
      es_down = es_dn,
      connectivity_score = raw_conn,
      direction = direction,
      stringsAsFactors = FALSE
    )
  })
  tbl <- do.call(rbind, rows)
  tbl <- tbl[order(tbl$connectivity_score, -tbl$n_up_overlap - tbl$n_down_overlap), , drop = FALSE]
  rownames(tbl) <- NULL

  prov <- new_provenance_entry(
    analysis_id = "bulk-cmap-offline",
    method = "cmap_ks_rank_connectivity_offline",
    parameters = list(n_ranked_genes = n_total, n_signatures = nrow(tbl),
                       top_k = top_k, offline = TRUE),
    dataset = vec
  )

  list(
    type = "cmap_offline_result",
    table = tbl,
    qc = list(n_ranked_genes = as.integer(n_total),
              n_signatures = as.integer(nrow(tbl)),
              offline = TRUE),
    provenance = prov
  )
}

#' Pack integre de signatures de perturbateurs de reference (hors-ligne)
#'
#' Fournit un jeu de 12 signatures consensus (medicaments / modulateurs de voies)
#' pret a l'emploi pour le scoreur CMAP hors-ligne lorsqu'aucun fichier externe
#' n'est fourni.
#'
#' @return Liste de signatures compatible avec `score_cmap_connectivity()`.
.cmap_builtin_perturbagen_pack <- function() {
  list(
    list(id = "Dexamethasone", target = "NR3C1", moa = "Glucocorticoid receptor agonist",
         up = c("FKBP5", "TSC22D3", "DUSP1", "PER1", "SGK1", "ERRFI1", "ZBTB16", "NFKBIA", "CEBPD", "KLF9", "DDIT4", "PDK4"),
         down = c("IL6", "IL1B", "TNF", "CCL2", "CXCL8", "PTGS2", "MMP1", "MMP3", "VCAM1", "ICAM1", "SELE", "NFKB1")),
    list(id = "Sirolimus (Rapamycin)", target = "MTOR", moa = "mTOR inhibitor",
         up = c("DDIT4", "SQSTM1", "MAP1LC3B", "BECN1", "ULK1", "FOXO3", "CDKN1B", "SESN2", "TXNIP", "GABARAPL1"),
         down = c("MYC", "CCND1", "CDK4", "EIF4EBP1", "RPS6KB1", "HIF1A", "VEGFA", "LDHA", "HK2", "FASN")),
    list(id = "Vorinostat (SAHA)", target = "HDAC1/2/3/6", moa = "HDAC inhibitor",
         up = c("CDKN1A", "GADD45A", "BTG2", "TXNIP", "RHOB", "HIST1H1C", "DDIT3", "PMAIP1", "BAX", "FAS"),
         down = c("MYC", "CCNA2", "CCNB1", "CDK1", "AURKA", "BIRC5", "TOP2A", "TYMS", "E2F1", "EZH2")),
    list(id = "Metformin", target = "PRKAA1 / Complex I", moa = "AMPK activator",
         up = c("PRKAA1", "DDIT4", "SESN2", "PPARGC1A", "FOXO3", "TXNIP", "GDF15", "ATF4", "SLC2A4", "CDKN1A"),
         down = c("SREBF1", "FASN", "ACACA", "SCD", "HMGCR", "MTOR", "CCND1", "MYC", "IL6", "NFKB1")),
    list(id = "Bortezomib", target = "PSMB5", moa = "Proteasome inhibitor",
         up = c("HSPA1A", "HSPA1B", "HSP90AA1", "DNAJB1", "DDIT3", "ATF3", "ATF4", "PMAIP1", "CDKN1A", "HMOX1", "SQSTM1"),
         down = c("MYC", "CCND1", "NFKBIA", "BCL2", "BIRC5", "TOP2A", "MKI67", "CDK1", "PCNA", "MCM2")),
    list(id = "Doxorubicin", target = "TOP2A", moa = "Topoisomerase II inhibitor / DNA damage",
         up = c("CDKN1A", "MDM2", "GADD45A", "BAX", "BBC3", "PMAIP1", "FAS", "TP53I3", "BTG2", "DDB2", "RRM2B"),
         down = c("TOP2A", "BIRC5", "CCNB1", "CDK1", "MKI67", "AURKB", "PLK1", "E2F1", "CDC20", "CENPA")),
    list(id = "Tamoxifen", target = "ESR1", moa = "Estrogen receptor modulator",
         up = c("CDKN1A", "CDKN1B", "BTG2", "GADD45A", "FOXO3", "TGFB1", "KLF4", "NFKBIA"),
         down = c("TFF1", "GREB1", "PGR", "ESR1", "CCND1", "MYC", "E2F1", "MKI67", "TOP2A", "BIRC5")),
    list(id = "Imatinib", target = "ABL1 / KIT / PDGFR", moa = "Tyrosine kinase inhibitor",
         up = c("CDKN1B", "FOXO3", "BCL2L11", "GADD45A", "DUSP1", "KLF4", "ID2"),
         down = c("MYC", "CCND1", "STAT5A", "BIRC5", "MCL1", "BCL2L1", "CDK4", "TYMS", "HK2", "SLC2A1")),
    list(id = "Gefitinib", target = "EGFR", moa = "EGFR tyrosine kinase inhibitor",
         up = c("CDKN1B", "FOXO3", "DUSP6", "ERRFI1", "BCL2L11", "CDH1", "KRT19"),
         down = c("MYC", "CCND1", "FOS", "JUN", "EGR1", "DUSP4", "VEGFA", "MMP9", "SNAI2", "VIM")),
    list(id = "LY-294002", target = "PIK3CA/B/D", moa = "PI3K inhibitor",
         up = c("FOXO1", "FOXO3", "CDKN1B", "BCL2L11", "TXNIP", "SOD2", "CAT", "GADD45A"),
         down = c("AKT1", "CCND1", "MYC", "SLC2A1", "HK2", "LDHA", "VEGFA", "BIRC5", "MCL1", "MDM2")),
    list(id = "IFNA2 / IFN-I", target = "IFNAR1/2", moa = "Type I Interferon agonist",
         up = c("ISG15", "MX1", "OAS1", "IFIT1", "IFIT3", "STAT1", "IRF7", "IFI44L", "CXCL10", "RSAD2", "BST2", "B2M"),
         down = c("CCND1", "MYC", "TOP2A", "MKI67", "CDK1", "E2F1", "FASN", "SREBF1")),
    list(id = "TNF / NF-kB stimulus", target = "TNFRSF1A", moa = "Pro-inflammatory NF-kB activator",
         up = c("NFKBIA", "TNFAIP3", "CCL2", "CXCL8", "IL6", "ICAM1", "VCAM1", "SELE", "PTGS2", "MMP9", "RELB", "BIRC3"),
         down = c("CDH1", "PPARG", "KLF4", "FOXO1", "ID1", "BMP4", "IGF1", "COL1A1"))
  )
}


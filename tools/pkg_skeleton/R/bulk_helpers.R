# =============================================================================
# helpers_bulk.R — Bulk RNA-seq differential expression engine + plots
# =============================================================================
# Extracted from global.R (refactor, session post-v1.0 Bulk) — pure functions
# used by the mod_bulk_* family (mod_bulk_filter.R, mod_bulk_de.R,
# mod_bulk_report.R). No Shiny reactivity here.
#
# Contents:
#   - Filtering        : filter_bulk_counts()
#   - DESeq2 engine     : build_dds(), check_design_confounding(),
#                         validate_bulk_design(), extract_deseq2_contrast()
#   - Fallback engines  : run_edger_de(), run_limma_voom_de(),
#                         run_bulk_de_dispatch(), .normalize_de_cols()
#   - Plots             : get_vst_matrix(), plot_bulk_pca(), plot_volcano_bulk(),
#                         plot_ma_bulk(), plot_heatmap_bulk(),
#                         plot_sample_correlation_heatmap()
#   - DT tables         : build_de_results_dt()
#
# Pathway enrichment (ORA/GSEA) is shared with single-cell — see
# helpers_pathway.R, NOT duplicated here even though it's used by
# mod_bulk_pathways.R too.
# Depends on: DESeq2/edgeR/limma (one of, checked via has_deseq2/has_edger/
# has_limma flags set in global.R), ComplexHeatmap (optional, ggplot fallback),
# ggplot2, dplyr.
# =============================================================================







#' Filter low-count genes from a bulk counts matrix

#'

#' @param counts_matrix Numeric matrix, genes in rows, samples in columns.

#' @param min_count Minimum total count across all samples to keep a gene.

#' @param min_samples Minimum number of samples reaching `min_count_per_sample`.

#' @param min_count_per_sample Per-sample count threshold used with `min_samples`.

#' @return Filtered numeric matrix (same column order, fewer rows).

filter_bulk_counts <- function(counts_matrix, min_count = 10,

                                min_samples = 1, min_count_per_sample = 1) {

  keep_total <- rowSums(counts_matrix, na.rm = TRUE) >= min_count

  keep_n     <- rowSums(counts_matrix >= min_count_per_sample, na.rm = TRUE) >= min_samples

  out <- counts_matrix[keep_total & keep_n, , drop = FALSE]

  if (nrow(out) == 0) stop(errorCondition("Aucun gène ne passe le filtre — seuils trop stricts.", class = "bulk_de_error"))

  out

}



#' Build a DESeqDataSet and (optionally) fit DESeq()

#'

#' @param counts_matrix Integer-like counts matrix (genes x samples).

#' @param metadata Sample metadata; rownames must match colnames(counts_matrix).

#' @param design_formula Character, e.g. "~ condition" or "~ batch + condition".

#' @param run_deseq Logical — if FALSE, returns the unfit DDS (used for blind VST).

#' @return A DESeqDataSet (fit or unfit depending on `run_deseq`).

build_dds <- function(counts_matrix, metadata, design_formula = "~ condition",

                       run_deseq = TRUE, allow_non_integer = FALSE,
                       ref_col = NULL, ref_level = NULL) {

  if (!requireNamespace("DESeq2", quietly = TRUE)) {

    stop(errorCondition("Le package 'DESeq2' est requis pour cette analyse.", class = "bulk_de_error"))

  }

  common <- intersect(colnames(counts_matrix), rownames(metadata))

  if (length(common) < 2) {

    stop(errorCondition("Moins de 2 échantillons communs entre la matrice de counts et les métadonnées.", class = "bulk_de_error"))

  }

  counts_matrix <- counts_matrix[, common, drop = FALSE]

  metadata      <- metadata[common, , drop = FALSE]



  # Convert character design columns to factor explicitly, BEFORE

  # DESeqDataSetFromMatrix — silences the "converting to factors" warning

  # and gives us control over level ordering (first level = reference).

  design_terms <- all.vars(stats::as.formula(design_formula))

  for (term in design_terms) {

    if (term %in% colnames(metadata) && is.character(metadata[[term]])) {

      metadata[[term]] <- factor(metadata[[term]])

    }

  }

  # D2 (2026-12-20): enforce user-declared reference level before DESeqDataSetFromMatrix()
  # so factor order never depends on alphabetical sorting (e.g., "CoV2" before "mock").
  if (!is.null(ref_col) && !is.null(ref_level) &&
      length(ref_col) >= 1L && length(ref_level) >= 1L &&
      nzchar(as.character(ref_col)[1L]) && nzchar(as.character(ref_level)[1L])) {
    rc <- as.character(ref_col)[1L]
    rl <- as.character(ref_level)[1L]
    if (rc %in% colnames(metadata)) {
      if (!is.factor(metadata[[rc]])) metadata[[rc]] <- factor(metadata[[rc]])
      if (rl %in% levels(metadata[[rc]])) {
        metadata[[rc]] <- stats::relevel(metadata[[rc]], ref = rl)
      }
    }
  }



  if (any(counts_matrix < 0, na.rm = TRUE)) {

    stop(errorCondition("La matrice de counts contient des valeurs négatives — DESeq2 requiert des counts bruts.", class = "bulk_de_error"))

  }

  # PLOT-S6c (P0, audit §2an) — GARDE DE COUNTS ENFIN CÂBLÉE SUR LE CHEMIN DE.
  # Avant : build_dds() arrondissait les valeurs non entières avec un simple
  # warning, et les branches edgeR/limma le faisaient SANS aucun avertissement
  # (`DGEList(counts = round(...))`) : les chiffres analysés n'étaient plus
  # ceux fournis. La garde canonique du dépôt (domaine correction de batch)
  # refuse désormais par défaut ; l'arrondi reste possible mais doit être
  # DÉCLARÉ (allow_non_integer = TRUE) — et il est alors annoncé ci-dessous.
  bulk_assert_raw_counts(counts_matrix, "analyse différentielle (counts)",
                         allow_non_integer = allow_non_integer)

  if (any(counts_matrix != round(counts_matrix), na.rm = TRUE)) {

    warning("Valeurs non-entières détectées — arrondi automatique (DESeq2 requiert des counts entiers).")

    counts_matrix <- round(counts_matrix)

  }



  dds <- DESeq2::DESeqDataSetFromMatrix(

    countData = counts_matrix,

    colData   = metadata,

    design    = stats::as.formula(design_formula)

  )

  if (run_deseq) {
    # FIX (audit GUI 2026-11-22, vérification V4) : sur les matrices éparses la
    # méthode ratio par défaut de estimateSizeFactors échoue DÈS DESeq()
    # ("every gene contains at least one zero") — même famille que le repli
    # poscounts déjà posé dans mod_bulk_filter.R. On pré-estime les facteurs de
    # taille ICI (repli poscounts si besoin) : DESeq() les détecte et saute
    # sa propre estimation (comportement documenté DESeq2).
    dds <- tryCatch(
      DESeq2::estimateSizeFactors(dds),
      error = function(e) DESeq2::estimateSizeFactors(dds, type = "poscounts")
    )
    dds <- DESeq2::DESeq(dds, quiet = TRUE)
  }

  dds

}



# CHRYSALIS PHASE — canonical guards MOVED to R/core/validation.R.
# This file NO LONGER defines check_design_confounding / validate_bulk_design.
# They are re-exported here via a thin shim that sources the canonical file
# on demand, avoiding a 15+ line duplication that would trip
# tests/testthat/test-check_duplication.R. In production app.R already
# sourced validation.R BEFORE this file, so the shim is a no-op.
# D2 M5 lot 5 : validation.R vit desormais DANS l'arbre du paquet (meme
# namespace que ce fichier) — sous load_project_pkg() les deux symboles se
# resolvent dans le namespace et le shim reste un no-op ; les candidats
# suivent le nouveau chemin pour les chargements globalenv tardifs.
if (!exists("check_design_confounding", envir = .GlobalEnv) ||
    !exists("validate_bulk_design", envir = .GlobalEnv)) {
  # Resolve project root relative to this file's location (works both in app.R
  # and when test-bulk-helpers.R sources this file directly via helper-source.R)
  # D2 M5 lot 3 : le fichier vit desormais dans tools/pkg_skeleton/R/ — TROIS
  # dirname() pour remonter a la racine projet (etait : deux, chemin R/bulk/).
  .bulk_helpers_validation_candidates <- c(
    "tools/pkg_skeleton/R/validation.R",
    file.path(dirname(dirname(dirname(normalizePath("tools/pkg_skeleton/R/bulk_helpers.R", mustWork = FALSE)))), "tools", "pkg_skeleton", "R", "validation.R"),
    file.path(getwd(), "tools", "pkg_skeleton", "R", "validation.R")
  )
  for (.p in .bulk_helpers_validation_candidates) {
    if (file.exists(.p)) { source(.p, local = FALSE); break }
  }
}



#' Extract a (shrunk) contrast result table from a fitted DESeqDataSet

#'

#' @param dds Fitted DESeqDataSet (post-DESeq()).

#' @param condition_col Column name used for the contrast.

#' @param group_target Numerator level ("treatment").

#' @param group_ref Denominator level ("reference").

#' @param shrink Apply apeglm/normal LFC shrinkage when possible.

#' @param alpha Significance threshold passed to results().

#' @param p_adjust_method Méthode de correction pour tests multiples ("BH",
#'   "BY", "bonferroni", "holm", ... — voir stats::p.adjust.methods).
#'   Défaut "BH" : comportement historique strictement inchangé.

#' @return data.frame: gene, baseMean, log2FoldChange, pvalue, padj, ...

extract_deseq2_contrast <- function(dds, condition_col, group_target, group_ref,

                                     shrink = TRUE, alpha = 0.05,
                                     p_adjust_method = "BH") {

  # STAT-Q1 : la correction pour tests multiples est appliquée ICI, par
  # results(). Conséquence voulue : re-appeler cette fonction sur un dds DÉJÀ
  # ajusté suffit à recalculer padj avec une autre méthode SANS relancer
  # DESeq() — c'est le mécanisme du recalcul « live » de l'onglet DE.
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)

  contrast_vec <- c(condition_col, group_target, group_ref)

  res <- DESeq2::results(dds, contrast = contrast_vec, alpha = alpha,
                         pAdjustMethod = p_adjust_method)



  shrunk <- FALSE

  shrink_method <- NA_character_

  shrink_reason <- NA_character_

  shrink_error  <- NULL

  if (shrink) {

    coef_name_raw <- paste0(condition_col, "_", group_target, "_vs_", group_ref)
    coef_name_san <- paste0(make.names(condition_col), "_",
                            make.names(group_target), "_vs_",
                            make.names(group_ref))

    avail_coefs  <- DESeq2::resultsNames(dds)

    coef_name <- if (coef_name_raw %in% avail_coefs) {
      coef_name_raw
    } else if (coef_name_san %in% avail_coefs) {
      coef_name_san
    } else {
      coef_name_raw
    }

    use_coef     <- coef_name %in% avail_coefs

    shrink_method <- if (use_coef) "apeglm" else "normal"

    if (!use_coef) {
      message(sprintf(
        "DESeq2 lfcShrink: coef '%s' not in resultsNames(dds) [%s]; falling back to type='normal'.",
        coef_name_raw, paste(avail_coefs, collapse = ", ")
      ))
    }

    # ── Le shrinker est une DÉPENDANCE OPTIONNELLE ─────────────────────────
    # `apeglm` n'est PAS requis par DESeq2 : il est SUGGÉRÉ, donc absent d'une
    # installation minimale. MESURÉ sur cet hôte : `apeglm` et `ashr` ne sont PAS
    # installés (alors qu'ils sont listés dans renv.lock — l'écart d'herméticité
    # connu). La branche `coef_name %in% avail_coefs`, celle normalmente prise
    # pour un design `~condition`, demande `type = "apeglm"` : sans le paquet,
    # elle échouait et retombait SILENCIEUSEMENT sur le résultat non-shrunk.
    #
    # ⚠️ PAS DE SUBSTITUTION par `type = "normal"`. Le shrinkage "normal" de
    # DESeq2 ne demande aucun paquet, donc l'utiliser ici ferait MARCHER la case
    # à cocher... en changeant l'estimateur que l'utilisateur a demandé. L'UI
    # annonce « apeglm » ; substituer en silence est exactement la même
    # malhonnêteté que le repli silencieux. Donc : pas de paquet, pas de
    # substitution, un AVERTISSEMENT nomme le paquet, et `shrunk = FALSE`.
    if (use_coef && !requireNamespace("apeglm", quietly = TRUE)) {

      shrink_reason <- sprintf(paste0("le paquet optionnel 'apeglm' n'est pas installe : ",

                                       "les log2FoldChange affiches sont ceux de results(), ",

                                       "NON retrecis. Installez-le avec ",

                                       "BiocManager::install('apeglm'), ou decochez 'Shrinkage LFC'."))

    } else {

      out <- tryCatch({

        if (use_coef) {

          DESeq2::lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

        } else {

          DESeq2::lfcShrink(dds, contrast = contrast_vec, res = res, type = "normal", quiet = TRUE)

        }

      }, error = function(e) { shrink_error <<- e; NULL })

      if (!is.null(out)) {

        res <- out

        shrunk <- TRUE

      } else {

        shrink_reason <- sprintf(paste0("le shrinkage '%s' a echoue : ",

                                         "les log2FoldChange affiches sont ceux de results(), ",

                                         "NON retrecis. Motif : %s"),

                                 shrink_method, conditionMessage(shrink_error %||% "erreur inconnue"))

      }

    }

  }

  # ⚠️ L'AVERTISSEMENT EST LA CORRECTION. Le tableau reste renvoyé — un resultat

  # non-retreci plus un avertissement est le bon resultat ; seul le SILENCE etait

  # faux. `shrunk` est un ATTRIBUT, pas une colonne : une colonne par ligne

  # mentirait (un seul appel, un seul appel possible) et fuirait dans write.csv().

  if (shrink && !shrunk) {

    warning(sprintf("Shrinkage LFC non applique : %s", shrink_reason), call. = FALSE)

  }

  attr(res, "shrunk")         <- shrunk

  attr(res, "shrunk_method")  <- if (shrunk) shrink_method else NA_character_

  attr(res, "shrunk_reason")  <- if (shrunk) NA_character_ else shrink_reason

  out <- as.data.frame(res)

  out$gene <- rownames(out)

  out <- out[order(out$padj), ]

  rownames(out) <- NULL

  # ⚠️ Les attributs sont reportes sur l'objet RENVOYE, pas poses sur `res` :

  # `as.data.frame()` ne les propage pas. Les poser sur `res` donnerait un tableau

  # corrige mais un drapeau absent — c'est-à-dire exactement le défaut que ce

  # lot corrige, reintroduit trois lignes plus bas.

  attr(out, "shrunk")        <- shrunk

  attr(out, "shrunk_method") <- if (shrunk) shrink_method else NA_character_

  attr(out, "shrunk_reason") <- if (shrunk) NA_character_ else shrink_reason

  out

}

#' The SHRINKAGE state of a differential result, as three bounded scalars.
#'
#' @description
#' `extract_deseq2_contrast()` already records what it did to the
#' log2FoldChange column, in three attributes on the frame it returns:
#' `shrunk`, `shrunk_method` and `shrunk_reason` (see above). Nothing published
#' them, so a consumer of a DE result could read a significance COUNT without
#' knowing whether the LFCs behind it were shrunk — and the two are not
#' interchangeable readings of the same column.
#'
#' This function turns those attributes into the smallest honest answer:
#'
#' \describe{
#'   \item{`shrunk`}{`TRUE`/`FALSE` — the published LFCs are shrunk. `NULL`
#'     when the engine has no shrinkage step at all.}
#'   \item{`shrink_requested`}{`TRUE` when shrinkage was asked for, `FALSE` when
#'     the user left the box unticked.}
#'   \item{`shrink_method`}{`"apeglm"` / `"normal"` when something was applied,
#'     `NULL` otherwise.}
#' }
#'
#' 🔴 `shrunk = FALSE` alone is NOT enough, and that is the reason this function
#' exists. Three different situations all yield `shrunk = FALSE`:
#'
#'   1. the user unticked the box — nothing was asked, nothing is wrong;
#'   2. the box was ticked, the package was missing, so the table fell back to
#'      raw MLE log2FC **and warned** (the normal path for a `~condition` design
#'      when `apeglm` is absent);
#'   3. the box was ticked and `lfcShrink()` raised.
#'
#' `shrink_requested` separates them, and it is derived from `shrunk_reason`
#' because that is the one field the code fills on EVERY failure path and
#' leaves `NA` only when the `if (shrink)` block never ran.
#'
#' 🔴 ABSENT IS NOT FALSE, and this is the property most likely to be got wrong.
#' The edgeR and limma frames carry NO `shrunk` attribute, because neither
#' engine shrinks. Reporting `FALSE` there would assert "we tried and did not
#' shrink"; the truth is "there is no such step here". So a result without the
#' attribute yields three `NULL`s, never a `FALSE`.
#'
#' @param res A DE result (data.frame), or `NULL`.
#' @return A named list of three atomic scalars; `NULL` where not applicable.
#' @noRd
bulk_de_shrinkage_state <- function(res) {

  out <- list(shrunk = NULL, shrink_requested = NULL, shrink_method = NULL)

  if (is.null(res)) return(out)

  # Only DESeq2 sets the attribute. edgeR/limma must read as "not applicable".
  shrunk <- attr(res, "shrunk")

  if (is.null(shrunk)) return(out)

  reason <- attr(res, "shrunk_reason")

  # NA / absent => the `if (shrink)` block never ran => nothing was requested.
  has_reason <- !is.null(reason) && length(reason) == 1L && !is.na(reason)

  out$shrunk           <- isTRUE(shrunk)

  out$shrink_requested <- isTRUE(shrunk) || has_reason

  if (isTRUE(shrunk)) {

    method <- attr(res, "shrunk_method")

    if (!is.null(method) && length(method) == 1L && !is.na(method)) {

      out$shrink_method <- as.character(method)

    }

  }

  out

}



#' Build the edgeR contrast vector for "group_target vs group_ref"
#'
#' The design is always `~ grp_keep` (+ optional covariates), so a level is
#' either a column named `grp_keep<level>` or — when it is the FIRST level —
#' the intercept, which has no column. Both cases are handled: a level sitting
#' on the intercept simply contributes 0 to the contrast, and the other one
#' carries the sign.
#'
#' @param design Model matrix (from `stats::model.matrix(~ grp_keep, ...)`).
#' @param group_target Character, target level.
#' @param group_ref Character, reference level.
#' @return Numeric vector of length `ncol(design)`.
.edger_contrast_vector <- function(design, group_target, group_ref) {
  nm <- colnames(design)
  .find_level_col <- function(level) {
    cand <- c(make.names(paste0("grp_keep", level)), paste0("grp_keep", level))
    for (c in cand) {
      hit <- which(nm == c)
      if (length(hit) == 1L) return(hit)
    }
    NA_integer_
  }
  i_target <- .find_level_col(group_target)
  i_ref    <- .find_level_col(group_ref)
  if (is.na(i_target) && is.na(i_ref)) {
    stop(errorCondition(
      sprintf("Contraste edgeR introuvable : '%s' / '%s' absents des colonnes du design (%s).",
              group_target, group_ref, paste(nm, collapse = ", ")),
      class = "bulk_de_error", state = "invalid_contrast"))
  }
  v <- rep(0, ncol(design))
  if (!is.na(i_target)) v[i_target] <- v[i_target] + 1
  if (!is.na(i_ref))    v[i_ref]    <- v[i_ref]    - 1
  if (all(v == 0)) {
    stop(errorCondition(
      sprintf("Contraste edgeR nul : '%s' et '%s' désignent le même niveau.", group_target, group_ref),
      class = "bulk_de_error", state = "invalid_contrast"))
  }
  v
}

#' edgeR fallback differential expression (2-group comparison)
#'
#' @param fixed_dispersion Optional numeric scalar > 0. When supplied, the model
#'   is fitted with this dispersion IMPOSED instead of estimated
#'   (`glmFit(dispersion = ...)` + `glmLRT(contrast = ...)`), and ALL levels of
#'   `condition_col` are kept in the design instead of only the two compared
#'   groups. This is the "no-replicate exploratory mode": it exists because a
#'   saturated design (`n <= p`, see `design_saturation()`) has no residual
#'   degrees of freedom, so `estimateDisp()` returns NA and `glmQLFit()` dies.
#'   The resulting p-values are conditional on the dispersion the caller chose —
#'   they are NOT inferential. Measured 2026-09-17 on 4 samples x 4 conditions:
#'   the same data gives 1197 / 2 / 0 genes at FDR<0.05 for BCV 0.1 / 0.4 / 0.8.
run_edger_de <- function(counts_matrix, metadata, condition_col, group_target, group_ref,
                         covariates = character(0), p_adjust_method = "BH",
                         fixed_dispersion = NULL) {

  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)

  if (!requireNamespace("edgeR", quietly = TRUE)) stop(errorCondition("Package 'edgeR' requis.", class = "bulk_de_error"))

  impose_disp <- !is.null(fixed_dispersion)
  if (impose_disp &&
      (!is.numeric(fixed_dispersion) || length(fixed_dispersion) != 1L ||
       !is.finite(fixed_dispersion) || fixed_dispersion <= 0)) {
    stop(errorCondition(
      sprintf("run_edger_de() : fixed_dispersion doit être un scalaire numérique fini > 0 (reçu : %s).",
              paste(format(fixed_dispersion), collapse = ", ")),
      class = "bulk_de_error", state = "invalid_input"))
  }

  common <- intersect(colnames(counts_matrix), rownames(metadata))

  counts_matrix <- counts_matrix[, common, drop = FALSE]

  metadata      <- metadata[common, , drop = FALSE]



  # Mode dispersion imposée : on garde TOUS les niveaux pour que la
  # normalisation (calcNormFactors) et l'ajustement portent sur tous les
  # échantillons disponibles ; le contraste voulu est extrait ensuite.
  # Mode normal : on se limite aux 2 groupes comparés (comportement historique).
  grp  <- if (impose_disp) {
    factor(metadata[[condition_col]])
  } else {
    factor(metadata[[condition_col]], levels = c(group_ref, group_target))
  }

  covariates <- intersect(covariates, colnames(metadata))

  keep <- !is.na(grp)

  for (cov in covariates) keep <- keep & !is.na(metadata[[cov]])

  if (sum(keep) < if (impose_disp) 2L else 4L) {
    stop(errorCondition(sprintf("Trop peu d'échantillons valides pour edgeR (minimum %s).",
                 if (impose_disp) "2 en mode dispersion imposée" else "4 recommandé"), class = "bulk_de_error"))
  }



  meta_keep <- droplevels(metadata[keep, , drop = FALSE])

  grp_keep  <- droplevels(grp[keep])

  design <- if (length(covariates) > 0) {

    stats::model.matrix(stats::as.formula(paste("~ grp_keep +", paste(covariates, collapse = " + "))),

                        data = data.frame(grp_keep = grp_keep, meta_keep[, covariates, drop = FALSE]))

  } else stats::model.matrix(~grp_keep)



  y      <- edgeR::DGEList(counts = round(counts_matrix[, keep, drop = FALSE]), group = grp_keep)

  y      <- edgeR::calcNormFactors(y)

  # Deux chemins MUTUELLEMENT EXCLUSIFS — ne jamais les mélanger :
  #   - normal        : dispersion ESTIMEE (estimateDisp) puis test QL.
  #   - imposée (n=p) : dispersion FOURNIE, pas d'estimation possible, test LRT
  #     sur un contraste explicite (coef = 2 n'a pas de sens quand le design
  #     porte tous les niveaux).
  if (impose_disp) {

    fit    <- edgeR::glmFit(y, design, dispersion = fixed_dispersion)

    qlf    <- edgeR::glmLRT(fit, contrast = .edger_contrast_vector(design, group_target, group_ref))

  } else {

    y      <- edgeR::estimateDisp(y, design)

    fit    <- edgeR::glmQLFit(y, design)

    qlf    <- edgeR::glmQLFTest(fit, coef = 2)

  }



  res <- edgeR::topTags(qlf, n = Inf, adjust.method = p_adjust_method)$table

  res$gene <- rownames(res)

  colnames(res)[colnames(res) == "logFC"]  <- "log2FoldChange"

  colnames(res)[colnames(res) == "PValue"] <- "pvalue"

  # edgeR nomme la colonne ajustée "FDR" pour BH/BY mais "FWER" pour
  # bonferroni/holm/hochberg/hommel (vérifié empiriquement le 2026-09-10).
  # Les deux doivent être ramenées à "padj" : sinon .normalize_de_cols()
  # ajouterait une colonne padj entièrement NA et le résultat non-BH
  # paraîtrait silencieusement « non testé ».
  colnames(res)[colnames(res) == "FDR"]    <- "padj"

  colnames(res)[colnames(res) == "FWER"]   <- "padj"

  res[order(res$padj), ]

}



#' limma-voom fallback differential expression (2-group comparison)

run_limma_voom_de <- function(counts_matrix, metadata, condition_col, group_target, group_ref,
                              covariates = character(0), p_adjust_method = "BH",
                              pair_col = NULL, treat_lfc = 0) {

  # GEMS PA v1 (fiche PROPOSAL_GEMS_IMPROVEMENT_PACKAGES_2026-11-04.md §PA,
  # décisions D1/D2) — trois améliorations additives, zéro changement des
  # colonnes de sortie (log2FoldChange/pvalue/padj/gene inchangées) :
  #   1. `pair_col` : designs appariés/bloqués analysés par
  #      `duplicateCorrelation` (l'ancien chemin les traitait comme
  #      indépendants — puissance perdue, DF faux). Refus honnête
  #      (bulk_de_error) si la colonne est absente ou si un bloc porte
  #      moins de 2 échantillons (le bloc n'a alors aucun sens) ;
  #   2. `voomWithQualityWeights` remplace `voom` sur le second passage
  #      (pondération qualité — recette standard limma : voom simple pour
  #      ESTIMER la corrélation intra-bloc, re-voom pondéré avec elle) ;
  #   3. `treat_lfc > 0` bascule sur `limma::treat()` : test CONTRE un seuil
  #      de FC (kill la classe « significatif mais trivial »). 0 = chemin
  #      eBayes/topTable inchangé.
  # D1 : `dream()` est HORS périmètre v1 (seconde vague, derrière re-mesure).

  # STAT-Q1 : limma::topTable(adjust.method=) accepte toute valeur de
  # stats::p.adjust.methods ; la colonne ajustée reste "adj.P.Val" quel que
  # soit le choix (contrairement à edgeR, voir run_edger_de()).
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)

  missing_pkgs <- c(

    if (!requireNamespace("limma", quietly = TRUE)) "limma",

    if (!requireNamespace("edgeR", quietly = TRUE)) "edgeR"

  )

  if (length(missing_pkgs) > 0) {

    stop(errorCondition(paste0("Package(s) manquant(s) pour limma-voom : ", paste(missing_pkgs, collapse = ", "),

         ". Vérifiez .libPaths() — installé mais peut-être dans une autre librairie R."), class = "bulk_de_error"))

  }

  common <- intersect(colnames(counts_matrix), rownames(metadata))

  counts_matrix <- counts_matrix[, common, drop = FALSE]

  metadata      <- metadata[common, , drop = FALSE]



  grp  <- factor(metadata[[condition_col]], levels = c(group_ref, group_target))

  covariates <- intersect(covariates, colnames(metadata))

  keep <- !is.na(grp)

  for (cov in covariates) keep <- keep & !is.na(metadata[[cov]])

  if (sum(keep) < 4) stop(errorCondition("Trop peu d'échantillons valides pour limma-voom (minimum 4 recommandé).", class = "bulk_de_error"))



  meta_keep <- droplevels(metadata[keep, , drop = FALSE])

  grp_keep  <- droplevels(grp[keep])

  design <- if (length(covariates) > 0) {

    stats::model.matrix(stats::as.formula(paste("~ grp_keep +", paste(covariates, collapse = " + "))),

                        data = data.frame(grp_keep = grp_keep, meta_keep[, covariates, drop = FALSE]))

  } else stats::model.matrix(~grp_keep)

  # ── PA-1 : bloc apparié — validation stricte AVANT tout fitting ───────────
  # Refus honnête (jamais de fallback silencieux vers « indépendant » : c'est
  # précisément l'analyse fausse que PA corrige).
  pair_keep <- NULL
  if (!is.null(pair_col) && length(pair_col) == 1L && nzchar(trimws(as.character(pair_col)))) {
    pair_col <- trimws(as.character(pair_col))
    if (!pair_col %in% colnames(meta_keep)) {
      stop(errorCondition(paste0("Colonne d'appariement « ", pair_col, " » introuvable dans les métadonnées (colonnes disponibles : ",
                                 paste(colnames(meta_keep), collapse = ", "), ")."), class = "bulk_de_error"))
    }
    pair_keep <- droplevels(factor(meta_keep[[pair_col]]))
    blk_tbl   <- table(pair_keep)
    if (anyNA(pair_keep) || nlevels(pair_keep) < 2 || min(blk_tbl) < 2) {
      stop(errorCondition(paste0("Colonne d'appariement « ", pair_col, " » invalide : chaque bloc doit porter au moins 2 échantillons et compter au moins 2 blocs (mesuré : min bloc = ",
                                 if (length(blk_tbl)) min(blk_tbl) else 0,
                                 ", blocs = ", nlevels(pair_keep), ")."), class = "bulk_de_error"))
    }
  }

  y      <- edgeR::DGEList(counts = round(counts_matrix[, keep, drop = FALSE]))

  y      <- edgeR::calcNormFactors(y)

  fit <- if (!is.null(pair_keep)) {
    # Recette limma (user guide §blocking) : voom simple → corrélation
    # consensus intra-bloc → re-voom PONDÉRÉ (voomWithQualityWeights) avec
    # cette corrélation → lmFit avec bloc + corrélation → eBayes.
    v0      <- limma::voom(y, design)
    corfit  <- limma::duplicateCorrelation(v0, design, block = pair_keep)
    v       <- limma::voomWithQualityWeights(y, design, block = pair_keep,
                                             correlation = corfit$consensus)
    limma::eBayes(limma::lmFit(v, design, block = pair_keep,
                               correlation = corfit$consensus))
  } else {
    v <- limma::voomWithQualityWeights(y, design)
    limma::eBayes(limma::lmFit(v, design))
  }

  # ── PA-2 : test contre un seuil de FC (treat) — opt-in treat_lfc > 0 ─────
  res <- if (is.numeric(treat_lfc) && length(treat_lfc) == 1L &&
             is.finite(treat_lfc) && treat_lfc > 0) {
    limma::topTreat(limma::treat(fit, lfc = treat_lfc), coef = 2, number = Inf,
                    sort.by = "P", adjust.method = p_adjust_method)
  } else {
    limma::topTable(fit, coef = 2, number = Inf, sort.by = "P",
                    adjust.method = p_adjust_method)
  }

  res$gene <- rownames(res)

  colnames(res)[colnames(res) == "logFC"]     <- "log2FoldChange"

  colnames(res)[colnames(res) == "P.Value"]   <- "pvalue"

  colnames(res)[colnames(res) == "adj.P.Val"] <- "padj"

  res[order(res$padj), ]

}



#' GEMS PA v2b : disponibilite du moteur mixte variancePartition::dream()
#'
#' Verifie la presence des packages requis ET l'absence d'incompatibilite
#' connue lme4 >= 2.0 / variancePartition < 1.38 (as_lmerModLmerTest2 attend
#' le formel 'theta' alors que lme4 2.0+ expose 'par').
bulk_dream_available <- function() {
  if (!requireNamespace("variancePartition", quietly = TRUE) ||
      !requireNamespace("limma", quietly = TRUE) ||
      !requireNamespace("edgeR", quietly = TRUE) ||
      !requireNamespace("BiocParallel", quietly = TRUE)) {
    return(FALSE)
  }
  if (requireNamespace("lme4", quietly = TRUE) &&
      utils::packageVersion("lme4") >= "2.0.0" &&
      utils::packageVersion("variancePartition") < "1.38.0") {
    return(FALSE)
  }
  TRUE
}

#' GEMS PA v2a : modèle mixte variancePartition::dream() pour blocs appariés
run_dream_de <- function(counts_matrix, metadata, condition_col,
                         group_target, group_ref,
                         covariates = character(0), p_adjust_method = "BH",
                         pair_col = NULL, treat_lfc = 0) {
  p_adjust_method <- match.arg(p_adjust_method, stats::p.adjust.methods)

  if (is.numeric(treat_lfc) && length(treat_lfc) == 1L &&
      is.finite(treat_lfc) && treat_lfc > 0) {
    stop(errorCondition(
      "Le seuil treat_lfc > 0 n'est pas supporte par dream (utilisez limma-voom pour treat).",
      class = "bulk_de_error"
    ))
  }

  missing_pkgs <- c(
    if (!requireNamespace("variancePartition", quietly = TRUE)) "variancePartition",
    if (!requireNamespace("limma", quietly = TRUE)) "limma",
    if (!requireNamespace("edgeR", quietly = TRUE)) "edgeR",
    if (!requireNamespace("BiocParallel", quietly = TRUE)) "BiocParallel"
  )
  if (length(missing_pkgs) > 0L) {
    stop(errorCondition(
      paste0("Package(s) manquant(s) pour dream : ", paste(missing_pkgs, collapse = ", "), "."),
      class = "bulk_de_error"
    ))
  }

  common <- intersect(colnames(counts_matrix), rownames(metadata))
  counts_matrix <- counts_matrix[, common, drop = FALSE]
  metadata      <- metadata[common, , drop = FALSE]

  grp <- factor(metadata[[condition_col]], levels = c(group_ref, group_target))
  covariates <- intersect(covariates, colnames(metadata))
  keep <- !is.na(grp)
  for (cov in covariates) keep <- keep & !is.na(metadata[[cov]])

  if (is.null(pair_col) || length(pair_col) != 1L || !nzchar(trimws(as.character(pair_col)))) {
    stop(errorCondition(
      "Le moteur dream requiert une colonne d'appariement (pair_col) non vide.",
      class = "bulk_de_error"
    ))
  }
  pair_col <- trimws(as.character(pair_col))
  if (!pair_col %in% colnames(metadata)) {
    stop(errorCondition(
      paste0("Colonne d'appariement '", pair_col, "' introuvable dans les metadonnees."),
      class = "bulk_de_error"
    ))
  }
  keep <- keep & !is.na(metadata[[pair_col]])
  if (sum(keep) < 4L) {
    stop(errorCondition(
      "Trop peu d'echantillons valides pour dream (minimum 4 recommande).",
      class = "bulk_de_error"
    ))
  }

  meta_keep <- droplevels(metadata[keep, , drop = FALSE])
  grp_keep  <- droplevels(grp[keep])
  pair_keep <- droplevels(factor(meta_keep[[pair_col]]))
  blk_tbl   <- table(pair_keep)
  if (nlevels(pair_keep) < 2L || min(blk_tbl) < 2L) {
    stop(errorCondition(
      paste0("Colonne d'appariement '", pair_col, "' invalide pour dream : ",
             "au moins 2 blocs et 2 observations par bloc requis (mesure : blocs = ",
             nlevels(pair_keep), ", min bloc = ", if (length(blk_tbl)) min(blk_tbl) else 0L, ")."),
      class = "bulk_de_error"
    ))
  }

  meta_keep[[pair_col]] <- pair_keep
  data_df <- data.frame(grp_keep = grp_keep, meta_keep, check.names = FALSE)
  rhs <- c("grp_keep", setdiff(covariates, pair_col), sprintf("(1 | `%s`)", pair_col))
  form <- stats::as.formula(paste("~", paste(rhs, collapse = " + ")))

  y <- edgeR::DGEList(counts = round(counts_matrix[, keep, drop = FALSE]))
  y <- edgeR::calcNormFactors(y)
  bp <- BiocParallel::SerialParam()
  v <- tryCatch(
    variancePartition::voomWithDreamWeights(y, form, data_df, BPPARAM = bp),
    error = function(e) stop(errorCondition(
      paste0("Echec voomWithDreamWeights() : ", conditionMessage(e)),
      class = "bulk_de_error"
    ))
  )
  fit <- tryCatch(
    variancePartition::dream(v, form, data_df, BPPARAM = bp),
    error = function(e) stop(errorCondition(
      paste0("Echec variancePartition::dream() : ", conditionMessage(e)),
      class = "bulk_de_error"
    ))
  )
  fit <- variancePartition::eBayes(fit)
  res <- variancePartition::topTable(
    fit, coef = 2L, number = Inf, sort.by = "P", adjust.method = p_adjust_method
  )

  res$gene <- rownames(res)
  colnames(res)[colnames(res) == "logFC"]     <- "log2FoldChange"
  colnames(res)[colnames(res) == "P.Value"]   <- "pvalue"
  colnames(res)[colnames(res) == "adj.P.Val"] <- "padj"
  res[order(res$padj), ]
}



#' Dispatch DE engine call

.run_mnar_de_contrast <- function(counts_matrix, metadata, condition_col,
                                  group_target, group_ref,
                                  p_adjust_method = "BH") {
  if (!exists("run_bulk_mnar_de", mode = "function")) {
    stop(errorCondition("Moteur MNAR (run_bulk_mnar_de) indisponible.", class = "bulk_de_error"))
  }
  if (is.null(metadata) || !condition_col %in% colnames(metadata)) {
    stop(errorCondition(paste0("Colonne de condition absente des m\u00e9tadonn\u00e9es : ", condition_col),
                        class = "bulk_de_error"))
  }
  cond_vals <- as.character(metadata[[condition_col]])
  keep <- !is.na(cond_vals) & cond_vals %in% c(group_ref, group_target)
  if (sum(keep) < 2L) {
    stop(errorCondition("Au moins 2 \u00e9chantillons requis pour l'analyse MNAR/MAR.",
                        class = "bulk_de_error"))
  }
  sub_mat <- as.matrix(counts_matrix[, keep, drop = FALSE])
  sub_grp <- factor(cond_vals[keep], levels = c(group_ref, group_target))
  out <- run_bulk_mnar_de(
    mat = sub_mat,
    groups = sub_grp,
    ctrl_level = group_ref,
    case_level = group_target,
    fdr_method = p_adjust_method
  )
  tbl <- out$table
  res_df <- data.frame(
    log2FoldChange = tbl$log2FC,
    pvalue = tbl$pvalue_combined,
    padj = tbl$FDR,
    baseMean = rowMeans(cbind(tbl$mean_ctrl, tbl$mean_case), na.rm = TRUE),
    regime = tbl$regime,
    pct_na_ctrl = tbl$pct_na_ctrl,
    pct_na_case = tbl$pct_na_case,
    pvalue_intensity = tbl$pvalue_intensity,
    pvalue_missingness = tbl$pvalue_missingness,
    row.names = tbl$feature,
    stringsAsFactors = FALSE
  )
  res_df
}

.run_generic_omics_de_contrast <- function(counts_matrix, metadata, condition_col,
                                            group_target, group_ref,
                                            p_adjust_method = "BH") {
  if (!exists("run_generic_omics_de", mode = "function")) {
    stop(errorCondition("Moteur Omics générique (run_generic_omics_de) indisponible.", class = "bulk_de_error"))
  }
  if (is.null(metadata) || !condition_col %in% colnames(metadata)) {
    stop(errorCondition(paste0("Colonne de condition absente des m\u00e9tadonn\u00e9es : ", condition_col),
                        class = "bulk_de_error"))
  }
  cond_vals <- as.character(metadata[[condition_col]])
  keep <- !is.na(cond_vals) & cond_vals %in% c(group_ref, group_target)
  if (sum(keep) < 4L) {
    stop(errorCondition("Au moins 2 r\u00e9plicats par groupe requis pour l'analyse Omics g\u00e9n\u00e9rique.",
                        class = "bulk_de_error"))
  }
  sub_mat <- as.matrix(counts_matrix[, keep, drop = FALSE])
  out <- run_generic_omics_de(
    mat = sub_mat,
    group = cond_vals[keep],
    case_level = group_target,
    control_level = group_ref
  )
  tbl <- out$table
  padj_vals <- if (identical(p_adjust_method, "BH")) {
    tbl$adj.P.Val
  } else {
    stats::p.adjust(tbl$P.Value, method = p_adjust_method)
  }
  res_df <- data.frame(
    log2FoldChange = tbl$logFC,
    pvalue = tbl$P.Value,
    padj = padj_vals,
    baseMean = rowMeans(cbind(tbl$mean_control, tbl$mean_case), na.rm = TRUE),
    t_stat = tbl$t,
    mean_control = tbl$mean_control,
    mean_case = tbl$mean_case,
    row.names = tbl$feature,
    stringsAsFactors = FALSE
  )
  attr(res_df, "generic_omics_engine") <- out$engine
  res_df
}

run_bulk_de_dispatch <- function(engine, counts_matrix, metadata, condition_col,

                                  group_target, group_ref, dds = NULL, shrink = TRUE,

                                  covariates = character(0), p_adjust_method = "BH",

                                  allow_non_integer = FALSE, fixed_dispersion = NULL,

                                  pair_col = NULL, treat_lfc = 0) {

  # PLOT-S6c (P0, audit §2an) — les moteurs edgeR et limma faisaient
  # `round(counts)` SANS le moindre avertissement (DGEList(counts = round(...))).
  # La garde est posée ici, une seule fois, pour les trois moteurs : le moteur
  # deseq2 consomme un dds déjà construit par build_dds(), qui applique la même
  # garde — les deux chemins sont donc couverts.
  # BK-05 / BK-03 : les moteurs mnar et generic_omics acceptent les intensités continues et les NAs.
  if (!(engine %in% c("mnar", "generic_omics"))) {
    bulk_assert_raw_counts(counts_matrix, paste0("analyse différentielle (", engine, ")"),
                           allow_non_integer = allow_non_integer)
  }

  # GEMS PA v1/v2 : le bloc apparié (pair_col) est supporté par limma et dream.
  # Refus HONNÊTE plutôt qu'un traitement silencieux comme indépendant —
  # c'est précisément l'analyse fausse que PA corrige.
  if (!is.null(pair_col) && length(pair_col) == 1L && nzchar(trimws(as.character(pair_col))) &&
      !(engine %in% c("limma", "dream"))) {
    stop(errorCondition(paste0("Le bloc apparié (pair_col) n'est supporté que par les moteurs limma et dream — moteur demandé : ", engine,
                               ". Choisissez limma ou dream, ou désélectionnez la colonne d'appariement."), class = "bulk_de_error"))
  }

  switch(engine,

    deseq2 = {

      if (is.null(dds)) stop(errorCondition("DESeqDataSet manquant pour le moteur DESeq2.", class = "bulk_de_error"))

      extract_deseq2_contrast(dds, condition_col, group_target, group_ref, shrink = shrink,
                              p_adjust_method = p_adjust_method)

    },

    edger = run_edger_de(counts_matrix, metadata, condition_col, group_target, group_ref,
                         covariates = covariates, p_adjust_method = p_adjust_method,
                         fixed_dispersion = fixed_dispersion),

    limma = run_limma_voom_de(counts_matrix, metadata, condition_col, group_target, group_ref, covariates = covariates, p_adjust_method = p_adjust_method, pair_col = pair_col, treat_lfc = treat_lfc),

    dream = run_dream_de(counts_matrix, metadata, condition_col, group_target, group_ref, covariates = covariates, p_adjust_method = p_adjust_method, pair_col = pair_col, treat_lfc = treat_lfc),

    mnar = .run_mnar_de_contrast(counts_matrix, metadata, condition_col, group_target, group_ref, p_adjust_method = p_adjust_method),

    generic_omics = .run_generic_omics_de_contrast(counts_matrix, metadata, condition_col, group_target, group_ref, p_adjust_method = p_adjust_method),

    stop(errorCondition(paste0("Moteur DE non supporté : ", engine), class = "bulk_de_error"))

  )

}



#' GEMS PA (D2) — détection AUTOMATIQUE d'une colonne d'appariement.
#'
#' Un candidat est une colonne (hors condition, hors covariates déclarées,
#' non numérique) dont CHAQUE niveau porte EXACTEMENT 2 échantillons portant
#' DES VALEURS DE CONDITION DIFFÉRENTES — le motif d'un design apparié
#' (patient: contrôle + traité). Retourne le PREMIER candidat dans l'ordre
#' des colonnes (déterministe), ou NULL (aucun candidat — le module reste
#' alors sur « aucun appariement »). Fonction PURE, jamais de throw.
bulk_detect_pair_col <- function(metadata, condition_col, covariates = character(0)) {
  if (is.null(metadata) || !is.data.frame(metadata) || !ncol(metadata) ||
      !condition_col %in% colnames(metadata)) return(NULL)
  cond <- droplevels(factor(metadata[[condition_col]]))
  if (nlevels(cond) < 2) return(NULL)
  for (col in colnames(metadata)) {
    if (identical(col, condition_col)) next
    if (col %in% covariates) next
    if (is.numeric(metadata[[col]])) next
    blk <- factor(metadata[[col]])
    blk <- blk[!is.na(blk)]
    tbl <- table(blk)
    if (nlevels(blk) < 2 || length(tbl) != nlevels(blk) || any(tbl != 2)) next
    # Chaque bloc doit porter exactement les 2 niveaux de condition distincts.
    ok <- all(vapply(names(tbl), function(b) {
      sub <- cond[which(metadata[[col]] == b)]
      length(unique(as.character(sub))) == 2L
    }, logical(1)))
    if (ok) return(col)
  }
  NULL
}



#' Normalize DE result column names + fill baseMean if missing (edgeR/limma)

.normalize_de_cols <- function(df, counts_for_basemean = NULL) {

  if (is.null(df) || nrow(df) == 0) return(df)

  if (!"gene" %in% colnames(df))           df$gene <- rownames(df)

  if (!"log2FoldChange" %in% colnames(df)) df$log2FoldChange <- NA_real_

  if (!"pvalue" %in% colnames(df))         df$pvalue <- NA_real_

  if (!"padj" %in% colnames(df))           df$padj   <- NA_real_

  if (!"baseMean" %in% colnames(df)) {

    df$baseMean <- if (!is.null(counts_for_basemean)) {

      rowMeans(counts_for_basemean[df$gene, , drop = FALSE], na.rm = TRUE)

    } else NA_real_

  }

  df

}

#' One differential-expression computation, from counts to normalized table
#'
#' Jalon D4 (2026-10-20). Le calcul DE était recopié dans deux observateurs de
#' `mod_bulk_de_run.R` (contraste piloté par l'agent, et comparaison ad-hoc) :
#' construire le `dds` si besoin, lancer le moteur, normaliser les colonnes.
#' Recopier cette séquence dans le corps d'un `mirai` l'aurait dupliquée une
#' troisième fois — et deux copies d'une même vérité divergent toujours.
#'
#' Cette fonction est PURE (aucune réactivité, aucun accès à `input`), donc :
#'   - elle tourne à l'identique dans un daemon mirai (préchargée via
#'     `APP_DAEMON_SOURCE_FILES`) et dans le processus principal ;
#'   - c'est le repli SYNCHRONE et le chemin asynchrone qui partagent le MÊME
#'     code, au lieu de deux implémentations qui peuvent se contredire.
#'
#' @param counts_matrix Matrice de comptages bruts (gènes x échantillons).
#' @param metadata data.frame d'échantillons, aligné sur les colonnes.
#' @param engine "deseq2", "edger" ou "limma".
#' @param condition_col,group_target,group_ref Contraste à extraire.
#' @param dds `DESeqDataSet` déjà ajusté (le modèle peut porter des covariables
#'   que cette fonction ne saurait pas reconstruire). `NULL` = à construire
#'   ici quand `engine == "deseq2"`.
#' @param shrink,p_adjust_method,covariates,fixed_dispersion Voir
#'   `run_bulk_de_dispatch()`.
#' @param design_formula Formule utilisée SI `dds` doit être construit ici.
#' @return `list(res = <data.frame normalisé>, dds = <DESeqDataSet ou NULL>)`.
run_de_core <- function(counts_matrix, metadata, engine,
                        condition_col, group_target, group_ref,
                        dds = NULL, shrink = TRUE, p_adjust_method = "BH",
                        covariates = character(0), fixed_dispersion = NULL,
                        design_formula = "~condition",
                        pair_col = NULL, treat_lfc = 0) {
  dds_out <- dds
  if (is.null(dds_out) && identical(engine, "deseq2")) {
    dds_out <- build_dds(counts_matrix, metadata, design_formula = design_formula,
                         run_deseq = TRUE, ref_col = condition_col, ref_level = group_ref)
  }
  res <- run_bulk_de_dispatch(engine, counts_matrix, metadata, condition_col,
                              group_target, group_ref, dds = dds_out,
                              shrink = shrink, p_adjust_method = p_adjust_method,
                              covariates = covariates,
                              fixed_dispersion = fixed_dispersion,
                              pair_col = pair_col, treat_lfc = treat_lfc)
  res <- .normalize_de_cols(res, counts_for_basemean = counts_matrix)
  list(res = res, dds = dds_out)
}



# =============================================================================
# M13 (MASTERPLAN 2026-10-17) — le moteur DE VOYAGE avec son résultat
# =============================================================================
# Le sous-titre statistique (Volcano / MA-Plot / Heatmap) annonce le moteur qui
# a produit le contraste AFFICHÉ. Lire `input$de_engine` à cet endroit décrivait
# en réalité la sélection COURANTE du panneau : le panneau pairwise dispatche
# sur `input$ap_engine` (autre select), et le mode exploratoire sans réplicat
# dispatche toujours "edger". Changer le select après coup réécrivait donc le
# passé — un contraste edgeR s'affichait « — DESeq2 ».
#
# L'information est donc portée par le RÉSULTAT (attribut `de_engine`), jamais
# par l'état de l'UI. Quatre primitives : normaliser, estampiller, relire,
# traduire — plus un résolveur unique pour le contraste actif.

#' Nom technique d'un moteur, normalisé — NULL si absent ou vide
.bulk_de_engine_norm <- function(engine) {
  if (is.null(engine) || length(engine) != 1L) return(NULL)
  eng <- suppressWarnings(as.character(engine))
  if (length(eng) != 1L || is.na(eng)) return(NULL)
  eng <- trimws(eng)
  if (!nzchar(eng)) NULL else eng
}

#' Estampille un résultat DE de son moteur
#'
#' @param res data.frame de résultats DE.
#' @param engine Nom technique du moteur ("deseq2", "edger", "limma").
#' @return `res` avec l'attribut `de_engine`. Un moteur absent/vide ne pose
#'   AUCUN attribut : une fausse trace serait pire que pas de trace.
bulk_de_stamp_engine <- function(res, engine) {
  if (is.null(res)) return(res)
  eng <- .bulk_de_engine_norm(engine)
  if (is.null(eng)) return(res)
  attr(res, "de_engine") <- eng
  res
}

#' Moteur enregistré avec un résultat DE — NULL s'il est inconnu
#'
#' @param res data.frame de résultats DE.
#' @return Le nom technique du moteur, ou NULL.
bulk_de_engine_of <- function(res) {
  if (is.null(res)) return(NULL)
  .bulk_de_engine_norm(attr(res, "de_engine", exact = TRUE))
}

#' Étiquette lisible d'un moteur DE — "" si inconnu
#'
#' Rend "" (et non "inconnu") : les sous-titres omettent alors le moteur au lieu
#' d'afficher un mot qui n'apprend rien.
#'
#' @param engine Nom technique ("deseq2", "edger", "limma") ou déjà lisible.
#' @return Chaîne prête à afficher.
bulk_de_engine_label <- function(engine) {
  eng <- .bulk_de_engine_norm(engine)
  if (is.null(eng)) return("")
  switch(tolower(eng),
         deseq2 = "DESeq2",
         edger  = "edgeR",
         limma  = "limma-voom",
         dream  = "limma-dream",
         mnar          = "PolySTest (MNAR/MAR)",
         generic_omics = "Omics g\u00e9n\u00e9rique (limma/Welch)",
         toupper(eng))
}

#' Étiquette du moteur du contraste ACTIF
#'
#' Résolveur unique, sans état d'UI : c'est lui que lisent les sous-titres.
#'
#' @param contrasts Liste des contrastes (`shared_rv$contrasts`).
#' @param active Nom du contraste affiché.
#' @return Étiquette, ou "" si le moteur n'est pas connu.
bulk_de_active_engine_label <- function(contrasts, active) {
  if (is.null(contrasts) || is.null(active) || length(active) != 1L) return("")
  if (is.na(active) || !nzchar(active)) return("")
  if (!active %in% names(contrasts)) return("")
  bulk_de_engine_label(bulk_de_engine_of(contrasts[[active]]))
}

#' Run the SAME contrast through DESeq2 + edgeR + limma-voom (when available)
#'
#' Multi-method comparison helper: dispatches the same group_target vs
#' group_ref contrast across all available engines and returns normalized
#' results per method, so downstream code can compute rank consensus or
#' compare significant gene sets via Venn/UpSet across METHODS (as opposed
#' to across CONTRASTS — see `build_contrast_gene_sets()` for that). Reuses
#' the exact same `run_bulk_de_dispatch()` + `.normalize_de_cols()` already
#' used by the single-engine path, so results are byte-for-byte identical
#' to running each engine individually — no parallel code path to drift.
#' limma-voom is skipped if `has_limma` is FALSE (flag set in global.R), or
#' silently dropped if its fit errors (e.g. too few replicates).
#'
#' @param counts_matrix Filtered counts matrix (genes x samples).
#' @param metadata Sample metadata data.frame.
#' @param condition_col Name of the grouping column.
#' @param group_target,group_ref Levels of `condition_col` being compared.
#' @param dds_full Pre-built DESeqDataSet (real design) — reused as-is.
#' @param shrink Passed to the DESeq2 engine only (apeglm LFC shrinkage).
#' @param p_adjust_method Multiple-testing correction passed to EVERY engine
#'   (DESeq2 results(), edgeR topTags(), limma topTable()). Default "BH" —
#'   behaviour strictly unchanged for existing callers.
#' @return Named list of normalized data.frames: any of `deseq2`/`edger`/
#'   `limma` that succeeded (length >= 1; methods that errored are omitted,
#'   with a `warning()` raised for each — caller decides whether to surface it).
getAllDE <- function(counts_matrix, metadata, condition_col, group_target, group_ref,
                     dds_full, shrink = TRUE, covariates = character(0),
                     p_adjust_method = "BH") {
  out <- list()

  out$deseq2 <- tryCatch({
    res <- run_bulk_de_dispatch("deseq2", counts_matrix, metadata, condition_col,
                                group_target, group_ref, dds = dds_full, shrink = shrink,
                                p_adjust_method = p_adjust_method)
    .normalize_de_cols(res, counts_for_basemean = counts_matrix)
  }, error = function(e) { warning("DESeq2 a échoué : ", conditionMessage(e)); NULL })

  out$edger <- tryCatch({
    res <- run_bulk_de_dispatch("edger", counts_matrix, metadata, condition_col,
                                group_target, group_ref, covariates = covariates,
                                p_adjust_method = p_adjust_method)
    .normalize_de_cols(res, counts_for_basemean = counts_matrix)
  }, error = function(e) { warning("edgeR a échoué : ", conditionMessage(e)); NULL })

  if (isTRUE(has_limma)) {
    out$limma <- tryCatch({
      res <- run_bulk_de_dispatch("limma", counts_matrix, metadata, condition_col,
                                  group_target, group_ref, covariates = covariates,
                                  p_adjust_method = p_adjust_method)
      .normalize_de_cols(res, counts_for_basemean = counts_matrix)
    }, error = function(e) { warning("limma-voom a échoué : ", conditionMessage(e)); NULL })
  }

  out[!vapply(out, is.null, logical(1))]
}

#' Rank-aggregation consensus across DE methods (mean-rank, dependency-free)
#'
#' For each gene tested by ALL supplied methods, ranks genes by p-value
#' WITHIN each method (rank 1 = most significant), then averages the
#' per-method ranks — a simple, transparent, well-understood aggregation
#' scheme (equivalent to a Borda count), deliberately NOT using an extra
#' package (e.g. RobustRankAggreg) per the project's RAM/CPU-only /
#' minimal-dependency guidance. Genes a given method didn't report at all
#' (NA padj — can happen with DESeq2's automatic outlier filtering) are
#' excluded from the common gene set across methods.
#'
#' @param de_list Named list of normalized DE data.frames — typically the
#'   output of `getAllDE()`. Must contain >= 2 methods.
#' @param lfc_thresh,padj_thresh Significance thresholds, used only to
#'   compute `n_methods_sig` / `consistent_sign` — does NOT filter rows out.
#' @return data.frame ordered by `mean_rank` ascending (most consistently
#'   significant first), with columns: gene, mean_rank, n_methods_sig,
#'   mean_log2FC, consistent_sign, plus per-method log2FC_<m>/padj_<m>/rank_<m>.
rankConsensus <- function(de_list, lfc_thresh = 1, padj_thresh = 0.05) {
  de_list <- de_list[!vapply(de_list, is.null, logical(1))]
  if (length(de_list) < 2) stop(errorCondition("Au moins 2 méthodes requises pour un consensus de rang.", class = "bulk_de_error"))

  common_genes <- Reduce(intersect, lapply(de_list, function(d) d$gene[!is.na(d$padj)]))
  if (length(common_genes) == 0) {
    stop(errorCondition("Aucun gène commun (avec p-adj valide) entre les méthodes sélectionnées.", class = "bulk_de_error"))
  }

  per_method <- lapply(names(de_list), function(m) {
    d <- de_list[[m]]
    d <- d[match(common_genes, d$gene), c("gene", "log2FoldChange", "padj")]
    d$rank <- rank(d$padj, ties.method = "average", na.last = "keep")
    d$sig  <- !is.na(d$padj) & d$padj < padj_thresh & abs(d$log2FoldChange) > lfc_thresh
    setNames(d, c("gene", paste0("log2FC_", m), paste0("padj_", m), paste0("rank_", m), paste0("sig_", m)))
  })

  merged <- Reduce(function(a, b) merge(a, b, by = "gene"), per_method)

  rank_cols <- grep("^rank_",   colnames(merged))
  sig_cols  <- grep("^sig_",    colnames(merged))
  lfc_cols  <- grep("^log2FC_", colnames(merged))

  merged$mean_rank     <- rowMeans(merged[, rank_cols, drop = FALSE], na.rm = TRUE)
  merged$n_methods_sig <- rowSums(merged[, sig_cols, drop = FALSE], na.rm = TRUE)
  merged$mean_log2FC   <- rowMeans(merged[, lfc_cols, drop = FALSE], na.rm = TRUE)
  merged$consistent_sign <- apply(merged[, lfc_cols, drop = FALSE], 1, function(x) {
    x <- x[!is.na(x)]
    length(x) > 0 && (all(x > 0) || all(x < 0))
  })

  merged[order(merged$mean_rank), ]
}


#' Variance-stabilizing matrix for PCA/heatmap (falls back to log2 for small n)

get_vst_matrix <- function(dds) {

  # Guard 1: too few samples for blind dispersion estimation.

  if (ncol(dds) < 4) {

    return(log2(DESeq2::counts(dds, normalized = TRUE) + 1))

  }

  # Guard 2: vst() requires >= nsub genes (default 1000) for the

  # subsampling-based dispersion fit. Small gene panels (e.g. targeted

  # capture panels, custom panels < 1000 genes) must use the direct

  # variance-stabilizing transformation instead (slower, but correct

  # regardless of gene count — no subsampling involved).

  nsub <- min(1000, nrow(dds))

  if (nrow(dds) < 1000) {

    vsd <- tryCatch(

      DESeq2::varianceStabilizingTransformation(dds, blind = TRUE),

      error = function(e) {

        warning("VST direct a échoué (", conditionMessage(e),

                "), repli sur log2(counts normalisés + 1).")

        NULL

      }

    )

    if (is.null(vsd)) return(log2(DESeq2::counts(dds, normalized = TRUE) + 1))

    return(SummarizedExperiment::assay(vsd))

  }

  vsd <- DESeq2::vst(dds, blind = TRUE, nsub = nsub)

  SummarizedExperiment::assay(vsd)

}



# -----------------------------------------------------------------------------
# Palette helpers REMOVED (generalisation) : bulk_color_scale(),
# .default_manual_colors(), manual_color_picker_ui(), bulk_annotation_colors()
# et bulk_role_colors() vivaient en DOUBLE ici et dans R/palettes.R. app.R
# source R/palettes.R APRES ce fichier, donc la copie de palettes.R ecrasait
# silencieusement celle-ci a chaque lancement. Une seule source de verite
# desormais (R/palettes.R), etendue aux resolvers partages SC/Bulk/Spatial :
# diverging_ramp_colors() / sequential_ramp_colors() / role_colors_generic().
# -----------------------------------------------------------------------------


#' Safe plot render guard — "figure margins too large" (Bug C)
.safe_plot_render <- function(session, output_id, plot_fn, min_px = 30) {
  w <- session$clientData[[paste0("output_", output_id, "_width")]]
  h <- session$clientData[[paste0("output_", output_id, "_height")]]
  if (isTRUE(w < min_px) || isTRUE(h < min_px)) {
    grid::grid.newpage()
    grid::grid.text("Redimensionnement en cours...", gp = grid::gpar(col = "grey40", fontsize = 11))
    return(invisible(NULL))
  }
  tryCatch(plot_fn(), error = function(e) {
    if (grepl("figure margins too large", conditionMessage(e))) {
      grid::grid.newpage()
      grid::grid.text("Conteneur trop petit.", gp = grid::gpar(col = "grey40", fontsize = 11))
      return(invisible(NULL))
    }
    stop(e)
  })
}


#' Bulk PCA plot colored/shaped by metadata

plot_bulk_pca <- function(vst_matrix, metadata, color_by = NULL, shape_by = NULL, ntop = 500,
                          palette = "default", manual_colors = NULL,
                          theme_choice = TS_THEME_DEFAULT, base_size = TS_BASE_SIZE_DEFAULT, tr = NULL) {

  tr <- tr %||% function(x) x

  rv   <- apply(vst_matrix, 1, var)

  ntop <- min(ntop, nrow(vst_matrix))

  sel  <- order(rv, decreasing = TRUE)[seq_len(ntop)]

  pca  <- prcomp(t(vst_matrix[sel, , drop = FALSE]), scale. = FALSE)

  pct  <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)



  df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], sample = colnames(vst_matrix))



  # Defensive normalisation: treat NULL/NA/""/length!=1 all the same way, and

  # never let an ambiguous condition reach an `if`/`&&` — R >= 4.3 errors hard

  # ("missing value where TRUE/FALSE needed" or "length(0) in coercion to

  # 'logical(1)'") on exactly this class of bug, e.g. `shape_by != color_by`

  # when one side is NULL, or a stray length-0/NA value slips through from

  # an upstream selectInput.

  .clean_scalar <- function(x) {

    if (is.null(x) || length(x) != 1 || is.na(x) || !nzchar(x)) NULL else x

  }

  color_by <- .clean_scalar(color_by)

  shape_by <- .clean_scalar(shape_by)



  has_color <- !is.null(color_by) && isTRUE(color_by %in% colnames(metadata))

  has_shape <- !is.null(shape_by) && isTRUE(shape_by %in% colnames(metadata)) &&

               isTRUE(is.null(color_by) || shape_by != color_by)



  if (has_color) df$color <- as.character(metadata[df$sample, color_by])

  if (has_shape) df$shape <- as.character(metadata[df$sample, shape_by])



  p <- ggplot(df, aes(x = PC1, y = PC2, label = sample))

  if (has_color && has_shape) {

    p <- p + geom_point(aes(color = color, shape = shape), size = 3.5, alpha = 0.85)

  } else if (has_color) {

    p <- p + geom_point(aes(color = color), size = 3.5, alpha = 0.85)

  } else {

    p <- p + geom_point(size = 3.5, alpha = 0.85, color = "#2C3E50")

  }

  if (has_color) {
    sc <- bulk_color_scale(palette, manual_colors)
    if (!is.null(sc)) p <- p + sc
  }

  p + geom_text(size = 3, vjust = -1, check_overlap = TRUE) +

    labs(title = tr("PCA — Échantillons Bulk RNA-seq"),

         x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),

         color = if (has_color) color_by else NULL,

         shape = if (has_shape) shape_by else NULL) +

    ts_theme(theme_choice, base_size) +

    theme(plot.title = element_text(face = "bold", size = 14))

}

#' Volcano plot for bulk DE results
#'
#' @param engine Optional DE engine name (e.g. "DESeq2", "edgeR") surfaced in
#'   the statistical subtitle. NULL omits the engine from the subtitle.
plot_volcano_bulk <- function(res_df, lfc_thresh = 1, padj_thresh = 0.05, top_label = 10,
                              up_color = "#E74C3C", down_color = "#2980B9", ns_color = "#BDC3C7",
                              engine = NULL, theme_choice = TS_THEME_DEFAULT,
                              base_size = TS_BASE_SIZE_DEFAULT, tr = NULL,
                              highlight_genes = NULL) {

  tr <- tr %||% function(x) x

  res_df <- res_df[!is.na(res_df$padj), ]

  res_df$status <- dplyr::case_when(

    res_df$padj < padj_thresh & res_df$log2FoldChange >  lfc_thresh ~ "Up",

    res_df$padj < padj_thresh & res_df$log2FoldChange < -lfc_thresh ~ "Down",

    TRUE ~ "NS"

  )

  ord      <- order(res_df$padj)

  up_lbl   <- head(res_df$gene[ord][res_df$status[ord] == "Up"],   top_label)

  down_lbl <- head(res_df$gene[ord][res_df$status[ord] == "Down"], top_label)

  hi_genes <- unique(trimws(as.character(highlight_genes %||% character(0))))
  hi_genes <- hi_genes[!is.na(hi_genes) & nzchar(hi_genes)]
  res_df$label <- ifelse(res_df$gene %in% c(up_lbl, down_lbl, hi_genes), res_df$gene, NA)

  # Statistical subtitle (PLOT-Q3) — counts reflect the LIVE thresholds passed
  # by the caller (reactive), so the subtitle doubles as the "which cutoffs?"
  # answer in a meeting. `engine` is optional: callers that know the DE engine
  # pass it; otherwise the subtitle simply omits it.
  n_up    <- sum(res_df$status == "Up")
  n_down  <- sum(res_df$status == "Down")
  n_tot   <- nrow(res_df)
  tail_str <- if (is.null(engine) || !nzchar(engine %||% "")) {
    sprintf(" (padj<%.2g, |log2FC|>%.2g)", padj_thresh, lfc_thresh)
  } else {
    sprintf(" — %s (padj<%.2g, |log2FC|>%.2g)", engine, padj_thresh, lfc_thresh)
  }
  stat_subtitle <- sprintf(tr("%d Up · %d Down · %d testés%s"), n_up, n_down, n_tot, tail_str)

  res_df$neg_log10_padj <- -log10(pmax(res_df$padj, 1e-300))

  p <- ggplot(res_df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
    geom_point(alpha = 0.7, size = 1.6) +
    scale_color_manual(values = c(Up = up_color, Down = down_color, NS = ns_color)) +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_thresh), linetype = "dashed", color = "grey40")

  if (length(hi_genes) > 0L) {
    hi_df <- res_df[res_df$gene %in% hi_genes, , drop = FALSE]
    if (nrow(hi_df) > 0L) {
      p <- p + ggplot2::geom_point(
        data = hi_df,
        ggplot2::aes(x = .data$log2FoldChange, y = .data$neg_log10_padj),
        shape = 21, fill = "#F59E0B", color = "#111827", stroke = 0.9, size = 3.4,
        inherit.aes = FALSE
      )
    }
  }

  # PLOT-Q1 — repel gene labels instead of overlapping geom_text(); the
  # >15-labelled-genes acceptance case is exactly the one geom_text() failed.
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(aes(label = label), size = 2.8, na.rm = TRUE,
                                      max.overlaps = 20, box.padding = 0.4,
                                      segment.size = 0.3, show.legend = FALSE,
                                      min.segment.length = 0)
  } else {
    # Graceful degradation — ggrepel is declared in global.R required_packages;
    # if it is somehow absent the volcano must still render (no hard stop).
    p <- p + geom_text(aes(label = label), size = 2.8, na.rm = TRUE,
                       vjust = -0.6, show.legend = FALSE)
  }

  p +
    labs(title = tr("Volcano Plot — Analyse Différentielle"),
         subtitle = stat_subtitle,
         x = tr("Log2 Fold Change"), y = tr("-Log10(P-adj)"), color = tr("Statut")) +
    ts_theme(theme_choice, base_size) +
    theme(plot.title = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 10, color = "grey35"))

}

#' Summarize per-replicate VST expression for a clicked/selected Volcano gene (F-02)
#'
#' @param vst_mat Numeric matrix of normalized/VST expression (genes x samples).
#' @param metadata data.frame of sample metadata (rownames or sample column matching colnames(vst_mat)).
#' @param gene Character scalar gene symbol/ID present in rownames(vst_mat).
#' @param group_col Optional metadata column name for grouping replicates.
#' @return A list(gene, group_col, samples_df, summary_df) or NULL if inputs cannot be aligned.
summarize_volcano_replicate_stats <- function(vst_mat, metadata, gene, group_col = NULL) {
  if (is.null(vst_mat) || is.null(metadata) || !is.character(gene) || length(gene) != 1L || !nzchar(gene)) {
    return(NULL)
  }
  rn <- rownames(vst_mat)
  cn <- colnames(vst_mat)
  if (is.null(rn) || is.null(cn) || !(gene %in% rn)) return(NULL)

  meta <- as.data.frame(metadata, stringsAsFactors = FALSE)
  if (is.null(rownames(meta)) || !any(rownames(meta) %in% cn)) {
    id_col <- intersect(c("sample", "Sample", "sample_id", "SampleID", "ID"), colnames(meta))[1L]
    if (!is.na(id_col)) rownames(meta) <- as.character(meta[[id_col]])
  }
  common_samples <- intersect(cn, rownames(meta))
  if (length(common_samples) == 0L) return(NULL)

  if (is.null(group_col) || !nzchar(group_col) || !(group_col %in% colnames(meta))) {
    cand_cols <- setdiff(colnames(meta), c("sample", "Sample", "sample_id", "SampleID", "ID"))
    group_col <- NULL
    for (col in cand_cols) {
      vals <- meta[common_samples, col]
      if (!is.numeric(vals) || length(unique(vals)) <= 8L) {
        group_col <- col
        break
      }
    }
    if (is.null(group_col)) return(NULL)
  }

  expr_vals <- as.numeric(vst_mat[gene, common_samples])
  grp_vals  <- as.character(meta[common_samples, group_col])
  valid_grp <- !is.na(grp_vals) & nzchar(grp_vals)
  keep <- !is.na(expr_vals) & valid_grp
  if (!any(keep)) return(NULL)

  all_grps <- unique(grp_vals[valid_grp])
  samples_df <- data.frame(
    sample = common_samples[keep],
    group  = factor(grp_vals[keep], levels = all_grps),
    expr   = expr_vals[keep],
    stringsAsFactors = FALSE
  )

  summary_df <- do.call(rbind, lapply(all_grps, function(g) {
    in_grp <- valid_grp & (grp_vals == g)
    v_all <- expr_vals[in_grp]
    v <- v_all[!is.na(v_all)]
    n_obs <- length(v)
    n_miss <- sum(is.na(v_all))
    data.frame(
      group     = g,
      n         = as.integer(n_obs),
      n_missing = as.integer(n_miss),
      mean      = if (n_obs >= 1L) mean(v) else NA_real_,
      sd        = if (n_obs > 1L) stats::sd(v) else NA_real_,
      median    = if (n_obs >= 1L) stats::median(v) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))

  list(
    gene       = gene,
    group_col  = group_col,
    samples_df = samples_df,
    summary_df = summary_df
  )
}

# Deterministic symmetric horizontal beeswarm offsets (zero-dep, A-BE-06)
.ts_beeswarm_offsets <- function(y_vals, max_width = 0.28, n_bins = 18L) {
  n <- length(y_vals)
  if (n <= 1L) return(rep(0, n))
  fin <- is.finite(y_vals)
  offs <- rep(0, n)
  if (sum(fin) <= 1L) return(offs)
  yf <- y_vals[fin]
  rng <- range(yf)
  bins <- if (rng[2L] > rng[1L]) {
    as.integer(cut(yf, breaks = seq(rng[1L], rng[2L], length.out = max(2L, n_bins) + 1L),
                   include.lowest = TRUE))
  } else {
    rep(1L, length(yf))
  }
  fin_idx <- which(fin)
  for (b in unique(bins)) {
    pos <- which(bins == b)
    k <- length(pos)
    if (k <= 1L) next
    # Symmetric centered pattern: 0, -1, +1, -2, +2, ...
    ord_local <- pos[order(yf[pos])]
    step <- min(0.085, (2 * max_width) / max(2, k))
    ranks <- seq_len(k)
    pat <- ifelse(ranks == 1L, 0, ifelse(ranks %% 2L == 0L, -(ranks / 2L), (ranks - 1L) / 2L))
    if (k %% 2L == 0L) pat <- (seq_len(k) - (k + 1) / 2)
    offs[fin_idx[ord_local]] <- pmax(-max_width, pmin(max_width, pat * step))
  }
  offs
}

#' Plot per-replicate distribution drilldown for a Volcano/DE gene (F-02 / A-PM-01 / A-BE-06)
#'
#' @param vst_mat Numeric matrix of normalized/VST expression.
#' @param metadata Sample metadata data.frame.
#' @param gene Gene symbol/ID to inspect.
#' @param group_col Optional grouping column name.
#' @param de_row Optional 1-row DE data.frame for subtitle stats (log2FoldChange, padj, baseMean).
#' @param palette Optional named or unnamed vector of group colors.
#' @param theme_choice Biomentat theme identifier passed to ts_theme().
#' @param base_size Base font size passed to ts_theme().
#' @param tr Optional translation function.
#' @param style Display geometry: `"violin"` (default, violin + boxplot + jitter),
#'   `"box"` (boxplot + jitter), `"bar"` (group mean bar + SD error bar when `n >= 2` + jitter),
#'   or `"beeswarm"` (deterministic symmetric beeswarm + median crossbar).
#' @param y_label Optional y-axis label (defaults to translated VST label).
#' @return A ggplot object.
plot_volcano_replicate_drilldown <- function(vst_mat, metadata, gene, group_col = NULL,
                                             de_row = NULL, palette = NULL,
                                             theme_choice = TS_THEME_DEFAULT,
                                             base_size = TS_BASE_SIZE_DEFAULT,
                                             tr = NULL,
                                             style = c("violin", "box", "bar", "beeswarm"),
                                             y_label = NULL) {
  tr <- tr %||% function(x) x
  style <- match.arg(style)
  stats <- summarize_volcano_replicate_stats(vst_mat, metadata, gene, group_col = group_col)
  if (is.null(stats)) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = tr("Expression par réplicat indisponible pour ce gène"),
                 size = 4, color = "grey45") +
        ts_theme(theme_choice, base_size) +
        theme(axis.title = element_blank(), axis.text = element_blank(),
              axis.ticks = element_blank(), panel.grid = element_blank())
    )
  }

  df <- stats$samples_df
  n_grp <- nlevels(df$group)
  cols <- if (!is.null(palette) && length(palette) >= n_grp) {
    palette[seq_len(n_grp)]
  } else {
    .ts_expand_pal(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"), n_grp)
  }

  sub_parts <- character(0)
  if (!is.null(de_row) && is.data.frame(de_row) && nrow(de_row) >= 1L) {
    if ("log2FoldChange" %in% names(de_row) && !is.na(de_row$log2FoldChange[1L])) {
      sub_parts <- c(sub_parts, sprintf("log2FC = %.2f", de_row$log2FoldChange[1L]))
    }
    if ("padj" %in% names(de_row) && !is.na(de_row$padj[1L])) {
      sub_parts <- c(sub_parts, sprintf("padj = %.2e", de_row$padj[1L]))
    }
    if ("baseMean" %in% names(de_row) && !is.na(de_row$baseMean[1L])) {
      sub_parts <- c(sub_parts, sprintf("baseMean = %.1f", de_row$baseMean[1L]))
    }
  }
  subtitle_txt <- if (length(sub_parts) > 0L) paste(sub_parts, collapse = " · ") else stats$group_col

  n_miss_tot <- sum(stats$summary_df$n_missing, na.rm = TRUE)
  has_small_n <- any(stats$summary_df$n < 2L)
  cap_parts <- character(0)
  if (n_miss_tot > 0L) cap_parts <- c(cap_parts, sprintf("%d NA", n_miss_tot))
  if (identical(style, "bar") && has_small_n) cap_parts <- c(cap_parts, "SD omitted for groups with n < 2")
  cap_txt <- if (length(cap_parts) > 0L) paste(cap_parts, collapse = " | ") else NULL

  if (identical(style, "beeswarm")) {
    grp_lvls <- levels(df$group)
    df_bee <- df
    df_bee$x_num <- as.numeric(df_bee$group)
    for (g in grp_lvls) {
      idx_g <- which(as.character(df_bee$group) == g)
      if (length(idx_g) > 1L) {
        df_bee$x_num[idx_g] <- df_bee$x_num[idx_g] + .ts_beeswarm_offsets(df_bee$expr[idx_g])
      }
    }
    sum_med <- stats$summary_df[stats$summary_df$n >= 1L, , drop = FALSE]
    sum_med$x_num <- match(sum_med$group, grp_lvls)
    p <- ggplot(df_bee, ggplot2::aes(x = .data$x_num, y = .data$expr, color = .data$group, fill = .data$group)) +
      ggplot2::geom_segment(
        data = sum_med,
        ggplot2::aes(x = .data$x_num - 0.25, xend = .data$x_num + 0.25,
                     y = .data$median, yend = .data$median, color = .data$group),
        linewidth = 1.1, inherit.aes = FALSE
      ) +
      ggplot2::geom_point(size = 2.8, alpha = 0.92) +
      ggplot2::scale_x_continuous(breaks = seq_along(grp_lvls), labels = grp_lvls,
                                  limits = c(0.45, length(grp_lvls) + 0.55)) +
      scale_fill_manual(values = cols, drop = FALSE) +
      scale_color_manual(values = cols, drop = FALSE)
  } else {
    p <- ggplot(df, aes(x = group, y = expr, fill = group, color = group))
    if (identical(style, "bar")) {
      sum_obs <- stats$summary_df[stats$summary_df$n >= 1L, , drop = FALSE]
      sum_obs$group <- factor(sum_obs$group, levels = levels(df$group))
      sum_sd <- sum_obs[sum_obs$n >= 2L & is.finite(sum_obs$sd), , drop = FALSE]
      sum_sd$ymin <- sum_sd$mean - sum_sd$sd
      sum_sd$ymax <- sum_sd$mean + sum_sd$sd
      p <- p +
        ggplot2::geom_col(
          data = sum_obs,
          ggplot2::aes(x = .data$group, y = .data$mean, fill = .data$group),
          alpha = 0.32, width = 0.58, color = NA, inherit.aes = FALSE
        )
      if (nrow(sum_sd) > 0L) {
        p <- p + ggplot2::geom_errorbar(
          data = sum_sd,
          ggplot2::aes(x = .data$group, ymin = .data$ymin, ymax = .data$ymax, color = .data$group),
          width = 0.20, linewidth = 0.65, inherit.aes = FALSE
        )
      }
      p <- p + geom_jitter(width = 0.12, size = 2.5, alpha = 0.9)
    } else if (identical(style, "box")) {
      p <- p +
        geom_boxplot(width = 0.45, alpha = 0.35, outlier.shape = NA, linewidth = 0.55) +
        geom_jitter(width = 0.14, size = 2.5, alpha = 0.9)
    } else {
      if (all(stats$summary_df$n >= 3L)) {
        p <- p + geom_violin(alpha = 0.22, trim = FALSE, width = 0.72, color = NA)
      }
      p <- p +
        geom_boxplot(width = 0.22, alpha = 0.35, outlier.shape = NA, linewidth = 0.45) +
        geom_jitter(width = 0.12, size = 2.5, alpha = 0.9)
    }
    p <- p +
      ggplot2::scale_x_discrete(drop = FALSE) +
      scale_fill_manual(values = cols, drop = FALSE) +
      scale_color_manual(values = cols, drop = FALSE)
  }

  p +
    labs(
      title    = sprintf("%s — %s", stats$gene, tr("Distribution par réplicat")),
      subtitle = subtitle_txt,
      caption  = cap_txt,
      x        = stats$group_col,
      y        = y_label %||% tr("Expression normalisée (VST)")
    ) +
    ts_theme(theme_choice, base_size) +
    theme(
      legend.position = "none",
      plot.title      = element_text(face = "bold", size = base_size + 1),
      plot.subtitle   = element_text(size = max(9, base_size - 2), color = "grey35"),
      axis.text.x     = element_text(angle = if (n_grp > 4L) 25 else 0,
                                     hjust = if (n_grp > 4L) 1 else 0.5)
    )
}



#' MA-plot for bulk DE results
#'
#' @param engine Optional DE engine name surfaced in the statistical subtitle.
plot_ma_bulk <- function(res_df, lfc_thresh = 1, padj_thresh = 0.05,
                         sig_color = "#E74C3C", ns_color = "#BDC3C7",
                         engine = NULL, theme_choice = TS_THEME_DEFAULT,
                         base_size = TS_BASE_SIZE_DEFAULT, tr = NULL,
                         highlight_genes = NULL) {

  tr <- tr %||% function(x) x

  res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$baseMean), ]

  res_df$sig <- res_df$padj < padj_thresh & abs(res_df$log2FoldChange) > lfc_thresh

  # Statistical subtitle (PLOT-Q3) — same Up/Down/tested + thresholds contract
  # as the volcano, so the two panels of the same contrast cannot disagree.
  n_sig   <- sum(res_df$sig)
  n_tot   <- nrow(res_df)
  tail_str <- if (is.null(engine) || !nzchar(engine %||% "")) {
    sprintf(" (padj<%.2g, |log2FC|>%.2g)", padj_thresh, lfc_thresh)
  } else {
    sprintf(" — %s (padj<%.2g, |log2FC|>%.2g)", engine, padj_thresh, lfc_thresh)
  }
  stat_subtitle <- sprintf(tr("%d significatifs · %d testés%s"), n_sig, n_tot, tail_str)

  p <- ggplot(res_df, aes(x = log10(baseMean + 1), y = log2FoldChange, color = sig)) +

    geom_point(alpha = 0.6, size = 1.4) +

    scale_color_manual(values = c(`TRUE` = sig_color, `FALSE` = ns_color), guide = "none") +

    geom_hline(yintercept = 0, color = "grey30")

  hi_genes <- unique(trimws(as.character(highlight_genes %||% character(0))))
  hi_genes <- hi_genes[!is.na(hi_genes) & nzchar(hi_genes)]
  if (length(hi_genes) > 0L && "gene" %in% names(res_df)) {
    hi_df <- res_df[res_df$gene %in% hi_genes, , drop = FALSE]
    if (nrow(hi_df) > 0L) {
      hi_df$x_ma <- log10(hi_df$baseMean + 1)
      p <- p + ggplot2::geom_point(
        data = hi_df,
        ggplot2::aes(x = .data$x_ma, y = .data$log2FoldChange),
        shape = 21, fill = "#F59E0B", color = "#111827", stroke = 0.9, size = 3.4,
        inherit.aes = FALSE
      )
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(
          data = hi_df,
          ggplot2::aes(x = .data$x_ma, y = .data$log2FoldChange, label = .data$gene),
          size = 2.9, color = "#111827", max.overlaps = 15, box.padding = 0.35,
          inherit.aes = FALSE
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = hi_df,
          ggplot2::aes(x = .data$x_ma, y = .data$log2FoldChange, label = .data$gene),
          size = 2.9, color = "#111827", vjust = -0.7, check_overlap = TRUE,
          inherit.aes = FALSE
        )
      }
    }
  }

  p +
    labs(title = tr("MA-Plot"), subtitle = stat_subtitle,
         x = tr("Log10(Expression Moyenne + 1)"), y = tr("Log2 Fold Change")) +

    ts_theme(theme_choice, base_size) +

    theme(plot.title = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 10, color = "grey35"))

}



#' Heatmap of selected genes (ComplexHeatmap if available, ggplot fallback otherwise)
#'
#' @param subtitle Optional statistical subtitle (PLOT-Q3) shown as a second
#'   column title line. Ignored by the ggplot fallback path.
#' @param clustering_distance,clustering_method PLOT-S4 — transmis au coeur
#'   unifie `ts_complex_heatmap()`. Les defauts ("euclidean"/"complete")
#'   reproduisent exactement le comportement anterieur (defauts de
#'   ComplexHeatmap).
#' @param k_row PLOT-S4 — NULL (defaut) = pas de decoupage. Entier >= 2 =
#'   decoupage du dendrogramme de lignes en k groupes.
plot_heatmap_bulk <- function(vst_matrix, genes, metadata, annotation_col = NULL, scale_rows = TRUE,

                              palette = "default", manual_colors = NULL, subtitle = NULL,
                              theme_choice = TS_THEME_DEFAULT, base_size = TS_BASE_SIZE_DEFAULT,
                              clustering_distance = "euclidean", clustering_method = "complete",
                              k_row = NULL, clip_quantiles = FALSE, tr = NULL) {

  tr <- tr %||% function(x) x

  genes <- intersect(genes, rownames(vst_matrix))

  if (length(genes) < 2) stop(errorCondition("Au moins 2 gènes requis pour la heatmap.", class = "bulk_de_error"))

  mat <- vst_matrix[genes, , drop = FALSE]

  if (scale_rows) mat <- t(scale(t(mat)))

  if (isTRUE(clip_quantiles)) {
    fin <- mat[is.finite(mat)]
    if (length(fin) >= 2L) {
      qs <- stats::quantile(fin, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE)
      if (length(qs) == 2L && all(is.finite(qs)) && qs[2L] > qs[1L]) {
        mat[mat < qs[1L]] <- qs[1L]
        mat[mat > qs[2L]] <- qs[2L]
      }
    }
  }



  if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {

    col_meta <- NULL

    col_ann_colors <- NULL

    if (!is.null(annotation_col) && annotation_col %in% colnames(metadata)) {

      grp_vals   <- metadata[colnames(mat), annotation_col]

      ann_colors <- bulk_annotation_colors(grp_vals, palette, manual_colors)

      col_meta   <- list(group = grp_vals)

      if (!is.null(ann_colors)) col_ann_colors <- list(group = ann_colors)

    }

    # PLOT-S4 : delegue au coeur unifie (R/plotting/complex_heatmap.R).
    # - draw = TRUE : dessin explicite a marge sure, comme avant (le bug
    #   "figure margins too large" corrige ici en PLOT-Q n'est pas reintroduit).
    # - show_column_names = TRUE est EXPLICITE : le defaut du coeur applique la
    #   regle "<= 60", que ce site n'appliquait PAS (ComplexHeatmap : TRUE).
    # - `manual_colors` n'est PAS transmis a la rampe : le code historique ne
    #   l'utilise que pour l'annotation (via bulk_annotation_colors). Le passer
    #   changerait la rampe en mode "manual".
    return(ts_complex_heatmap(

      mat,

      name                  = tr("Z-score"),

      column_title          = tr("Heatmap — Gènes Différentiels"),

      col_meta              = col_meta,

      col_annotation_colors = col_ann_colors,

      ramp                  = "diverging",

      palette               = palette,

      show_row_names        = nrow(mat) <= 60,

      show_column_names     = TRUE,

      clustering_distance   = clustering_distance,

      clustering_method     = clustering_method,

      k_row                 = k_row,

      tr                    = tr

    ))

  }

  melted <- reshape2::melt(mat, varnames = c("gene", "sample"))

  ggplot(melted, aes(x = sample, y = gene, fill = value)) +

    geom_tile() +

    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = tr("Z-score")) +

    ts_theme(theme_choice, base_size) + theme(axis.text.x = element_text(angle = 45, hjust = 1))

}



#' Sample-to-sample correlation heatmap (QC diagnostic, computed on VST matrix)

#'

#' High diagnostic value, near-zero extra cost: detects mislabeled samples,

#' batch outliers, or unexpected duplicates BEFORE the user spends time

#' interpreting a differential expression result built on bad input.

#' Reuses the already-computed VST matrix — no extra heavy computation.

#'

#' @param vst_matrix Matrix, VST-transformed expression (genes x samples).

#' @param metadata Sample metadata, for optional column annotation.

#' @param annotation_col Character, metadata column used to annotate samples (optional).

#' @param method Correlation method, "pearson" (default, standard for VST data) or "spearman".

#' @return A ComplexHeatmap object if available, otherwise a ggplot fallback.

plot_sample_correlation_heatmap <- function(vst_matrix, metadata = NULL,

                                             annotation_col = NULL, method = "pearson",

                                             palette = "default", manual_colors = NULL,
                                             theme_choice = TS_THEME_DEFAULT,
                                             base_size = TS_BASE_SIZE_DEFAULT, tr = NULL) {

  tr <- tr %||% function(x) x

  if (ncol(vst_matrix) < 2) stop(errorCondition("Au moins 2 échantillons requis pour la corrélation.", class = "bulk_de_error"))

  cor_mat <- cor(vst_matrix, method = method, use = "pairwise.complete.obs")



  if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {

    col_meta <- NULL

    col_ann_colors <- NULL

    if (!is.null(metadata) && !is.null(annotation_col) && annotation_col %in% colnames(metadata)) {

      grp_vals   <- metadata[colnames(cor_mat), annotation_col]

      ann_colors <- bulk_annotation_colors(grp_vals, palette, manual_colors)

      col_meta   <- list(group = grp_vals)

      if (!is.null(ann_colors)) col_ann_colors <- list(group = ann_colors)

    }

    # PLOT-S4 : delegue au coeur unifie. draw = FALSE CONSERVE exactement le
    # comportement historique : l'objet Heatmap est rendu (pas dessine) et
    # c'est print(), chez l'appelant, qui le dessine.
    # ⚠️ ECART CONNU, volontairement PRESERVE (zero changement) : ce site n'est
    # donc PAS protege contre "figure margins too large", contrairement a
    # plot_heatmap_bulk()/build_sc_hierarchical_heatmap(). A corriger dans un
    # jalon dedie — cf. docs/contracts/PLOT_HEATMAP_CONTRACT.md §Ecart connu.
    return(ts_complex_heatmap(

      cor_mat,

      name                  = paste0(toupper(substring(method, 1, 1)), substring(method, 2)),

      column_title          = tr("Corrélation Inter-Échantillons (QC)"),

      col_meta              = col_meta,

      col_annotation_colors = col_ann_colors,

      ramp                  = "sequential",

      ramp_domain           = c(min(cor_mat), 1),

      palette               = palette,

      show_row_names        = TRUE,

      show_column_names     = TRUE,

      cell_fun = function(j, i, x, y, width, height, fill) {

        grid::grid.text(sprintf("%.2f", cor_mat[i, j]), x, y, gp = grid::gpar(fontsize = 8))

      },

      draw                  = FALSE,

      tr                    = tr

    ))

  }



  melted <- reshape2::melt(cor_mat, varnames = c("sample1", "sample2"))

  ggplot(melted, aes(x = sample1, y = sample2, fill = value)) +

    geom_tile() +

    geom_text(aes(label = sprintf("%.2f", value)), size = 2.8, color = "black") +

    scale_fill_gradient(low = "white", high = "#2C3E50", name = toupper(method)) +

    labs(title = tr("Corrélation Inter-Échantillons (QC)"), x = NULL, y = NULL) +

    ts_theme(theme_choice, base_size) +

    theme(axis.text.x = element_text(angle = 45, hjust = 1),

          plot.title  = element_text(face = "bold", size = 14))

}



#' Compte les genes exclus du test differentiel (STAT-Q3)

#'

#' DESeq2 exclut des genes du test sans que l'utilisateur le voie : `pvalue`

#' mise a NA pour les outliers de distance de Cook (un echantillon aberrant

#' domine l'ajustement) et pour les genes non exprimes (`baseMean` nul) ; `padj`

#' mise a NA par le filtrage independant (genes de trop faible expression pour

#' que le test ait une chance d'etre significatif APRES correction).

#'

#' L'information est deja presente dans l'objet DESeqResults — cette fonction ne

#' fait que la rendre lisible. Volontairement PURE (aucune dependance a

#' DESeq2 ni a Shiny) : elle travaille sur le data.frame de resultats deja

#' stocke dans `shared_rv$contrasts`, donc utilisable aussi bien par l'UI que par

#' le rapport.

#'

#' Distinction Cook / non exprime : un gene dont `baseMean > 0` et dont la

#' `pvalue` est NA a ete ecarte PAR le filtrage Cook ; un gene de `baseMean` nul

#' n'est pas un outlier, il n'etait simplement pas testable. Confondre les deux

#' ferait afficher « outliers Cook » pour des genes jamais exprimes.

#'

#' @param res_df data.frame de resultats DE (colonnes `pvalue`, `padj` ;

#'   `baseMean` optionnelle).

#' @return liste de compteurs entiers : `n_total`, `n_tested`, `n_excluded`

#'   (= `n_cooks` + `n_zero`), `n_cooks`, `n_zero`, `n_filtered`.

de_exclusion_counts <- function(res_df) {
  if (is.null(res_df) || nrow(res_df) == 0) {
    return(list(n_total = 0L, n_tested = 0L, n_excluded = 0L,
                n_cooks = 0L, n_zero = 0L, n_filtered = 0L))
  }

  pv <- res_df$pvalue
  bm <- if ("baseMean" %in% colnames(res_df)) res_df$baseMean else rep(NA_real_, nrow(res_df))
  pa <- if ("padj"     %in% colnames(res_df)) res_df$padj     else rep(NA_real_, nrow(res_df))

  na_p <- is.na(pv)

  # Cook : pvalue NA alors que le gene EST exprime.
  n_cooks <- sum(na_p & !is.na(bm) & bm > 0)
  # Non exprime : baseMean nul ou absent => hors test, pas un outlier.
  n_zero  <- sum(na_p & (is.na(bm) | bm == 0))
  # Filtrage independant : pvalue calculee mais padj retiree.
  n_filtered <- sum(!na_p & is.na(pa))

  list(n_total    = nrow(res_df),
       n_tested   = sum(!na_p),
       n_excluded = sum(na_p),
       n_cooks    = as.integer(n_cooks),
       n_zero     = as.integer(n_zero),
       n_filtered = as.integer(n_filtered))
}

#' Ecrit une table en Excel si possible, sinon en CSV (STAT-Q4)

#'

#' Export partage. `openxlsx` est OPTIONNEL : un downloadHandler ne doit jamais

#' echouer en silence, et un CSV s'ouvre parfaitement dans Excel. Mieux vaut donc

#' livrer un CSV qu'une erreur — c'est le comportement historique de l'export DE,

#' factorise ici pour etre reutilise par l'export pathways.

#'

#' L'EXTENSION du fichier n'est PAS geree ici : c'est l'appelant qui la choisit

#' dans son `filename =`, en testant `requireNamespace("openxlsx")` de la meme

#' facon. Ainsi le nom du fichier annonce toujours le format reellement ecrit.

#'

#' @param df data.frame a exporter. `NULL` est refuse (rien a ecrire) ; une table

#'   de 0 ligne est acceptee et produit un fichier vide mais valide.

#' @param file chemin de destination fourni par `downloadHandler`.

#' @return `file`, invisiblement.

write_table_excel_or_csv <- function(df, file) {
  if (is.null(df)) stop("Aucune table \u00e0 exporter.", call. = FALSE)
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    openxlsx::write.xlsx(df, file)
  } else {
    utils::write.csv(df, file, row.names = FALSE)
  }
  invisible(file)
}

#' Standardized DE results DT table (shared by mod_bulk.R Shiny render AND the

#' bulk HTML/PDF report). Centralizing this fixes a real bug: the report's

#' previous inline call to DT::datatable() omitted rownames = FALSE, so the

#' first column displayed auto-numbered row indices (1..n) instead of gene

#' symbols (which live in the "gene" column, since extract_deseq2_contrast()

#' resets rownames to NULL). One function, used everywhere, prevents this

#' divergence from reappearing.

#'

#' @param df DE results data.frame (must have gene, baseMean, log2FoldChange, pvalue, padj).
#'   An optional `lfcSE` column is surfaced as-is when present (DESeq2 only —
#'   STAT-Q2); edgeR/limma results simply render without it.

#' @return A DT::datatable object.

build_de_results_dt <- function(df) {

  df_display <- data.frame(

    Gene     = df$gene,

    BaseMean = round(df$baseMean, 1),

    Log2FC   = round(df$log2FoldChange, 3),

    stringsAsFactors = FALSE

  )

  # STAT-Q2 : lfcSE (erreur standard du log2FC) est fourni par DESeq2 — par
  # results() ET par lfcShrink() — mais il est ABSENT des sorties edgeR
  # (topTags) et limma (topTable). On ne l'affiche donc que lorsque la colonne
  # existe réellement : dégradation gracieuse, jamais une colonne entièrement
  # NA qui laisserait croire à un échec du calcul.
  if ("lfcSE" %in% colnames(df)) df_display[["lfcSE"]] <- round(df$lfcSE, 3)

  df_display[["PValue"]] <- format(df$pvalue, scientific = TRUE, digits = 3)

  df_display[["Padj"]]   <- format(df$padj,   scientific = TRUE, digits = 3)

  ts_datatable(df_display, page_length = 15L, filename_base = "bulk_degenes") %>%

    DT::formatStyle("Padj", color = DT::styleInterval(c(0.001, 0.01, 0.05),

                                                       c("darkgreen", "green", "orange", "red")))

}


# =============================================================================
# Multi-contrast comparison: Venn / UpSet (added post-v1.0, roadmap item #3)
# =============================================================================
# Compares the SIGNIFICANT-gene sets across 2+ contrasts already stored in
# shared_rv$contrasts (single-pair runs and/or pairwise-auto). Deliberately
# takes lfc_thresh/padj_thresh as PLAIN ARGUMENTS rather than reading
# shared_rv directly: the caller (mod_bulk_de.R) wraps this in a reactive()
# keyed on the live input$lfc_thresh/input$padj_thresh, so the sets are
# always recomputed against the CURRENT threshold — not frozen at whatever
# the threshold happened to be when each contrast was originally computed.
# Uses ComplexHeatmap::make_comb_mat()/UpSet() (already a hard dependency —
# NOT the separate "ComplexUpset" package, which adds nothing here and isn't
# in any install list). Venn uses the optional 'VennDiagram' package, only
# for 2-4 sets (unreadable beyond that — UpSet is the right tool there).

#' Build significant-gene sets from a named list of DE result data.frames
#'
#' @param contrasts Named list of data.frames (each needs log2FoldChange + padj,
#'   and either a "gene" column or rownames as gene identifiers).
#' @param lfc_thresh,padj_thresh Significance thresholds, evaluated NOW.
#' @param direction_aware If TRUE, splits each contrast into "<name> (Up)" /
#'   "<name> (Down)" sets instead of one set per contrast.
#' @return Named list of character vectors (gene IDs per set).
build_contrast_gene_sets <- function(contrasts, lfc_thresh = 1, padj_thresh = 0.05,
                                     direction_aware = FALSE) {
  stopifnot(length(contrasts) >= 2)
  sets <- list()
  for (nm in names(contrasts)) {
    df    <- contrasts[[nm]]
    genes <- if ("gene" %in% colnames(df)) df$gene else rownames(df)
    sig   <- !is.na(df$padj) & df$padj < padj_thresh & abs(df$log2FoldChange) > lfc_thresh
    if (direction_aware) {
      sets[[paste0(nm, " (Up)")]]   <- genes[sig & df$log2FoldChange > 0]
      sets[[paste0(nm, " (Down)")]] <- genes[sig & df$log2FoldChange < 0]
    } else {
      sets[[nm]] <- genes[sig]
    }
  }
  sets
}

#' UpSet plot from gene sets — works for any number of sets >= 2.
#' @return A drawn ComplexHeatmap object (call inside renderPlot, no extra draw() needed by caller besides this).
plot_upset_contrasts <- function(gene_sets, min_comb_size = 1) {
  if (length(unlist(gene_sets)) == 0) {
    stop(errorCondition("Aucun gène significatif dans les contrastes sélectionnés avec ces seuils.", class = "bulk_de_error"))
  }
  # Tighter margins lower the minimum device size plot.new()-based layout
  # needs before throwing "figure margins too large" (verified: default
  # ~200px floor vs ~50px with mar=c(1,1,1,1)) — restored on exit regardless
  # of success/failure so it never leaks into other plots on the same device.
  old_mar <- graphics::par("mar")
  on.exit(graphics::par(mar = old_mar), add = TRUE)
  graphics::par(mar = c(1, 1, 1, 1))

  m <- ComplexHeatmap::make_comb_mat(gene_sets)
  m <- m[ComplexHeatmap::comb_size(m) >= min_comb_size]
  ComplexHeatmap::draw(ComplexHeatmap::UpSet(
    m,
    comb_order       = order(-ComplexHeatmap::comb_size(m)),
    top_annotation   = ComplexHeatmap::upset_top_annotation(m, add_numbers = TRUE),
    right_annotation = ComplexHeatmap::upset_right_annotation(m, add_numbers = TRUE)
  ))
}

#' Venn diagram from gene sets — readable for 2 to 4 sets only.
#' @return invisible(NULL); draws directly onto the current grid device (call inside renderPlot).
plot_venn_contrasts <- function(gene_sets, palette = "default") {
  n <- length(gene_sets)
  if (n < 2 || n > 4) {
    stop(errorCondition(paste0("Le diagramme de Venn n'est lisible que pour 2 à 4 contrastes (vous en avez ",
        n, ") -- utilisez UpSet au-delà."), class = "bulk_de_error"))
  }
  venn_load_error <- tryCatch({
    loadNamespace("VennDiagram")
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(venn_load_error)) {
    stop(errorCondition(sprintf(
      paste0("Impossible de charger le package 'VennDiagram' : %s\n",
            "(VennDiagram dépend de 'futile.logger' — si VennDiagram est bien installe mais ",
            "cette erreur persiste, c'est probablement futile.logger/futile.options/lambda.r ",
            "qui manque, pas VennDiagram lui-même. Vérifiez aussi que .libPaths() dans cette ",
            "session R correspond bien à là où vous avez installé les packages.)"),
      venn_load_error
    ), class = "bulk_de_error"))
  }
  if (length(unlist(gene_sets)) == 0) {
    stop(errorCondition("Aucun gène significatif dans les contrastes sélectionnés avec ces seuils.", class = "bulk_de_error"))
  }
  # Same margin safety as plot_upset_contrasts() — NOTE: VennDiagram has no
  # "margin" parameter on venn.diagram()/draw.*.venn() (checked against the
  # actual installed package: passing one is silently swallowed by ... and
  # does nothing). par(mar=) on the device is the real, verified lever here.
  old_mar <- graphics::par("mar")
  on.exit(graphics::par(mar = old_mar), add = TRUE)
  graphics::par(mar = c(1, 1, 1, 1))

  # VennDiagram writes a stray "VennDiagram*.log" file to the working
  # directory on every call unless this logger is silenced first — long
  # documented quirk of the package, not specific to this app.
  if (requireNamespace("futile.logger", quietly = TRUE)) {
    futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
  }
  grid::grid.newpage()
  fill_cols <- if (identical(palette %||% "default", "default")) {
    grDevices::rainbow(n, alpha = 0.5)
  } else {
    cols <- bulk_annotation_colors(names(gene_sets), palette) %||% .default_manual_colors(n)
    scales::alpha(unname(cols)[seq_len(n)], 0.5)
  }
  v <- VennDiagram::venn.diagram(
    x = gene_sets, filename = NULL,
    fill = fill_cols,
    main = "", cex = 1, cat.cex = 0.9
  )
  grid::grid.draw(v)
  invisible(NULL)
}

#' Build a downloadable per-gene/per-intersection table from gene sets.
#' One row per gene, listing every set it belongs to and the intersection
#' code — lets the user actually pull "give me the genes in A AND B but not C".
#' @return data.frame(gene, sets, n_sets, comb_code)
build_contrast_intersection_dt <- function(gene_sets) {
  m <- ComplexHeatmap::make_comb_mat(gene_sets)
  combs <- ComplexHeatmap::comb_name(m)
  set_names <- names(gene_sets)

  rows <- lapply(combs, function(code) {
    genes <- ComplexHeatmap::extract_comb(m, code)
    if (length(genes) == 0) return(NULL)
    bits <- as.integer(strsplit(code, "")[[1]])
    sets_here <- paste(set_names[bits == 1], collapse = " & ")
    data.frame(gene = genes, sets = sets_here, n_sets = sum(bits),
              comb_code = code, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out)) {
    return(data.frame(gene = character(0), sets = character(0),
                      n_sets = integer(0), comb_code = character(0)))
  }
  out[order(-out$n_sets, out$sets), ]
}


# =============================================================================
# Up/Down summary + Scree plot (BingleSeq-inspired additions, Step-2 session)
# =============================================================================

#' Per-contrast Up/Down/Significant summary table (active thresholds, live)
#'
#' Single source of truth for the "n_sig/n_up/n_down per contrast" summary,
#' shared by the HTML/PDF report (mod_bulk_report.R) and the "Resume Up/Down"
#' tab (mod_bulk_de.R) — avoids the two diverging the way the report-only
#' inline version used to, before this was extracted.
#'
#' @param contrasts Named list of DE result data.frames (log2FoldChange, padj).
#' @param lfc_thresh,padj_thresh Significance thresholds, evaluated NOW.
#' @param active_contrast Optional name flagged TRUE in the `actif` column.
#' @return data.frame(Contraste, n_testes, n_sig, n_up, n_down, actif)
summarize_contrasts_updown <- function(contrasts, lfc_thresh = 1, padj_thresh = 0.05,
                                       active_contrast = NULL) {
  contrasts <- contrasts %||% list()
  if (length(contrasts) == 0) {
    return(data.frame(Contraste = character(0), n_testes = integer(0),
                      n_sig = integer(0), n_up = integer(0), n_down = integer(0),
                      actif = logical(0)))
  }
  do.call(rbind, lapply(names(contrasts), function(nm) {
    r   <- contrasts[[nm]]
    sig <- !is.na(r$padj) & r$padj < padj_thresh & abs(r$log2FoldChange) > lfc_thresh
    data.frame(
      Contraste = nm,
      n_testes  = nrow(r),
      n_sig     = sum(sig),
      n_up      = sum(sig & r$log2FoldChange > 0),
      n_down    = sum(sig & r$log2FoldChange < 0),
      actif     = identical(nm, active_contrast),
      stringsAsFactors = FALSE
    )
  }))
}

#' Up/Down summary barchart — one or several contrasts side by side
#' @param summary_df Output of `summarize_contrasts_updown()`.
#' @return ggplot object (grouped bar chart, counts labelled).
plot_updown_barchart <- function(summary_df, tr = NULL, palette = "default", manual_colors = NULL,
                                 theme_choice = TS_THEME_DEFAULT, base_size = 12) {
  tr <- tr %||% function(x) x
  if (is.null(summary_df) || nrow(summary_df) == 0) {
    stop(errorCondition("Aucun contraste calculé.", class = "bulk_de_error"))
  }
  long_df <- data.frame(
    Contraste = rep(summary_df$Contraste, 2),
    Direction = rep(c("Up", "Down"), each = nrow(summary_df)),
    Count     = c(summary_df$n_up, summary_df$n_down)
  )
  long_df$Contraste <- factor(long_df$Contraste, levels = summary_df$Contraste)
  long_df$Direction <- factor(long_df$Direction, levels = c("Up", "Down"))

  role_cols <- bulk_role_colors(palette, manual_colors)

  ggplot(long_df, aes(x = Contraste, y = Count, fill = Direction)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    geom_text(aes(label = Count), position = position_dodge(width = 0.7),
              vjust = -0.3, size = 3.4) +
    scale_fill_manual(values = c(Up = role_cols[["Up"]], Down = role_cols[["Down"]])) +
    labs(title = tr("Gènes significatifs Up / Down par contraste"),
         x = NULL, y = tr("Nombre de gènes"), fill = NULL) +
    ts_theme(theme_choice, base_size) +
    theme(plot.title = element_text(face = "bold", size = 14),
          axis.text.x = element_text(angle = if (nrow(summary_df) > 4) 30 else 0, hjust = 1))
}

#' Scree plot (variance expliquée par composante) — PCA companion
#'
#' Reuses the exact same top-variable-gene selection as `plot_bulk_pca()`
#' (ntop = 500, scale. = FALSE) so the % variance shown here matches what
#' PC1/PC2 actually represent on the PCA tab.
#'
#' @param vst_matrix Matrix, VST-transformed expression (genes x samples).
#' @param ntop Number of most-variable genes used (must match plot_bulk_pca()).
#' @param max_pc Maximum number of components to display.
#' @return ggplot object (bars = % variance per PC, line = cumulative %).
plot_scree_bulk <- function(vst_matrix, ntop = 500, max_pc = 10,
                            theme_choice = TS_THEME_DEFAULT, base_size = 12, tr = NULL) {
  tr <- tr %||% function(x) x
  rv   <- apply(vst_matrix, 1, var)
  ntop <- min(ntop, nrow(vst_matrix))
  sel  <- order(rv, decreasing = TRUE)[seq_len(ntop)]
  pca  <- prcomp(t(vst_matrix[sel, , drop = FALSE]), scale. = FALSE)

  n_pc <- min(max_pc, length(pca$sdev))
  pct  <- 100 * pca$sdev[seq_len(n_pc)]^2 / sum(pca$sdev^2)
  df <- data.frame(PC = factor(paste0("PC", seq_len(n_pc)), levels = paste0("PC", seq_len(n_pc))),
                   pct = pct, cum_pct = cumsum(pct))

  ggplot(df, aes(x = PC)) +
    geom_col(aes(y = pct), fill = "#18BC9C", width = 0.6) +
    geom_line(aes(y = cum_pct, group = 1), color = "#2C3E50", linewidth = 0.8) +
    geom_point(aes(y = cum_pct), color = "#2C3E50", size = 2) +
    geom_text(aes(y = pct, label = paste0(round(pct, 1), "%")), vjust = -0.6, size = 3) +
    labs(title = tr("Scree Plot — Variance Expliquée"), x = NULL,
         y = tr("% Variance (barres) / % Cumulée (ligne)")) +
    ts_theme(theme_choice, base_size) +
    theme(plot.title = element_text(face = "bold", size = 13))
}

#' Compute data-aware visibility for Bulk RNA-seq result tabs (A-BE-04 / exploreDE)
#'
#' Pure-R predicate engine inspecting the loaded `bulk_obj`, computed `shared_rv`
#' results, and `bulk_datasets` registry to decide which optional Bulk tabs are
#' applicable to the current study. When `bulk_obj` is `NULL` (empty session),
#' all tabs remain visible (`reason = "no_dataset_loaded"`) so initial UI
#' exploration and automated Drive navigation are unaffected.
#'
#' @param bulk_obj Optional list with `counts`, `metadata`, and optional
#'   `tx_counts` / `transcript_counts` / `isoform_counts`.
#' @param shared_rv Optional list (or named snapshot of reactiveValues) holding
#'   computed results (`dtu_results`, `wgcna_res`, `survival_res`, `pattern_res`,
#'   `dose_res`, `batch_qc_res`, `multi_res`).
#' @param bulk_datasets Optional named list of saved datasets for multi-study tabs.
#' @return Named list with `table` (`data.frame(tab, visible, category, reason)`),
#'   `visible_tabs`, `hidden_tabs`, `n_visible`, `n_hidden`, and `dataset_loaded`.
ts_bulk_tab_visibility <- function(bulk_obj = NULL,
                                   shared_rv = NULL,
                                   bulk_datasets = NULL) {
  core_tabs <- c(
    "tab_pca", "tab_qc", "tab_volcano", "tab_ma", "tab_de_diag",
    "tab_heatmap", "tab_table", "tab_updown", "tab_multimethod",
    "tab_venn", "tab_pathway", "tab_signatures", "tab_bulk_network",
    "tab_resume"
  )
  cond_tabs <- c(
    "tab_batch_qc", "tab_dtu", "tab_wgcna", "tab_survival",
    "tab_pattern", "tab_dose", "tab_bulk_multi", "tab_bulk_merge"
  )
  all_tabs <- c(core_tabs, cond_tabs)

  has_obj <- is.list(bulk_obj) &&
    (!is.null(bulk_obj$counts) || !is.null(bulk_obj$metadata))

  if (!has_obj) {
    df <- data.frame(
      tab      = all_tabs,
      visible  = rep(TRUE, length(all_tabs)),
      category = ifelse(all_tabs %in% core_tabs, "core", "conditional"),
      reason   = rep("no_dataset_loaded", length(all_tabs)),
      stringsAsFactors = FALSE
    )
    return(list(
      table          = df,
      visible_tabs   = all_tabs,
      hidden_tabs    = character(0),
      n_visible      = as.integer(length(all_tabs)),
      n_hidden       = 0L,
      dataset_loaded = FALSE
    ))
  }

  sr <- if (is.list(shared_rv)) shared_rv else list()
  has_res <- function(key) {
    val <- sr[[key]]
    !is.null(val) && (if (is.data.frame(val) || is.matrix(val)) nrow(val) > 0L else length(val) > 0L)
  }

  meta <- if (is.data.frame(bulk_obj$metadata)) bulk_obj$metadata else NULL
  n_samples <- if (!is.null(bulk_obj$counts) && length(dim(bulk_obj$counts)) == 2L) {
    as.integer(ncol(bulk_obj$counts))
  } else if (!is.null(meta)) {
    as.integer(nrow(meta))
  } else {
    0L
  }

  id_cols <- c("sample", "Sample", "sample_id", "SampleID", "ID", "id")
  meta_cols <- if (!is.null(meta)) setdiff(colnames(meta), id_cols) else character(0)

  # Categorical covariates & max group cardinality
  cat_cols <- character(0)
  max_cat_levels <- 0L
  has_batch_col <- FALSE
  has_surv_time <- FALSE
  has_surv_event <- FALSE
  has_dose_numeric <- FALSE

  for (cn in meta_cols) {
    v <- meta[[cn]]
    v_non_na <- v[!is.na(v)]
    if (length(v_non_na) == 0L) next
    if (is.character(v_non_na)) v_non_na <- v_non_na[nzchar(trimws(v_non_na))]
    n_uniq <- length(unique(v_non_na))

    if (!is.numeric(v) || n_uniq <= 8L) {
      if (n_uniq >= 2L && n_uniq < length(v)) {
        cat_cols <- c(cat_cols, cn)
        if (n_uniq > max_cat_levels) max_cat_levels <- as.integer(n_uniq)
      }
    }
    if (grepl("batch|plate|lane|run|center|centre|donor|cohort|prep|seq", cn, ignore.case = TRUE) &&
        n_uniq >= 2L) {
      has_batch_col <- TRUE
    }
    if (is.numeric(v) && n_uniq >= 3L && all(is.finite(v_non_na))) {
      if (grepl("time|os$|os_time|pfs|dfs|rfs|surv|follow|month|day|year", cn, ignore.case = TRUE)) {
        has_surv_time <- TRUE
      }
      if (!grepl("^(lib|total|size|depth|nCount|nFeature)", cn, ignore.case = TRUE)) {
        has_dose_numeric <- TRUE
      }
    }
    if (grepl("status|event|vital|cens|dead|death|alive|os_stat|pfs_stat", cn, ignore.case = TRUE) &&
        n_uniq >= 2L && n_uniq <= 4L) {
      has_surv_event <- TRUE
    }
  }

  has_tx <- any(vapply(c("tx_counts", "transcript_counts", "isoform_counts"), function(k) {
    x <- bulk_obj[[k]]
    !is.null(x) && length(dim(x)) == 2L && nrow(x) > 0L && ncol(x) > 0L
  }, logical(1)))
  n_datasets <- if (is.list(bulk_datasets)) length(bulk_datasets) else 0L

  eval_cond <- list(
    tab_batch_qc = list(
      visible = has_res("batch_qc_res") || (n_samples >= 4L && (has_batch_col || length(cat_cols) >= 2L)),
      reason  = if (has_res("batch_qc_res")) "result_present"
                else if (n_samples >= 4L && (has_batch_col || length(cat_cols) >= 2L)) "batch_or_multi_covariate_detected"
                else "no_batch_covariate_detected"
    ),
    tab_dtu = list(
      visible = has_res("dtu_results") || isTRUE(has_tx),
      reason  = if (has_res("dtu_results")) "result_present"
                else if (isTRUE(has_tx)) "transcript_counts_present"
                else "no_isoform_matrix"
    ),
    tab_wgcna = list(
      visible = has_res("wgcna_res") || (n_samples >= 6L),
      reason  = if (has_res("wgcna_res")) "result_present"
                else if (n_samples >= 6L) "n_samples_ge_6"
                else sprintf("n_samples_lt_6 (%d)", n_samples)
    ),
    tab_survival = list(
      visible = has_res("survival_res") || (isTRUE(has_surv_time) && isTRUE(has_surv_event)),
      reason  = if (has_res("survival_res")) "result_present"
                else if (isTRUE(has_surv_time) && isTRUE(has_surv_event)) "survival_columns_detected"
                else "no_survival_time_and_status_columns"
    ),
    tab_pattern = list(
      visible = has_res("pattern_res") || (max_cat_levels >= 3L),
      reason  = if (has_res("pattern_res")) "result_present"
                else if (max_cat_levels >= 3L) "multi_group_ge_3_detected"
                else "fewer_than_3_groups"
    ),
    tab_dose = list(
      visible = has_res("dose_res") || isTRUE(has_dose_numeric),
      reason  = if (has_res("dose_res")) "result_present"
                else if (isTRUE(has_dose_numeric)) "numeric_covariate_ge_3_levels"
                else "no_continuous_dose_or_time_covariate"
    ),
    tab_bulk_multi = list(
      visible = has_res("multi_res") || (n_datasets >= 2L),
      reason  = if (has_res("multi_res")) "result_present"
                else if (n_datasets >= 2L) "multi_datasets_saved"
                else "fewer_than_2_saved_datasets"
    ),
    tab_bulk_merge = list(
      visible = (n_datasets >= 2L),
      reason  = if (n_datasets >= 2L) "multi_datasets_saved" else "fewer_than_2_saved_datasets"
    )
  )

  vis <- vapply(all_tabs, function(tb) {
    if (tb %in% core_tabs) TRUE else isTRUE(eval_cond[[tb]]$visible)
  }, logical(1))
  rsn <- vapply(all_tabs, function(tb) {
    if (tb %in% core_tabs) "core_tab" else eval_cond[[tb]]$reason
  }, character(1))

  df <- data.frame(
    tab      = all_tabs,
    visible  = unname(vis),
    category = ifelse(all_tabs %in% core_tabs, "core", "conditional"),
    reason   = unname(rsn),
    stringsAsFactors = FALSE
  )

  list(
    table          = df,
    visible_tabs   = df$tab[df$visible],
    hidden_tabs    = df$tab[!df$visible],
    n_visible      = as.integer(sum(df$visible)),
    n_hidden       = as.integer(sum(!df$visible)),
    dataset_loaded = TRUE
  )
}

# =============================================================================
# A-BE-01 (OmicNavigator): Cross-linked sortable DE table <-> plots helper
# =============================================================================

#' Resolve bidirectional selection between a sortable Bulk DE table and plots (A-BE-01)
#'
#' Maps DT row indices to canonical gene symbols (and vice versa), safely
#' ignoring out-of-range indices, deduplicating gene IDs, and supporting
#' deterministic sorting by `padj`, `log2FoldChange`, `abs_lfc`, or `baseMean`.
#'
#' @param de_df Bulk DE results `data.frame` containing `gene`.
#' @param selected_rows Optional integer vector of 1-based row indices from DT.
#' @param selected_genes Optional character vector of gene symbols from plots.
#' @param sort_col Optional sort key (`"none"`, `"padj"`, `"log2FoldChange"`, `"abs_lfc"`, `"baseMean"`).
#' @param descending Logical; sort descending when `TRUE`.
#' @param max_selected Maximum highlighted genes returned (default `25L`).
#' @return Named list with `table`, `selected_rows`, `selected_genes`,
#'   `primary_gene`, and `n_selected`.
ts_bulk_de_link_selection <- function(de_df,
                                      selected_rows = NULL,
                                      selected_genes = NULL,
                                      sort_col = c("none", "padj", "log2FoldChange", "abs_lfc", "baseMean"),
                                      descending = FALSE,
                                      max_selected = 25L) {
  sort_col <- match.arg(sort_col)
  empty <- list(
    table          = if (is.data.frame(de_df)) de_df else data.frame(),
    selected_rows  = integer(0),
    selected_genes = character(0),
    primary_gene   = NULL,
    n_selected     = 0L
  )
  if (!is.data.frame(de_df) || nrow(de_df) == 0L) return(empty)
  g_col <- intersect(c("gene", "Gene", "gene_symbol", "SYMBOL", "feature"), colnames(de_df))[1L]
  if (is.na(g_col)) return(empty)

  df <- de_df
  if (!identical(sort_col, "none")) {
    ord_vec <- if (identical(sort_col, "abs_lfc") && "log2FoldChange" %in% colnames(df)) {
      abs(suppressWarnings(as.numeric(df$log2FoldChange)))
    } else if (sort_col %in% colnames(df)) {
      suppressWarnings(as.numeric(df[[sort_col]]))
    } else NULL
    if (!is.null(ord_vec)) {
      ord <- order(ord_vec, decreasing = isTRUE(descending), na.last = TRUE)
      df <- df[ord, , drop = FALSE]
      rownames(df) <- NULL
    }
  }

  genes_all <- as.character(df[[g_col]])
  cap <- max(1L, as.integer(max_selected)[1L])
  rows_valid <- integer(0)
  if (!is.null(selected_rows) && length(selected_rows) > 0L) {
    ri <- suppressWarnings(as.integer(selected_rows))
    rows_valid <- unique(ri[is.finite(ri) & ri >= 1L & ri <= nrow(df)])
  }
  from_rows <- if (length(rows_valid) > 0L) genes_all[rows_valid] else character(0)

  from_genes <- character(0)
  if (!is.null(selected_genes) && length(selected_genes) > 0L) {
    sg <- unique(trimws(as.character(selected_genes)))
    sg <- sg[!is.na(sg) & nzchar(sg)]
    from_genes <- intersect(sg, genes_all)
  }

  sel_genes <- utils::head(unique(c(from_rows, from_genes)), cap)
  sel_genes <- sel_genes[!is.na(sel_genes) & nzchar(sel_genes)]
  sel_rows <- if (length(sel_genes) > 0L) {
    unique(stats::na.omit(match(sel_genes, genes_all)))
  } else integer(0)

  list(
    table          = df,
    selected_rows  = as.integer(sel_rows),
    selected_genes = sel_genes,
    primary_gene   = if (length(sel_genes) > 0L) sel_genes[1L] else NULL,
    n_selected     = as.integer(length(sel_genes))
  )
}

# =============================================================================
# A-BE-05 (exploreDE): Portable JSON Session State Persistence
# =============================================================================

.bulk_state_stop <- function(msg) {
  errorCondition(msg, class = "bulk_state_json_error")
}

.bulk_state_confine_file <- function(path, allowed_roots = NULL) {
  if (!is.character(path) || length(path) != 1L || !nzchar(trimws(path)))
    stop(.bulk_state_stop("State JSON file path must be a single non-empty character string."))
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path))
    stop(.bulk_state_stop("State JSON file path must not contain '..' traversal segments."))
  p <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || !length(allowed_roots))
      stop(.bulk_state_stop("allowed_roots must be a non-empty character vector."))
    rn <- vapply(allowed_roots, function(r) sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE)), character(1))
    f <- if (identical(.Platform$OS.type, "windows")) tolower else identity
    if (!any(nzchar(f(rn)) & (f(p) == f(rn) | startsWith(f(p), paste0(f(rn), "/")))))
      stop(.bulk_state_stop("State JSON file path escapes allowed_roots confinement."))
  }
  p
}

#' Serialize portable Bulk UI & analysis settings to a JSON-safe list (A-BE-05)
#'
#' Captures lightweight, human-readable Bulk parameters (thresholds, contrast,
#' palette, pathway DB, language, pinned Study Cart genes, and dataset shape
#' fingerprint) without serializing binary R objects or count matrices.
#'
#' @param shared_rv Plain list or isolated snapshot of Bulk `shared_rv`.
#' @param global_data Plain list or isolated snapshot of `global_data`.
#' @param extra Optional named list of extra scalar settings (e.g. `data_aware_tabs`).
#' @return Versioned state list (`schema = "biomentat-bulk-state/v1"`).
ts_bulk_state_serialize <- function(shared_rv = NULL, global_data = NULL, extra = list()) {
  sr <- if (is.list(shared_rv)) shared_rv else list()
  gd <- if (is.list(global_data)) global_data else list()
  ex <- if (is.list(extra)) extra else list()

  scalar_chr <- function(x, default = "") {
    if (is.null(x) || length(x) == 0L || is.na(x[1L])) return(default)
    trimws(as.character(x)[1L])
  }
  scalar_num <- function(x, default) {
    v <- suppressWarnings(as.numeric(x)[1L])
    if (length(v) == 1L && is.finite(v)) v else default
  }

  bo <- gd$bulk_obj
  n_genes <- if (is.list(bo) && !is.null(bo$counts) && length(dim(bo$counts)) == 2L) as.integer(nrow(bo$counts)) else 0L
  n_samps <- if (is.list(bo) && !is.null(bo$counts) && length(dim(bo$counts)) == 2L) as.integer(ncol(bo$counts)) else 0L
  s_names <- if (is.list(bo) && !is.null(bo$counts) && !is.null(colnames(bo$counts))) colnames(bo$counts) else character(0)
  s_sha <- if (length(s_names) > 0L && requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(paste(s_names, collapse = "|"), algo = "sha256", serialize = FALSE))
  } else ""

  pad <- gd$gene_scratchpad
  cart_genes <- if (is.list(pad) && is.character(pad$genes)) {
    utils::head(unique(trimws(pad$genes[nzchar(trimws(pad$genes))])), 500L)
  } else character(0)
  contrasts_avail <- if (is.list(sr$contrasts) && !is.null(names(sr$contrasts))) {
    as.character(names(sr$contrasts))
  } else character(0)

  list(
    schema      = "biomentat-bulk-state/v1",
    saved_utc   = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    app_version = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) as.character(get("BIOMENTAT_VERSION", inherits = TRUE))[1L] else "1.8.0",
    settings = list(
      lfc_thresh           = scalar_num(sr$lfc_thresh, 1.0),
      padj_thresh          = scalar_num(sr$padj_thresh, 0.05),
      heatmap_top_n        = as.integer(scalar_num(sr$heatmap_top_n, 30L)),
      active_contrast      = scalar_chr(sr$active_contrast, ""),
      active_condition_col = scalar_chr(sr$active_condition_col, ""),
      bulk_palette         = scalar_chr(sr$bulk_palette, "default"),
      pca_color_by         = scalar_chr(sr$pca_color_by, ""),
      pathway_db           = scalar_chr(sr$pathway_db, "GOBP"),
      language             = scalar_chr(gd$language, "en"),
      data_aware_tabs      = isTRUE(if (is.null(ex$data_aware_tabs)) TRUE else ex$data_aware_tabs)
    ),
    cart_genes = cart_genes,
    dataset_fingerprint = list(
      n_genes             = n_genes,
      n_samples           = n_samps,
      sample_names_sha256 = s_sha,
      contrasts_available = contrasts_avail
    )
  )
}

#' Save portable Bulk JSON state to a confined path (A-BE-05)
#'
#' @param state State list from [ts_bulk_state_serialize()].
#' @param file Destination `.json` path.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Invisible list with `path`, `bytes`, `sha256`.
ts_bulk_state_save_json <- function(state, file, allowed_roots = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(.bulk_state_stop("jsonlite package is required for ts_bulk_state_save_json()."))
  }
  if (!is.list(state) || !identical(state$schema, "biomentat-bulk-state/v1") || !is.list(state$settings)) {
    stop(.bulk_state_stop("'state' must be a valid biomentat-bulk-state/v1 object."))
  }
  p_abs <- .bulk_state_confine_file(file, allowed_roots = allowed_roots)
  parent <- dirname(p_abs)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(state, path = p_abs, auto_unbox = TRUE, pretty = TRUE, null = "null")
  sha <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = p_abs, algo = "sha256", serialize = FALSE))
  } else NA_character_
  invisible(list(path = p_abs, bytes = as.integer(file.info(p_abs)$size), sha256 = sha))
}

#' Load, confine, and schema-validate a portable Bulk JSON state file (A-BE-05)
#'
#' @param file Path to a `.json` state file.
#' @param max_bytes Maximum permitted file size in bytes (default `1048576L` = 1 MB).
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Validated & range-clamped `biomentat-bulk-state/v1` list.
ts_bulk_state_load_json <- function(file, max_bytes = 1048576L, allowed_roots = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(.bulk_state_stop("jsonlite package is required for ts_bulk_state_load_json()."))
  }
  p_abs <- .bulk_state_confine_file(file, allowed_roots = allowed_roots)
  if (!file.exists(p_abs)) {
    stop(.bulk_state_stop(sprintf("Bulk state JSON not found: %s", p_abs)))
  }
  fsize <- as.numeric(file.info(p_abs)$size)
  if (!is.finite(fsize) || fsize <= 0 || fsize > as.numeric(max_bytes)) {
    stop(.bulk_state_stop(sprintf("Bulk state JSON size (%s bytes) exceeds safe bounds (1..%d).",
                                  as.character(fsize), as.integer(max_bytes))))
  }
  raw <- tryCatch(jsonlite::fromJSON(p_abs, simplifyVector = TRUE), error = function(e) NULL)
  if (!is.list(raw) || !identical(raw$schema, "biomentat-bulk-state/v1") || !is.list(raw$settings)) {
    stop(.bulk_state_stop("Invalid or unsupported Bulk state JSON schema (expected biomentat-bulk-state/v1)."))
  }

  s <- raw$settings
  clamp_num <- function(val, lo, hi, default) {
    v <- suppressWarnings(as.numeric(val)[1L])
    if (length(v) != 1L || !is.finite(v)) return(default)
    max(lo, min(hi, v))
  }
  clean_chr <- function(val, default = "") {
    if (is.null(val) || length(val) == 0L || is.na(val[1L])) return(default)
    trimws(as.character(val)[1L])
  }

  lang <- tolower(clean_chr(s$language, "en"))
  if (!(lang %in% c("fr", "en"))) lang <- "en"

  cg <- if (!is.null(raw$cart_genes)) {
    v <- unique(trimws(as.character(unlist(raw$cart_genes))))
    utils::head(v[!is.na(v) & nzchar(v)], 500L)
  } else character(0)

  list(
    schema      = "biomentat-bulk-state/v1",
    saved_utc   = clean_chr(raw$saved_utc, ""),
    app_version = clean_chr(raw$app_version, ""),
    settings = list(
      lfc_thresh           = clamp_num(s$lfc_thresh, 0, 20, 1.0),
      padj_thresh          = clamp_num(s$padj_thresh, 1e-12, 1.0, 0.05),
      heatmap_top_n        = as.integer(round(clamp_num(s$heatmap_top_n, 2, 500, 30))),
      active_contrast      = clean_chr(s$active_contrast, ""),
      active_condition_col = clean_chr(s$active_condition_col, ""),
      bulk_palette         = clean_chr(s$bulk_palette, "default"),
      pca_color_by         = clean_chr(s$pca_color_by, ""),
      pathway_db           = clean_chr(s$pathway_db, "GOBP"),
      language             = lang,
      data_aware_tabs      = isTRUE(if (is.null(s$data_aware_tabs)) TRUE else s$data_aware_tabs)
    ),
    cart_genes          = cg,
    dataset_fingerprint = if (is.list(raw$dataset_fingerprint)) raw$dataset_fingerprint else list()
  )
}

#' Compute an honest apply/skip plan for restoring a Bulk JSON state (A-BE-05)
#'
#' Checks which settings from a loaded `biomentat-bulk-state/v1` object match
#' the currently loaded session (e.g. skipping `active_contrast` cleanly if not
#' present in `available_contrasts`, or `pca_color_by` if absent from metadata).
#'
#' @param state Validated list from [ts_bulk_state_load_json()].
#' @param available_contrasts Character vector of currently computed contrast names.
#' @param available_meta_cols Character vector of metadata column names in active `bulk_obj`.
#' @return Named list with `applied`, `skipped`, `values`, and `cart_genes`.
ts_bulk_state_apply <- function(state,
                                available_contrasts = character(0),
                                available_meta_cols = character(0)) {
  if (!is.list(state) || !identical(state$schema, "biomentat-bulk-state/v1") || !is.list(state$settings)) {
    stop(.bulk_state_stop("'state' must be a valid biomentat-bulk-state/v1 object."))
  }
  s <- state$settings
  applied <- character(0)
  skipped <- character(0)
  vals <- list()

  for (k in c("lfc_thresh", "padj_thresh", "heatmap_top_n", "bulk_palette",
              "pathway_db", "language", "data_aware_tabs")) {
    if (!is.null(s[[k]])) {
      vals[[k]] <- s[[k]]
      applied <- c(applied, k)
    }
  }

  ac <- as.character(s$active_contrast %||% "")[1L]
  if (nzchar(ac)) {
    if (ac %in% as.character(available_contrasts)) {
      vals$active_contrast <- ac
      applied <- c(applied, "active_contrast")
    } else {
      skipped <- c(skipped, sprintf("active_contrast (%s absent)", ac))
    }
  }

  pc <- as.character(s$pca_color_by %||% "")[1L]
  if (nzchar(pc)) {
    if (pc %in% as.character(available_meta_cols)) {
      vals$pca_color_by <- pc
      applied <- c(applied, "pca_color_by")
    } else {
      skipped <- c(skipped, sprintf("pca_color_by (%s absent)", pc))
    }
  }

  list(
    applied    = applied,
    skipped    = skipped,
    values     = vals,
    cart_genes = as.character(state$cart_genes %||% character(0))
  )
}

# =============================================================================
# A-BE-02 (OmicNavigator) — Dynamic Multi-Model Threshold UpSet Filter
# =============================================================================

#' Filter multiple DE models/contrasts with per-model dynamic rules & compute UpSet intersections (A-BE-02)
#'
#' Unlike `build_contrast_gene_sets()` which applies one global threshold across
#' all contrasts, this engine lets each model/contrast carry independent
#' `lfc_min`, `padj_max`, `direction` (`"any"`, `"up"`, `"down"`), optional
#' custom numeric metric operator (`>=`, `<=`, `>`, `<`, `abs>=`, `abs<=`),
#' and `active` flag, returning exact exclusive UpSet intersections ready for
#' plotting, tabular inspection, and Study Cart pinning.
#'
#' @param models Named list of >= 2 DE data.frames (each with gene + LFC + padj cols).
#' @param rules Optional named list of per-model override lists (`lfc_min`,
#'   `padj_max`, `direction`, `metric_col`, `metric_op`, `metric_val`, `active`).
#' @param default_lfc Default minimum `|log2FoldChange|` threshold (default `1`).
#' @param default_padj Default maximum adjusted p-value threshold (default `0.05`).
#' @param default_direction Default direction filter: `"any"`, `"up"`, or `"down"`.
#' @param min_intersection_size Minimum genes per UpSet intersection (default `1L`).
#' @param max_intersections Maximum number of intersections returned (default `20L`).
#' @return A `ts_multimodel_upset` list with `gene_sets`, `set_sizes`,
#'   `intersections`, `genes_by_combo`, `membership_matrix`, `active_models`,
#'   and `total_unique`.
ts_multimodel_upset_filter <- function(models,
                                       rules = NULL,
                                       default_lfc = 1,
                                       default_padj = 0.05,
                                       default_direction = c("any", "up", "down"),
                                       min_intersection_size = 1L,
                                       max_intersections = 20L) {
  default_direction <- match.arg(default_direction)
  if (!is.list(models) || length(models) < 2L) {
    stop(errorCondition("'models' must be a named list of at least 2 DE data.frames.", class = "bulk_de_error"))
  }
  nms <- names(models)
  if (is.null(nms) || anyNA(nms) || any(!nzchar(trimws(nms)))) {
    stop(errorCondition("All elements of 'models' must have non-empty unique names.", class = "bulk_de_error"))
  }
  if (anyDuplicated(nms) > 0L) {
    stop(errorCondition("Model names in 'models' must be unique.", class = "bulk_de_error"))
  }

  def_lfc <- suppressWarnings(as.numeric(default_lfc)[1L])
  if (!is.finite(def_lfc) || def_lfc < 0) def_lfc <- 1
  def_padj <- suppressWarnings(as.numeric(default_padj)[1L])
  if (!is.finite(def_padj) || def_padj <= 0 || def_padj > 1) def_padj <- 0.05
  min_sz <- max(1L, suppressWarnings(as.integer(min_intersection_size)[1L]) %||% 1L)
  max_int <- max(1L, min(60L, suppressWarnings(as.integer(max_intersections)[1L]) %||% 20L))

  gene_sets <- list()
  rule_summaries <- character(0)
  active_models <- character(0)

  for (nm in nms) {
    df <- models[[nm]]
    if (!is.data.frame(df)) {
      stop(errorCondition(sprintf("Model '%s' must be a data.frame.", nm), class = "bulk_de_error"))
    }
    rl <- if (is.list(rules) && nm %in% names(rules) && is.list(rules[[nm]])) rules[[nm]] else list()
    if (identical(rl$active, FALSE)) next

    lfc_min <- suppressWarnings(as.numeric(rl$lfc_min %||% def_lfc)[1L])
    if (!is.finite(lfc_min) || lfc_min < 0) lfc_min <- def_lfc
    padj_max <- suppressWarnings(as.numeric(rl$padj_max %||% def_padj)[1L])
    if (!is.finite(padj_max) || padj_max <= 0 || padj_max > 1) padj_max <- def_padj
    dir_use <- tolower(as.character(rl$direction %||% default_direction)[1L])
    if (!(dir_use %in% c("any", "up", "down"))) dir_use <- default_direction

    g_col <- intersect(c("gene", "symbol", "Gene", "gene_id", "feature"), colnames(df))[1L]
    l_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC", "log2FC"), colnames(df))[1L]
    p_col <- intersect(c("padj", "adj.P.Val", "FDR", "p_val_adj", "pvalue"), colnames(df))[1L]

    genes <- if (!is.na(g_col)) as.character(df[[g_col]]) else rownames(df)
    if (is.null(genes) || nrow(df) == 0L || is.na(l_col) || is.na(p_col)) {
      passed <- character(0)
    } else {
      lfc_v <- suppressWarnings(as.numeric(df[[l_col]]))
      padj_v <- suppressWarnings(as.numeric(df[[p_col]]))
      ok <- !is.na(genes) & nzchar(trimws(genes)) & is.finite(lfc_v) & is.finite(padj_v) & (padj_v <= padj_max)
      ok <- ok & switch(
        dir_use,
        up = lfc_v >= lfc_min,
        down = lfc_v <= -lfc_min,
        abs(lfc_v) >= lfc_min
      )
      m_col <- as.character(rl$metric_col %||% "")[1L]
      m_op <- as.character(rl$metric_op %||% "")[1L]
      m_val <- suppressWarnings(as.numeric(rl$metric_val %||% NA_real_)[1L])
      if (nzchar(m_col) && (m_col %in% colnames(df)) && is.finite(m_val) &&
          m_op %in% c(">=", "<=", ">", "<", "abs>=", "abs<=")) {
        mv <- suppressWarnings(as.numeric(df[[m_col]]))
        ok <- ok & is.finite(mv) & switch(
          m_op,
          ">=" = mv >= m_val,
          "<=" = mv <= m_val,
          ">" = mv > m_val,
          "<" = mv < m_val,
          "abs>=" = abs(mv) >= m_val,
          "abs<=" = abs(mv) <= m_val
        )
      }
      passed <- unique(trimws(genes[ok]))
    }

    active_models <- c(active_models, nm)
    gene_sets[[nm]] <- passed
    extra_s <- if (!is.null(rl$metric_col) && nzchar(as.character(rl$metric_col)[1L]) &&
                   !is.null(rl$metric_op) && is.finite(suppressWarnings(as.numeric(rl$metric_val)[1L]))) {
      sprintf(" & %s %s %.2g", rl$metric_col, rl$metric_op, as.numeric(rl$metric_val)[1L])
    } else ""
    rule_summaries <- c(rule_summaries, sprintf("|LFC|>=%.2g, padj<=%.2g (%s)%s", lfc_min, padj_max, dir_use, extra_s))
  }

  if (length(active_models) < 2L) {
    stop(errorCondition("At least 2 active models are required for UpSet filtering.", class = "bulk_de_error"))
  }

  set_sizes <- data.frame(
    model = active_models,
    n_genes = vapply(gene_sets, length, integer(1L)),
    rule_summary = rule_summaries,
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  universe <- sort(unique(unlist(gene_sets, use.names = FALSE)))
  n_u <- length(universe)
  mem_mat <- matrix(0L, nrow = n_u, ncol = length(active_models),
                    dimnames = list(universe, active_models))
  if (n_u > 0L) {
    for (j in seq_along(active_models)) {
      hits <- match(gene_sets[[active_models[j]]], universe)
      hits <- hits[!is.na(hits)]
      if (length(hits) > 0L) mem_mat[hits, j] <- 1L
    }
  }

  intersections <- data.frame(
    combo_id = character(0),
    models = character(0),
    degree = integer(0),
    n_genes = integer(0),
    genes_preview = character(0),
    stringsAsFactors = FALSE
  )
  genes_by_combo <- list()

  if (n_u > 0L) {
    keys <- apply(mem_mat, 1L, paste0, collapse = "")
    uniq_keys <- unique(keys)
    rows_l <- list()
    for (k in uniq_keys) {
      bits <- as.integer(strsplit(k, "", fixed = TRUE)[[1L]])
      deg <- sum(bits)
      if (deg < 1L) next
      g_k <- universe[keys == k]
      if (length(g_k) < min_sz) next
      inc_models <- active_models[bits == 1L]
      cid <- paste(inc_models, collapse = " & ")
      genes_by_combo[[cid]] <- g_k
      rows_l[[length(rows_l) + 1L]] <- data.frame(
        combo_id = cid,
        models = cid,
        degree = as.integer(deg),
        n_genes = as.integer(length(g_k)),
        genes_preview = paste(utils::head(g_k, 8L), collapse = ", "),
        stringsAsFactors = FALSE
      )
    }
    if (length(rows_l) > 0L) {
      intersections <- do.call(rbind, rows_l)
      intersections <- intersections[order(-intersections$n_genes, -intersections$degree, intersections$combo_id), , drop = FALSE]
      intersections <- utils::head(intersections, max_int)
      rownames(intersections) <- NULL
      genes_by_combo <- genes_by_combo[intersections$combo_id]
    }
  }

  structure(
    list(
      gene_sets = gene_sets,
      set_sizes = set_sizes,
      intersections = intersections,
      genes_by_combo = genes_by_combo,
      membership_matrix = mem_mat,
      active_models = active_models,
      total_unique = as.integer(n_u)
    ),
    class = c("ts_multimodel_upset", "list")
  )
}

#' Plot a dynamic multi-model UpSet filter result (A-BE-02)
#'
#' @param upset_res Object returned by `ts_multimodel_upset_filter()`.
#' @param highlight_combo Optional `combo_id` to highlight in amber `#F59E0B`.
#' @param title Optional plot title.
#' @param theme_choice Biomentat theme identifier.
#' @param base_size Base font size.
#' @param tr Optional translation function.
#' @return A `ggplot` or `patchwork` object.
ts_plot_multimodel_upset <- function(upset_res,
                                     highlight_combo = NULL,
                                     title = NULL,
                                     theme_choice = TS_THEME_DEFAULT,
                                     base_size = TS_BASE_SIZE_DEFAULT,
                                     tr = NULL) {
  if (!inherits(upset_res, "ts_multimodel_upset") || !is.data.frame(upset_res$intersections)) {
    stop(errorCondition("'upset_res' must be created by ts_multimodel_upset_filter().", class = "bulk_de_error"))
  }
  tr_fn <- tr %||% function(x) x
  th <- if (exists("ts_theme", mode = "function")) ts_theme(theme_choice, base_size) else ggplot2::theme_minimal(base_size = base_size)
  cdf <- upset_res$intersections
  if (nrow(cdf) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = tr_fn("Aucun gène dans les intersections avec les seuils actuels."),
                          size = 4, color = "grey45") +
        th +
        ggplot2::theme(axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                       axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
    )
  }

  hi_id <- as.character(highlight_combo %||% "")[1L]
  n_combos <- nrow(cdf)
  cdf$x_idx <- seq_len(n_combos)
  cdf$is_hi <- nzchar(hi_id) & (cdf$combo_id == hi_id)
  cdf$bar_fill <- ifelse(cdf$is_hi, "#F59E0B", "#1E3A8A")
  x_lim <- c(0.5, n_combos + 0.5)

  ttl <- title %||% sprintf("%s (%d %s)", tr_fn("UpSet multi-modèles (filtres dynamiques)"),
                            upset_res$total_unique, tr_fn("gènes uniques"))
  sub_txt <- paste(sprintf("%s: %d", upset_res$set_sizes$model, upset_res$set_sizes$n_genes), collapse = " · ")

  p_top <- ggplot2::ggplot(cdf, ggplot2::aes(x = .data$x_idx, y = .data$n_genes, fill = .data$bar_fill)) +
    ggplot2::geom_col(width = 0.65, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = .data$n_genes), vjust = -0.35, size = 3.1, fontface = "bold") +
    ggplot2::scale_x_continuous(breaks = seq_len(n_combos), limits = x_lim, expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
    ggplot2::labs(title = ttl, subtitle = sub_txt, x = NULL, y = tr_fn("Effectif")) +
    th +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(size = max(9, base_size - 2), color = "grey35")
    )

  mods <- upset_res$active_models
  rev_mods <- rev(mods)
  mat_rows <- list()
  seg_rows <- list()
  for (i in seq_len(n_combos)) {
    inc <- trimws(strsplit(cdf$combo_id[i], " & ", fixed = TRUE)[[1L]])
    pres <- mods %in% inc
    mat_rows[[i]] <- data.frame(
      x_idx = i,
      y_idx = match(mods, rev_mods),
      present = pres,
      is_hi = cdf$is_hi[i],
      stringsAsFactors = FALSE
    )
    y_pos <- match(mods[pres], rev_mods)
    if (length(y_pos) >= 2L) {
      seg_rows[[length(seg_rows) + 1L]] <- data.frame(
        x_idx = i,
        ymin = min(y_pos),
        ymax = max(y_pos),
        col = if (cdf$is_hi[i]) "#D97706" else "#1E293B",
        stringsAsFactors = FALSE
      )
    }
  }
  mdf <- do.call(rbind, mat_rows)
  mdf$pt_col <- ifelse(!mdf$present, "#CBD5E1", ifelse(mdf$is_hi, "#F59E0B", "#0F172A"))
  mdf$pt_size <- ifelse(mdf$present, 3.6, 2.2)

  p_bot <- ggplot2::ggplot(mdf, ggplot2::aes(x = .data$x_idx, y = .data$y_idx))
  if (length(seg_rows) > 0L) {
    sdf <- do.call(rbind, seg_rows)
    p_bot <- p_bot + ggplot2::geom_segment(
      data = sdf,
      ggplot2::aes(x = .data$x_idx, xend = .data$x_idx, y = .data$ymin, yend = .data$ymax, color = .data$col),
      linewidth = 1.1, inherit.aes = FALSE, show.legend = FALSE
    ) + ggplot2::scale_color_identity()
  }
  p_bot <- p_bot +
    ggplot2::geom_point(ggplot2::aes(fill = .data$pt_col, size = .data$pt_size),
                        shape = 21, color = "#334155", stroke = 0.4, show.legend = FALSE) +
    ggplot2::scale_x_continuous(breaks = seq_len(n_combos), limits = x_lim, expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_y_continuous(
      breaks = seq_along(rev_mods),
      labels = rev_mods,
      limits = c(0.5, length(rev_mods) + 0.5),
      expand = ggplot2::expansion(mult = 0)
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::labs(x = NULL, y = NULL) +
    th +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank()
    )

  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(p_top, p_bot, ncol = 1L, heights = c(2.4, 1.3))
  } else {
    p_top
  }
}

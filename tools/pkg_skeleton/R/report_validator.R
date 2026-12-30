# =============================================================================
# tools/pkg_skeleton/R/report_validator.R (ex-R/reports/ — D2 M5 lot 2) — Rapport consolide 4F : VALIDATEUR (Stage 17)
# =============================================================================
# Valide AVANT rendu chaque section de l'entree collectee :
#   - result absent            -> "absent"   (message gracieux, PAS une erreur
#                                  technique — le rapport dit simplement que
#                                  l'analyse n'a pas ete executee) ;
#   - result present, domaine a contrat :
#       * provenance absente   -> "blocked"  (section REFUSEE — aucune
#                                  reconstruction de provenance, regle 7) ;
#       * identite obsolete    -> "stale"    (l'objet courant a change depuis le
#                                  calcul — bandeau explicite, contenu quand
#                                  meme trace) ;
#       * identite inverifiable-> "unknown"  (objet courant absent ou empreinte
#                                  indisponible) ;
#       * sinon                -> "valid" ;
#   - result present, domaine legacy -> "valid_legacy" (tracabilite par la
#       provenance partagee ; pas d'identite figee pour ces domaines).
#
# Le validateur ne RE-INTERPRETE pas le statut scientifique des resultats :
# un resultat canonique stocke a DEJA passe les gardes assert_* de son contrat
# au moment de sa production. La seule exception figee : design DA de statut
# "invalid_design" -> "invalid" (design refuse, bandeau rouge).
# =============================================================================

#' Etats de validation figés du rapport consolidé
consolidated_report_validation_states <- function() {
  c("absent", "valid", "valid_legacy", "stale", "invalid", "unknown", "blocked")
}

.report_val_stop <- function(msg) {
  stop(errorCondition(
    msg,
    state = "invalid_input",
    class = "report_error"
  ))
}

#' Libellés français figés des états de validation
.report_state_labels <- c(
  absent       = "Analyse non exécutée pour ce projet.",
  valid        = "Résultat canonique valide et traçable.",
  valid_legacy = "Résultat présent — traçabilité par la provenance partagée (pas d'identité figée pour ce domaine).",
  stale        = "Identité obsolète : l'objet courant a changé depuis le calcul (résultat conservé à titre de trace).",
  invalid      = "Résultat produit mais INVALIDE sur le plan scientifique (voir statut).",
  unknown      = "Identité invérifiable (objet courant absent ou empreinte indisponible).",
  blocked      = "Section refusée : provenance absente du résultat canonique — aucune reconstruction."
)

#' Valider l'entrée du rapport consolidé (verdicts par section)
#'
#' @param report_input Sortie de \code{collect_consolidated_report_input()}.
#' @return Liste \code{type = "consolidated_report_validation"} :
#'   \code{verdicts} (liste nommée par domaine : state, label, reason,
#'   analysis_ids), \code{counts} (data.frame état/fréquence),
#'   \code{blocked_sections}, \code{ok_overall}.
#' @errors \code{report_error} (\code{invalid_input}) si l'entrée n'est pas
#'   une sortie du collecteur.
validate_consolidated_report_input <- function(report_input) {
  if (!is.list(report_input) ||
      !identical(report_input$type, "consolidated_report_input")) {
    .report_val_stop(paste0(
      "validate_consolidated_report_input() : attend la sortie de ",
      "collect_consolidated_report_input() (type 'consolidated_report_input')."
    ))
  }

  is_en <- identical(tolower(as.character(report_input$options$language %||% "fr")[1L]), "en")
  state_labels_active <- if (is_en) {
    c(
      absent       = "Analysis not executed for this project.",
      valid        = "Valid and traceable canonical result.",
      valid_legacy = "Result present — traced via shared provenance (no frozen identity for this domain).",
      stale        = "Stale identity: current object changed since computation (result kept for trace).",
      invalid      = "Result produced but scientifically INVALID (see status).",
      unknown      = "Identity unverifiable (current object absent or fingerprint unavailable).",
      blocked      = "Section refused: provenance missing from canonical result — no reconstruction."
    )
  } else {
    .report_state_labels
  }

  verdicts <- setNames(lapply(.report_analysis_domains, function(dm) {
    entry <- report_input$analyses[[dm]]
    state <- "absent"
    reason <- unname(state_labels_active[["absent"]])
    ids <- character(0)

    if (isTRUE(entry$present)) {
      ids <- as.character(entry$analysis_ids %||% character(0))
      state <- "valid"
      reason <- unname(state_labels_active[["valid"]])

      if (dm %in% .report_contract_domains) {
        # Statut scientifique fige : design DA refuse -> section invalide.
        st <- as.character(
          report_input$analyses[[dm]]$summary$valeur[
            report_input$analyses[[dm]]$summary$champ == "statut"])
        st <- if (length(st) == 1L && nzchar(st)) st else NA_character_
        if (!is.na(st) && st == "invalid_design") {
          state <- "invalid"
          reason <- paste(unname(state_labels_active[["invalid"]]),
                          if (is_en) "Result status: invalid_design." else "Statut du résultat : invalid_design.")
        } else if (!isTRUE(entry$provenance_available)) {
          state <- "blocked"
          reason <- unname(state_labels_active[["blocked"]])
        } else if (isTRUE(entry$identity_checked)) {
          if (isFALSE(entry$identity_ok)) {
            state <- "stale"
            reason <- unname(state_labels_active[["stale"]])
          } else if (is.na(entry$identity_ok)) {
            state <- "unknown"
            reason <- unname(state_labels_active[["unknown"]])
          }
        }
      } else if (dm == "bulk") {
        # 4F-ext (UPGRADE §3c) : état bulk — sources DISTINCTES tracées par
        # l'horodatage d'enregistrement (motif du domaine global auto-daté)
        # et, pour les résultats à contrat (pattern/dose), par leur
        # provenance. Une source à contrat présente SANS provenance ->
        # section REFUSÉE (motif règle 7, aucune reconstruction).
        if (!isTRUE(entry$provenance_complete)) {
          state <- "blocked"
          reason <- unname(state_labels_active[["blocked"]])
        } else {
          state <- "valid_legacy"
          reason <- if (is_en) {
            paste("Bulk state present — distinct sources traced",
                  "(recording timestamp + provenance of contract results),",
                  "compiled without re-analysis.")
          } else {
            paste("État bulk présent — sources distinctes tracées",
                  "(horodatage d'enregistrement + provenance des",
                  "résultats à contrat), compilées sans re-analyse.")
          }
        }
      } else if (dm == "spatial") {
        # 4F-ext (UPGRADE §3c) : état spatial — datasets importés descriptifs,
        # résultat de déconvolution retenu TRACÉ par deconv_params. Résultat
        # présent sans sa provenance -> REFUS ; sans résultat de déconvolution
        # -> état descriptif honnête (rien n'est fabriqué).
        if (isFALSE(entry$deconv_traced)) {
          state <- "blocked"
          reason <- if (is_en) {
            paste("Section refused: deconvolution result missing",
                  "deconv_params (missing provenance) — no reconstruction.")
          } else {
            paste("Section refusée : résultat de déconvolution sans",
                  "deconv_params (provenance absente) — aucune",
                  "reconstruction.")
          }
        } else if (isTRUE(entry$has_deconv)) {
          state <- "valid"
          reason <- unname(state_labels_active[["valid"]])
        } else {
          state <- "valid_legacy"
          reason <- if (is_en) {
            paste("Spatial state present (imported datasets) — no",
                  "retained deconvolution result.")
          } else {
            paste("État spatial présent (datasets importés) — aucun",
                  "résultat de déconvolution retenu.")
          }
        }
      } else if (dm %in% .report_global_domains) {
        # 4F-EXT : résultat global auto-daté (global_data) — même état
        # valid_legacy (jamais bloqué), libellé dédié (la traçabilité
        # repose sur ran_at, pas sur la provenance partagée).
        state <- "valid_legacy"
        reason <- if (is_en) {
          "Global result present — self-dated at production (ran_at), compiled without re-analysis."
        } else {
          "Résultat global présent — auto-daté à la production (ran_at), compilé sans re-analyse."
        }
      } else {
        state <- "valid_legacy"
        reason <- unname(state_labels_active[["valid_legacy"]])
      }
    }

    list(section = dm, state = state, label = reason,
         analysis_ids = ids, summary = entry$summary,
         identity_note = as.character(entry$identity_note %||% character(0)))
  }), .report_analysis_domains)

  state_vec <- vapply(verdicts, function(v) v$state, character(1))
  counts <- as.data.frame(
    table(etat = factor(state_vec, levels = consolidated_report_validation_states())),
    responseName = "n_sections", stringsAsFactors = FALSE
  )
  counts <- counts[counts$n_sections > 0L, , drop = FALSE]
  rownames(counts) <- NULL

  list(
    type = "consolidated_report_validation",
    version = "1.0",
    validated_at = Sys.time(),
    input_analysis_id = report_input$analysis_id,
    verdicts = verdicts,
    counts = counts,
    blocked_sections = names(state_vec)[state_vec == "blocked"],
    ok_overall = !any(state_vec == "blocked")
  )
}

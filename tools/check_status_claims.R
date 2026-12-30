# tools/check_status_claims.R — garde local « document vs relevé » (H2 #9).
# POURQUOI : en 3 jours, les chiffres hérités des documents ont mentis 5 fois
# (8 baselines du brief d'audit, « 171/171 » vs 173, « 2 skips » vs 4). La CI
# GitHub Actions étant abandonnée (2026-10-03), ce garde vit LOCALEMENT :
# à lancer à la main après chaque suite complète, ou avant un push sensible.
#
# Ce qu'il fait : extrait de `docs/STATUS.md` §0 la(les) baseline(s) chiffrée(s)
# revendiquée(s) — `failed=… passed=… error=… skipped=…` et `N fichiers` — et
# les compare aux FAITS mesurés quand ils existent :
#   * `QC/full_suite_results.txt` (BILAN + CENSUS: total) ;
#   * `docs/audits/census.txt` (CENSUS: total).
# Règles :
#   * plusieurs baselines dans §0 ⇒ elles doivent être IDENTIQUES entre elles
#     (deux chiffres contradictoires dans le même §0 = échec) ;
#   * faits absents (clone frais : §7 exclut docs/ et le relevé est local)
#     ⇒ « RAS », exit 0 — le garde ne juge pas là où il n'a pas de faits ;
#   * désaccord fait/relevé ⇒ exit 1.
# Usage : LC_ALL=French_France.65001 Rscript tools/check_status_claims.R
# (jsonlite requis pour preprint_facts.json ; chemins surchargeables en
#  arguments pour les tests : status, results, census, facts_json, expected_sha).

.localectl <- Sys.setlocale("LC_CTYPE", "fr_FR.UTF-8")
if (!nzchar(.localectl)) {
  warning("LC_CTYPE fr_FR.UTF-8 unavailable: parse() false failures are likely")
}
args <- commandArgs(trailingOnly = TRUE)
status_path   <- if (length(args) >= 1L) args[1] else "docs/STATUS.md"
results_path  <- if (length(args) >= 2L) args[2] else "QC/full_suite_results.txt"
census_path   <- if (length(args) >= 3L) args[3] else "docs/audits/census.txt"
facts_path    <- if (length(args) >= 4L) args[4] else "paper/preprint_facts.json"
expected_sha  <- if (length(args) >= 5L && nzchar(args[5])) args[5] else NA_character_

fail <- function(msg) {
  cat(sprintf("ERREUR : %s\n", msg))
  quit(save = "no", status = 1L)
}

git_head_short <- function() {
  out <- tryCatch(
    suppressWarnings(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE, stderr = FALSE)),
    error = function(e) character(0)
  )
  if (!length(out) || !nzchar(trimws(out[1L]))) return(NA_character_)
  trimws(out[1L])
}

check_preprint_facts <- function(path, exp_sha = NA_character_) {
  errs <- character(0)
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    return("jsonlite requis pour verifier preprint_facts.json")
  }
  facts <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) NULL
  )
  if (is.null(facts) || !is.list(facts)) {
    return(sprintf("%s illisible ou JSON invalide", path))
  }
  # Champs de provenance E2 requis
  for (fld in c("head_sha", "generated_at", "command")) {
    val <- facts[[fld]]
    if (is.null(val) || !is.character(val) || length(val) != 1L || !nzchar(trimws(val))) {
      errs <- c(errs, sprintf("%s : champ de provenance '%s' absent ou vide (E2)", path, fld))
    }
  }
  gd <- facts[["git_dirty"]]
  if (is.null(gd) || !is.logical(gd) || length(gd) != 1L || is.na(gd)) {
    errs <- c(errs, sprintf("%s : champ 'git_dirty' absent ou non booleen (E2)", path))
  } else if (isTRUE(gd)) {
    errs <- c(errs, sprintf("%s : produit sur un arbre sale (git_dirty=true) — refuser (E2)", path))
  }
  # Concordance SHA avec HEAD courant (ou expected_sha injecte)
  ref_sha <- if (!is.na(exp_sha)) trimws(exp_sha) else git_head_short()
  f_sha <- facts[["head_sha"]]
  if (!is.na(ref_sha) && !is.null(f_sha) && is.character(f_sha) && length(f_sha) == 1L && nzchar(trimws(f_sha))) {
    f_sha_clean <- tolower(trimws(f_sha))
    ref_sha_clean <- tolower(ref_sha)
    n <- min(nchar(f_sha_clean), nchar(ref_sha_clean))
    if (n < 7L || substr(f_sha_clean, 1L, n) != substr(ref_sha_clean, 1L, n)) {
      errs <- c(errs, sprintf(
        "%s : head_sha=%s ne correspond pas a HEAD=%s — regenerer (E2)",
        path, f_sha_clean, ref_sha_clean
      ))
    }
  }
  # Coherence des gardes statiques (pas de chiffres hard-codes d'un autre SHA)
  sg <- facts[["static_guards"]]
  if (is.list(sg)) {
    sg_sha <- sg[["measured_at_sha"]]
    if (!is.null(sg_sha) && is.character(sg_sha) && length(sg_sha) == 1L && nzchar(trimws(sg_sha)) &&
        !is.null(f_sha) && is.character(f_sha) && length(f_sha) == 1L && nzchar(trimws(f_sha))) {
      n <- min(nchar(trimws(sg_sha)), nchar(trimws(f_sha)))
      if (n < 7L || tolower(substr(trimws(sg_sha), 1L, n)) != tolower(substr(trimws(f_sha), 1L, n))) {
        errs <- c(errs, sprintf(
          "%s : static_guards.measured_at_sha=%s != head_sha=%s (E2)",
          path, trimws(sg_sha), trimws(f_sha)
        ))
      }
    }
  }
  errs
}

if (!file.exists(status_path)) {
  if (file.exists(facts_path) && length(args) >= 4L) {
    f_errs <- check_preprint_facts(facts_path, expected_sha)
    if (length(f_errs)) {
      for (p in f_errs) cat(sprintf("ERREUR : %s\n", p))
      quit(save = "no", status = 1L)
    }
    cat(sprintf("---- Resume : 0 desaccord — %s conforme (E2) ----\n", facts_path))
    quit(save = "no", status = 0L)
  }
  cat("RAS : pas de STATUS.md à vérifier (clone frais, §7)\n")
  quit(save = "no", status = 0L)
}
# §0 uniquement : du titre « ## 0. » jusqu'au prochain titre « ## » — découpage
# PAR LIGNES (un regex `.` ne traverse pas les \n, et les fins CRLF/LF varient).
status_lines <- readLines(status_path, warn = FALSE, encoding = "UTF-8")
i0 <- grep("^## 0\\.", status_lines)[1]
if (is.na(i0)) fail("§0 introuvable dans STATUS.md — la baseline n'est plus déclarée")
headings <- grep("^## ", status_lines)
i1 <- headings[headings > i0][1]
if (is.na(i1)) i1 <- length(status_lines) + 1L
section0 <- paste(status_lines[i0:(i1 - 1L)], collapse = "\n")
section0_lines <- status_lines[i0:(i1 - 1L)]

# Toutes les baselines revendiquées dans §0 — elles doivent coïncider.
claims_m <- gregexpr("failed=\\d+ passed=\\d+ error=\\d+ skipped=\\d+", section0, perl = TRUE)
claims_txt <- regmatches(section0, claims_m)[[1]]
if (!length(claims_txt)) fail("§0 ne revendique aucune baseline chiffrée (failed=/passed=/…)")
if (length(unique(claims_txt)) > 1L) {
  fail(sprintf("§0 porte %d baselines CONTRADICTOIRES : %s",
               length(unique(claims_txt)), paste(unique(claims_txt), collapse = "  VS  ")))
}
# Comptes de fichiers : uniquement sur les LIGNES qui portent une baseline
# (sinon « 3 fichiers de R/ à couverture nulle » du tableau serait capté) ;
# comparaison sur les ENTIERS (« 173** fichiers » et « 173 fichiers » = pareil).
claim_lines <- grep("failed=\\d+ passed=\\d+", section0_lines, value = TRUE)
nf <- unlist(regmatches(claim_lines, gregexpr("\\d+\\*{0,2}\\s*fichiers", claim_lines, perl = TRUE)))
nf_n <- as.integer(sub("\\*{0,2}\\s*fichiers", "", nf))
if (length(unique(nf_n)) > 1L) {
  fail(sprintf("§0 porte %d comptes de fichiers CONTRADICTOIRES : %s",
               length(unique(nf_n)), paste(unique(nf_n), collapse = "  VS  ")))
}
claim_nfiles <- if (length(nf_n)) nf_n[1] else NA_integer_
getn <- function(txt, tag) {
  m <- regmatches(txt, regexpr(paste0(tag, "=(\\d+)"), txt))
  if (!length(m)) return(NA_integer_)
  as.integer(sub(paste0(tag, "="), "", m))
}
claim <- c(failed = getn(claims_txt[1], "failed"), passed = getn(claims_txt[1], "passed"),
           error = getn(claims_txt[1], "error"), skipped = getn(claims_txt[1], "skipped"))

problems <- character(0)

mode_txt <- ""
if (file.exists(results_path)) {
  res_lines <- readLines(results_path, warn = FALSE)
  # M-SH4 : exactement UNE ligne BILAN. Un relevé mergé/contaminé qui en porte
  # plusieurs est AMBIGU — le garde ne doit jamais en choisir une au hasard
  # (l'ancien regexpr prenait le PREMIER match, faux verdict dans les 2 sens).
  n_bilan <- sum(grepl("^BILAN:", res_lines))
  if (n_bilan != 1L) {
    problems <- append(problems, sprintf(
      "relevé porte %d lignes BILAN (exactement 1 requis)", n_bilan))
  }
  res_txt <- paste(res_lines, collapse = "\n")
  bilan <- regmatches(res_txt, regexpr("BILAN: [^|]*", res_txt))
  if (!length(bilan)) {
    problems <- append(problems, "full_suite_results.txt présent mais sans ligne BILAN")
  } else {
    mode_m <- regmatches(bilan, regexpr("mode=sharded_\\d+", bilan))
    if (length(mode_m)) mode_txt <- paste0(" [", mode_m, "]")
    fact <- c(failed = getn(bilan, "failed"), passed = getn(bilan, "passed"),
              error = getn(bilan, "error"), skipped = getn(bilan, "skipped"))
    diffs <- names(claim)[which(claim != fact)]
    if (length(diffs)) {
      problems <- append(problems, sprintf(
        "BILAN contredit §0 sur %s (document : %s / relevé : %s)", paste(diffs, collapse = ","),
        claims_txt[1], trimws(sub("\\|.*$", "", bilan))))
    }
  }
  # NB : le « CENSUS: total » du RELEVÉ décrit la population du run mesuré —
  # il n'est PAS comparé ici (il diverge légitimement à chaque test ajouté).
  # Le compte de fichiers de §0 est confronté au census COURANT (bloc suivant).
} else {
  cat("Note : aucun full_suite_results.txt local — les chiffres de §0 ne sont pas confrontés au relevé.\n")
}

if (file.exists(census_path)) {
  cen_all <- paste(readLines(census_path, warn = FALSE), collapse = "\n")
  cen <- regmatches(cen_all, regexpr("CENSUS: total=\\d+", cen_all))
  if (length(cen)) {
    fact_n <- as.integer(sub("CENSUS: total=", "", cen))
    if (!is.na(claim_nfiles) && fact_n != claim_nfiles) {
      problems <- append(problems, sprintf(
        "census.txt (%d fichiers) contredit §0 (%d fichiers)", fact_n, claim_nfiles))
    }
  }
} else {
  cat("Note : pas de docs/audits/census.txt (clone frais, §7) — régénérer avec tools/build_census.R.\n")
}

if (file.exists(facts_path)) {
  f_errs <- check_preprint_facts(facts_path, expected_sha)
  if (length(f_errs)) problems <- append(problems, f_errs)
} else if (length(args) >= 4L) {
  problems <- append(problems, sprintf("preprint_facts.json introuvable : %s", facts_path))
}

if (length(problems)) {
  for (p in problems) cat(sprintf("ERREUR : %s\n", p))
  cat(sprintf("---- Resume : %d desaccord(s) document vs releve ----\n", length(problems)))
  quit(save = "no", status = 1L)
}
cat(sprintf("---- Resume : 0 desaccord — §0 (%s ; %s fichiers)%s concorde avec les faits disponibles ----\n",
            claims_txt[1], if (is.na(claim_nfiles)) "?" else claim_nfiles, mode_txt))
quit(save = "no", status = 0L)

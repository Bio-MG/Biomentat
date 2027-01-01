# =============================================================================
# provenance.R — Manifeste de provenance des analyses (CHRYSALIS 2C)
# =============================================================================
# PRINCIPE (AGENTS.md, regle 7) : la provenance est PRODUITE a chaque etape
# d'analyse — new_provenance_entry() au moment ou le calcul reussit,
# provenance_append() immediatement apres — et seulement CONSOLIDEE au moment
# du rapport (provenance_to_dataframe()). Elle n'est JAMAIS reconstruite apres
# coup. Aucune logique de rendu de rapport ici : uniquement la structure de
# donnees et les appenders.
#
# D2 M5 lot 1 (2026-10-25) : ce fichier demenage R/core/ -> tools/pkg_skeleton/R/
# (deplacement physique seul, app.R le source() a la meme position d'ordre ;
# cf. cartographie d2_reports_cartography.md §1).
#
# Dependances :
#   - state.R (state_get/state_set) pour l'appending dans l'etat
#     partage ; chargé paresseusement ci-dessous si absent (convention des
#     shims bulk_helpers.R / sc_state.R). Le socle vit dans le meme arbre
#     paquet depuis ce lot.
#   - 'digest' (optionnel, requireNamespace) pour l'empreinte du jeu de
#     donnees ; sans lui, dataset_hash reste NA.
#   - Aucune dependance directe Seurat/DESeq2 : les versions logicielles sont
#     collectees dynamiquement pour les packages installes uniquement.
# =============================================================================

if (!exists("state_get", envir = globalenv(), mode = "function") ||
    !exists("state_set", envir = globalenv(), mode = "function")) {
  # M5 lot 1 : state.R vit dans l'arbre du paquet — le shim suit le chemin.
  for (.p in c("tools/pkg_skeleton/R/state.R",
               file.path(getwd(), "tools", "pkg_skeleton", "R", "state.R"))) {
    if (file.exists(.p)) { sys.source(.p, envir = globalenv()); break }
  }
}

# Packages dont la version est enregistree quand ils sont installes (les
# cles scientifiques du roadmap ; la liste peut s'etendre sans breaking change
# puisque seuls les packages presents figurent dans le manifeste).
.provenance_pkg_candidates <- c(
  "Seurat", "SeuratObject", "DESeq2", "edgeR", "limma",
  "clusterProfiler", "slingshot", "scran", "BPCells", "mirai", "digest",
  "liana", "OmnipathR"
)

#' Collecter les versions logicielles (R + packages installes parmi les cles)
#'
#' @return Vecteur character nomme, toujours au moins l'entree "R".
.provenance_versions <- function() {
  v <- c(R = paste0(R.version$major, ".", R.version$minor))
  for (pkg in .provenance_pkg_candidates) {
    path <- tryCatch(find.package(pkg, quiet = TRUE), error = function(e) character(0))
    if (length(path) == 1L && nzchar(path)) {
      version <- tryCatch(
        as.character(utils::packageVersion(pkg)),
        error = function(e) NA_character_
      )
      if (!is.na(version)) v[pkg] <- version
    }
  }
  v
}

#' Identite d'un jeu de donnees : nom, empreinte, dimensions
#'
#' - NULL                      -> tout NA (etape sans dataset identifiable)
#' - chaine de caracteres      -> nom direct (ex. accession GEO), pas d'empreinte
#' - objet a `dim()` (matrice, data.frame, Seurat) -> dimensions + empreinte :
#'     * objet < ~10 Mo  : empreinte EXACTE (digest de l'objet serialise)
#'     * objet volumineux: empreinte SUPERFICIELLE (dims + classe + taille),
#'       hash_exact = FALSE — on ne serialise jamais des gigaoctets juste
#'       pour la provenance.
#'
#' @param dataset Objet ou nom de jeu de donnees.
#' @return list(name=, hash=, hash_exact=, dims=) — dims toujours longueur 2.
.provenance_dataset_identity <- function(dataset) {
  na_dims <- c(NA_integer_, NA_integer_)
  if (is.null(dataset)) {
    return(list(name = NA_character_, hash = NA_character_, hash_exact = NA,
                dims = na_dims))
  }
  if (is.character(dataset) && length(dataset) == 1L) {
    return(list(name = dataset, hash = NA_character_, hash_exact = NA,
                dims = na_dims))
  }

  dims <- tryCatch(dim(dataset), error = function(e) NULL)
  dims <- if (is.null(dims) || length(dims) == 0L || all(is.na(dims))) na_dims else dims
  if (length(dims) == 1L) dims <- c(dims, NA_integer_)
  dims <- as.integer(dims[seq_len(2L)])

  # Nom lisible pour un objet Seurat (nom du projet) ; NA sinon.
  nm <- tryCatch(
    if (inherits(dataset, "Seurat")) as.character(dataset@project.name) else NA_character_,
    error = function(e) NA_character_
  )

  hash <- NA_character_
  hash_exact <- NA
  if (requireNamespace("digest", quietly = TRUE)) {
    size_bytes <- tryCatch(as.numeric(utils::object.size(dataset)), error = function(e) 0)
    if (is.finite(size_bytes) && size_bytes > 0 && size_bytes < 1e7) {
      hash <- digest::digest(dataset, algo = "xxhash64")
      hash_exact <- TRUE
    } else {
      hash <- digest::digest(
        list(dims = dims, classe = class(dataset)[1], taille_Mo = round(size_bytes / 1e6, 3)),
        algo = "xxhash64"
      )
      hash_exact <- FALSE
    }
  }

  list(name = nm, hash = hash, hash_exact = hash_exact, dims = dims)
}

#' Construire une entree de provenance (PRODUITE a l'etape d'analyse)
#'
#' @param analysis_id Identifiant unique de l'etape (ex. "sc-trajectory-1").
#' @param method Methode appliquee (ex. "slingshot", "deseq2").
#' @param parameters Liste nommee des parametres REELLEMENT utilises — ne pas
#'   inventer de parametres, enregistrer uniquement ce qui existait deja.
#' @param dataset Objet (matrice/data.frame/Seurat) ou nom du jeu de donnees.
#' @param cells_used,cells_excluded Cellules utilisees/exclues (scalaire
#'   numerique ou vecteur d'identifiants ; NULL si non applicable).
#' @param seed Graine (NULL si non fixee).
#' @param warnings Vecteur character (vide si aucune).
#' @param timestamp POSIXct, horodatage de PRODUCTION.
#' @return Liste plate documentee.
new_provenance_entry <- function(analysis_id, method, parameters = list(),
                                 dataset = NULL, cells_used = NULL,
                                 cells_excluded = NULL, seed = NULL,
                                 warnings = character(0),
                                 timestamp = Sys.time()) {
  analysis_id <- as.character(analysis_id)
  if (length(analysis_id) != 1L || is.na(analysis_id) || !nzchar(analysis_id)) {
    stop("new_provenance_entry() : 'analysis_id' requis (chaine non vide).", call. = FALSE)
  }
  method <- as.character(method)
  if (length(method) != 1L || is.na(method) || !nzchar(method)) {
    stop("new_provenance_entry() : 'method' requise (chaine non vide).", call. = FALSE)
  }

  ds <- .provenance_dataset_identity(dataset)

  list(
    analysis_id     = analysis_id,
    method          = method,
    timestamp       = timestamp,
    dataset_name    = ds$name,
    dataset_hash    = ds$hash,
    hash_exact      = ds$hash_exact,
    dataset_dims    = ds$dims,
    parameters      = as.list(parameters),
    versions        = .provenance_versions(),
    cells_used      = cells_used,
    cells_excluded  = cells_excluded,
    seed            = seed,
    warnings        = as.character(warnings)
  )
}

#' Ajouter une entree au champ `provenance` de l'etat (PRODUITE, jamais reconstruite)
#'
#' @param state Etat partage (reactiveValues/environment, cf. R/core/state.R).
#'   NULL est tolere et ignore silencieusement : un module sans etat partage
#'   ne doit pas planter parce qu'il produit sa provenance.
#' @param entry Entree issue de new_provenance_entry().
#' @return invisible(index de l'entree), invisible(NULL) si state NULL.
provenance_append <- function(state, entry) {
  if (is.null(state)) return(invisible(NULL))
  if (!is.list(entry) || is.null(entry$analysis_id) || is.null(entry$method)) {
    stop("provenance_append() : 'entry' doit provenir de new_provenance_entry().", call. = FALSE)
  }
  cur <- state_get(state, "provenance")
  if (is.null(cur)) cur <- list()
  # NB : un data.frame EST un is.list() — refuse explicitement, sinon
  # l'appending [[<- exploserait avec un message obscur.
  if (!is.list(cur) || is.data.frame(cur)) {
    stop("provenance_append() : le champ 'provenance' de l'etat n'est pas une liste — etat corrompu.", call. = FALSE)
  }
  entry$index <- length(cur) + 1L
  cur[[entry$index]] <- entry
  state_set(state, "provenance", cur)
  invisible(entry$index)
}

#' Aplatir toutes les entrees de provenance pour consommation par le rapport
#'
#' CONSOLIDATION uniquement (regle 7) : cette fonction lit ce qui a ete
#' PRODUIT, ne deduit rien, ne complete rien.
#'
#' @param state Etat partage (ou NULL).
#' @return data.frame une ligne par entree, colonnes stables (vide mais
#'   correctement typee si aucune entree).
provenance_to_dataframe <- function(state) {
  entries <- if (is.null(state)) NULL else state_get(state, "provenance")

  .fmt_vec  <- function(v) paste(v, collapse = "; ")
  .params_str <- function(p) {
    if (length(p) == 0L) return("")
    .fmt_vec(vapply(names(p), function(k) {
      sprintf("%s=%s", k, paste(format(p[[k]]), collapse = ","))
    }, character(1)))
  }
  .versions_str <- function(v) {
    if (length(v) == 0L) return("")
    .fmt_vec(vapply(names(v), function(k) sprintf("%s=%s", k, v[[k]]), character(1)))
  }
  .count_str <- function(x) {
    if (is.null(x)) ""
    else if (length(x) == 1L) format(x)
    else as.character(length(x))
  }
  .ts_str <- function(ts) {
    tryCatch(format(ts, "%Y-%m-%d %H:%M:%S"), error = function(e) as.character(ts))
  }

  cols <- c("analysis_id", "method", "timestamp", "dataset_name", "dataset_hash",
            "hash_exact", "dataset_n_rows", "dataset_n_cols", "parameters",
            "versions", "cells_used", "cells_excluded", "seed", "warnings")
  empty_df <- as.data.frame(
    setNames(rep(list(character(0)), length(cols)), cols),
    stringsAsFactors = FALSE
  )
  if (is.null(entries) || length(entries) == 0L) return(empty_df)

  rows <- lapply(entries, function(e) {
    data.frame(
      stringsAsFactors = FALSE,
      analysis_id     = as.character(e$analysis_id %||% ""),
      method          = as.character(e$method %||% ""),
      timestamp       = .ts_str(e$timestamp),
      dataset_name    = as.character(e$dataset_name %||% ""),
      dataset_hash    = as.character(e$dataset_hash %||% ""),
      hash_exact      = as.character(e$hash_exact %||% ""),
      dataset_n_rows  = as.character(e$dataset_dims[[1]] %||% ""),
      dataset_n_cols  = as.character(e$dataset_dims[[2]] %||% ""),
      parameters      = .params_str(e$parameters),
      versions        = .versions_str(e$versions),
      cells_used      = .count_str(e$cells_used),
      cells_excluded  = .count_str(e$cells_excluded),
      seed            = .count_str(e$seed),
      warnings        = .fmt_vec(e$warnings %||% character(0))
    )
  })
  do.call(rbind, rows)
}

#' #15 biomentat-methods-drafter : rédige une section Matériel & Méthodes
#' déterministe à partir de la provenance enregistrée (aucune hallucination).
#'
#' @param state_or_entries État partagé (`state_get(..., "provenance")`) ou
#'   liste directe d'entrées `new_provenance_entry()`.
#' @param lang Langue de sortie (`"fr"` ou `"en"`).
#' @param dataset_label Nom lisible du jeu de données (optionnel).
#' @return Liste `list(markdown, text, n_steps, packages_cited)`.
#' @export
build_methods_draft <- function(state_or_entries,
                                lang = c("fr", "en"),
                                dataset_label = NULL) {
  lang <- match.arg(lang)
  entries <- if (is.null(state_or_entries)) {
    list()
  } else if (is.data.frame(state_or_entries)) {
    if ("analysis_id" %in% colnames(state_or_entries) && nrow(state_or_entries) > 0L) {
      lapply(seq_len(nrow(state_or_entries)), function(i) {
        row <- state_or_entries[i, , drop = FALSE]
        list(
          analysis_id = as.character(row$analysis_id[1L]),
          method = if ("method" %in% colnames(row)) as.character(row$method[1L]) else NA_character_,
          timestamp_utc = if ("timestamp_utc" %in% colnames(row)) as.character(row$timestamp_utc[1L]) else NA_character_,
          parameters = list(),
          dataset = list(),
          warnings = character(0)
        )
      })
    } else {
      list()
    }
  } else if (inherits(state_or_entries, "reactivevalues") || is.environment(state_or_entries)) {
    state_get(state_or_entries, "provenance") %||% list()
  } else if (is.list(state_or_entries) &&
             all(vapply(state_or_entries, function(x) is.list(x) && !is.null(x$analysis_id), logical(1)))) {
    state_or_entries
  } else {
    state_get(state_or_entries, "provenance") %||% list()
  }

  if (length(entries) == 0L) {
    msg <- if (identical(lang, "en")) {
      "No analysis steps recorded in provenance."
    } else {
      "Aucune \u00e9tape d'analyse enregistr\u00e9e dans la provenance."
    }
    return(list(markdown = msg, text = msg, n_steps = 0L, packages_cited = character(0)))
  }

  df <- provenance_to_dataframe(
    if (inherits(state_or_entries, "reactivevalues") || is.environment(state_or_entries)) {
      state_or_entries
    } else {
      list(provenance = entries)
    }
  )
  pkgs <- character(0)
  for (e in entries) {
    v <- e$versions
    if (length(v) > 0L && !is.null(names(v))) {
      for (nm in names(v)) pkgs[[nm]] <- as.character(v[[nm]])
    }
  }
  pkg_str <- if (length(pkgs) > 0L) {
    paste(sprintf("%s (%s)", names(pkgs), unname(pkgs)), collapse = ", ")
  } else {
    paste0("R (", R.version$major, ".", R.version$minor, ")")
  }

  hdr <- if (identical(lang, "en")) "## Materials and Methods" else "## Mat\u00e9riel et M\u00e9thodes"
  intro <- if (identical(lang, "en")) {
    sprintf(
      "Analyses were performed with Biomentat using %s%s.",
      pkg_str,
      if (!is.null(dataset_label) && nzchar(dataset_label)) sprintf(" on dataset '%s'", dataset_label) else ""
    )
  } else {
    sprintf(
      "Les analyses ont \u00e9t\u00e9 r\u00e9alis\u00e9es avec Biomentat \u00e0 l'aide de %s%s.",
      pkg_str,
      if (!is.null(dataset_label) && nzchar(dataset_label)) sprintf(" sur le jeu \u00ab %s \u00bb", dataset_label) else ""
    )
  }

  bullets <- vapply(seq_len(nrow(df)), function(i) {
    parts <- c(
      sprintf("**%s** (`%s`)", df$analysis_id[i], df$method[i]),
      if (nzchar(df$parameters[i])) paste0(if (identical(lang, "en")) "parameters: " else "param\u00e8tres : ", df$parameters[i]),
      if (nzchar(df$cells_used[i])) paste0(if (identical(lang, "en")) "cells used: " else "cellules utilis\u00e9es : ", df$cells_used[i]),
      if (nzchar(df$seed[i])) paste0("seed: ", df$seed[i])
    )
    paste0("- ", paste(parts[!is.na(parts) & nzchar(parts)], collapse = " ; "), ".")
  }, character(1L))

  md <- paste(c(hdr, "", intro, "", bullets), collapse = "\n")
  txt <- gsub("[`*]", "", md)
  list(
    markdown = md,
    text = txt,
    n_steps = nrow(df),
    packages_cited = pkgs
  )
}

# ==============================================================================
# SOTA Wave 1 — Lane A (AI-03, AI-09): W3C-PROV JSON-LD + Executable
# .ipynb / .qmd Pipeline Export (100% pure R, zero-dep, deterministic, no paths)
# ==============================================================================

.prov_extract_entries <- function(state_or_entries) {
  if (is.null(state_or_entries)) return(list())
  if (is.data.frame(state_or_entries)) {
    if ("analysis_id" %in% colnames(state_or_entries) && nrow(state_or_entries) > 0L) {
      return(lapply(seq_len(nrow(state_or_entries)), function(i) {
        row <- state_or_entries[i, , drop = FALSE]
        list(
          analysis_id = as.character(row$analysis_id[1L]),
          method = if ("method" %in% colnames(row)) as.character(row$method[1L]) else "unknown",
          timestamp = if ("timestamp" %in% colnames(row)) as.character(row$timestamp[1L]) else "",
          parameters = list(),
          versions = c(R = paste0(R.version$major, ".", R.version$minor))
        )
      }))
    }
    return(list())
  }
  if (inherits(state_or_entries, "reactivevalues") || is.environment(state_or_entries)) {
    return(state_get(state_or_entries, "provenance") %||% list())
  }
  if (is.list(state_or_entries) && !is.null(state_or_entries$provenance) && is.list(state_or_entries$provenance)) {
    return(state_or_entries$provenance)
  }
  if (is.list(state_or_entries) &&
      all(vapply(state_or_entries, function(x) is.list(x) && !is.null(x$analysis_id), logical(1)))) {
    return(state_or_entries)
  }
  list()
}

.prov_scrub_paths <- function(x) {
  if (is.character(x)) {
    out <- gsub("[A-Za-z]:\\\\[^\\s\"'<>]*", "<redacted-path>", x, perl = TRUE)
    out <- gsub("[A-Za-z]:/[^\\s\"'<>]+", "<redacted-path>", out, perl = TRUE)
    out <- gsub("/(?:Users|home|tmp|var|mnt)/[^\\s\"'<>]*", "<redacted-path>", out, perl = TRUE)
    return(out)
  }
  if (is.list(x)) {
    res <- lapply(x, .prov_scrub_paths)
    names(res) <- names(x)
    return(res)
  }
  x
}

.prov_normalize_origin <- function(origin) {
  val <- tolower(trimws(as.character(origin %||% "human")[1L]))
  if (val %in% c("ai", "agent", "llm", "assistant", "bot")) "AI" else "Human"
}

.prov_entry_origin <- function(entry, default_origin = "Human") {
  raw <- entry$origin %||% (if (is.list(entry$parameters)) entry$parameters$origin else NULL) %||% default_origin
  .prov_normalize_origin(raw)
}

.prov_entry_hash <- function(entry) {
  h <- entry$dataset_hash %||% (if (is.list(entry$dataset)) entry$dataset$hash else NULL)
  if (is.null(h) || length(h) == 0L || is.na(h[1L]) || !nzchar(as.character(h[1L]))) {
    return(NA_character_)
  }
  as.character(h[1L])
}

.prov_slug <- function(x) {
  s <- gsub("[^A-Za-z0-9_.-]+", "_", trimws(as.character(x %||% "item")[1L]))
  s <- gsub("^_+|_+$", "", s)
  if (nzchar(s)) s else "item"
}

#' AI-03: Build deterministic W3C-PROV DAG edges distinguishing Human vs AI origin
#'
#' @param state_or_entries Shared state object or list of `new_provenance_entry()` records.
#' @param origin Default origin (`"Human"` or `"AI"`) when an entry omits `origin`.
#' @return A `data.frame` with columns `source_id`, `source_type`, `relation`,
#'   `target_id`, `target_type`, `origin`, `step_index`.
provenance_w3c_dag_edges <- function(state_or_entries, origin = "Human") {
  default_orig <- .prov_normalize_origin(origin)
  entries <- .prov_extract_entries(state_or_entries)
  empty_df <- data.frame(
    source_id = character(0),
    source_type = character(0),
    relation = character(0),
    target_id = character(0),
    target_type = character(0),
    origin = character(0),
    step_index = integer(0),
    stringsAsFactors = FALSE
  )
  if (!length(entries)) return(empty_df)

  rows <- list()
  prev_entity_id <- NULL
  for (i in seq_along(entries)) {
    e <- entries[[i]]
    orig <- .prov_entry_origin(e, default_origin = default_orig)
    aid_slug <- .prov_slug(e$analysis_id %||% sprintf("step_%02d", i))
    act_id <- sprintf("biomentat:activity/%02d_%s", i, aid_slug)
    out_ent_id <- sprintf("biomentat:entity/output_%02d_%s", i, aid_slug)
    agent_id <- if (identical(orig, "AI")) "biomentat:agent/ai" else "biomentat:agent/human"

    in_ent_id <- if (!is.null(prev_entity_id)) {
      prev_entity_id
    } else {
      ds_h <- .prov_entry_hash(e)
      ds_nm <- e$dataset_name %||% NA_character_
      if (!is.na(ds_h)) {
        sprintf("biomentat:entity/dataset_%s", .prov_slug(ds_h))
      } else if (!is.na(ds_nm) && nzchar(as.character(ds_nm))) {
        sprintf("biomentat:entity/dataset_%s", .prov_slug(ds_nm))
      } else {
        "biomentat:entity/dataset_initial"
      }
    }

    rows[[length(rows) + 1L]] <- data.frame(source_id = act_id, source_type = "prov:Activity", relation = "prov:used", target_id = in_ent_id, target_type = "prov:Entity", origin = orig, step_index = as.integer(i), stringsAsFactors = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(source_id = out_ent_id, source_type = "prov:Entity", relation = "prov:wasGeneratedBy", target_id = act_id, target_type = "prov:Activity", origin = orig, step_index = as.integer(i), stringsAsFactors = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(source_id = act_id, source_type = "prov:Activity", relation = "prov:wasAssociatedWith", target_id = agent_id, target_type = "prov:Agent", origin = orig, step_index = as.integer(i), stringsAsFactors = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(source_id = out_ent_id, source_type = "prov:Entity", relation = "prov:wasDerivedFrom", target_id = in_ent_id, target_type = "prov:Entity", origin = orig, step_index = as.integer(i), stringsAsFactors = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(source_id = out_ent_id, source_type = "prov:Entity", relation = "prov:wasAttributedTo", target_id = agent_id, target_type = "prov:Agent", origin = orig, step_index = as.integer(i), stringsAsFactors = FALSE)
    prev_entity_id <- out_ent_id
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' AI-03: Export provenance graph as deterministic W3C-PROV JSON-LD
#'
#' Records `prov:Entity`, `prov:Activity`, and `prov:Agent` nodes distinguishing
#' `Human` vs `AI` origin. Never includes raw local filesystem paths.
#'
#' @param state_or_entries Shared state object or list of `new_provenance_entry()` records.
#' @param origin Default origin (`"Human"` or `"AI"`).
#' @param dataset_label Optional sanitized dataset label.
#' @param pretty Logical; pretty-print JSON-LD output.
#' @return List with `doc`, `json`, `n_entities`, `n_activities`, `n_agents`, and `edges`.
provenance_to_w3c_prov_jsonld <- function(
  state_or_entries,
  origin = "Human",
  dataset_label = NULL,
  pretty = TRUE
) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("provenance_to_w3c_prov_jsonld() requires package 'jsonlite'.", call. = FALSE)
  }
  default_orig <- .prov_normalize_origin(origin)
  entries <- .prov_extract_entries(state_or_entries)
  edges <- provenance_w3c_dag_edges(entries, origin = default_orig)

  entities <- list()
  activities <- list()
  agents_seen <- character(0)

  add_entity <- function(eid, label, extra = list()) {
    if (!eid %in% names(entities)) {
      node <- c(
        list(`@id` = eid, `@type` = "prov:Entity", `biomentat:label` = label),
        extra
      )
      entities[[eid]] <<- node
    }
  }

  prev_entity_id <- NULL
  for (i in seq_along(entries)) {
    e <- entries[[i]]
    orig <- .prov_entry_origin(e, default_origin = default_orig)
    agents_seen <- unique(c(agents_seen, orig))
    aid_raw <- as.character(e$analysis_id %||% sprintf("step_%02d", i))
    aid_slug <- .prov_slug(aid_raw)
    act_id <- sprintf("biomentat:activity/%02d_%s", i, aid_slug)
    out_ent_id <- sprintf("biomentat:entity/output_%02d_%s", i, aid_slug)
    agent_id <- if (identical(orig, "AI")) "biomentat:agent/ai" else "biomentat:agent/human"

    ds_h <- .prov_entry_hash(e)
    ds_nm <- if (!is.null(dataset_label) && nzchar(as.character(dataset_label)[1L]) && is.null(prev_entity_id)) {
      as.character(.prov_scrub_paths(as.character(dataset_label)[1L]))[1L]
    } else if (!is.null(e$dataset_name) && !is.na(e$dataset_name) && nzchar(as.character(e$dataset_name))) {
      as.character(.prov_scrub_paths(as.character(e$dataset_name)))[1L]
    } else {
      "initial_dataset"
    }

    in_ent_id <- if (!is.null(prev_entity_id)) {
      prev_entity_id
    } else if (!is.na(ds_h)) {
      sprintf("biomentat:entity/dataset_%s", .prov_slug(ds_h))
    } else if (!is.null(e$dataset_name) && !is.na(e$dataset_name) && nzchar(as.character(e$dataset_name))) {
      sprintf("biomentat:entity/dataset_%s", .prov_slug(e$dataset_name))
    } else {
      "biomentat:entity/dataset_initial"
    }

    in_extra <- list()
    if (!is.na(ds_h)) in_extra[["biomentat:datasetHash"]] <- ds_h
    add_entity(in_ent_id, ds_nm, extra = in_extra)

    clean_params <- .prov_scrub_paths(e$parameters %||% list())
    if (length(clean_params) > 0L && !is.null(names(clean_params))) {
      clean_params <- clean_params[order(names(clean_params))]
    }
    act_node <- list(
      `@id` = act_id,
      `@type` = "prov:Activity",
      `biomentat:stepIndex` = as.integer(i),
      `biomentat:analysisId` = aid_raw,
      `biomentat:method` = as.character(e$method %||% "unknown"),
      `biomentat:origin` = orig,
      `prov:used` = list(`@id` = in_ent_id),
      `prov:wasAssociatedWith` = list(`@id` = agent_id),
      `biomentat:parameters` = clean_params
    )
    if (!is.null(e$seed) && !is.na(e$seed)) {
      act_node[["biomentat:seed"]] <- as.integer(e$seed)
    }
    activities[[act_id]] <- act_node

    add_entity(
      out_ent_id,
      sprintf("Output of %s", aid_raw),
      extra = list(
        `prov:wasGeneratedBy` = list(`@id` = act_id),
        `prov:wasDerivedFrom` = list(`@id` = in_ent_id),
        `prov:wasAttributedTo` = list(`@id` = agent_id),
        `biomentat:origin` = orig
      )
    )
    prev_entity_id <- out_ent_id
  }

  agents <- list()
  if ("Human" %in% agents_seen) {
    agents[[length(agents) + 1L]] <- list(
      `@id` = "biomentat:agent/human",
      `@type` = list("prov:Agent", "prov:Person"),
      `biomentat:origin` = "Human",
      `biomentat:label` = "Human Operator"
    )
  }
  if ("AI" %in% agents_seen) {
    agents[[length(agents) + 1L]] <- list(
      `@id` = "biomentat:agent/ai",
      `@type` = list("prov:Agent", "prov:SoftwareAgent"),
      `biomentat:origin` = "AI",
      `biomentat:label` = "Biomentat AI Assistant"
    )
  }

  graph <- c(unname(entities), unname(activities), agents)
  doc <- list(
    `@context` = list(
      prov = "http://www.w3.org/ns/prov#",
      xsd = "http://www.w3.org/2001/XMLSchema#",
      biomentat = "https://biomentat.org/prov#"
    ),
    `@graph` = graph
  )
  json_txt <- as.character(jsonlite::toJSON(doc, auto_unbox = TRUE, pretty = isTRUE(pretty), null = "null"))
  list(
    doc = doc,
    json = json_txt,
    n_entities = length(entities),
    n_activities = length(activities),
    n_agents = length(agents),
    edges = edges
  )
}

.prov_format_r_params <- function(params) {
  clean <- .prov_scrub_paths(params %||% list())
  if (!length(clean) || is.null(names(clean))) return("list()")
  clean <- clean[order(names(clean))]
  parts <- vapply(names(clean), function(nm) {
    v <- clean[[nm]]
    val_txt <- if (is.character(v)) {
      paste0('"', gsub('"', '\\"', v, fixed = TRUE), '"')
    } else if (is.logical(v)) {
      paste(ifelse(v, "TRUE", "FALSE"), collapse = ", ")
    } else if (is.numeric(v)) {
      paste(format(v, scientific = FALSE, trim = TRUE), collapse = ", ")
    } else if (is.null(v)) {
      "NULL"
    } else {
      paste0('"', gsub('"', '\\"', as.character(v)[1L], fixed = TRUE), '"')
    }
    if (length(v) > 1L) val_txt <- sprintf("c(%s)", paste(val_txt, collapse = ", "))
    sprintf("  %s = %s", nm, val_txt)
  }, character(1))
  paste0("list(\n", paste(parts, collapse = ",\n"), "\n)")
}

.prov_to_source_lines <- function(lines) {
  if (!length(lines)) return(character(0))
  vapply(seq_along(lines), function(i) {
    if (i < length(lines)) paste0(lines[i], "\n") else lines[i]
  }, character(1))
}

#' AI-09: Export recorded provenance pipeline as executable Jupyter `.ipynb` (nbformat 4.5)
#'
#' Produces deterministic R-kernel notebook JSON without leaking local file paths.
#'
#' @param state_or_entries Shared state object or list of `new_provenance_entry()` records.
#' @param title Notebook title.
#' @param dataset_label Optional sanitized dataset label.
#' @param path Optional output `.ipynb` path. If `NULL`, nothing is written to disk.
#' @return List with `notebook`, `json`, `n_cells`, `n_steps`, and `path`.
provenance_export_ipynb <- function(
  state_or_entries,
  title = "Biomentat Reproducible Pipeline",
  dataset_label = NULL,
  path = NULL
) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("provenance_export_ipynb() requires package 'jsonlite'.", call. = FALSE)
  }
  entries <- .prov_extract_entries(state_or_entries)
  safe_title <- as.character(.prov_scrub_paths(as.character(title %||% "Biomentat Reproducible Pipeline")[1L]))[1L]
  safe_ds <- if (!is.null(dataset_label) && nzchar(as.character(dataset_label)[1L])) {
    as.character(.prov_scrub_paths(as.character(dataset_label)[1L]))[1L]
  } else {
    NULL
  }

  cells <- list()
  mk_cell <- function(cell_type, lines, idx) {
    c_obj <- list(
      id = sprintf("cell-%03d", idx),
      cell_type = cell_type,
      metadata = stats::setNames(list(), character(0)),
      source = as.list(.prov_to_source_lines(lines))
    )
    if (identical(cell_type, "code")) {
      c_obj$execution_count <- NULL
      c_obj$outputs <- list()
    }
    c_obj
  }

  hdr_lines <- c(
    sprintf("# %s", safe_title),
    "",
    sprintf("Generated from Biomentat provenance (%d recorded step(s)).", length(entries)),
    if (!is.null(safe_ds)) sprintf("Dataset: `%s`", safe_ds) else NULL,
    "Offline-safe export: local file paths are scrubbed."
  )
  cells[[1L]] <- mk_cell("markdown", hdr_lines, 1L)

  setup_lines <- c(
    "# Reproducible Biomentat setup",
    sprintf("# Target R version: %s.%s", R.version$major, R.version$minor),
    "pipeline_log <- list()"
  )
  cells[[2L]] <- mk_cell("code", setup_lines, 2L)

  for (i in seq_along(entries)) {
    e <- entries[[i]]
    aid <- as.character(.prov_scrub_paths(as.character(e$analysis_id %||% sprintf("step-%02d", i))))[1L]
    mth <- as.character(.prov_scrub_paths(as.character(e$method %||% "unknown")))[1L]
    code_lines <- c(
      sprintf("# Step %d: %s (%s)", i, aid, mth),
      if (!is.null(e$seed) && !is.na(e$seed)) sprintf("set.seed(%dL)", as.integer(e$seed)) else NULL,
      sprintf("params_%02d <- %s", i, .prov_format_r_params(e$parameters)),
      sprintf('pipeline_log[["%s"]] <- list(method = "%s", params = params_%02d)',
              gsub('"', '\\"', aid, fixed = TRUE),
              gsub('"', '\\"', mth, fixed = TRUE),
              i)
    )
    cells[[length(cells) + 1L]] <- mk_cell("code", code_lines, length(cells) + 1L)
  }

  cells[[length(cells) + 1L]] <- mk_cell("code", c("# Reproducibility check", "sessionInfo()"), length(cells) + 1L)

  nb <- list(
    nbformat = 4L,
    nbformat_minor = 5L,
    metadata = list(
      kernelspec = list(
        display_name = "R",
        language = "R",
        name = "ir"
      ),
      language_info = list(
        name = "R",
        version = paste0(R.version$major, ".", R.version$minor),
        mimetype = "text/x-r-source",
        file_extension = ".R"
      )
    ),
    cells = cells
  )

  json_txt <- as.character(jsonlite::toJSON(nb, auto_unbox = TRUE, pretty = TRUE, null = "null"))
  out_path <- NULL
  if (!is.null(path) && nzchar(trimws(as.character(path)[1L]))) {
    parent <- dirname(path)
    if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    writeLines(enc2utf8(json_txt), con = path, useBytes = TRUE)
    out_path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  }

  list(
    notebook = nb,
    json = json_txt,
    n_cells = length(cells),
    n_steps = length(entries),
    path = out_path
  )
}

#' AI-09: Export recorded provenance pipeline as executable Quarto `.qmd`
#'
#' Produces deterministic Quarto markdown without leaking local file paths.
#'
#' @param state_or_entries Shared state object or list of `new_provenance_entry()` records.
#' @param title Document title.
#' @param dataset_label Optional sanitized dataset label.
#' @param lang Language code (`"en"` or `"fr"`).
#' @param path Optional output `.qmd` path. If `NULL`, nothing is written to disk.
#' @return List with `markdown`, `n_steps`, and `path`.
provenance_export_qmd <- function(
  state_or_entries,
  title = "Biomentat Reproducible Pipeline",
  dataset_label = NULL,
  lang = "en",
  path = NULL
) {
  entries <- .prov_extract_entries(state_or_entries)
  is_en <- identical(tolower(as.character(lang %||% "en")[1L]), "en")
  safe_title <- as.character(.prov_scrub_paths(as.character(title %||% "Biomentat Reproducible Pipeline")[1L]))[1L]
  safe_ds <- if (!is.null(dataset_label) && nzchar(as.character(dataset_label)[1L])) {
    as.character(.prov_scrub_paths(as.character(dataset_label)[1L]))[1L]
  } else {
    NULL
  }

  lines <- c(
    "---",
    sprintf('title: "%s"', gsub('"', '\\"', safe_title, fixed = TRUE)),
    "format: html",
    "engine: knitr",
    "execute:",
    "  echo: true",
    "  warning: false",
    "---",
    "",
    if (is_en) "## Pipeline Overview" else "## Aper\u00e7u du pipeline",
    "",
    if (is_en) {
      sprintf("Recorded steps: **%d**%s.", length(entries), if (!is.null(safe_ds)) sprintf(" | Dataset: `%s`", safe_ds) else "")
    } else {
      sprintf("\u00c9tapes enregistr\u00e9es : **%d**%s.", length(entries), if (!is.null(safe_ds)) sprintf(" | Jeu : `%s`", safe_ds) else "")
    },
    "",
    "```{r setup}",
    sprintf("# Target R version: %s.%s", R.version$major, R.version$minor),
    "pipeline_log <- list()",
    "```",
    ""
  )

  for (i in seq_along(entries)) {
    e <- entries[[i]]
    aid <- as.character(.prov_scrub_paths(as.character(e$analysis_id %||% sprintf("step-%02d", i))))[1L]
    mth <- as.character(.prov_scrub_paths(as.character(e$method %||% "unknown")))[1L]
    chunk_lbl <- sprintf("step-%02d", i)
    lines <- c(
      lines,
      sprintf("### %d. %s (`%s`)", i, aid, mth),
      "",
      sprintf("```{r %s}", chunk_lbl),
      if (!is.null(e$seed) && !is.na(e$seed)) sprintf("set.seed(%dL)", as.integer(e$seed)) else NULL,
      sprintf("params_%02d <- %s", i, .prov_format_r_params(e$parameters)),
      sprintf('pipeline_log[["%s"]] <- list(method = "%s", params = params_%02d)',
              gsub('"', '\\"', aid, fixed = TRUE),
              gsub('"', '\\"', mth, fixed = TRUE),
              i),
      "```",
      ""
    )
  }

  lines <- c(
    lines,
    if (is_en) "## Session Info" else "## Informations de session",
    "",
    "```{r session-info}",
    "sessionInfo()",
    "```"
  )

  md <- paste(lines, collapse = "\n")
  out_path <- NULL
  if (!is.null(path) && nzchar(trimws(as.character(path)[1L]))) {
    parent <- dirname(path)
    if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    writeLines(enc2utf8(md), con = path, useBytes = TRUE)
    out_path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  }

  list(
    markdown = md,
    n_steps = length(entries),
    path = out_path
  )
}

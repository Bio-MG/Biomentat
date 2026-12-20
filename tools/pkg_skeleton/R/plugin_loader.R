# =============================================================================
# tools/pkg_skeleton/R/plugin_loader.R — Gate #19
# =============================================================================
# Chargeur controle de plugins/extensions tiers conforme aux contrats geles et
# a capability_registry.R (SOTA Gate #19).
#
# ROLE :
#   - Valider les manifestes plugin.json selon un schema strict (SemVer, API
#     majeure compatible, domaine, licence SPDX, politique reseau, points
#     d'entree et declarations de capacites).
#   - Gerer un registre isole (new.env(parent = emptyenv())) sans muter
#     ts_capability_registry().
#   - Charger des plugins depuis un repertoire en isolant le code source dans
#     un environnement enfant de baseenv() et en bloquant toute traversee de
#     chemin ("..").
#   - Logique PURE R (C2 : ZERO appel Shiny).
# =============================================================================

TS_PLUGIN_API_VERSION <- "1.0.0"
TS_PLUGIN_ALLOWED_DOMAINS <- c("bulk", "sc", "spatial", "core")
TS_PLUGIN_ALLOWED_NETWORK <- c("offline_strict", "optin_online")

.ts_plugin_is_scalar_chr <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
}

.ts_plugin_major <- function(ver) {
  if (!.ts_plugin_is_scalar_chr(ver)) return(NA_integer_)
  m <- regmatches(trimws(ver), regexpr("^[0-9]+", trimws(ver)))
  if (!length(m) || !nzchar(m)) return(NA_integer_)
  suppressWarnings(as.integer(m))
}

.ts_plugin_safe_rel_path <- function(p) {
  if (!.ts_plugin_is_scalar_chr(p)) return(FALSE)
  p <- trimws(p)
  if (grepl("^(/|\\\\|[A-Za-z]:)", p)) return(FALSE)
  parts <- strsplit(p, "[/\\\\]+")[[1L]]
  if (any(parts == "..") || any(parts == "")) return(FALSE)
  TRUE
}

.ts_plugin_normalize_capabilities <- function(caps, plugin_id, domain) {
  if (is.null(caps) || length(caps) == 0L) {
    return(list(ok = TRUE, errors = character(0), rows = NULL))
  }
  if (!is.list(caps)) {
    return(list(
      ok = FALSE,
      errors = "capabilities must be a list/array of capability objects",
      rows = NULL
    ))
  }
  if (is.data.frame(caps)) {
    caps <- lapply(seq_len(nrow(caps)), function(i) as.list(caps[i, , drop = FALSE]))
  }
  enums <- if (exists("TS_CAPABILITY_ENUMS", mode = "list")) {
    get("TS_CAPABILITY_ENUMS", mode = "list")
  } else {
    list(
      domain = TS_PLUGIN_ALLOWED_DOMAINS,
      storage = c("in_memory", "bpcells_disk", "anndata_disk", "both"),
      materialization = c("none", "sparse_subset", "dense_matrix", "png_raster",
                          "html_widget", "tabular"),
      subset_strategy = c("none", "top_variable", "sketch_or_cap", "sample_cells",
                          "quantile_clip"),
      worker_mode = c("sync", "mirai_daemon", "python_optin", "sync_or_mirai"),
      network_policy = TS_PLUGIN_ALLOWED_NETWORK
    )
  }

  errors <- character(0)
  rows <- vector("list", length(caps))
  for (i in seq_along(caps)) {
    item <- caps[[i]]
    if (!is.list(item)) {
      errors <- c(errors, sprintf("capabilities[%d] must be an object/list", i))
      next
    }
    op_id <- if (.ts_plugin_is_scalar_chr(item$operation_id)) {
      trimws(item$operation_id)
    } else {
      errors <- c(errors, sprintf("capabilities[%d].operation_id is required", i))
      next
    }
    dom <- if (.ts_plugin_is_scalar_chr(item$domain)) trimws(item$domain) else domain
    sto <- if (.ts_plugin_is_scalar_chr(item$storage)) trimws(item$storage) else "in_memory"
    mat <- if (.ts_plugin_is_scalar_chr(item$materialization)) trimws(item$materialization) else "tabular"
    sub <- if (.ts_plugin_is_scalar_chr(item$subset_strategy)) trimws(item$subset_strategy) else "none"
    wrk <- if (.ts_plugin_is_scalar_chr(item$worker_mode)) trimws(item$worker_mode) else "sync"
    net <- if (.ts_plugin_is_scalar_chr(item$network_policy)) trimws(item$network_policy) else "offline_strict"
    max_items <- if (!is.null(item$max_items) && length(item$max_items) == 1L && !is.na(item$max_items)) {
      suppressWarnings(as.integer(item$max_items))
    } else {
      NA_integer_
    }
    desc <- if (.ts_plugin_is_scalar_chr(item$description)) {
      trimws(item$description)
    } else {
      sprintf("Plugin %s capability %s", plugin_id, op_id)
    }

    checks <- list(
      domain = dom,
      storage = sto,
      materialization = mat,
      subset_strategy = sub,
      worker_mode = wrk,
      network_policy = net
    )
    for (nm in names(checks)) {
      if (!is.null(enums[[nm]]) && !(checks[[nm]] %in% enums[[nm]])) {
        errors <- c(
          errors,
          sprintf("capabilities[%d].%s invalid ('%s')", i, nm, checks[[nm]])
        )
      }
    }

    rows[[i]] <- data.frame(
      operation_id = paste0("plugin_", plugin_id, "_", op_id),
      domain = dom,
      storage = sto,
      materialization = mat,
      subset_strategy = sub,
      worker_mode = wrk,
      network_policy = net,
      max_items = max_items,
      description = desc,
      plugin_id = plugin_id,
      stringsAsFactors = FALSE
    )
  }

  valid_rows <- Filter(Negate(is.null), rows)
  row_df <- if (length(valid_rows) > 0L && length(errors) == 0L) {
    do.call(rbind, valid_rows)
  } else {
    NULL
  }
  list(ok = length(errors) == 0L, errors = errors, rows = row_df)
}

#' Validate a Biomentat plugin manifest
#'
#' Checks schema, SemVer, API compatibility (major version matching
#' `TS_PLUGIN_API_VERSION`), domain, license, network policy, entry points,
#' and optional `capabilities` declarations against `TS_CAPABILITY_ENUMS`.
#'
#' @param manifest Named list representing a parsed `plugin.json` manifest.
#' @return Named list with `ok` (logical), `errors` (character), `warnings`
#'   (character), and `normalized` (list or `NULL`).
ts_plugin_validate_manifest <- function(manifest) {
  errors <- character(0)
  warnings <- character(0)

  if (!is.list(manifest) || is.null(names(manifest))) {
    return(list(
      ok = FALSE,
      errors = "manifest must be a named list",
      warnings = warnings,
      normalized = NULL
    ))
  }

  id <- manifest$id
  if (!.ts_plugin_is_scalar_chr(id) ||
      !grepl("^[a-z][a-z0-9_-]{2,47}$", trimws(id))) {
    errors <- c(errors, "id must match ^[a-z][a-z0-9_-]{2,47}$")
  } else {
    id <- trimws(id)
  }

  name <- manifest$name
  if (!.ts_plugin_is_scalar_chr(name)) {
    errors <- c(errors, "name must be a non-empty string")
  } else {
    name <- trimws(name)
  }

  version <- manifest$version
  if (!.ts_plugin_is_scalar_chr(version) ||
      !grepl("^[0-9]+\\.[0-9]+\\.[0-9]+([+-][0-9A-Za-z.-]+)?$", trimws(version))) {
    errors <- c(errors, "version must be a valid SemVer string (x.y.z)")
  } else {
    version <- trimws(version)
  }

  api_version <- manifest$api_version
  expected_major <- .ts_plugin_major(TS_PLUGIN_API_VERSION)
  if (!.ts_plugin_is_scalar_chr(api_version) ||
      !grepl("^[0-9]+\\.[0-9]+\\.[0-9]+$", trimws(api_version))) {
    errors <- c(errors, "api_version must be a SemVer string (x.y.z)")
  } else {
    api_version <- trimws(api_version)
    maj <- .ts_plugin_major(api_version)
    if (is.na(maj) || maj != expected_major) {
      errors <- c(
        errors,
        sprintf("api_version major %s is incompatible with host %s",
                api_version, TS_PLUGIN_API_VERSION)
      )
    }
  }

  domain <- manifest$domain
  if (!.ts_plugin_is_scalar_chr(domain) ||
      !(trimws(domain) %in% TS_PLUGIN_ALLOWED_DOMAINS)) {
    errors <- c(
      errors,
      sprintf("domain must be one of: %s",
              paste(TS_PLUGIN_ALLOWED_DOMAINS, collapse = ", "))
    )
  } else {
    domain <- trimws(domain)
  }

  license <- manifest$license
  if (!.ts_plugin_is_scalar_chr(license)) {
    errors <- c(errors, "license must be a non-empty SPDX identifier")
  } else {
    license <- trimws(license)
  }

  network_policy <- if (!is.null(manifest$network_policy)) {
    manifest$network_policy
  } else {
    "offline_strict"
  }
  if (!.ts_plugin_is_scalar_chr(network_policy) ||
      !(trimws(network_policy) %in% TS_PLUGIN_ALLOWED_NETWORK)) {
    errors <- c(
      errors,
      sprintf("network_policy must be one of: %s",
              paste(TS_PLUGIN_ALLOWED_NETWORK, collapse = ", "))
    )
  } else {
    network_policy <- trimws(network_policy)
  }

  entry_fn <- if (.ts_plugin_is_scalar_chr(manifest$entry_fn)) trimws(manifest$entry_fn) else NULL
  entry_ui <- if (.ts_plugin_is_scalar_chr(manifest$entry_ui)) trimws(manifest$entry_ui) else NULL
  entry_server <- if (.ts_plugin_is_scalar_chr(manifest$entry_server)) trimws(manifest$entry_server) else NULL
  has_fn <- !is.null(entry_fn)
  has_module <- !is.null(entry_ui) && !is.null(entry_server)
  if (!has_fn && !has_module) {
    errors <- c(errors, "manifest must declare entry_fn or both entry_ui and entry_server")
  }
  if ((!is.null(entry_ui) && is.null(entry_server)) ||
      (is.null(entry_ui) && !is.null(entry_server))) {
    errors <- c(errors, "entry_ui and entry_server must both be declared together")
  }

  entry_file <- if (!is.null(manifest$entry_file)) manifest$entry_file else "plugin.R"
  if (!.ts_plugin_safe_rel_path(entry_file)) {
    errors <- c(errors, "entry_file must be a safe relative path without '..'")
  } else {
    entry_file <- trimws(entry_file)
  }

  cap_check <- if (.ts_plugin_is_scalar_chr(id) && .ts_plugin_is_scalar_chr(domain)) {
    .ts_plugin_normalize_capabilities(manifest$capabilities, id, domain)
  } else {
    list(ok = TRUE, errors = character(0), rows = NULL)
  }
  if (!cap_check$ok) {
    errors <- c(errors, cap_check$errors)
  }

  if (length(errors) > 0L) {
    return(list(ok = FALSE, errors = errors, warnings = warnings, normalized = NULL))
  }

  description <- if (.ts_plugin_is_scalar_chr(manifest$description)) {
    trimws(manifest$description)
  } else {
    ""
  }
  author <- if (.ts_plugin_is_scalar_chr(manifest$author)) {
    trimws(manifest$author)
  } else {
    "unknown"
  }

  if (identical(network_policy, "optin_online")) {
    warnings <- c(warnings, "plugin declares optin_online network_policy")
  }

  normalized <- list(
    id = id,
    name = name,
    version = version,
    api_version = api_version,
    domain = domain,
    license = license,
    network_policy = network_policy,
    description = description,
    author = author,
    entry_file = entry_file,
    entry_fn = entry_fn,
    entry_ui = entry_ui,
    entry_server = entry_server,
    capability_rows = cap_check$rows
  )

  list(ok = TRUE, errors = character(0), warnings = warnings, normalized = normalized)
}

#' Create a new isolated plugin registry
#'
#' @return An object of class `ts_plugin_registry` backed by an isolated
#'   environment with parent `emptyenv()`.
ts_plugin_registry_new <- function() {
  reg <- new.env(parent = emptyenv())
  reg$plugins <- list()
  reg$created_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  structure(reg, class = "ts_plugin_registry")
}

.ts_plugin_assert_registry <- function(registry) {
  if (!inherits(registry, "ts_plugin_registry") || !is.environment(registry)) {
    stop(errorCondition(
      "registry must be created with ts_plugin_registry_new()",
      class = c("ts_plugin_error", "error", "condition")
    ))
  }
}

#' Register a validated plugin into a registry
#'
#' @param registry A `ts_plugin_registry` object.
#' @param manifest Named list representing the plugin manifest.
#' @param fn_map Optional named list of R functions exposed by the plugin.
#' @param allow_overwrite Logical; allow replacing an existing plugin ID.
#' @param enforce_offline Logical; if `TRUE`, reject `optin_online` plugins.
#' @return Named list with `ok`, `id`, `errors`, `warnings`.
ts_plugin_register <- function(registry, manifest, fn_map = NULL,
                               allow_overwrite = FALSE,
                               enforce_offline = FALSE) {
  .ts_plugin_assert_registry(registry)

  val <- ts_plugin_validate_manifest(manifest)
  if (!val$ok) {
    return(list(ok = FALSE, id = manifest$id, errors = val$errors, warnings = val$warnings))
  }
  norm <- val$normalized

  if (isTRUE(enforce_offline) && identical(norm$network_policy, "optin_online")) {
    return(list(
      ok = FALSE,
      id = norm$id,
      errors = "plugin rejected: optin_online is disallowed when enforce_offline = TRUE",
      warnings = val$warnings
    ))
  }

  if ((norm$id %in% names(registry$plugins)) && !isTRUE(allow_overwrite)) {
    return(list(
      ok = FALSE,
      id = norm$id,
      errors = sprintf("plugin '%s' is already registered (set allow_overwrite = TRUE to replace)", norm$id),
      warnings = val$warnings
    ))
  }

  if (!is.null(fn_map)) {
    if (!is.list(fn_map) || (length(fn_map) > 0L && is.null(names(fn_map)))) {
      return(list(
        ok = FALSE,
        id = norm$id,
        errors = "fn_map must be a named list of functions",
        warnings = val$warnings
      ))
    }
    bad <- names(fn_map)[!vapply(fn_map, is.function, logical(1))]
    if (length(bad) > 0L) {
      return(list(
        ok = FALSE,
        id = norm$id,
        errors = sprintf("fn_map contains non-function entries: %s", paste(bad, collapse = ", ")),
        warnings = val$warnings
      ))
    }
  }

  registry$plugins[[norm$id]] <- list(
    manifest = norm,
    fn_map = fn_map %||% list(),
    registered_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )

  list(ok = TRUE, id = norm$id, errors = character(0), warnings = val$warnings)
}

#' Unregister a plugin by ID
#'
#' @param registry A `ts_plugin_registry` object.
#' @param id Plugin ID to remove.
#' @return Logical indicating whether the plugin existed and was removed.
ts_plugin_unregister <- function(registry, id) {
  .ts_plugin_assert_registry(registry)
  if (!.ts_plugin_is_scalar_chr(id) || !(id %in% names(registry$plugins))) {
    return(FALSE)
  }
  registry$plugins[[id]] <- NULL
  TRUE
}

#' List registered plugins as a sorted data.frame
#'
#' @param registry A `ts_plugin_registry` object.
#' @return Sorted `data.frame` summarizing registered plugins.
ts_plugin_list <- function(registry) {
  .ts_plugin_assert_registry(registry)
  ids <- sort(names(registry$plugins))
  if (length(ids) == 0L) {
    return(data.frame(
      id = character(0),
      name = character(0),
      version = character(0),
      api_version = character(0),
      domain = character(0),
      license = character(0),
      network_policy = character(0),
      n_capabilities = integer(0),
      stringsAsFactors = FALSE
    ))
  }
  rows <- lapply(ids, function(id) {
    m <- registry$plugins[[id]]$manifest
    n_cap <- if (is.data.frame(m$capability_rows)) nrow(m$capability_rows) else 0L
    data.frame(
      id = m$id,
      name = m$name,
      version = m$version,
      api_version = m$api_version,
      domain = m$domain,
      license = m$license,
      network_policy = m$network_policy,
      n_capabilities = as.integer(n_cap),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Return combined host + plugin capability registry without mutating host
#'
#' @param registry A `ts_plugin_registry` object.
#' @return `data.frame` with all rows from `ts_capability_registry()` plus any
#'   validated capabilities declared by registered plugins.
ts_plugin_capabilities <- function(registry) {
  .ts_plugin_assert_registry(registry)
  base_df <- if (exists("ts_capability_registry", mode = "function")) {
    ts_capability_registry()
  } else {
    data.frame(
      operation_id = character(0),
      domain = character(0),
      storage = character(0),
      materialization = character(0),
      subset_strategy = character(0),
      worker_mode = character(0),
      network_policy = character(0),
      max_items = integer(0),
      description = character(0),
      stringsAsFactors = FALSE
    )
  }
  base_df$source <- rep("host", nrow(base_df))

  plugin_rows <- list()
  for (id in sort(names(registry$plugins))) {
    cr <- registry$plugins[[id]]$manifest$capability_rows
    if (is.data.frame(cr) && nrow(cr) > 0L) {
      cr_out <- cr[, intersect(names(base_df), names(cr)), drop = FALSE]
      cr_out$source <- rep(paste0("plugin:", id), nrow(cr_out))
      plugin_rows[[length(plugin_rows) + 1L]] <- cr_out
    }
  }
  if (length(plugin_rows) == 0L) return(base_df)
  do.call(rbind, c(list(base_df), plugin_rows))
}

#' Scan a directory and load valid Biomentat plugins into a registry
#'
#' Each immediate subdirectory containing a `plugin.json` is validated. When
#' `source_code = TRUE`, `manifest$entry_file` (default `plugin.R`) is sourced
#' into an isolated child environment of `baseenv()`. Invalid plugins are
#' recorded in `rejected` without aborting discovery of other plugins.
#'
#' @param dir Path to directory containing plugin subdirectories.
#' @param registry Optional `ts_plugin_registry` (default: new empty registry).
#' @param source_code Logical; source plugin R code into an isolated env.
#' @param enforce_offline Logical; reject `optin_online` plugins.
#' @return Named list with `registry`, `loaded` (character), and `rejected`
#'   (data.frame with `dir`, `id`, `reason`).
ts_plugin_load_dir <- function(dir,
                               registry = ts_plugin_registry_new(),
                               source_code = TRUE,
                               enforce_offline = FALSE) {
  .ts_plugin_assert_registry(registry)

  empty_rejected <- data.frame(
    dir = character(0),
    id = character(0),
    reason = character(0),
    stringsAsFactors = FALSE
  )

  if (!.ts_plugin_is_scalar_chr(dir) || !dir.exists(dir)) {
    return(list(registry = registry, loaded = character(0), rejected = empty_rejected))
  }

  subdirs <- sort(list.dirs(dir, full.names = TRUE, recursive = FALSE))
  loaded <- character(0)
  rejected_rows <- list()

  reject <- function(sd, id, reason) {
    rejected_rows[[length(rejected_rows) + 1L]] <<- data.frame(
      dir = basename(sd),
      id = if (.ts_plugin_is_scalar_chr(id)) id else NA_character_,
      reason = as.character(reason),
      stringsAsFactors = FALSE
    )
  }

  for (sd in subdirs) {
    manifest_path <- file.path(sd, "plugin.json")
    if (!file.exists(manifest_path)) next

    manifest <- tryCatch(
      jsonlite::fromJSON(manifest_path, simplifyVector = TRUE),
      error = function(e) NULL
    )
    if (is.null(manifest) || !is.list(manifest)) {
      reject(sd, NA_character_, "failed to parse plugin.json")
      next
    }

    val <- ts_plugin_validate_manifest(manifest)
    if (!val$ok) {
      reject(sd, manifest$id, paste(val$errors, collapse = "; "))
      next
    }
    norm <- val$normalized

    fn_map <- list()
    if (isTRUE(source_code)) {
      code_path <- file.path(sd, norm$entry_file)
      sd_norm <- normalizePath(sd, winslash = "/", mustWork = TRUE)
      if (!file.exists(code_path)) {
        reject(sd, norm$id, sprintf("entry_file not found: %s", norm$entry_file))
        next
      }
      code_norm <- normalizePath(code_path, winslash = "/", mustWork = TRUE)
      if (!startsWith(code_norm, paste0(sd_norm, "/"))) {
        reject(sd, norm$id, "entry_file resolves outside plugin directory")
        next
      }

      plugin_env <- new.env(parent = baseenv())
      src_err <- tryCatch({
        sys.source(code_norm, envir = plugin_env, keep.source = FALSE)
        NULL
      }, error = function(e) e$message)
      if (!is.null(src_err)) {
        reject(sd, norm$id, sprintf("failed to source entry_file: %s", src_err))
        next
      }

      expected_syms <- c(norm$entry_fn, norm$entry_ui, norm$entry_server)
      expected_syms <- expected_syms[!is.null(expected_syms)]
      missing_syms <- expected_syms[!vapply(expected_syms, function(sym) {
        exists(sym, envir = plugin_env, inherits = FALSE) &&
          is.function(get(sym, envir = plugin_env, inherits = FALSE))
      }, logical(1))]
      if (length(missing_syms) > 0L) {
        reject(
          sd, norm$id,
          sprintf("missing declared entry function(s): %s", paste(missing_syms, collapse = ", "))
        )
        next
      }
      for (sym in expected_syms) {
        fn_map[[sym]] <- get(sym, envir = plugin_env, inherits = FALSE)
      }
    }

    reg_res <- ts_plugin_register(
      registry, manifest,
      fn_map = fn_map,
      enforce_offline = enforce_offline
    )
    if (!reg_res$ok) {
      reject(sd, norm$id, paste(reg_res$errors, collapse = "; "))
      next
    }
    loaded <- c(loaded, norm$id)
  }

  rejected_df <- if (length(rejected_rows) > 0L) {
    do.call(rbind, rejected_rows)
  } else {
    empty_rejected
  }

  list(registry = registry, loaded = loaded, rejected = rejected_df)
}

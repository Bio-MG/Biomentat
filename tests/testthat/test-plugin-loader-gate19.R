# =============================================================================
# tests/testthat/test-plugin-loader-gate19.R — Gate #19
# =============================================================================

source_project_file("tools/pkg_skeleton/R/capability_registry.R")
source_project_file("tools/pkg_skeleton/R/plugin_loader.R")

test_that("ts_plugin_validate_manifest accepts valid manifest and rejects invalid fields", {
  valid <- list(
    id = "my_plugin-01",
    name = "My Test Plugin",
    version = "1.2.3",
    api_version = "1.0.0",
    domain = "bulk",
    license = "MIT",
    network_policy = "offline_strict",
    entry_fn = "run_plugin",
    capabilities = list(
      list(
        operation_id = "custom_qc",
        storage = "in_memory",
        materialization = "tabular",
        subset_strategy = "none",
        worker_mode = "sync",
        network_policy = "offline_strict",
        description = "Custom QC table"
      )
    )
  )
  res <- ts_plugin_validate_manifest(valid)
  expect_true(res$ok)
  expect_length(res$errors, 0L)
  expect_equal(res$normalized$id, "my_plugin-01")
  expect_s3_class(res$normalized$capability_rows, "data.frame")
  expect_equal(res$normalized$capability_rows$operation_id, "plugin_my_plugin-01_custom_qc")

  # Incompatible API major version
  bad_api <- valid
  bad_api$api_version <- "2.0.0"
  expect_false(ts_plugin_validate_manifest(bad_api)$ok)

  # Invalid ID format
  bad_id <- valid
  bad_id$id <- "Bad ID!"
  expect_false(ts_plugin_validate_manifest(bad_id)$ok)

  # Path traversal in entry_file
  bad_path <- valid
  bad_path$entry_file <- "../evil.R"
  expect_false(ts_plugin_validate_manifest(bad_path)$ok)

  # Invalid domain
  bad_dom <- valid
  bad_dom$domain <- "proteomics_unknown"
  expect_false(ts_plugin_validate_manifest(bad_dom)$ok)

  # Missing entry point
  no_entry <- valid
  no_entry$entry_fn <- NULL
  expect_false(ts_plugin_validate_manifest(no_entry)$ok)
})

test_that("registry CRUD, enforce_offline and capability merge work without mutating host", {
  reg <- ts_plugin_registry_new()
  base_n <- nrow(ts_capability_registry())

  m_offline <- list(
    id = "alpha_qc",
    name = "Alpha QC",
    version = "0.1.0",
    api_version = "1.0.0",
    domain = "core",
    license = "GPL-3.0",
    network_policy = "offline_strict",
    entry_fn = "run_alpha",
    capabilities = list(list(operation_id = "score", materialization = "tabular"))
  )
  m_online <- list(
    id = "beta_net",
    name = "Beta Net",
    version = "0.2.0",
    api_version = "1.0.0",
    domain = "bulk",
    license = "MIT",
    network_policy = "optin_online",
    entry_fn = "run_beta"
  )

  r1 <- ts_plugin_register(reg, m_offline, fn_map = list(run_alpha = function(x) x))
  expect_true(r1$ok)

  # Duplicate rejected unless allow_overwrite = TRUE
  expect_false(ts_plugin_register(reg, m_offline)$ok)
  expect_true(ts_plugin_register(reg, m_offline, allow_overwrite = TRUE)$ok)

  # enforce_offline rejects optin_online
  expect_false(ts_plugin_register(reg, m_online, enforce_offline = TRUE)$ok)
  expect_true(ts_plugin_register(reg, m_online, enforce_offline = FALSE)$ok)

  lst <- ts_plugin_list(reg)
  expect_equal(lst$id, c("alpha_qc", "beta_net"))

  merged <- ts_plugin_capabilities(reg)
  expect_equal(nrow(merged), base_n + 1L)
  expect_equal(nrow(ts_capability_registry()), base_n)
  expect_true("plugin_alpha_qc_score" %in% merged$operation_id)

  expect_true(ts_plugin_unregister(reg, "beta_net"))
  expect_false(ts_plugin_unregister(reg, "beta_net"))
  expect_equal(ts_plugin_list(reg)$id, "alpha_qc")
})

test_that("ts_plugin_load_dir isolates valid plugins and rejects malformed or traversal entries", {
  root <- tempfile("biomentat_plugins_")
  dir.create(root, recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  # 1. Valid plugin
  p_ok <- file.path(root, "valid_plugin")
  dir.create(p_ok)
  jsonlite::write_json(list(
    id = "valid_demo",
    name = "Valid Demo",
    version = "1.0.0",
    api_version = "1.0.0",
    domain = "spatial",
    license = "MIT",
    network_policy = "offline_strict",
    entry_file = "plugin.R",
    entry_fn = "compute_metric"
  ), file.path(p_ok, "plugin.json"), auto_unbox = TRUE)
  writeLines(c(
    "compute_metric <- function(x) sum(x)"
  ), file.path(p_ok, "plugin.R"))

  # 2. Malformed JSON plugin
  p_bad <- file.path(root, "broken_json")
  dir.create(p_bad)
  writeLines("{ not valid json", file.path(p_bad, "plugin.json"))

  # 3. Path traversal attempt
  p_trav <- file.path(root, "traversal_plugin")
  dir.create(p_trav)
  jsonlite::write_json(list(
    id = "bad_trav",
    name = "Traversal",
    version = "1.0.0",
    api_version = "1.0.0",
    domain = "core",
    license = "MIT",
    network_policy = "offline_strict",
    entry_file = "../secret.R",
    entry_fn = "leak"
  ), file.path(p_trav, "plugin.json"), auto_unbox = TRUE)

  out <- ts_plugin_load_dir(root, source_code = TRUE, enforce_offline = TRUE)
  expect_equal(out$loaded, "valid_demo")
  expect_equal(nrow(out$rejected), 2L)
  expect_true(all(c("broken_json", "traversal_plugin") %in% out$rejected$dir))

  fn <- out$registry$plugins[["valid_demo"]]$fn_map[["compute_metric"]]
  expect_true(is.function(fn))
  expect_equal(fn(c(2, 3, 5)), 10)
})

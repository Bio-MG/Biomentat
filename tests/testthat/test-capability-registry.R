# =============================================================================
# test-capability-registry.R — BH-03 / BK-81
# =============================================================================

source_project_file("tools/pkg_skeleton/R/capability_registry.R")

test_that("ts_capability_registry() retourne un registre valide et non vide", {
  reg <- ts_capability_registry()
  expect_true(is.data.frame(reg))
  expect_gte(nrow(reg), 20L)
  expect_true(ts_capability_validate(reg))
  expect_identical(
    names(reg),
    c("operation_id", "domain", "storage", "materialization",
      "subset_strategy", "worker_mode", "network_policy",
      "max_items", "description")
  )
})

test_that("ts_capability_validate() rejette doublons, valeurs invalides et colonnes manquantes", {
  reg <- ts_capability_registry()
  bad_dup <- rbind(reg, reg[1L, , drop = FALSE])
  expect_error(ts_capability_validate(bad_dup), class = "ts_capability_error")

  bad_enum <- reg
  bad_enum$domain[1L] <- "unknown_domain"
  expect_error(ts_capability_validate(bad_enum), class = "ts_capability_error")

  expect_error(ts_capability_validate(reg[, 1:3]), class = "ts_capability_error")
})

test_that("ts_capability_get() et ts_capability_list() fonctionnent avec erreurs classees", {
  cap <- ts_capability_get("sc_auto_pipeline")
  expect_identical(cap$domain, "sc")
  expect_identical(cap$storage, "both")
  expect_identical(cap$network_policy, "offline_strict")

  expect_error(ts_capability_get("nonexistent_op"), class = "ts_capability_unknown")
  expect_error(ts_capability_get(""), class = "ts_capability_error")

  sc_ops <- ts_capability_list(domain = "sc")
  expect_true(all(sc_ops$domain == "sc"))
  expect_gte(nrow(sc_ops), 6L)

  online_ops <- ts_capability_list(network_policy = "optin_online")
  expect_identical(online_ops$operation_id, "core_enrichr_download")
})

test_that("ts_capability_check() applique offline_strict, stockage et plafonds", {
  res_off <- ts_capability_check("core_enrichr_download", offline_strict = TRUE)
  expect_false(res_off$allowed)
  expect_match(res_off$reason, "BIOMENTAT_OFFLINE_STRICT")

  res_on <- ts_capability_check("core_enrichr_download", offline_strict = FALSE)
  expect_true(res_on$allowed)

  res_store <- ts_capability_check("sc_cellchat", storage = "bpcells_disk")
  expect_false(res_store$allowed)
  expect_match(res_store$reason, "incompatible")

  res_both <- ts_capability_check("sc_auto_pipeline", storage = "bpcells_disk",
                                  n_items = 100000)
  expect_true(res_both$allowed)

  res_cap <- ts_capability_check("bulk_heatmap_de", n_items = 50000)
  expect_false(res_cap$allowed)
  expect_match(res_cap$reason, "plafond")
})

test_that("ts_estimate_matrix_ram_mb() estime dense, sparse et bpcells_disk", {
  dense_100k <- ts_estimate_matrix_ram_mb(2000L, 100000L, storage = "dense_double", max_mb = 512)
  expect_equal(dense_100k$estimated_mb, 1525.88, tolerance = 0.01)
  expect_false(dense_100k$within_budget)

  sparse_100k <- ts_estimate_matrix_ram_mb(2000L, 100000L, storage = "sparse_dgc",
                                           sparsity = 0.95, max_mb = 512)
  expect_lt(sparse_100k$estimated_mb, 150)
  expect_true(sparse_100k$within_budget)

  disk_100k <- ts_estimate_matrix_ram_mb(2000L, 100000L, storage = "bpcells_disk", max_mb = 512)
  expect_lt(disk_100k$estimated_mb, 5)
  expect_true(disk_100k$within_budget)

  expect_error(ts_estimate_matrix_ram_mb(-1, 10), class = "ts_capability_error")
  expect_error(ts_estimate_matrix_ram_mb(10, 10, storage = "bad"), class = "ts_capability_error")
})

test_that("ts_capability_badge_info() combine garde capacite et budget RAM", {
  ok_info <- ts_capability_badge_info("bulk_heatmap_de", n_rows = 50L, n_cols = 12L)
  expect_true(ok_info$allowed)
  expect_equal(ok_info$badge_tone, "secondary")
  expect_match(ok_info$badge_label, "offline_strict")
  expect_match(ok_info$badge_label, "Mo")

  over_cap <- ts_capability_badge_info("bulk_heatmap_de", n_rows = 10000L, n_cols = 10L)
  expect_false(over_cap$allowed)
  expect_equal(over_cap$badge_tone, "danger")

  over_ram <- ts_capability_badge_info("sc_heatmap_hier", n_rows = 2000L, n_cols = 50000L,
                                       ram_storage = "dense_double", max_mb = 512)
  expect_false(over_ram$allowed)
  expect_equal(over_ram$badge_tone, "danger")
  expect_match(over_ram$reason, "RAM estimee")

  ok_en <- ts_capability_badge_info("bulk_heatmap_de", n_rows = 50L, n_cols = 12L, lang = "en")
  expect_match(ok_en$badge_label, "MB")
  expect_false(grepl("\\bMo\\b", ok_en$badge_label))

  over_en <- ts_capability_badge_info("sc_heatmap_hier", n_rows = 2000L, n_cols = 50000L,
                                      ram_storage = "dense_double", max_mb = 512, lang = "en")
  expect_match(over_en$reason, "Estimated RAM")
  expect_match(over_en$reason, "MB")
})

test_that("Wave 1 SOTA A-Tier capability rows are registered and validate cleanly", {
  reg <- ts_capability_registry()
  expect_true(ts_capability_validate(reg))

  wave1_ops <- c(
    "core_storyboard_canvas",
    "core_rag_context",
    "sc_conf_metadata",
    "sc_qc_wizard",
    "sc_cellvote",
    "sc_plot1cell",
    "spatial_lazy_unload",
    "bulk_pattern_hunter",
    "lipid_refmet_harmonizer"
  )
  expect_true(all(wave1_ops %in% reg$operation_id))

  for (op in wave1_ops) {
    cap <- ts_capability_get(op, reg = reg)
    expect_identical(cap$network_policy, "offline_strict")
    expect_true(cap$domain %in% TS_CAPABILITY_ENUMS$domain)
    expect_true(cap$storage %in% TS_CAPABILITY_ENUMS$storage)
    expect_true(cap$materialization %in% TS_CAPABILITY_ENUMS$materialization)
    expect_true(cap$subset_strategy %in% TS_CAPABILITY_ENUMS$subset_strategy)
    expect_true(cap$worker_mode %in% TS_CAPABILITY_ENUMS$worker_mode)
    chk <- ts_capability_check(op, offline_strict = TRUE, reg = reg)
    expect_true(chk$allowed, info = op)
  }

  online_ops <- ts_capability_list(network_policy = "optin_online", reg = reg)
  expect_identical(online_ops$operation_id, "core_enrichr_download")
})

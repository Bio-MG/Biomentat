# ==============================================================================
# test-p12-preseq-clinic.R — Tests for P1.2 (Pilier #3) Pre-Sequencing Clinic
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/preseq_clinic.R")
source_project_file("modules/session/mod_preseq_clinic.R")

test_that("preseq_compute_power is monotonic in n and handles all 3 modalities", {
  for (mod in c("bulk_nb", "sc_pseudobulk", "spatial_fov")) {
    r3 <- preseq_compute_power(modality = mod, n_per_group = 3L, lfc = 1.0, dispersion = 0.2)
    r8 <- preseq_compute_power(modality = mod, n_per_group = 8L, lfc = 1.0, dispersion = 0.2)
    expect_identical(r3$modality, mod)
    expect_true(r3$power >= 0 && r3$power <= 1)
    expect_true(r8$power >= r3$power)
  }

  r2 <- preseq_compute_power(modality = "bulk_nb", n_per_group = 2L)
  expect_identical(r2$status, "underpowered")
  expect_true(length(r2$warnings) >= 1L)

  r_high_icc <- preseq_compute_power(modality = "spatial_fov", n_per_group = 4L, icc = 0.8)
  expect_true(any(grepl("ICC", r_high_icc$warnings, fixed = TRUE)))

  r_low_cells <- preseq_compute_power(modality = "sc_pseudobulk", n_per_group = 4L, cells_per_donor = 30, celltype_prop = 0.1)
  expect_true(any(grepl("effective cells", r_low_cells$warnings, fixed = TRUE)))
})

test_that("preseq_power_curve and plot_preseq_power_curve return valid outputs", {
  cdf <- preseq_power_curve(modality = "bulk_nb", n_range = 2L:10L, lfc = 1.0, dispersion = 0.15)
  expect_s3_class(cdf, "data.frame")
  expect_equal(nrow(cdf), 9L)
  expect_true(all(diff(cdf$power) >= -1e-12))

  p <- plot_preseq_power_curve(cdf, target_power = 0.80, current_n = 5L)
  expect_s3_class(p, "ggplot")
})

test_that("preseq_audit_design_csv detects confounding, balance, and pseudoreplication", {
  res_conf <- preseq_audit_design_csv(
    preseq_demo_design("confounded"),
    condition_col = "condition",
    batch_col = "batch",
    subject_col = "donor"
  )
  expect_identical(res_conf$status, "fail")
  expect_true(is.finite(res_conf$cramers_v) && res_conf$cramers_v >= 0.99)
  expect_true(any(grepl("PERFECT confounding", res_conf$checks$detail, fixed = TRUE)))
  expect_true(any(res_conf$checks$check == "Pseudoreplication risk"))

  res_bal <- preseq_audit_design_csv(
    preseq_demo_design("balanced"),
    condition_col = "condition",
    batch_col = "batch",
    subject_col = "donor"
  )
  expect_identical(res_bal$status, "pass")
  expect_equal(res_bal$score, 100L)
  expect_true(is.finite(res_bal$cramers_v) && res_bal$cramers_v < 0.01)

  df_imb <- data.frame(
    sample = paste0("S", 1L:12L),
    cond = c(rep("A", 2L), rep("B", 10L)),
    stringsAsFactors = FALSE
  )
  res_imb <- preseq_audit_design_csv(df_imb, condition_col = "cond")
  expect_identical(res_imb$status, "fail")
  expect_true(any(res_imb$checks$check == "Group balance" & res_imb$checks$severity == "fail"))
})

test_that("preseq_grant_justification outputs FR and EN formatted justifications", {
  pr <- preseq_compute_power(modality = "bulk_nb", n_per_group = 6L, lfc = 1.0, dispersion = 0.15)
  ar <- preseq_audit_design_csv(preseq_demo_design("balanced"), "condition", "batch", "donor")

  fr <- preseq_grant_justification(pr, ar, lang = "fr", agency = "ANR/ERC")
  en <- preseq_grant_justification(pr, ar, lang = "en", agency = "NIH R01")
  expect_match(fr, "ANR/ERC", fixed = TRUE)
  expect_match(fr, "Justification statistique", fixed = TRUE)
  expect_match(fr, "mod\u00e8le appari\u00e9/bloqu\u00e9", fixed = TRUE)
  expect_false(grepl("Use a paired/blocked model", fr, fixed = TRUE))
  expect_match(en, "NIH R01", fixed = TRUE)
  expect_match(en, "Statistical Power", fixed = TRUE)
})

test_that("mod_preseq_clinic_server reacts to inputs and demo buttons", {
  gd <- shiny::reactiveValues(i18n = NULL, language = "fr")
  shiny::testServer(mod_preseq_clinic_server, args = list(global_data = gd), {
    session$setInputs(
      modality = "bulk_nb",
      n_per_group = 5L,
      lfc = 1.0,
      alpha = 0.05,
      dispersion = 0.1,
      mean_counts = 50,
      grant_lang = "en",
      grant_agency = "NIH R01",
      btn_demo_confounded = 1L,
      audit_cond_col = "condition",
      audit_batch_col = "batch",
      audit_subj_col = "donor"
    )
    expect_true(power_res()$power > 0.5)
    expect_identical(audit_res()$status, "fail")
    expect_match(output$grant_text, "NIH R01", fixed = TRUE)

    session$setInputs(btn_demo_balanced = 1L)
    expect_identical(audit_res()$status, "pass")
  })
})

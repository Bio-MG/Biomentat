# =============================================================================
# tests/testthat/test-import-contract-gate21.R — Gate #21
# =============================================================================

source_project_file("tools/pkg_skeleton/R/bulk_import_engine.R")
source_project_file("tools/pkg_skeleton/R/import_contract.R")

test_that("ts_import_contract_spec returns valid specs for all three formats", {
  for (fmt in c("counts_matrix", "salmon_quant", "per_sample_tsv")) {
    spec <- ts_import_contract_spec(fmt)
    expect_equal(spec$format, fmt)
    expect_true(nzchar(spec$version))
    expect_true(length(spec$required_cols) >= 2L)
    expect_true(length(spec$value_rules) >= 1L)
    expect_true(nzchar(spec$example_header))
  }
  expect_true(all(c("Name", "Length", "EffectiveLength", "TPM", "NumReads") %in%
                    ts_import_contract_spec("salmon_quant")$required_cols))
})

test_that("ts_validate_salmon_quant validates data.frame, files and error cases", {
  df_ok <- data.frame(
    Name = c("ENST0001", "ENST0002", "ENST0003"),
    Length = c(1000, 1500, 800),
    EffectiveLength = c(850, 1300, 650),
    TPM = c(10.5, 20.0, 5.2),
    NumReads = c(120.5, 300.0, 42.1),
    stringsAsFactors = FALSE
  )
  r_ok <- ts_validate_salmon_quant(df_ok, sample_id = "S1")
  expect_true(r_ok$ok)
  expect_equal(r_ok$n_transcripts, 3L)
  expect_equal(r_ok$total_reads, sum(df_ok$NumReads))
  expect_length(r_ok$warnings, 0L)

  # Temp file roundtrip
  tmp_dir <- tempfile("salmon_one_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  qf <- file.path(tmp_dir, "quant.sf")
  utils::write.table(df_ok, qf, sep = "\t", quote = FALSE, row.names = FALSE)
  r_file <- ts_validate_salmon_quant(qf)
  expect_true(r_file$ok)
  expect_equal(r_file$sample_id, basename(tmp_dir))

  # Missing column
  expect_false(ts_validate_salmon_quant(df_ok[, -5])$ok)

  # Negative NumReads
  df_neg <- df_ok
  df_neg$NumReads[1] <- -1
  expect_false(ts_validate_salmon_quant(df_neg)$ok)

  # EffectiveLength warning
  df_eff <- df_ok
  df_eff$EffectiveLength <- df_eff$Length * 1.2
  r_eff <- ts_validate_salmon_quant(df_eff)
  expect_true(r_eff$ok)
  expect_true(length(r_eff$warnings) >= 1L)
})

test_that("ts_validate_salmon_dir checks multi-sample directories and shared transcripts", {
  root <- tempfile("salmon_dir_")
  dir.create(file.path(root, "ctrl_1"), recursive = TRUE)
  dir.create(file.path(root, "treat_1"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  df1 <- data.frame(
    Name = c("TX1", "TX2", "TX3"),
    Length = c(1000, 1200, 900),
    EffectiveLength = c(900, 1000, 800),
    TPM = c(10, 20, 30),
    NumReads = c(50, 100, 150),
    stringsAsFactors = FALSE
  )
  df2 <- df1
  df2$Name <- c("TX1", "TX2", "TX4")

  utils::write.table(df1, file.path(root, "ctrl_1", "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(df2, file.path(root, "treat_1", "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)

  r_dir <- ts_validate_salmon_dir(root)
  expect_true(r_dir$ok)
  expect_equal(r_dir$n_samples, 2L)
  expect_equal(r_dir$shared_transcripts, 2L)
  expect_true(any(grepl("shared across all samples", r_dir$warnings)))

  # 0 shared transcripts -> error
  df3 <- df1
  df3$Name <- c("TXA", "TXB", "TXC")
  utils::write.table(df3, file.path(root, "treat_1", "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
  r_zero <- ts_validate_salmon_dir(root)
  expect_false(r_zero$ok)
  expect_equal(r_zero$shared_transcripts, 0L)
})

test_that("ts_validate_counts_contract checks values, integer-like flag and metadata", {
  mat <- matrix(c(10, 20, 30, 40, 15, 25, 35, 45), nrow = 2,
                dimnames = list(c("G1", "G2"), c("S1", "S2", "S3", "S4")))
  meta <- data.frame(
    sample_id = c("S1", "S2", "S3", "S4"),
    condition = c("ctrl", "ctrl", "treat", "treat"),
    stringsAsFactors = FALSE
  )

  r_ok <- ts_validate_counts_contract(mat, metadata = meta)
  expect_true(r_ok$ok)
  expect_true(r_ok$integer_like)
  expect_length(r_ok$warnings, 0L)

  # Fractional matrix warns
  r_frac <- ts_validate_counts_contract(mat + 0.5, metadata = meta)
  expect_true(r_frac$ok)
  expect_false(r_frac$integer_like)
  expect_true(any(grepl("non-integer", r_frac$warnings)))

  # Negative matrix fails
  mat_neg <- mat
  mat_neg[1, 1] <- -2
  expect_false(ts_validate_counts_contract(mat_neg)$ok)

  # Metadata mismatch warns
  meta_mis <- data.frame(
    sample_id = c("S1", "S2", "S3", "S9"),
    condition = c("ctrl", "ctrl", "treat", "treat"),
    stringsAsFactors = FALSE
  )
  r_mis <- ts_validate_counts_contract(mat, metadata = meta_mis)
  expect_true(r_mis$ok)
  expect_true(any(grepl("mismatch|overlap", r_mis$warnings, ignore.case = TRUE)))

  # Single replicate group warns
  meta_rep <- data.frame(
    sample_id = c("S1", "S2", "S3", "S4"),
    condition = c("ctrl", "ctrl", "ctrl", "treat"),
    stringsAsFactors = FALSE
  )
  r_rep <- ts_validate_counts_contract(mat, metadata = meta_rep)
  expect_true(r_rep$ok)
  expect_true(any(grepl("fewer than 2 replicates", r_rep$warnings)))
})

test_that("EN and FR onboarding vignettes exist with required sections", {
  root <- ts_project_root()
  en_path <- file.path(root, "vignettes", "onboarding_en.md")
  fr_path <- file.path(root, "vignettes", "onboarding_fr.md")
  expect_true(file.exists(en_path))
  expect_true(file.exists(fr_path))

  en_txt <- paste(readLines(en_path, warn = FALSE), collapse = "\n")
  fr_txt <- paste(readLines(fr_path, warn = FALSE), collapse = "\n")
  for (kw in c("Salmon", "Single-Cell", "SpatialData", "Generic Omics", "Plugin API")) {
    expect_true(grepl(kw, en_txt, fixed = TRUE), info = paste("EN missing:", kw))
  }
  for (kw in c("Salmon", "Single-Cell", "SpatialData", "Omique Générique", "API Plugin")) {
    expect_true(grepl(kw, fr_txt, fixed = TRUE), info = paste("FR missing:", kw))
  }
})

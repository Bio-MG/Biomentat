# ==============================================================================
# tests/testthat/test-out4-lotf-delivery.R
# OUT-4 Lot F (#18 Table S1 Excel, #19 Offline Reviewer Dossier, #20 ReproCapsule)
# ==============================================================================

load_project_pkg()

.lotf_demo_bulk_de <- function() {
  data.frame(
    gene = c("SEPT2", "MARCH1", "DEC1", "TP53", "BRCA1", "MYC"),
    log2FoldChange = c(2.4, -1.8, 0.5, 3.1, -2.2, 1.4),
    padj = c(1e-6, 2e-4, 0.42, 1e-9, 5e-5, 0.012),
    baseMean = c(450, 210, 95, 1200, 630, 880),
    stringsAsFactors = FALSE
  )
}

.lotf_demo_pathways <- function() {
  data.frame(
    ID = c("GO:0006915", "GO:0007049"),
    Description = c("apoptotic process", "cell cycle"),
    pvalue = c(1e-5, 3e-4),
    p.adjust = c(2e-4, 1e-3),
    stringsAsFactors = FALSE
  )
}

.lotf_demo_markers <- function() {
  data.frame(
    gene = c("CD3D", "MS4A1", "LYZ", "SEPT2"),
    cluster = c("T_cell", "B_cell", "Mono", "T_cell"),
    avg_log2FC = c(2.1, 2.8, 1.9, 0.9),
    p_val_adj = c(1e-12, 1e-10, 3e-8, 0.02),
    stringsAsFactors = FALSE
  )
}

test_that("OUT-4 #18: Table S1 Excel preserves SEPT2/MARCH1 as text and writes multi-sheet workbook", {
  skip_if_not_installed("openxlsx")

  de_df <- .lotf_demo_bulk_de()
  pw_df <- .lotf_demo_pathways()
  mk_df <- .lotf_demo_markers()

  gd <- list(
    bulk_de_results = de_df,
    bulk_pathway_results = pw_df,
    sc_results = list(markers = mk_df),
    global_palette = "okabe_ito",
    language = "en",
    gene_scratchpad = list(genes = c("SEPT2", "TP53"), clusters = "T_cell",
                           rois = character(0), signatures = character(0))
  )

  tbls <- ts_supp_s1_collect_tables(global_data = gd)
  expect_true(all(c("Bulk_DE", "Pathways", "SC_Markers") %in% names(tbls)))
  expect_type(tbls$Bulk_DE$gene, "character")

  # Create a tiny PNG thumbnail
  thumb <- tempfile(fileext = ".png")
  grDevices::png(thumb, width = 200, height = 150)
  graphics::plot(1:5, 1:5, main = "Thumb")
  grDevices::dev.off()
  on.exit(unlink(thumb), add = TRUE)

  xlsx_path <- tempfile(fileext = ".xlsx")
  on.exit(unlink(xlsx_path), add = TRUE)

  prov <- ts_collect_session_provenance(gd)
  res <- ts_export_supp_table_s1(
    file = xlsx_path,
    tables = tbls,
    provenance = prov,
    thumbnail_paths = c(Overview = thumb)
  )

  expect_true(file.exists(xlsx_path))
  sheets <- openxlsx::getSheetNames(xlsx_path)
  expect_true("Cover_Provenance" %in% sheets)
  expect_true("Bulk_DE" %in% sheets)
  expect_true("Pathways" %in% sheets)
  expect_true("SC_Markers" %in% sheets)
  expect_true("Figures_Thumbnails" %in% sheets)
  expect_true(nzchar(res$sha256_file))

  de_back <- openxlsx::read.xlsx(xlsx_path, sheet = "Bulk_DE")
  expect_type(de_back$gene, "character")
  expect_true(all(c("SEPT2", "MARCH1", "DEC1") %in% de_back$gene))

  # Empty fallback
  xlsx_empty <- tempfile(fileext = ".xlsx")
  on.exit(unlink(xlsx_empty), add = TRUE)
  res_e <- ts_export_supp_table_s1(file = xlsx_empty, tables = list())
  expect_true(file.exists(xlsx_empty))
  expect_identical(res_e$sheets, "Cover_Provenance")
})

test_that("OUT-4 #19: Offline Interactive Reviewer Dossier builds payload and renders self-contained HTML", {
  skip_if_not_installed("rmarkdown")
  skip_if(!isTRUE(.ts_ensure_pandoc()), "pandoc not available")

  payload <- ts_reviewer_dossier_payload(
    global_data = list(
      global_palette = "okabe_ito",
      language = "en",
      gene_scratchpad = list(genes = c("TP53", "SEPT2"), clusters = character(0),
                             rois = character(0), signatures = character(0))
    ),
    bulk_de = .lotf_demo_bulk_de(),
    pathways = .lotf_demo_pathways(),
    sc_markers = .lotf_demo_markers(),
    title = "Biomentat Test Reviewer Dossier"
  )

  expect_true(is.list(payload))
  expect_true(nzchar(payload$methods_text))
  expect_true(nzchar(payload$r_script))
  expect_s3_class(payload$bulk_de, "data.frame")

  html_out <- tempfile(fileext = ".html")
  on.exit(unlink(html_out), add = TRUE)

  res <- ts_render_reviewer_dossier(output_file = html_out, payload = payload, quiet = TRUE)
  expect_true(file.exists(res$path))
  expect_gt(res$size_bytes, 10000)
  expect_true(nzchar(res$sha256))

  html_txt <- paste(readLines(res$path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl("Biomentat Test Reviewer Dossier", html_txt, fixed = TRUE))
  expect_true(grepl("SEPT2", html_txt, fixed = TRUE))
  # Ensure no external CDN script/stylesheet links
  expect_false(grepl("https?://cdn\\.", html_txt))
  expect_false(grepl("https?://unpkg\\.com", html_txt))
})

test_that("OUT-4 #20: Study Lakehouse (DuckDB + Parquet) and ReproCapsule.zip round-trip cleanly", {
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("zip")
  skip_if_not_installed("jsonlite")

  tbls <- list(
    Bulk_DE = .lotf_demo_bulk_de(),
    Pathways = .lotf_demo_pathways()
  )

  lh_dir <- tempfile("lotf_lakehouse_")
  on.exit(unlink(lh_dir, recursive = TRUE), add = TRUE)

  lh <- ts_build_study_lakehouse(lh_dir, tables = tbls, provenance = list(
    timestamp_utc = "2026-12-24T00:00:00Z",
    biomentat_version = "1.6.0-dev",
    r_version = R.version.string,
    active_palette = "okabe_ito",
    language = "en",
    active_bulk_de_method = "DESeq2"
  ))

  expect_true(file.exists(lh$db_path))
  expect_equal(length(lh$parquet_files), 2L)
  expect_true(all(file.exists(lh$parquet_files)))

  pq_de <- nanoparquet::read_parquet(file.path(lh_dir, "data", "bulk_de.parquet"))
  expect_equal(nrow(pq_de), 6L)
  expect_true("SEPT2" %in% pq_de$gene)

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = lh$db_path, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  sql_de <- DBI::dbGetQuery(con, "SELECT gene, log2FoldChange FROM bulk_de WHERE log2FoldChange > 2")
  expect_equal(nrow(sql_de), 2L)
  expect_true(all(c("SEPT2", "TP53") %in% sql_de$gene))

  zip_out <- tempfile(fileext = ".zip")
  on.exit(unlink(zip_out), add = TRUE)

  cap <- ts_export_repro_capsule(zip_path = zip_out, tables = tbls)
  expect_true(file.exists(cap$zip_path))

  entries <- zip::zip_list(cap$zip_path)$filename
  expect_true("study.duckdb" %in% entries)
  expect_true("report.qmd" %in% entries)
  expect_true("reproducible_session.R" %in% entries)
  expect_true("provenance.json" %in% entries)
  expect_true("renv_slice.json" %in% entries)
  expect_true("agent_audit.jsonl" %in% entries)
  expect_true("SHA256SUMS.txt" %in% entries)
  expect_true(any(grepl("bulk_de\\.parquet$", entries)))

  unzip_dir <- tempfile("lotf_unzip_")
  on.exit(unlink(unzip_dir, recursive = TRUE), add = TRUE)
  zip::unzip(cap$zip_path, exdir = unzip_dir)

  sums <- readLines(file.path(unzip_dir, "SHA256SUMS.txt"), warn = FALSE)
  expect_gte(length(sums), 7L)
  for (line in sums) {
    parts <- strsplit(line, "  ", fixed = TRUE)[[1L]]
    expect_equal(length(parts), 2L)
    f_abs <- file.path(unzip_dir, parts[2L])
    expect_true(file.exists(f_abs), info = paste("Missing file:", parts[2L]))
    expect_identical(unname(.ts_capsule_sha256_file(f_abs)), parts[1L],
                     info = paste("Hash mismatch:", parts[2L]))
  }

  # A-AI-04 (ClawBio Reproducibility Pack upgrade): report.md + commands.sh + verifier
  expect_true("report.md" %in% entries)
  expect_true("commands.sh" %in% entries)
  expect_true(any(grepl("  report\\.md$", sums)))
  expect_true(any(grepl("  commands\\.sh$", sums)))

  md_txt <- paste(readLines(file.path(unzip_dir, "report.md"), warn = FALSE), collapse = "\n")
  expect_match(md_txt, "Biomentat Reproducibility Pack", fixed = TRUE)
  expect_match(md_txt, "bulk_de", fixed = TRUE)
  expect_match(md_txt, "SEPT2", fixed = TRUE)

  sh_raw <- readBin(file.path(unzip_dir, "commands.sh"), what = "raw",
                    n = file.info(file.path(unzip_dir, "commands.sh"))$size)
  expect_false(as.raw(0x0D) %in% sh_raw)  # POSIX LF line endings even on Windows
  sh_txt <- rawToChar(sh_raw)
  expect_match(sh_txt, "^#!/usr/bin/env bash")
  expect_match(sh_txt, "sha256sum -c SHA256SUMS.txt", fixed = TRUE)
  expect_match(sh_txt, "reproducible_session.R", fixed = TRUE)

  v_ok <- ts_verify_repro_capsule(cap$zip_path, allowed_roots = tempdir())
  expect_true(isTRUE(v_ok$ok))
  expect_gte(v_ok$n_verified, 9L)
  expect_identical(v_ok$mismatches, character(0))
  expect_identical(v_ok$missing_required, character(0))

  # Tamper detection: modify report.md inside a repacked zip -> verifier flags mismatch
  tamper_dir <- tempfile("lotf_tamper_")
  tamper_zip <- tempfile(fileext = ".zip")
  on.exit(unlink(c(tamper_dir, tamper_zip), recursive = TRUE, force = TRUE), add = TRUE)
  zip::unzip(cap$zip_path, exdir = tamper_dir)
  writeLines("TAMPERED", file.path(tamper_dir, "report.md"))
  zip::zipr(zipfile = tamper_zip,
            files = list.files(tamper_dir, full.names = TRUE, all.files = FALSE),
            mode = "cherry-pick")
  v_bad <- ts_verify_repro_capsule(tamper_zip, allowed_roots = tempdir())
  expect_false(isTRUE(v_bad$ok))
  expect_true("report.md" %in% v_bad$mismatches)

  # Strict path confinement (traversal + allowed_roots escape)
  expect_error(
    ts_export_repro_capsule(file.path(tempdir(), "..", "escape.zip"), tables = tbls,
                            allowed_roots = tempdir()),
    class = "repro_capsule_error"
  )
  expect_error(
    ts_verify_repro_capsule(cap$zip_path, allowed_roots = file.path(tempdir(), "other_root_xyz")),
    class = "repro_capsule_error"
  )
})

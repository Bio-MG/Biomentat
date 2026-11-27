# Bulk RNA-seq Autonomous Test Plan (ZCode / CI)

This document defines the autonomous verification protocol covering all Bulk RNA-seq features implemented through Jalon 11.

## 1. Fast Surgical E2E + Unit Suite

Run the autonomous E2E feature chain plus all Bulk unit/module/contract tests in one surgical `testthat::test_dir` call (respects `MODE BOOST`):

```powershell
D:\Data_science\R-4.4.2\bin\Rscript.exe -e "testthat::test_dir('tests/testthat', filter = '^(test-)?(bulk-e2e-autonomous|bulk-dtu|bulk-tx2gene|mod-bulk-de-dtu|mod-bulk|bulk-wgcna|bulk-pattern|bulk-network|bulk-multi|bulk-provenance|bulk-i18n-lock|i18n-integrity)$', stop_on_failure = TRUE)"
```

## 2. Feature Coverage Matrix

| Stage | Feature | Covered By |
|---|---|---|
| 1 | Count filtering & VST / log-CPM | `test-bulk-e2e-autonomous.R`, `test-mod-bulk.R` |
| 2 | DE (`edgeR`, `limma-voom`, `DESeq2`), pairwise & multi-method | `test-bulk-e2e-autonomous.R`, `test-mod-bulk-de-run.R`, `test-mod-bulk-de-multimethod.R` |
| 3 | PCA & sample QC | `test-bulk-e2e-autonomous.R`, `test-bulk-batch-qc.R` |
| 4 | DTU (`diffSpliceDGE`, `tx2gene`, volcano & per-gene switch plots) | `test-bulk-dtu.R`, `test-bulk-tx2gene.R`, `test-mod-bulk-de-dtu.R`, `test-bulk-e2e-autonomous.R` |
| 5 | Autopipeline (DE + Pathway ORA/GSEA + PCA + ssGSEA + WGCNA + Pattern + PCSF + Report) | `test-mod-bulk.R` |
| 6 | WGCNA (power, modules, trait rownames) | `test-bulk-wgcna.R`, `test-bulk-e2e-autonomous.R` |
| 7 | Pattern clustering | `test-bulk-pattern.R`, `test-bulk-e2e-autonomous.R` |
| 8 | PCSF Reactome subnetwork | `test-bulk-network.R`, `test-bulk-e2e-autonomous.R` |
| 9 | Multi-dataset comparison & meta-analysis | `test-bulk-multi.R`, `test-bulk-multi-compare.R`, `test-mod-bulk-multi-meta.R` |
| 10 | Provenance & `.rds` session save/restore | `test-bulk-provenance.R`, `test-session-full-restore-contract.R` |

## 3. Static & Convention Gates

```powershell
D:\Data_science\R-4.4.2\bin\Rscript.exe tools/check_conventions.R
D:\Data_science\R-4.4.2\bin\Rscript.exe tools/check_duplication.R
```

## 4. Live Shiny Headless Smoke (Drive)

Start the dev drive server (`tools/launch_dev_drive.R`) and verify `http://127.0.0.1:<PORT>/` loads with `0` Shiny UI errors.

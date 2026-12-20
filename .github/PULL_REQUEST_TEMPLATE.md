## Summary

<!-- Briefly describe what this PR fixes or adds and link any related issue. -->

## Type of Change

- [ ] Bug fix (non-breaking)
- [ ] New feature (non-breaking)
- [ ] Breaking change (explain migration path below)
- [ ] Documentation / governance / tests

## Checklist (`MODE BOOST`)

- [ ] Targeted `testthat` tests added/updated and passing locally
- [ ] `Rscript tools/check_conventions.R` reports **0 errors, 0 warnings**
- [ ] `Rscript tools/check_duplication.R` reports **0 errors, 0 warnings**
- [ ] **i18n FR/EN parity**: any new user-facing string is present in `i18n/translation.json` (and `.tr_plain()` used inside `selectInput` `choices`)
- [ ] **Offline-strict**: works cleanly with `BIOMENTAT_OFFLINE_STRICT=TRUE` (no silent network calls)
- [ ] **Clean-room / licensing**: no proprietary or incompatible code copied (`GPL-3.0`)
- [ ] No unrelated edits to `renv.lock`

## Test Evidence

<!-- Paste targeted testthat / guard output summary here. -->

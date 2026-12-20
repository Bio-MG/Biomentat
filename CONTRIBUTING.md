# Contributing to Biomentat

Thank you for contributing to **Biomentat** (`GPL-3.0`). This guide gets you running, testing, and submitting pull requests in under 10 minutes.

## 1. Prerequisites & Setup

- **R**: `4.6.2` with **Bioconductor `3.24`**
- **Package manager**: `renv` (`renv.lock` pins exact CRAN/Bioconductor versions)
- Clone the repository and restore the library:

```bash
git clone https://github.com/Bio-MG/Biomentat.git
cd Biomentat
Rscript -e "renv::restore()"
```

- Launch the app locally:

```bash
Rscript -e "options(shiny.port=4891, shiny.host='127.0.0.1'); shiny::runApp('.', launch.browser=FALSE)"
```

## 2. Testing Discipline (`MODE BOOST`)

During day-to-day development, run **targeted `testthat` files** plus the static guards instead of the full 473-file suite:

```bash
Rscript -e "testthat::test_file('tests/testthat/test-<your-feature>.R')"
Rscript tools/check_conventions.R
Rscript tools/check_duplication.R
```

Full-suite sharded verification (`N=6`, `tools/launch_shards.R` + `tools/compare_shard_equiv.R`) is reserved for deliberate release boundaries.

## 3. Repository Conventions & Static Guards

Both guards must report **0 errors, 0 warnings** before opening a PR:

- **Pure logic vs. Shiny UI**: Pure computation belongs in `tools/pkg_skeleton/R/` (no Shiny symbols, no `library()`/`require()` at top level). UI and reactive wiring belong in `modules/`.
- **Error handling**: Use classified `errorCondition(..., class = "...")` with a single positional message argument (`paste0()` when concatenating).
- **i18n parity (FR/EN)**: All user-facing strings must exist in `i18n/translation.json` (checked by rule `C7`). Never use `i18n$t()` inside `c(...)` for `selectInput()` choices — use `.tr_plain()` instead.
- **No duplicate handlers/blocks**: Avoid duplicate `output$`, duplicate top-level functions, or repeated `observeEvent()` triggers inside the same file.
- **Never commit unrelated lockfile churn**: Do not modify `renv.lock` unless the PR explicitly adds or updates a dependency.

## 4. Clean-Room & Licensing Policy (`GPL-3.0`)

- Biomentat is licensed under **GPL-3.0**.
- Do **not** copy source code from proprietary, non-free, or license-incompatible tools.
- When implementing published methods or features inspired by external software, use **clean-room reimplementation** from scientific papers, public specifications, or compatible open-source packages, and document the upstream citation/license.
- Respect `BIOMENTAT_OFFLINE_STRICT=TRUE`: new features must fail gracefully or work offline without silent external network calls.

## 5. Authoring Plugins (`plugin.json`)

Biomentat supports isolated, manifest-validated extensions loaded via `ts_plugin_load_dir()` (see `tools/pkg_skeleton/R/plugin_loader.R`):

1. Create a folder containing `plugin.json` (name, version, license, declared capabilities, entrypoints).
2. Keep plugin code self-contained and compatible with Biomentat's offline-strict policy.
3. Add unit tests confirming manifest validation, capability merging, and clean failure when invalid.

## 6. Branch & Commit Workflow

- Target `main` directly via focused, atomic PRs (one milestone/fix per commit).
- Use Conventional Commit prefixes: `feat(...)`, `fix(...)`, `docs(...)`, `test(...)`, `refactor(...)`.
- Before submitting, complete the checklist in `.github/PULL_REQUEST_TEMPLATE.md`.

## 7. Getting Help

- Report bugs via `.github/ISSUE_TEMPLATE/bug_report.yml`.
- Propose features via `.github/ISSUE_TEMPLATE/feature_request.yml`.
- Report security vulnerabilities privately following `SECURITY.md`.

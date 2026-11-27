# MCP / Drive — handoff after the gap-1 and gap-3 slices (2026-09-29)

Self-contained. A fresh conversation needs nothing else except
`docs/mcp_propagation.md` §13–§14 (the measured record) and the invariants below.

- **Project:** TranscriptoShiny ("Cerberus"), Shiny multi-omics app, R 4.4.2,
  renv. App root is the repository. Working language: French for user-facing
  strings, English for code comments and every protocol message.

---

## 1. State of the repository

- `HEAD` = `777311e`, **local only**. Nothing pushed, tagged, amended or
  rewritten in this whole line of work.
- **The committed tree is RED and must stay RED**: `C7 modules/spatial/mod_spatial_qc.R:1059`
  — the i18n key `Aucun resultat de hotspots a exporter.` exists only in the
  **uncommitted, foreign** `i18n/translation.json`. `tools/add_i18n_keys.R` is
  idempotent. **A C7 fix is a separate decision requiring the i18n owner's
  explicit word — never a side effect of a live run or a slice.**
- `renv.lock` (+716 lines, foreign) and `i18n/translation.json` are **byte-identical
  to their pre-run fingerprints** and were never touched.
- 🔴 **A concurrent agent commits to `main` and edits files unannounced.** During
  this work `modules/sc/mod_sc_annotation.R` appeared with mtime 22:49, between an
  integrity check and a launch. Always `git log --oneline -5` first, and never
  assume a file's provenance.

### Working-tree files (uncommitted; mine vs foreign)

| mine | foreign / pre-existing |
|---|---|
| `docs/mcp_propagation.md` (+715/−0, §12/§13/§14) | `i18n/translation.json`, `renv.lock`, `modules/bulk/mod_bulk_network.R`, `modules/sc/mod_sc_pathways.R`, `modules/sc/mod_sc_annotation.R`, `modules/spatial/mod_spatial_pipeline.R`, `tools/add_i18n_keys.R` |
| `modules/import/mod_import_bulk.R` (+25/−1, probe) | `modules/import/mod_import_spatial.R` carries **Phase F work + my probe** — do not `git checkout` it (see §5) |
| `tests/testthat/test-mcp-sc-local.R` (+11/−3, rename fix) | untracked: `driver.mjs`, `mcp_phaseF_artefacts.zip`, `tests/testthat/tools/`, 3 Phase F/E drive tests |
| `tests/testthat/test-sc-multi-contract-freeze.R` (+51/−4, invariant replaces a count pin) | |
| `tests/testthat/test-mod-import-spatial-drive.R` (untracked; extended, 160 assertions) | |
| `tests/testthat/test-mod-import-bulk-drive.R` (untracked; new, 31 assertions) | |

> 🆕 **SUPERSEDED IN PART, 2026-09-29 — three commits landed after this table was
> written**, so three rows above are no longer uncommitted: `7f09d8a` (sequence
> cursor + its tests in `test-drive-watcher.R`), `d502a74` (the `import_sc` state
> probe: `mod_import_sc.R` + `test-mod-import-sc-drive.R` + the `state` argument and
> registry mapper in `R/core/drive_allowlist.R` and the collector line in
> `R/core/drive_watcher.R`), and `90a8a2f` (the confinement fix in
> `R/core/drive_allowlist.R`, which also brought
> `test-mod-import-spatial-drive.R` **into version control** — it is no longer
> untracked). **The foreign column is untouched**, and so is everything this
> handoff never owned. See §6 items 3, 4 and 6.

---

## 2. What was delivered, and what is still open

### 2.1 Two stale test snapshots fixed (the tree was RED for a day)

| failure | cause | fix |
|---|---|---|
| `test-helper-ast-no-local-walk.R:100` — a local `walk <- function` | a JSON-schema flattener that is **not** an AST walk, but the guard is name-based | renamed `chr_leaves`; the guard is unchanged and still binds |
| `test-sc-multi-contract-freeze.R:110` — `Expected calls to be identical to 4L` | a count pin for `.register_sc_multi_dataset()` call sites; the drive importer made it a legitimate 5th | the **invariant** replaced the pin: `calls == assigns`, every registered name was written, a non-vacuity floor, and the 5th call attributed to the drive importer (`docs/STATUS.md` [§2dd](../archive/STATUS_JOURNAL.md) pattern) |

Both falsified (3 mutations, all red) and restored **byte-identically** — except
see §5 for the one time that went wrong.

### 2.2 Four live sessions, measured (2026-09-28)

One headless app, one fresh browser tab (= fresh Shiny session, rotated token)
per modality. `arm.json` written with the real token; **liveness proven every run**
(`hb_n` 1→2 in 10–11 s). Datasets: `lawlor_pancreas_10x`,
`SPATIAL/Visium_Brain_Anterior_1`, `bulk/GSE164073_Eye_count_matrix.csv/`
(**a directory** — the payload must name the inner file).

| run | result |
|---|---|
| **A — SC** 287 s | `import_file import_sc` **done 2.4 s**; DOM value boxes **638 cells / 26 616 genes / 1 sample**; `sc_pipeline` **done**, `n_results 6`, `ready true`, steps `qc/norm/pca/clusters/umap/tsne/markers/trajectory = ran` |
| **B — Spatial** 98–125 s ×4 | import **done**; `spatial_qc` **done**, `n_results 1808`, `steps.hotspots "ran"`; `hotspot_status_ui` **renders** *"959 hotspot(s), 849 coldspot(s) sur 2695 elements"*; `dl_hotspot_csv` **enabled with a real href**; export **done**; **four byte-identical CSVs**, 213 288 B, 2695 rows, 959+849 = 1808 = `n_results`; the Phase F `recalculating` signature is **GONE** |
| **C1** 286.5 s | injected `group_ref=CoV2, group_target=mock` → readback confirms → `active_contrast mock_vs_CoV2`, `n_contrasts 1`, `n_padj_finite 14102`, `n_significant 29`, `shrunk false` |
| **C2** 284.5 s | injected the **reversed** pair → readback confirms → `active_contrast CoV2_vs_mock`, `n_padj_finite 14102`, `n_significant 6`, `shrunk true`, `shrink_method "normal"` |

**Injected pairs ARE honoured** — the contrast name follows the pair.

### 2.3 Gap 1 — state probes: 2 of 3 delivered, `import_sc` BLOCKED

`done` on an import was indistinguishable from `done` on an import that loaded
nothing: none of the three importers published a `snapshot.modules` entry.

| importer | state | fields |
|---|---|---|
| `import_bulk` | ✅ delivered | `module`, `has_data`, `n_genes`, `n_samples`, `import_mode` |
| `import_spatial` | ✅ delivered | `module`, `has_data`, `n_genes`, `n_samples`, `n_total`, `technology` |
| `import_sc` | 🔴 **BLOCKED, do not force** | — |

Both delivered via the **existing** `state =` seam on each module's own
`ts_drive_publish_token()` call. **No `R/core/` change**: no drive logic, button,
action or export. `mcp_server.R --check` unchanged at 14 modules / 15 buttons.

**Why `import_sc` is structurally blocked:** `ts_drive_publish_state()` does not
exist; the collector reads **list** registry entries only
(`drive_watcher.R:1154`); `ts_drive_publish_importer()` stores a **bare
function** with no `state` argument (`drive_allowlist.R:1440`); and `import_sc`
has **no token at all** because no button is bound — **deliberately**
(`drive_allowlist.R:555-561`: *"a bound button that lies"*). Closing it needs a
`state` argument on `ts_drive_publish_importer()` plus a collector that maps
`tsdrive-importer-<module>` → `<module>`; that changes the registry element shape
and therefore `ts_drive_importer_of()`, i.e. **the live import path for all three
modalities**. It is its own slice, and it is **not started**.

### 2.4 Gap 3 — CLOSED IN FULL (the DE shrinkage divergence)

Cause, measured offline: `R/bulk/bulk_helpers.R:239-245`

```r
coef_name     <- paste0(condition_col, "_", group_target, "_vs_", group_ref)
use_coef      <- coef_name %in% DESeq2::resultsNames(dds)
shrink_method <- if (use_coef) "apeglm" else "normal"
```

A single-coefficient design publishes ONE name, so the **injected contrast
direction** selects the branch: the direction whose name matches takes
`apeglm` (absent on this host → `shrunk = FALSE`, `method = null`); the reversed
one falls to `type = "normal"` (`shrunk = TRUE`, `method = "normal"`).
**"Session-dependent" is REFUTED** — the session axis is eliminated offline.

And on the **real** corpus the pair reproduces every live number exactly:
**17925 × 18, `n_padj_finite 14102` both runs, `n_significant` 29 unshrunk → 6
shrunk.** **Shrinkage alone explains 29 → 6.**

⚠️ Retained because it is the kind of thing that gets re-learned: the FIRST
offline run used synthetic data and gave **22 vs 22** — internally consistent, and
still consistent with the opposite conclusion. A reproduction on synthetic data
that agrees with itself proves nothing about a magnitude.

⚠️ **For the product owner, recorded and NOT acted on:** the two branches apply
different estimators depending only on argument order, while the code's own
comment at `:255-260` refuses to substitute an estimator silently. No fix is
proposed.

### 2.5 Still open

1. 🔴 **Spatial hotspot table: MEASURED FAIL — and the cause is LAYOUT, not
   rendering.** Observed 2026-09-29, two independent runs, different ports and
   different sessions, identical numbers. Client = real Chrome (chromote 0.5.1),
   viewport **992×1323**, one app instance after an explicit cleanup (see the
   channel hazard in §5 — a second instance silently invalidates a run).

   | server side | value |
   |---|---|
   | `import_spatial` | `done` in **12.2 s** and **15.4 s**; probe `has_data=TRUE`, `n_genes 32285`, `n_samples 2695`, `n_total 2695`, `technology visium` |
   | `run_pipeline spatial_qc` | `running` → `job finished status=done elapsed=0.2s` (contract A works) |
   | `steps.hotspots` / `n_results` | **`ran`** / **1808** |
   | `#spatial-qc-hotspot_status_ui` | *959 hotspot(s), 849 coldspot(s) sur 2695 elements (p < 0.05).* |
   | `#spatial-qc-dl_hotspot_csv` | `disabled=false`, real href `session/…/download/spatial-qc-dl_hotspot_csv` |

   | DOM | rect / client | tables | tbody rows | img |
   |---|---|---|---|---|
   | `#spatial-qc-hotspot_table` | **0×0** | **0** | **0** | – |
   | `#spatial-qc-hotspot_map` | **32×0** (inline `height:520px`) | 0 | 0 | **320×240, `complete=true`** |
   | `#spatial-qc-hotspot_hist` | **0×0** (inline `height:520px`) | 0 | 0 | **320×240, `complete=true`** |
   | `#spatial-qc-dl_hotspot_csv` | 73×136 `inline-block` | – | – | – |
   | DT info node | *"(no info node)"* | | | |

   **Three hypotheses refuted by the same measurement.** (a) *"the pane was
   never open"* — `a[data-value=hotspots].active` **is** active, and every
   ancestor reads `display:flex` / `visibility:visible`; nothing is
   `display:none`. (b) *"DT pagination hid the rows"* — `tables = 0`: DT never
   constructed a table, so the 10-rows-vs-1808 criterion is **unreachable** and
   would itself have been a false FAIL. (c) *"it needed a real window"* — a real
   click on the tab, then a scroll to the bottom, left every number
   **byte-identical** 5 s later.

   🔑 **The unit of analysis was wrong: the PANEL is collapsed, not the table.**
   `tab-pane 14×112` → `tab-content 14×112` → `card 16×594`; the navset `<ul>`
   itself is **0 px wide** and the inner `layout_columns` grid is **0×0**. A
   census of **160** `.tab-pane` in the document returns almost all `0×0`. The
   download button is the only element of the panel with a real box. ⇒ a **bslib
   layout problem in the Spatial QC panel**, needing its own diagnosis and slice.
   **No fix attempted, no code changed.** Note also that
   `#spatial-qc-hotspot_status_ui` is itself **0×0** (`display:contents`) while
   its TEXT is present: text presence is not rendering.

   ⚠️ **`nav.value` is unanswerable, do not report it as `""`.** The navset is a
   `<ul class="nav nav-underline shiny-tab-input">`, **not an input**: it has no
   `value` property, and `JSON.stringify` DROPS an `undefined`, so an empty
   string and "no value" are indistinguishable. My first run printed
   `value=''` — the probe lied, not the app. Read `a[data-value=…].active`.

   🔴 **Three protocol prerequisites, each of which cost a real run** (two are
   protocol facts, and the third was a claim of mine that measurement REFUTED —
   read all three, the refutation is the valuable one):
   1. 🔴 **The sequence floor is RESUMED and PUBLISHED — as of 2026-09-29, and it
      was not before.** A new session used to start at `last_seq = 0`, so
      `seq <= last_seq` was FALSE for the **previous** session's leftover
      `scenario.json` and the first tick APPLIED a dead session's scenario (frozen
      by an existing test, `:3452`, where `d2` consumes `d1`'s `seq = 72`).
      `ts_drive_boot()` now resumes the floor from `result.json$ack_seq` and
      **publishes it in `ready.json$last_seq`**, so a first `seq` is READ from the
      file instead of guessed. The documented helper `ts_drive_read_result()` had
      **no call site at all**; it is now wired. Tests: `test-drive-watcher.R` §S8.
      ⚠️ **A stale `seq` is still answered with NOTHING on the wire** — and that is
      DELIBERATE, frozen by the test *"a stale scenario produces no result and no
      consumption"*. `ignored` is computed by `ts_drive_validate_scenario()` and
      **never written**, so it is **not a status an agent can ever observe**,
      whatever the six-status list in `tools/_drive/README.md` says. The reason is
      sound (the file is unchanged, so republishing every 800 ms is churn) and this
      slice did not reverse it; what makes it survivable is the published floor.
   2. `import_file` and `run_pipeline` **must carry `session_token`**: refused
      with *"`import_file` … addressed to no session is refused"*.
   3. A **bare `snapshot` is refused** with ``missing `module` `` — a snapshot is
      not exempt (handoff §4 already said so; the refusal is the proof).
   🔴 **REFUTED, and recorded because I wrote it down first: "a stale `seq` is
   dropped with NO result write and NO log line" was attributed to the PROTOCOL.
   It was my own harness.** Three of my clients used a `sink()`-based logger that
   silently stopped flushing mid-run; the two that wrote straight to the connection
   never froze. The protocol part that IS true is item 1 above, and it is a
   different thing. Lesson, sixth occurrence in this repo: *the instrument is a
   suspect until it is the thing under test.*
2. **`import_sc` state probe** — blocked, see §2.3.
3. **The arming bootstrap.** `drive_watcher.R:3285` advances the heartbeat only
   `if (cursor$armed && due)`; `ts_drive_hb_timeout()` is 15 s; so a fresh
   unarmed session is stale 15 s after attach. `mcp_server.R:610` calls
   `.ts_session_assert(expect)` **without** `allow_stale` (the parameter exists,
   used only by `wait` at `:1890`). The first action of every session still has
   to bypass the tool by writing `arm.json`. Read from source, not live-measured.
   🆕 **DELIVERED in the working tree, 2026-10-03:** `set_armed` — and ONLY
   `set_armed` — now passes `rescue_pinned_alive = TRUE`: a stale handshake is
   accepted when the caller pins the session identity (`session_id`, or
   `pid` + `started_at`) AND the pinned pid is alive, and the pin is still
   validated (a wrong pin fails closed as `SESSION_MISMATCH`); the answer
   reports `rescued_stale = true`. `set_inputs`/`run`/`export` keep the strict
   rule, and a falsifiable test pins all four behaviours plus the dead-pid
   refusal (`test-mcp-sc-local.R`, "the arming bootstrap").
4. **`shared_rv$pathway_results` is still shared** between
   `modules/bulk/mod_bulk_pathways.R:645,702` and `modules/sc/mod_sc_pathways.R:129`.
   Pre-existing; closing it is a behaviour change.
5. **`import_file` is unreachable from every MCP tool** (`mcp_server.R:1728`
   `not_reachable`). A tool-only client still cannot bootstrap ANY modality, not
   just SC. The smallest coherent fix is a `transcripto_drive_import` tool
   modelled on `transcripto_drive_export` — one file plus one test file, no
   app-side change — but it is the first tool whose payload carries a filesystem
   path, so it needs its own refusals.
   🆕 **DELIVERED in the working tree, 2026-10-03 (S3):** the tool writes ONE
   `scenario.json` with `action = "import_file"` and a REBUILT `import` block,
   validated per importer (`TS_MCP_IMPORT_SCHEMA`, 8 fields / 3 importers,
   cross-checked against `TS_DRIVE_IMPORT_SCHEMA` by `--check`). Division of
   authority, documented in the tool: the server enforces only the
   process-independent rule (no `..` on the RAW string, plus key set, required
   keys, enums, text bounds); roots, existence and loader kind stay the APP's
   verdict, because the import roots include the APP's `tempdir()` and the
   server is a different process. The inventory is now NINE tools (both local
   pins updated); no app-side change; family `mcp|drive` **2725 pass / 0 fail**.
6. **No commit-scoped fingerprint** for `9015044..777311e`;
   `docs/mcp_propagation.md` §1.7's live-tree value no longer describes the
   tree.
7. **Cosmetic:** `modules/import/mod_import_sc.R:511,517` lists
   `warnings = character(0)` twice in one `list()` — measured no behavioural
   impact, left in place.

---

## 3. Verification baseline (must be preserved)

| check | value |
|---|---|
| full suite | **10562 pass / 0 fail / 0 error / 1 skip**, 155 files (`tools/run_full_suite.R`) |
| the single skip | `test-mod-geo.R` (live GEO smoke) — the 4 e2e headless files now **PASS** (18/0 skip); the "chromote cannot start on this host" claim did not reproduce |
| `tools/check_conventions.R modules R . --ext=R` | **0 error / 59 warning** |
| `tools/check_duplication.R modules R . --ext=R --fail-on-warning` | **0 error / 3 warning** |
| `scripts/mcp_server.R --check` | 8 tools; run_pipeline over 14 modules / 15 buttons; run + schema check OK |
| `tools/verify_committed_tree.R` | **VERDICT RED** (C7), by design |

**Read the verdict from `full_suite_results.txt` in the repo root. The runner
exits 139 (SIGSEGV) even on success — the exit code is never the verdict.
`tools/run_tests.R` without a filter applies the "bulk" filter (30 of 155 files)
and is NOT a full run.**

---

## 4. How to drive a live session (measured, not inferred)

1. `tools/launch_dev_drive.R` (headless) — the only supported launcher; it sets
   `options(ts.drive.interactive = TRUE)`, without which the app is inert.
2. **The app writes its console to STDERR, not stdout.** A detector that reads
   stdout waits forever.
3. Connect a real browser client. chromote 0.5.1: `ChromoteSession$new()`,
   **`$go_to(url)`** (there is no `$goto`), JS via
   `b$Runtime$evaluate(js, returnByValue = TRUE)$result$value`.
4. Read `tools/_drive/ready.json`, write `arm.json` with the **real** token.
5. **Prove `hb_n` advances before the first scenario.**
6. Every scenario needs a `module`, and it must be in `TS_DRIVE_MODULES` — the
   parent `sc` is deliberately NOT a member; it is **`sc_pipeline`**. A snapshot
   is not exempt.
7. Poll by issuing a **fresh `snapshot` scenario**; re-reading `result.json` is
   guaranteed to time out.
8. Read a select's **`.value`**, never its option list; read a panel with
   `textContent`, never `innerText`.

### Two blockers that voided whole runs — measure before trusting

- **One channel per project.** `ts_drive_boot(root = getwd())` fixes
  `tools/_drive/` with **no override**. A second app instance of this project
  takes the channel, and a stale `ready.json` makes a harness feed scenarios to
  an app the browser is not attached to. **Guard by PID**, not by port:
  `ready.json$port` is the CLIENT's `REMOTE_PORT` (`drive_watcher.R:454`), never
  the server's listening port.
- **Never reuse a token**; opening a tab rotates it.

### Import paths must be inside an allowlisted root

`ts_drive_import_roots()` = app root + `tempdir()` + `TS_DRIVE_IMPORT_EXTRA_ROOTS`
+ `TRANSCRIPTO_DRIVE_DATA_DIR`. With the env var unset the corpus at
`D:\Data_science\datasets` is **REFUSED**. Set it in **PowerShell**, never inside
an `Rscript -e` string.
> **B3 re-point 2026-11-09:** the dataset root was renamed `Données` → `datasets`
> (ASCII — the whole point was eliminating the `é` encoding trap; physical state on
> 2026-11-09 = NTFS junction `datasets` → `Données`, real rename completes at next
> reboot). The historical advice below is kept as a measured fact for any tool still
> pointing at the old accented name: typing the `é` inside an `Rscript -e` string
> silently yields a non-existent path (measured), while `"Donn\u00e9es"` works.

🔴 **Known security finding, not fixed:** the confinement is a **raw string
prefix with no separator boundary** (`drive_allowlist.R:1085-1086`) — with root
`D:/Data_science/Données`, the path `Données_NOT_A_ROOT/secret.csv` is
**ACCEPTED**. `..` *is* correctly refused. A one-line boundary test fixes it; it
is a security-path change and needs its own slice.

---

## 5. 🔴 HAZARD — `git checkout --` IS UNSAFE ON THIS REPOSITORY

It destroyed the **uncommitted Phase F work** in `mod_import_spatial.R`
(`run_spatial_import`, `ts_drive_publish_importer`, `drive_ready`,
`drive_trigger`). With `core.autocrlf = true` over a mixed LF/CRLF tree it both
reverts uncommitted work and rewrites line endings, and `git status` then reports
either nothing or whole-file churn (430 lines on one file).

**Recovered byte-exactly** from `mcp_phaseF_artefacts.zip` →
`diff/patches/modules_import_mod_import_spatial.R.patch`, whose **post-image blob
`fd60c37` was still in the object store**:
`git cat-file -p fd60c37 > modules/import/mod_import_spatial.R`.
Verified by `git hash-object` (matched `fd60c37` at that moment) **and** by the
green re-run of `test-mod-import-spatial.R`, the test Phase F retargeted onto
`run_spatial_import` — it would have failed had the recovery been approximate.
(The file now hashes differently because my probe sits on top of the recovered
code.)

**RULE: restore a falsification with the byte-restore method** — record the
SHA-256 before, restore the exact bytes, prove the hash matches. Never
`git checkout --`. This is the third route to the same LF/CRLF trap
(`docs/mcp_propagation.md` §1.7's stash round-trip, and an earlier `.R`
checkout).

---

## 6. Recommended next actions, ranked

1. ~~**One careful visible-pane DOM observation** of the Spatial hotspot table~~
   — **DONE 2026-09-29, and it did not close the question: it produced a NEW
   diagnosis.** §2.5 item 1 is now a measured **FAIL caused by a bslib layout
   collapse of the Spatial QC panel** (content column 14–16 px, navset 0 px,
   `layout_columns` 0×0) — not by DT, not by navigation, not by the pane being
   closed. **Do not re-run the observation**; the numbers are recorded, and item 3
   below is the slice that follows from it.
2. **The Spatial QC panel layout diagnosis** — 🆕 **ranked 2 because it is the only
   open item that is a user-visible defect**, and 🆕 **the cause is now LOCALISED
   (live, 2026-09-29, no code change)** — see §2.5 item 1 for the numbers. The
   panel's content column measures 14–16 px because the panel's **own nested
   `bslib_sidebar_layout()`** asks for a **350 px** sidebar inside a results column
   that is only **334 px** wide: bslib's own rule
   `grid-template-columns: min(100% - 48px, var(--_sidebar-width)) minmax(0, 1fr)`
   resolves to `286px 48px`, so **`main` is left 48 px**, and every
   `html-fill-item` below it — each a flex item with `min-width: 0` and no
   intrinsic width — collapses to **0**. A secondary contributor:
   `.bslib-grid { height: var(--bslib-grid-height) }` with that variable
   **undefined**, so the declaration is invalid at computed-value time and the
   grid's height is `auto`.
   🔑 **Proof that layout is the SOLE cause:** with a populated store, setting
   `min-width: 600px !important` on the 7 zero-width ancestors — in memory, nothing
   written — turns `hotspot_table 0×0 (tables 0)` into **`553×88, 2 tables, 15 rows,
   DT info "Showing 1 to 15 of 2,695 entries"`**, and re-renders `hotspot_map` at
   **`600×45` with a fresh `600×240` image**. **The data was always there.**
   ⇒ the fix is a layout fix in the Spatial QC panel (a sidebar width that fits, or
   the results column that starves it) — **not** a DT fix, **not** a navigation fix,
   **not** a render fix. Needs its own slice and a real window to accept.
3. ~~**The prefix-confinement fix**~~ — ✅ **COMMITTED `90a8a2f` (2026-09-29),
   product and proof together.** `.ts_drive_resolve_import_path()` was a raw string
   **prefix** test, so a sibling sharing the root's characters
   (`…/roots-EVIL/secret.csv`) was **read** — one predicate, and it served every
   importer. Now boundary-aware containment, with each root's trailing separator
   trimmed first (fails closed) and four non-vacuity assertions.
   `R/core/drive_allowlist.R` `+13/−1`; family of six `1904 pass / 0 fail`.
   ✅ **The index-state problem is RESOLVED:** the test
   `tests/testthat/test-mod-import-spatial-drive.R` (772 lines — the Phase F/E
   drive-test file, not only the confinement assertions, which are at its line
   207) was authorised into the same commit, so the security fix no longer ships
   without its regression test. ⚠️ That commit is therefore larger than the fix.
4. ~~**The drive sequence floor**~~ — ✅ **COMMITTED `7f09d8a` (2026-09-29),
   product and proof together.** `ts_drive_boot()` resumes `last_seq` from
   `result.json$ack_seq` and publishes it, so a new session can no longer apply a
   dead session's leftover scenario and an agent reads its first `seq` from the
   file. `ts_drive_read_result()` had no call site; it is now wired.
   `R/core/drive_watcher.R` `+17/−2` plus five new tests in `test-drive-watcher.R`
   §S8. The deliberate **silence** below the floor was **not** reversed — see
   §2.5 item 1, prerequisite 1.
5. **A commit-scoped fingerprint** once this work is committed, so
   `docs/mcp_propagation.md` §1.7 has a comparable anchor again.
6. ~~**The `import_sc` state probe**~~ (§2.3) — ✅ **COMMITTED `d502a74`
   (2026-09-29)**, as a FEATURE commit, separate from the two corrections on
   purpose: mixing a new capability with two fixes would make a revert of the
   feature revert the fixes with it. The blocker was a shape, not a capability —
   the importer seam stored a bare function while the collector reads `state`
   from a list entry — so the change is three seams and no new surface.
   `mod_import_sc.R` `+37/−1`; `test-mod-import-sc-drive.R` `169 pass`, whole
   drive family `2560 pass / 0 fail`.
7. ~~**The arming bootstrap** (§2.5 item 3)~~ — ✅ **DELIVERED in the working
   tree, 2026-10-03** (`rescue_pinned_alive` in `.ts_session_assert()`, wired
   into `set_armed` only; see §2.5 item 3 for the measured scope).
8. ~~**`transcripto_drive_import`** (§2.5 item 5)~~ — ✅ **DELIVERED in the
   working tree, 2026-10-03** (S3; schema + division of authority + new
   inventory of NINE tools, see §2.5 item 5).
9. ~~The prefix-confinement fix (§4)~~ — **DONE, see item 3.**
10. 🆕 **DELIVERED in the working tree, 2026-10-03 (S2b): the SECOND export
    route** — `bulk_de -> bulk_de_results_csv`, the ACTIVE contrast's DE table
    (`modules/bulk_de/mod_bulk_de_export.R`, published by `mod_bulk_de_server()`).
    The export tool names WHICH closed route (`module`, enum read from
    `TS_DRIVE_EXPORT_ROUTES`); destination/filename/format stay the app's. One
    deliberate divergence, pinned by test: the descriptor omits `n_sig`, because
    a DE "significant" count depends on thresholds the caller does not see. The
    spatial_qc suite's TWO pins were updated, not deleted (route table size;
    the no-route refusal now proven with `bulk_filter`). Family `mcp|drive`
    **2733 pass / 0 fail**; conventions/duplication guards unchanged
    (0 error / 59 and 0 error / 3).
11. 🆕 **DELIVERED in the working tree, 2026-10-03 (S2c): the THIRD, FOURTH and
    FIFTH export routes** — `bulk_pathways -> bulk_pathways_enrichment_csv`
    (`modules/bulk/mod_bulk_pathways_export.R`), `sc_markers ->
    sc_markers_table_csv` (`modules/sc/mod_sc_markers_export.R`) and
    `sc_pathways -> sc_pathways_enrichment_csv`
    (`modules/sc/mod_sc_pathways_export.R`), each published by its own module
    server as a closure over the session's own `shared_rv` (SC files sourced
    explicitly in `app.R`). Facts pinned by test, not assumed: ONE route
    covers BOTH bulk enrichment modes (the module stores one table for
    whichever of ORA / GSEA ran last; the shape guard pins the INTERSECTION
    `ID`/`Description`/`pvalue`/`p.adjust`); the sc_markers exporter reads the
    SHARED store both producers write (button AND auto-pipeline); the
    sc_pathways drive filename does NOT embed the pathway database label the
    human filename embeds (a UI choice a drive run itself selects); the
    descriptors all omit `n_sig` (cutoff-dependent counts). The duplication
    guard flagged the 18-line-identical write/verdict block shared by the
    exporters — fixed structurally, not waived: the block moved into
    `ts_drive_export_write_table()` (`drive_allowlist.R`), which every CSV
    route now reuses. The MCP tool itself needed NO change (route enum and
    `--check` line are data-driven). Pins updated, not deleted: route table
    FIVE; the no-route refusal loop now proven with `bulk_filter` /
    `bulk_signatures`; the MCP refusal test proves `bulk_filter` refused AND
    the three new routes reachable end-to-end. Family `mcp|drive|export`
    **3278 pass / 0 fail** (21 files); guards at baseline (0 error / 59 and
    0 error / 3).
12. 🆕 **DELIVERED in the working tree, 2026-10-03 (S2c follow-up, option 1):
    the per-route column CONTRACT is now declared** — assessing the flag that
    the descriptor's `columns` arrives partially redacted on the wire
    (`baseMean`/`log2FoldChange` → `<redacted>`), the verdict was: the
    sanitiser's frozen rule stands ("a column name can be user-supplied",
    drive_watcher.R 2026-09-27), but a caller that cannot read the file has
    only the descriptor for schema knowledge, so the schema is now DECLARED
    instead of guessed. Three facts pinned, not assumed: (a) the app declares
    `TS_DRIVE_EXPORT_COLUMNS` (drive_allowlist.R) in three shapes — `fixed`
    (spatial_qc, deterministic 5 columns), `mode_ora`/`mode_gsea`
    (bulk_pathways, sc_pathways: one route, two deterministic schemas) and
    `guaranteed` (bulk_de, sc_markers: engine extras ride along and order
    varies, so NO full list is promised — measured across the
    deseq2/edger/limma engines); (b) the MCP server mirrors it
    (`TS_MCP_EXPORT_COLUMNS`), renders it into the export tool description
    ("the wire sanitises 8+-character alphanumeric names to <redacted> with
    positions preserved, so map hidden names by position"), and `--check`
    cross-checks the two copies (`.ts_mcp_export_problems()`, same pattern as
    the import schema; new `export columns:` / `export check:` lines, exit
    status now includes them); (c) test-drive-export-columns.R pins the
    declared contract against the exporters' REAL output — full lists must
    equal the descriptor's columns in order, guaranteed sets must survive,
    and a route with a guaranteed set must declare no full list. The wire
    redaction itself is unchanged — nothing was un-redacted; engine constants
    in static text are the same class of fact as the import schema's field
    names. Live stdio probe: `tools/list` description carries `baseMean`,
    `core_enrichment`, `avg_log2FC` and the redaction note. Family
    `mcp|drive|export` **3342 pass / 0 fail** (22 files); guards at baseline
    (0 error / 59 and 0 error / 3). Deliberately NOT done (recorded, needs the
    product owner's word): a per-route `verbatim` opt-out from the sanitiser
    — rejected for now because retrieval stays operator-side and the declared
    contract removes the practical need.
13. 🆕 **DELIVERED in the working tree, 2026-10-03 (Slice 2.3): FOUR more export
    routes — the route table is NINE** — `bulk_filter ->
    bulk_filter_vst_matrix_csv`, `bulk_signatures -> bulk_signatures_scores_csv`,
    `bulk_pattern -> bulk_pattern_clusters_csv`, `bulk_network ->
    bulk_network_nodes_csv`, each with its own exporter file, publish seam and
    test suite. Recorded product call: `bulk_filter`'s artefact is the VST
    matrix (`shared_rv$vst_mat`, written by BOTH the Step-1 and ComBat-seq
    paths) and it is deliberately NOT a downloadHandler mirror — the module
    offers no CSV download of its matrices — written `gene`-first so
    `import_bulk` can read it straight back, with sample names verbatim in the
    file and a sample named `gene` REFUSED (duplicate header = reader-breaking).
    The three other routes call the SAME builders the human downloads call
    (`build_signature_scores_export` — disclaimer column included, §M3;
    `build_pattern_table_export`; `build_bulk_network_table_export`), so the
    schema has one source of truth; builder errors map to honest `invalid`
    verdicts. The human filenames' session values (`<method>`, `<k>`) do not
    appear in the drive filenames (S2 rule). **MEASURED BUG, fixed
    (R/bulk/bulk_network.R):** `build_bulk_network_table_export()` computed the
    in-subgraph degree with `tabulate(match(...))` WITHOUT `nb = nrow(nd)` — a
    last node with no edges produced a shorter degree vector, and BOTH the
    human `dl_network` download AND the new route failed with "differing number
    of rows" (exposed by the isolated-node fixture; the zero-fill is the honest
    value). Contracts extended to the four new routes in
    `TS_DRIVE_EXPORT_COLUMNS` + server mirror (`--check` cross-check green);
    the MCP refusal test now drives EVERY route end-to-end from the app's own
    table (a new route joins the loop or the test goes red), and the no-route
    refusal is proven with `bulk_wgcna` (Slice 4, no export until its product
    call). ⚠️ Test hygiene note: a stale real `tools/_drive/ready.json` from a
    prior run can trip test-drive-watcher.R's "absent until written" test on
    the next run (measured once; deleting the file cleared it). Family
    `mcp|drive|export` **3519 pass / 0 fail** (26 files); guards at baseline
    (0 error / 59 and 0 error / 3).

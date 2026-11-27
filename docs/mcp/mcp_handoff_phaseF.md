# MCP / Drive — Phase F handoff

Self-contained record of Phase F, written for a fresh conversation that has not
read `docs/mcp_propagation.md`. Read this file first; it points at everything
else.

- **Project:** TranscriptoShiny ("Cerberus"), Shiny multi-omics app, R 4.4.2,
  renv project. App root is this repository.
- **Scope of Phase F:** close the Spatial import gap, extend MCP coverage through
  export, re-run the live end-to-end chains, re-measure the manifest.
- **Longer record:** `docs/mcp_propagation.md` (§1.7 fingerprint, §8.6 Bulk
  re-run, §9.5 SC, §10.4 Spatial, §11 v1 assessment).
- **Working language:** French for user-facing strings, English for code
  comments and for every protocol message. Follow the existing style.

---

## 1. The headline: Task 1's premise was false, and measuring that was the work

Phase F was asked to fix an "import_spatial UI blocker": a container measured at
`width 367, height 0, innerHTML length 0`, from which the earlier grade inferred
a three-step causal chain — *zero height ⇒ Shiny suspends the `uiOutput` ⇒ the
`shinyDirButton` is never rendered ⇒ there is nothing to click.*

**All three links of that chain are false.** Three measurements, taken on a live
session over the Chrome DevTools Protocol, each with a positive control so that
"empty" could not mean "my probe is wrong":

### 1.1 The container has no box at all — `display: contents`

`getComputedStyle(el).display === "contents"`. A box-less wrapper has no
rectangle, so `getBoundingClientRect()` returns `0 × 0` **whatever it contains**.
The positive control is decisive and is the fact that settles it: the same element
read **367 px wide and 352 px wide on two different runs while reading 0 px high
both times**. A container that genuinely had no content would have had no width
either. The zero is a property of the *measuring tool*, not of the UI.

`display: contents` is **Shiny's own CSS**, not a layout fault introduced here.

### 1.2 The `uiOutput` is not suspended, and the button was never missing

With the Spatial import tab active, `#import_spatial-dir_select_ui` has
`offsetParent !== null` (so it is not suspended) and `innerHTML` fills to
**326 bytes**. Inside it, `#import_spatial-dir_select` exists and is:

| property | measured |
|---|---|
| size | **352 × 37 px at y = 641** in a 1200 px viewport (in-viewport) |
| `disabled` | `false` |
| `visibility` / `opacity` | `visible` / `1` |
| rendered label | `📁 Choisir le dossier` |

The button was rendered, enabled, visible and clickable. Nothing was missing.

### 1.3 The `disabled` state was an *effect*, not a cause — and `innerHTML: 0` was a timing artefact

Clicking the button puts it into `disabled: true` while CDP's
`Page.setInterceptFileChooserDialog` reports **no `Page.fileChooserOpened`
event**. That is `shinyFiles` waiting for a native directory chooser that an
automated client cannot answer. The earlier grade read the `disabled` as the
*cause*; it is the *effect* of the one real obstacle, which the same record
already stated correctly in one clause: the only way in is a native chooser.

The `innerHTML length 0` was a **measurement taken too early**:

| time after selecting the tab | `innerHTML` length |
|---|---|
| 4 s | **0** |
| 6 s | **326** |

A conclusion drawn from the first reading describes a panel that had not finished
loading.

### 1.4 Consequence, and the decision that followed

**No UI fix was applied, because there was nothing in the UI to fix.** Inventing
an explicit height or a CSS rule would have "fixed" a container that was never
the problem, and would have left the real obstacle — a native chooser no
automated client can answer — exactly where it was. The fix that actually
unblocked the modality was a **protocol** change: give the module an importer, so
a folder can arrive as validated *data* instead of a widget value.

---

## 2. The four concrete changes

Line ranges are against the working tree at the time of writing. `scripts/mcp_server.R`
was gitignored until a concurrent agent's `fix(packaging)` commits tracked it (§6).

### 2.1 The `import_spatial` importer — the change that unblocked the modality

| file | lines | what |
|---|---:|---|
| `R/core/drive_allowlist.R` | 344–345 | `TS_DRIVE_SPATIAL_IMPORT_BUTTON` / `_MODULE` frozen constants, with the *measured* reason no nav target is declared (see §5.4) |
| `R/core/drive_allowlist.R` | 458 | `"import_spatial-btn_import"` allowlist entry, **as a quoted literal** — `list(NAME = )` takes a literal name, and the shared wiring test greps for it |
| `R/core/drive_allowlist.R` | 631–636 | `TS_DRIVE_SPATIAL_TECHNOLOGIES` — the four measured values of the `technology` radio |
| `R/core/drive_allowlist.R` | 662–672 | `TS_DRIVE_IMPORT_SCHEMA` — **per-module** payload shape, replacing the single flat key vector |
| `R/core/drive_allowlist.R` | 701 | `TS_DRIVE_IMPORT_MODULES` — declared as data instead of a hard-coded `!identical(module, "import_bulk")` inside a guard |
| `R/core/drive_allowlist.R` | 904 | new rule: every importer must be a reachable scenario module, or `import_file` can never route to it |
| `R/core/drive_allowlist.R` | 1061–1105 | `.ts_drive_resolve_import_path()` — the security-relevant half (`..` refusal, roots confinement) **shared** by both validators, so the rule is written once for a file and a folder |
| `R/core/drive_allowlist.R` | 1128–1156 | `ts_drive_validate_import_dir()` — the mirror of the file validator; a directory where the file one refuses, with wording that says which way round the mistake is |
| `R/core/drive_allowlist.R` | 1158–1172 | `.ts_drive_spatial_sample_name()` — a **rule**, not a read: a blank name falls back to `basename(dir)`, which is what the widget itself does |
| `R/core/drive_allowlist.R` | 1174–1260 | `ts_drive_validate_import()` now routes on the module; a key belonging to the *other* importer is refused and the message says who owns it |
| `R/core/drive_watcher.R` | 823 | the validator call now passes `module = module` |
| `R/core/drive_watcher.R` | 2480 | explicit nav branch for `import_spatial`, returning a **deliberate empty** plan |
| `R/core/drive_watcher.R` | 3376 | `ts_drive_perform_nav()` answers an empty plan explicitly, so "do not navigate" is a decision and not an error swallowed by a `tryCatch` |
| `modules/import/mod_import_spatial.R` | 387–406 | bound the real `actionButton`; `drive_ready()` returns a **named** refusal; `drive_trigger` merges the button and the counter into ONE observer |
| `modules/import/mod_import_spatial.R` | 507–740 | `run_spatial_import(path, sample_name, technology)` — the 180-line body, extracted with exactly three substitutions (`dir_path()`→`path`, `input$technology`→`technology`, every remaining widget read wrapped in `isolate()`) |
| `modules/import/mod_import_spatial.R` | 741–747 | the UI's click path, now a two-line adapter over the shared writer |
| `modules/import/mod_import_spatial.R` | 769–800 | the published importer, a straight translation of the writer's verdict |
| `scripts/mcp_server.R` | 1440 | `import_spatial = "import_spatial-btn_import"` in `TS_MCP_RUN_BUTTONS` |

**Why one writer and not two.** The repo's standing rule is *extend, never
duplicate*; a second copy of 180 lines of loader + BPCells conversion is how two
copies drift. The writer **never raises** — it returns a verdict — so the importer
needs no `tryCatch` of its own. `test-mod-import-spatial-drive.R` asserts exactly
one `convert_to_bpcells_and_fov()` call site in the module.

### 2.2 A second, independent `counts_path` assumption

Found **only on the wire**. The first live attempt of the Spatial import failed:

```
`import_file` needs an `import` block carrying `counts_path`
```

— for a payload carrying a `dir_path`. The key schema was already per-module, so
this was a **second copy of the same rule**, in the injector, naming the payload
key as a literal (`R/core/drive_watcher.R:2334`).

This is the third instance in this repository of one recurring lesson: **two
copies of a rule are worse than none, because each looks correct in isolation.**
A grep for the obvious spelling finds the schema and misses this; only a live
attempt with a payload the first copy had never seen exposed it. The injector now
reads the required key from `TS_DRIVE_IMPORT_SCHEMA[[module]]$required`, and
`test-drive-watcher.R:2531` pins both halves — the schema-driven read, and the
*absence* of any `req$counts_path` literal in the watcher.

### 2.3 The Spatial hotspot table export — the one genuinely missing export

A survey of every `downloadHandler` in `modules/` found **~120**. Bulk, SC and the
Spatial *viz*/*export* modules all have them. **`mod_spatial_qc.R` had zero** —
so the artefact the new `spatial-qc-btn_hotspots` action produces could not be
obtained by anyone, through any route.

| file | lines | what |
|---|---:|---|
| `modules/spatial/mod_spatial_qc.R` | ~470 | `downloadButton(ns("dl_hotspot_csv"))` beside the DT output |
| `modules/spatial/mod_spatial_qc.R` | 1049–1075 | `output$dl_hotspot_csv <- downloadHandler(...)`, reading the **same** `shared_rv$hotspot_result` the table renders, so the file and the DOM cannot disagree |
| `tools/add_i18n_keys.R` | 647 | the refusal message, registered in `i18n/translation.json` |

Additive only: a button and a handler, no change to the computation, the table or
its classification. Refusals: `validate(need(!is.null(df) && nrow(df) > 0, …))`
so an empty result cannot produce a 0-byte file that looks like a success;
`row.names = FALSE`; and the dataset name is sanitised (`gsub("[^A-Za-z0-9._-]",
"_", …)`) before entering the filename, so a dataset called `../../etc/passwd`
cannot escape the download directory.

⚠️ **The dataset name reaches the FILENAME and nothing else.** A biological
sample name has no business in `result.json`, which a remote caller reads.

### 2.4 The fingerprint-port bug — a defect I introduced, found by validating it

The manifest algorithm (§1 of `docs/mcp_propagation.md`) is a POSIX `find` with
`-path X -prune`. My first PowerShell port pruned **by directory NAME** — and that
is the *exact* defect §1 records as having produced a false confirmation: a first
port reproduced a published anchor byte-for-byte while being wrong, because
`tools/_drive/README.md` is **tracked** by git (so present in a `git archive`
extraction) and is precisely the kind of file `-path ./tools/_drive -prune`
exists to remove.

Fixed to prune by **ancestor PATH**, and validated in a way that does not repeat
the mistake:

* **population, not hash** — the port's file set is *exactly*
  `git ls-tree -r --name-only 3897228` minus the three paths the algorithm prunes,
  and nothing else. This is stronger than a hash match, because a hash cannot say
  *which* file differs;
* **determinism** — two consecutive runs on a quiescent tree are byte-identical;
* **ordinal sort** — `sort -z` is byte-wise; PowerShell's `Sort-Object
  -CaseSensitive` is culture-aware and the two disagree on accented names. First
  version used `Sort-Object`; corrected to `[StringComparer]::Ordinal`.

The port is **not** a repository file — it is a dev tool, and adding one was not
part of the frozen scope. It ships as `files/tools_manifest.ps1` in
`mcp_phaseF_artefacts.zip`, and §8 shows how to run it from the extracted archive.

**What the validation revealed about the published anchors.** Neither reproduces
under the algorithm, and §1.2's own arithmetic is wrong:

| pruned by the algorithm | why |
|---|---|
| `renv/activate.R` | under `-path ./renv -prune` |
| `renv/settings.json` | under `-path ./renv -prune` |
| **`tools/_drive/README.md`** | under **`-path ./tools/_drive -prune`** — and it is TRACKED |

`git ls-tree -r 3897228` = **329** files. `329 − 3 = 326`, which is what the
corrected port produces. §1.2 claims "327 entries, not 329: `renv/activate.R` and
`renv/settings.json` are pruned" — that reaches 327 only by **not** pruning
`tools/_drive/README.md`, i.e. by making the very mistake §1 attributes to the
first port. §1 flags this for §1.4 only; it is equally true of §1.2.

Anyone comparing a new value with `7b5adf06…` or `63357a01…` must add that file
back, or compare entry counts against 327 rather than 326.

---

## 3. Verification

### 3.1 Numbers

| check | result |
|---|---|
| targeted suite (`drive-`, `mcp-`, `import-spatial`, `spatial`, `sc-`, `bulk-`, `i18n`, `conventions`, `check-`) | **7358 pass / 0 fail / 0 error / 0 skip** |
| drive/MCP/Spatial subset, re-run after the concurrent commits | **1740 pass / 0 fail / 0 error** |
| `tools/check_conventions.R modules R . --ext=R` | **0 error / 59 warning** — identical to the pre-Phase-F baseline, measured by stashing |
| `tools/check_duplication.R … --fail-on-warning` | **0 error / 3 warning** — the pre-existing `observeEvent` repeats; no new one |
| `scripts/mcp_server.R --check` | **run_pipeline over 14 modules / 15 buttons**; run check **OK**; schema check **OK**; still **7 tools** |

The "identical to baseline" claims are measured, not asserted: both gates were
run on the stashed (pre-Phase-F) tree and returned the same 59 / 3.

⚠️ **Two of my own changes briefly pushed a gate up, and both are recorded in the
code comments as such.** A new private helper (`.ts_drive_resolve_import_path`)
raised the C9b debt by one until the eponymous test cited it; a comment quoting
`observeEvent(input$btn_import, …)` tripped the duplication gate's per-file
trigger counter, because that gate matches inside comments. The second was fixed
by **merging the two observers into one** with a two-source `drive_trigger` — the
better design — and by rewording the comment.

### 3.2 The real-domain happy path

`tests/testthat/test-mod-import-spatial-drive.R` builds a **synthetic Slide-seq
tree in `tempdir()`** (40 beads × 60 genes; 40 is the smallest shape
`load_spatial_slideseq()` accepts on its own terms, since it refuses a barcode
intersection below 10) and drives it through the module's own
`run_spatial_import()`, extracted **by name** via the shared AST harness so the
shipped code runs, not a copy.

- the real `load_spatial_slideseq()` and the real `convert_to_bpcells_and_fov()`
  run; **no mock anywhere on the import path**;
- asserts `res$ok`, the verdict scalars, and that the writer really wrote into the
  `global_data` **environment** it was given (a list would have accepted a copy,
  which would have made the assertion theatre);
- asserts `dir.exists(pkg$bpcells_dir)` and `S4(pkg$sketch, "Seurat")` — a real
  conversion, not a stub returning a list;
- ~6 s total (2.6 s load + 3.5 s BPCells), gated on `BPCells`/`Seurat` being
  installed.

The fixture is seeded (`set.seed(20260926L)`) because a fixture that moved would
make a failure impossible to reproduce.

### 3.3 The three falsifications

Each was applied, observed to go red, and reverted. This is what makes the tests
discriminating rather than decorative.

| # | what was broken | observed |
|---|---|---|
| **A** | the importer routed away from the shared writer (`run_spatial_import(isolate(input$technology_dir), …)` — widget faking, spec S5) | **8 red assertions** in the new test file |
| **B** | the allowlist's success branch inverted (`if (!length(problems)) problems else TRUE`) | the **source-time guard fired at `source()`**: `TS_DRIVE_ALLOWLIST is inconsistent` — it fails closed, before any test runs |
| **C** | a loader failure reported as `invalid` instead of `error` | **3 red assertions** |

**B is the one worth remembering.** I introduced it by flipping the condition
while leaving the branches in place, so the function returned `character(0)`
where `TRUE` was required. It was caught by the guard that exists precisely
because a silent allowlist contradiction is the hardest class of bug to
attribute. A test I wrote for it was, separately, *not* a valid falsification: it
tried to mutate `TS_DRIVE_IMPORT_MODULES` from the test frame, which the
sourced file's own environment cannot see — a check that cannot observe the
change cannot be failed. The comment says so, and the assertion was rewritten to
lock the rule's text instead.

---

## 4. The three things not smoothed over

### 4.1 The Spatial hotspot PANEL does not render — and it is not the drive's fault

The action reports `done` with `n_results: 1200` and the result slot is verifiably
correct. The table, map and histogram deliver no value. Measured:

| evidence | measurement |
|---|---|
| the slot is CORRECT | the sibling output `hotspot_status_ui`, reading the **same** `shared_rv$hotspot_result`, renders: `585 hotspot(s), 615 coldspot(s) sur 2702 elements (p < 0.05)` |
| the outputs are REGISTERED | all three carry `shiny-bound-output`; the server body did **not** abort |
| the app is IDLE, not busy | `hb_n` advanced by exactly 10 every 10 s for 120 s while the outputs stayed pending — a free event loop, so not a slow render |
| the outputs are ABORTING | they sit in Shiny's `recalculating` class indefinitely — the signature of an expression that never returns a value (a `req()` that never satisfies), not one that is computing |
| **it is not the drive** | clicking the **DOM** button `spatial-qc-btn_hotspots` — the human path, touching none of the drive code — produces the **identical** empty panel |
| the new export is correct | `spatial-qc-dl_hotspot_csv` renders at 275 × 30 with its French label, `bound: true`, class `shiny-download-link disabled` — Shiny refusing to ship an empty file, which is the behaviour to want |

**Therefore the Spatial export is wired but UNEXERCISED, and no document claims
otherwise.** Two candidate causes are visible in the source and **neither was
changed**, because a guess is worse than a recorded open item: `output$hotspot_map`
reads an `eventReactive` keyed on `input$btn_hotspots` while `hotspot_table` and
`hotspot_hist` read `shared_rv` — two groups of outputs invalidated by different
things, and only the `shared_rv` group should have re-rendered. Isolating which is
at fault is small, well-scoped work on a module Phase F already touches, and is
the obvious next step. Refs: `docs/mcp_propagation.md` §10.4.4, §11.2 item 0.

### 4.2 The SC chain was not re-run, and cannot be bootstrapped by MCP at all

`import_file` routes to a module's **published importer**. After Phase F exactly
two publish one:

```
TS_DRIVE_IMPORT_MODULES  ->  "import_bulk"  "import_spatial"
```

There is **no `import_sc` importer**, so there is no way to get a Seurat object
into an SC session through the protocol. The earlier grade achieved it by
driving the import through the **UI** — file-drop into a `fileInput`, which is
precisely what spec S5 forbids the drive from faking. The chain therefore starts,
on a fresh session, only with a human.

**No SC action was dispatched in Phase F.** Nothing in `docs/mcp_propagation.md`
§9.1–§9.4 is invalidated — that remains the last live measurement — but **no SC
export was verified on disk in this phase**, and this record does not claim one.

**Phase F changed nothing on the SC side.** No file under `modules/sc/`, `R/sc/`
or an SC path in `R/core/` was touched; the drive gain is purely additive.
`test-mcp-sc-local.R` and the `test-mod-sc-*` files were re-run and are green. The
pre-existing `shared_rv$pathway_results` collision between the Bulk and SC pathway
modules (§9.4.1) is **untouched and still open** — it was left alone deliberately,
because closing it changes what the Bulk panel reads, which is a behaviour change
and not a protocol change. Refs: §9.5, §11.1, §11.2 items 3 and 4.

### 4.3 The Bulk DE tail is still refused — a human must choose the design

Measured this phase, on `bulk/gse164073_eye` (500 genes × 6 samples, two groups of
three):

| seq | action | status | wall clock |
|---:|---|---|---:|
| 1 | `import_file` | `done` | 1.2 s |
| 3 | `bulk-filter-run_filter_norm` | `done` | 1.2 s |
| 5 | `bulk-de-run_de` | **`invalid`** | 1.2 s |
| 7 | `bulk-signatures-run_signatures` | `done` | 2.4 s |
| 9 | `bulk-pattern-run_pattern` | **`invalid`** — "Step 2 has not produced an active contrast" | 1.2 s |
| 11 | `bulk-network-run_network` | **`invalid`** — same | 1.2 s |

`bulk-de-condition_col` offers exactly one choice (`tissue`) and setting it is
**server-confirmed** — `Shiny.$inputValues` reads `condition_col = "tissue"` — but
`bulk-de-group_ref` and `bulk-de-group_target` then still offer only `[""]`. The
group choices come from server-side reactives that do not run under a
client-side `setInputValue`, so no contrast forms and the DE refuses with
`n_contrasts: 0`. Pattern and network then refuse correctly rather than running
on nothing.

This is **§8.5.1 unchanged**. It is a *capability* boundary, not a defect: the
four metadata-driven DE inputs are deliberately absent from the MCP `set_inputs`
schema because their value domain comes from the live session's metadata and the
MCP server cannot validate what it cannot read. Refs: §8.6, §8.6.1, §11.2 item 1.

**What export did verify, on disk, this phase:**

| stage | plots | file | content |
|---|---:|---|---|
| PCA / QC | 2 | `pca_bulk_2026-09-26.png`, **95 664 B** | PNG magic `89 50 4e 47 0d 0a 1a 0a` |
| PCA / QC | — | `scree_plot_bulk_2026-09-26.png`, **89 511 B** | PNG magic as above |
| signatures | 1 | `signature_scores_ssgsea_2026-09-26.csv`, **2 643 B** | **12 data rows**; header `signature,sample,score,method,analysis_id,disclaimer` |
| signatures | — | `signature_scores_ssgsea_2026-09-26.rds`, **2 737 B** | RDS |
| DE / pattern / network | 0 | **none** | link enabled, click produced no file — no analysis ran |

**Export is therefore reachable through the actions Bulk already had; no new
export action was needed for Bulk.** The three empty ones are empty because their
upstream analysis was refused.

---

## 5. Live-session results, for the record

Both chains ran against a real Chrome tab over CDP, `ready.json.viewer =
"headless"`, armed by writing `arm.json`, with liveness proven (`hb_n`
advancing) before the first scenario.

### 5.1 Spatial — the chain that was BLOCKED now runs

Dataset: `spatial/visium_mouse_brain`, a vendor Visium V1 `outs/` tree kept
intact, 2702 spots. No biological identifier is recorded.

| seq | action | status | wall clock | published state |
|---:|---|---|---:|---|
| 1 | `import_file` (`import_spatial`, `technology: "visium"`) | **`done`** | **16.9 s** | value boxes: `2,702` on disk / `2,702` RAM / `32,285` genes / `🟢 visium (LogNorm)` |
| 3 | `spatial-pipeline-btn_run_all` | **`done`** | **36.1 s** | `n_results: 9`, `has_data: true`, `ready: true` |
| 5 | `spatial-qc-btn_hotspots` | **`done`** | **1.5 s** | `n_results: 1200`, `steps.hotspots: "ran"` |

The import's own console log confirms a real conversion: four histology images
detected, a BPCells directory created under the app cache, and
`✓ Objet brut charge : 32285 genes x 2702 spots`.

### 5.2 Three harness defects that each first produced a FALSE reading

Worth recording, because each is the kind that manufactures a confident wrong
answer:

1. **Wrong pane.** `#bulk-main_tabs` is a `navset_card_tab`, so its *panes are
   siblings* of the nav element. `querySelector('.tab-pane.active')` therefore
   returned whichever pane another tabset had left active — and the first Bulk run
   reported **SC download links on the Bulk page**. Fixed by resolving scope by
   the anchor's own pane.
2. **Tabs never activated.** The client-side tab-link selector matched nothing, so
   no tab was ever opened and every non-default stage measured "0 plots". That
   number said nothing about those panels. Fixed by **stopping clicking** and
   letting the app navigate: a no-op `set_inputs` scenario carrying `expect.nav`,
   i.e. the same nav table the drive uses.
3. **Polling for a terminal that never comes.** `set_inputs` answers `applied` —
   by design, inputs updated, pipeline not started. A driver polling for a
   terminal waits its full timeout on a *successful* navigation.

### 5.3 An operational rule that saved hours

**Prove the heartbeat advances before issuing the first scenario.** This host's
Spatial module initialises six mirai daemons, and the app accepts scenario files
long before it answers them — a driver that does not check liveness reads that as
a hung app. An early run sat for roughly an hour before the first answer arrived.

Related: `ready.json` is removed by `ts_drive_invalidate_ready()` on session end,
so a driver that outlives its page must re-read rather than reuse. Opening a new
tab creates a new Shiny session and **rotates the token** — the documented
behaviour, and the reason every Phase F chain runs in **one process**.

### 5.4 The Spatial nav plan is deliberately EMPTY — and the reason is measured

`nav_panel(i18n$t("Spatial"), …)` (app.R) passes no `value=`, so bslib derives the
navbar value from the i18n **title TAG**. Read off a live session after clicking
Import ▸ Spatial, the navbar value is:

```
"<span class=\"i18n\" data-key=\"Spatial\">Spatial</span>"
```

A 47-character HTML fragment produced by the shim, **not an id**. Hard-coding it
would buy a navigation effect whose failure mode is a **silent no-op** the day
the shim markup changes — exactly the failure class this protocol is built to
avoid. So the plan is empty, `ts_drive_perform_nav()` answers it explicitly, and
the import announces itself with a `showNotification` instead. Both the
measurement and the branch are pinned by tests.

By contrast the **drive's own** Spatial navigation is correct where it exists: the
outer navset read `results_pipeline` and the QC action moved it to `results_qc`,
both the values the frozen constants declare.

### 5.5 The fingerprint is not stable across a `git stash` round-trip

| state | entries | fingerprint |
|---|---:|---|
| live tree, before any `git stash` | 446 | `41201c2d1850bda94142cc510614e86b7c892e5e7a4fcf3cb9a7d38503dd9744` |
| live tree, **after** `git stash push --include-untracked` + `pop` | 446 | `a8943d60c96caf0167a89fa3ad45d0dae1ef5cc32042ae8c832db8f4d38994d3` |

Same entry count, same `git status`, **different bytes**: the repository is mixed
LF/CRLF with `core.autocrlf = true` (already recorded in `AGENTS.md` [§2ca](../archive/STATUS_JOURNAL.md)), and a
stash round-trip rewrites the files it touches. Two consequences:

1. any Phase-to-Phase live-tree comparison that used a stash round-trip is
   unreliable — including the "before" figure in the table above;
2. **commit-scoped anchors are the only sound basis** for a fingerprint
   comparison, which is why they exist.

Phase F live tree: **446 entries**, fingerprint
`a8943d60c96caf0167a89fa3ad45d0dae1ef5cc32042ae8c832db8f4d38994d3` — itself
self-referential, since `docs/mcp_propagation.md` is a manifest member, as every
live-tree row is.

---

## 6. ⚠️ Repository state a fresh conversation must know

**A concurrent agent has been committing to `main` throughout Phase F.** Phase F
work is therefore **not** a single identifiable commit:

- `HEAD` is `777311e`, not the `9015044` this phase started from;
- `git log` shows a run of drive/packaging commits (`0ef7705`, `da652d7`,
  `95d3ee6`, `92d1882`, `6b9ba69`, `bde4f30`, `777311e`) of which **only this
  agent wrote Phase F**;
- my Phase F edits to `R/core/drive_allowlist.R`, `R/core/drive_watcher.R` and
  `docs/mcp_propagation.md` are **already in `HEAD`**, swept into another
  author's commit messages;
- the remaining uncommitted delta mixes my Phase F edits
  (`mod_import_spatial.R`, `test-mcp-spatial-local.R`, `test-mod-import-spatial.R`,
  `add_i18n_keys.R`, `i18n/translation.json`, plus the new test file) with the
  concurrent agent's own leftovers (`mod_bulk_network.R`, `mod_sc_pathways.R`,
  `mod_spatial_pipeline.R`, `renv.lock`).

Consequences, stated plainly:

- **`git diff HEAD~1..HEAD` is NOT this phase's diff.** The artefacts ZIP therefore
  also ships the Phase F delta as `git diff 9015044 -- <files>`, which captures
  the work regardless of who committed it.
- **`scripts/mcp_server.R` was gitignored for most of Phase F** and is tracked now
  only because of the concurrent agent's `fix(packaging)` commits. It is shipped in
  the ZIP as a whole file, since no `git diff` can contain it.
- **`renv.lock` is foreign-dirty** (+716 lines, not Phase F's). It was not touched.
- **`driver.mjs` in the repository root and `tests/testthat/tools/_drive/` are NOT
  mine** — the root `driver.mjs` has a different hash from my scratch copy of the
  same name. Neither was touched or deleted.
- **The working tree is currently GREEN** (1740 pass on the drive/MCP/Spatial
  subset; conventions 0/59; duplication 0/3). The concurrent commits did not break
  Phase F.
- **The committed tree is C7-RED**, and that is expected: `HEAD` does not contain
  the i18n key `Aucun resultat de hotspots a exporter.` that
  `mod_spatial_qc.R`'s new handler passes to `tr()`. The key exists only in the
  uncommitted `i18n/translation.json`. `tools/add_i18n_keys.R` is idempotent, so
  re-running it regenerates the key.

Nothing was pushed, tagged, or amended by this agent.

---

## 7. Recommendation

**Push the Bulk and Spatial surface as a documented beta, with the ten limitations
in `docs/mcp_propagation.md` §11.2 shipped alongside it. Not ready as "MCP is
complete", and the gap is now SC rather than Spatial.**

In one line: **the modality that was blocked is no longer blocked, and the
modality that was merely inconvenient is now the blocked one.** Spatial imports
through the protocol (`done`, 16.9 s, with the app's own value boxes agreeing),
and its pipeline and hotspots both run on a fresh session. SC cannot start
without a human, because no `import_sc` importer exists — a known amount of work
with a template already in the tree.

Three things to carry forward rather than smooth over:

1. **The Spatial "UI blocker" was a measurement artefact** (§1). The fix that
   unblocked the modality was a protocol change, not a CSS rule. **No UI change
   was made, because there was nothing in the UI to change.**
2. **The Spatial export is wired but unexercised** (§4.1), because a
   pre-existing presentation defect leaves the hotspot table empty — on the human
   path too. No claim of a Spatial export is made anywhere.
3. **The SC chain was not re-run this phase** (§4.2), so §9.1–§9.4 remain its last
   live measurement. Stated rather than papered over with a verdict.

### Next highest-value action: the `import_sc` importer

It is the only open item that changes a **verdict** rather than an observation;
it is the last instance of a class Phase F has now solved once; and it would make
"import → analysis → export" true for all three modalities rather than two. The
Spatial importer is the template, and the SC module's load path differs only in
that its dataset is a `.rds`/`.h5ad` **file** rather than a **folder**.

Then, in order:

2. **The Spatial hotspot panel rendering** (§4.1) — gates the Spatial export.
3. **The DE design** (§4.3) — not by exposing the four inputs to `set_inputs`
   (the server cannot validate a domain it cannot read), but by having the app
   *derive* a default design and letting a human choice override it.
4. **The arming bootstrap** — `set_armed` refuses a stale handshake, so the first
   action of every session has to bypass the tool by writing `arm.json`.
5. **A decision on `scripts/mcp_server.R`** — track it, or move the button map into
   `R/core/` where it is versioned with the app. Two halves of the MCP surface in
   different places, only one in git.
6. **A commit-scoped fingerprint** once Phase F is committed, given §5.5.
7. **`shared_rv$pathway_results`** (§4.2) — the one known defect that makes one
   modality's panel display another's result.

---

## 8. Re-running the verification

All commands run **from the project root** (cwd matters: `.Rprofile` activates
renv at startup only).

```bash
# tests (targeted; the default filter "bulk" is NOT a full run)
Rscript tools/run_tests.R "drive-|mcp-|import-spatial|import-bulk|spatial|i18n|conventions|check-|sc-|bulk-"

# gates — both must keep their pre-Phase-F counts (59 and 3)
Rscript tools/check_conventions.R modules R . --ext=R
Rscript tools/check_duplication.R modules R . --ext=R --fail-on-warning

# MCP surface: expect "14 modules / 15 buttons", run check OK, schema check OK
Rscript --no-init-file scripts/mcp_server.R --check

# fingerprint. The validated port ships in the artefacts ZIP as
# files/tools_manifest.ps1 (it is a dev tool, not a repository file).
# The algorithm of record is docs/mcp_propagation.md section 1.
pwsh -File ..\mcp_phaseF_artefacts\files\tools_manifest.ps1 -Root . -Fingerprint
```

The tests in the ZIP are `tests/testthat/test-mod-import-spatial-drive.R`
(new) plus the four updated files that pinned the old population:
`test-drive-allowlist.R`, `test-drive-watcher.R`, `test-mcp-spatial-local.R`,
`test-mod-import-spatial.R`. The last of these was **retargeted**, not patched: it
used to `eval()` the body of the confirm-button observer, which after the refactor
would have tested a six-line adapter and failed — i.e. measured nothing it claimed
to. It now extracts the writer **by name** through the shared AST harness, so the
four properties it asserts (the guard is reached, its class is swallowed, the guard
is conditional, the handler does not rethrow) are asserted against the thing that
now owns them.

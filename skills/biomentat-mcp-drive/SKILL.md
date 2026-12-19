---
name: biomentat-mcp-drive
display_name: "Biomentat MCP Server & Live Drive IPC"
description: "Operate Biomentat's native stdio NDJSON MCP server (scripts/mcp_server.R), drive IPC protocol (tools/_drive/), dry-run and write-approval gates, and deterministic Quarto (.qmd) audit export from agent_audit.jsonl."
version: "1.0.0"
license: "GPL-3.0-or-later"
---

# Biomentat MCP Server & Live Drive IPC

Use this skill when interacting with Biomentat programmatically through its native stdio MCP server (`scripts/mcp_server.R`) or inspecting the `tools/_drive/` audit trail.

## 1. Launching & Verifying the MCP Server

Always pass `--no-init-file` so `.Rprofile` / `renv/activate.R` never emit startup text onto the NDJSON stdout stream:

```powershell
# Self-check (prints diagnostics & schema verification to stderr, exits 0)
& "D:\Data_science\R-4.6.2\bin\x64\Rscript.exe" --no-init-file scripts/mcp_server.R --check

# Serve MCP over stdio (newline-delimited JSON-RPC 2.0)
& "D:\Data_science\R-4.6.2\bin\x64\Rscript.exe" --no-init-file scripts/mcp_server.R
```

## 2. Environment Variables & Safety Gates (`BK-83`)

| Variable | Effect |
|---|---|
| `TRANSCRIPTO_DRIVE_ROOT` | Overrides root directory for `tools/_drive/` IPC files (useful for sandboxed tests). |
| `BIOMENTAT_MCP_DRY_RUN=1` | Intercepts all non-read-only MCP tools before execution, logs `mcp_dry_run` to `agent_audit.jsonl`, and returns `dry_run=TRUE, executed=FALSE` without mutating `arm.json` or `scenario.json`. |
| `BIOMENTAT_MCP_REQUIRE_APPROVAL=1` | Requires a valid, non-expired `tools/_drive/approval.json` (`approved: true`, matching `tool` or `"*"`, future `expires_at`). Returns `APPROVAL_REQUIRED` otherwise. |
| `BIOMENTAT_MCP_APPROVAL_TOKEN` | Optional shared secret checked against `approval.json$token`. |

Read-only tools (`readOnlyHint = TRUE`, `side_effects = "none"`) bypass both `dry_run` and `approval` gates.

## 3. Complete 18-Tool Inventory

### Read-Only Tools (`9` tools)
1. `transcripto_drive_status`: Live session handshake (`ready.json`), derived `session_id` (raw `session_token` redacted), job liveness.
2. `transcripto_drive_state`: Passive `tools/_drive/state.json` digest (`active_module`, `pipeline_status`, `content_hash`, recent errors).
3. `transcripto_drive_datasets`: Session-free listing of local `biomentat-exchange/v1` drops (`validate=FALSE`, S11 allowlist confined).
4. `transcripto_drive_snapshot`: Detailed module-level state snapshot from `result.json` with truncation disclosure.
5. `transcripto_drive_read_result`: Bounded verdict and export descriptor from `result.json` (`ack_seq`, `status`, `errors`, `descriptor`).
6. `transcripto_drive_read_audit`: Reads and summarizes `tools/_drive/agent_audit.jsonl` (`max_rows` 1..500, `by_tool`, `by_status`).
7. `transcripto_analyze_cmap`: Session-free 12-perturbagen CMap connectivity scoring via `score_cmap_connectivity()`.
8. `transcripto_capabilities`: Session-free query of `ts_capability_registry()` (`bulk`/`sc`/`spatial`/`core`) + matrix RAM estimator.
9. `transcripto_query_s3_store`: Session-free DuckDB column-pruned query over `.parquet` / `.zarr` / `.h5ad` observation tables.

### Controlled Write, Execution, Observation & Audit Export Tools (`9` tools)
10. `transcripto_drive_set_armed`: Arms/disarms the live poller (`tools/_drive/arm.json` only; supports stale-alive bootstrap with `expect`).
11. `transcripto_drive_import`: Controlled dataset import (`scenario.json` only; requires `expect.session_id`).
12. `transcripto_drive_set_inputs`: Injects allowlisted module input values (`scenario.json` only; requires `expect.session_id`).
13. `transcripto_drive_run`: Triggers an allowlisted `run_pipeline` button (`scenario.json` only; guarded by one-in-flight `SCENARIO_IN_FLIGHT`).
14. `transcripto_drive_wait`: Bounded polling wait for terminal `result.json` status (`timeout_s`, `poll_ms`, optional single post-terminal snapshot).
15. `transcripto_drive_export`: Executes one declared route in `TS_DRIVE_EXPORT_ROUTES` (destination controlled by app).
16. `transcripto_drive_read`: Bounded preview read (`<= 200` rows, `<= 256 KiB`) of the latest export verdict.
17. `transcripto_drive_abort_inflight`: Emergency recovery clearing an orphaned `scenario.json` and writing an `"aborted"` receipt.
18. `transcripto_drive_export_audit`: Exports `agent_audit.jsonl` to a **deterministic, secret-redacted** `.qmd` or `.rmd` pipeline replay notebook inside `tools/_drive/`.

## 4. Deterministic Audit Export & Path Confinement

- `transcripto_drive_export_audit` calls `ts_drive_export_audit_qmd()` (`tools/pkg_skeleton/R/drive_watcher.R`), accepting `format` (`"qmd"`/`"rmd"`), `title`, `audit_path` (`.jsonl`), and `out_path` (`.qmd`/`.rmd`).
- **Strict MCP confinement**: Both `audit_path` and `out_path` are confined to `tools/_drive/` (`OUTSIDE_ALLOWLIST` on any `..` traversal, wrong extension, or out-of-root path such as `.Renviron` or `approval.json`).
- **Determinism & Secret Redaction**:
  - YAML `date:` is derived deterministically from the latest valid `YYYY-MM-DD` timestamp in `agent_audit.jsonl` (falling back to `"1970-01-01"` when empty — never `Sys.Date()`).
  - Secret fields (`session_token`, `approval_token`, `token`, `secret`, `password`, `api_key`, `authorization`) are recursively redacted to `"[REDACTED]"` before writing the `## Reproducible Pipeline Replay` section.
  - Files are written in binary mode (`"wb"`) with pure LF (`\n`) line endings so identical audit logs produce byte-for-byte identical notebooks.

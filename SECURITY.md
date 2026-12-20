# Security Policy

## Supported Versions

| Version | Supported |
| --- | --- |
| `main` (current development) | Yes |
| Latest tagged release | Yes |
| Older releases | No (please upgrade) |

## Reporting a Vulnerability

**Please do not open a public GitHub issue for security vulnerabilities.**

Report vulnerabilities privately by emailing **mastermarcg@gmail.com** (or using GitHub Private Vulnerability Reporting if enabled on the repository). Include:

- Affected component, file path, or MCP/plugin entrypoint
- Reproduction steps or proof-of-concept
- Expected vs. actual security boundary behavior
- Affected version / commit SHA

We aim to acknowledge reports within **72 hours** and provide a remediation timeline within **7 business days**.

## Security Architecture & Scope

The following boundaries are explicitly in scope for security reports:

1. **Offline-Strict Guarantee (`BIOMENTAT_OFFLINE_STRICT=TRUE`)**
   - Biomentat is designed to run offline inside air-gapped or local laboratory environments (`--network=none` verified via `bh01-docker-offline.yml`).
   - Any unexpected outbound network call when offline-strict mode is active is a security bug.
2. **MCP Server & Drive Automation Hardening (`scripts/mcp_server.R`, `tools/pkg_skeleton/R/drive_watcher.R`)**
   - Path confinement under `TRANSCRIPTO_DRIVE_ROOT` (traversal via `..` or symlink escape must be rejected).
   - Write-approval gates and `dry_run` controls must not be bypassed.
   - Allowlist validation (`drive_allowlist.R`) must reject unauthorized actions and parameter values.
3. **Plugin Loader Isolation (`tools/pkg_skeleton/R/plugin_loader.R`)**
   - `plugin.json` manifests are validated before loading; malformed manifests or unexpected capability escalation should fail closed.
4. **Report Rendering & File Exports**
   - Arbitrary code injection through dataset names, sample metadata, or report parameters inside `reports/*.Rmd` templates.

## Out of Scope

- Local resource exhaustion caused by intentionally loading datasets larger than available RAM/disk.
- Vulnerabilities inside upstream R/Bioconductor/system libraries (please also report those upstream, and let us know if a `renv.lock` pin update is needed).

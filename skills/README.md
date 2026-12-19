# Biomentat Portable Agent Skills (`skills/`)

This directory contains the tracked, zero-dependency portable `SKILL.md` pack for **Biomentat** (formerly *TranscriptoShiny*, `GPL-3.0-or-later`). Each skill follows the standard `SKILL.md` YAML frontmatter + Markdown instruction format so coding and bioinformatics agents can discover Biomentat's verified workflows, statistical guardrails, and safe MCP tools offline.

> **Note**: `docs/agent/skills/` contains local developer/audit skills and is gitignored (`docs/`). `skills/` is the tracked, portable user/agent-facing skill pack distributed with the repository.

---

## Available Skills

| Skill | Directory | Scope |
|---|---|---|
| **Bulk RNA-seq** | `skills/biomentat-bulk-rnaseq/SKILL.md` | Bulk Steps 0–7, `shared_rv` contracts, DE/GSEA/GSVA/WGCNA/Survival/PCSF, reproducible script & `.Rmd` report |
| **Single-Cell RNA-seq** | `skills/biomentat-single-cell/SKILL.md` | `BPCells` disk-backed + CUDA GPU worker, `SingleR`/`MapQuery`, Pseudobulk anti-pseudoreplication, `Milo`/`scCODA`, `CellChat`/`LIANA`/`NicheNet`, Velocity/Trajectory, WebGL2 & Consolidated 4F report |
| **Spatial Transcriptomics** | `skills/biomentat-spatial/SKILL.md` | Visium / Visium HD / Xenium / CosMx / MERSCOPE / Slide-seq, `BANKSY`, `RCTD`/`STdeconvolve`, `Voyager`, `hoodscanR`, `VoltRon`/`ProTIGY`, `OpenSeadragon`, multi-sample `.Rmd` report |
| **Generic Omics (`T9`)** | `skills/biomentat-generic-omics/SKILL.md` | `T9 generic_omics`, `biomentat-exchange/v1` UPSTREAM bundles, Proteomics MNAR DE & Missingness/Imputation QC, Lipidomics `C x DB` heatmap, PTM-to-protein normalization, Metabolomics |
| **MCP & Live Drive IPC** | `skills/biomentat-mcp-drive/SKILL.md` | `scripts/mcp_server.R --no-init-file`, `BIOMENTAT_MCP_DRY_RUN` / `BIOMENTAT_MCP_REQUIRE_APPROVAL`, 18-tool lifecycle, `agent_audit.jsonl` & deterministic Quarto `.qmd` export |

---

## Installing / Linking into Agent Clients

All five skills are self-contained Markdown files with zero external downloads or runtime dependencies. Copy or symlink the directories into your agent's skill folder:

### Claude Code / Antigravity / Codex (project-local)

```bash
# Option 1: symlink into .agents/skills/ (POSIX / macOS / Linux)
mkdir -p .agents/skills
for d in skills/biomentat-*; do
  ln -sfn "$(pwd)/$d" ".agents/skills/$(basename "$d")"
done

# Option 2: copy into .claude/skills/
mkdir -p .claude/skills
cp -R skills/biomentat-* .claude/skills/
```

### Windows PowerShell (copy or directory junction)

```powershell
New-Item -ItemType Directory -Force -Path ".agents\skills" | Out-Null
Get-ChildItem -Directory "skills" -Filter "biomentat-*" | ForEach-Object {
  Copy-Item -Recurse -Force $_.FullName -Destination ".agents\skills\$($_.Name)"
}
```

---

## Offline & License Compliance

- **Offline-strict**: Every workflow documented in `skills/` respects `BIOMENTAT_OFFLINE_STRICT=TRUE` (`tools/pkg_skeleton/R/defaults.R`, `tools/pkg_skeleton/R/capability_registry.R`). Online databases (e.g., Enrichr GMT downloads, GEO fetch) are strictly opt-in.
- **License (`GPL-3.0-or-later`)**: Only `GPL-3.0`-compatible R/Bioconductor packages and local Bring-Your-Own-File (BYO GMT/TSV/Parquet/Zarr) formats are referenced. No proprietary, `CC BY-NC*`, or `AGPL-3.0` assets are bundled.

# Governance

## 1. Project Mission

Biomentat is an open-source (`GPL-3.0`), offline-capable multi-omics R/Shiny workbench spanning Bulk RNA-seq, Generic Omics (proteomics, PTM, lipidomics, metabolomics), Single-Cell (with BPCells disk-backed scaling), Spatial Transcriptomics, and reproducible report/provenance export.

## 2. Roles

| Role | Responsibilities |
| --- | --- |
| **Lead Maintainer** | Overall architecture, release tagging, Zenodo/publication coordination, security triage, final approval on breaking contract changes. Current: `@Bio-MG` (`mastermarcg@gmail.com`). |
| **Co-Maintainer** | Code review and merge rights on assigned domains (Bulk / SC / Spatial / Generic Omics / Infra), running targeted `MODE BOOST` checks and static guards, participating in release verification. |
| **Contributor** | Bug reports, documentation improvements, plugins (`plugin.json`), tests, and focused pull requests following `CONTRIBUTING.md`. |

## 3. Bus-Factor Reduction & Co-Maintainer Onboarding Checklist

A contributor can be invited as **Co-Maintainer** after demonstrating consistent, clean-room contributions aligned with repository quality standards:

1. **Environment setup**: Can restore `renv` on `R 4.6.2` / Bioconductor `3.24` and run the app locally.
2. **Quality bar**: At least 3 merged PRs passing `tools/check_conventions.R` (`0/0`), `tools/check_duplication.R` (`0/0`), targeted `testthat` suites, and FR/EN i18n parity.
3. **Domain review**: Has reviewed at least 2 PRs or triaged issues constructively under the Code of Conduct.
4. **Security & license awareness**: Understands `GPL-3.0` clean-room policy, `BIOMENTAT_OFFLINE_STRICT=TRUE`, and MCP/drive path confinement.
5. **Access & documentation**: Added to this file with explicit domain scope, granted GitHub triage/write permissions, and introduced to the release checklist below.

## 4. Decision-Making & Release Protocol

- **Day-to-day changes**: Merged via PRs or focused commits on `main` once static guards and targeted tests pass.
- **Frozen contracts & breaking changes**: Require explicit maintainer sign-off and a documented migration/fallback path.
- **Releases & tags**:
  1. Complete targeted live verification on real datasets (Bulk, Generic Omics, Single-Cell, Spatial).
  2. Run full sharded verification (`N=6`, `tools/launch_shards.R` + `tools/compare_shard_equiv.R` verdict `EQUIVALENT`).
  3. Confirm CI workflows (`ci-smoke.yml` and `bh01-docker-offline.yml`) are GREEN.
  4. Update `CITATION.cff`, tag the release (`vX.Y.Z`), and allow Zenodo integration to mint a persistent DOI.

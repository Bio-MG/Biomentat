# Biomentat v2.0 Desktop (Tauri v2 + Portable R 4.6.2)

Lightweight native launcher wrapping Biomentat in offline-strict loopback mode (`127.0.0.1` only, `BIOMENTAT_OFFLINE_STRICT=TRUE`).

## Prerequisites
- **Node.js >= 20** & **Rust stable** (`cargo`, `rustc`)
- **R 4.6.2** portable (placed in `src-tauri/resources/r-portable/` or referenced via `BIOMENTAT_R_HOME`)
- Optional `zstd` for building `biomentat-offline-seed.tar.zst`

## Development & Build
```bash
cd desktop
npm install
npm run dev      # launches Tauri window connected to local R 4.6.2
npm run build    # builds platform installer (NSIS / DMG / AppImage)
```

## Offline Seed Archive
To build the air-gapped seed package with SHA-256 checksum:
```bash
bash scripts/build_offline_seed.sh            # Linux / macOS
bash scripts/build_offline_seed.sh --dry-run  # dry-run verification
```
```powershell
.\scripts\build_offline_seed.ps1          # Windows
.\scripts\build_offline_seed.ps1 -DryRun  # dry-run verification
```

## Release Notes & Guardrails
- **Zero network exposure**: binds exclusively to `127.0.0.1` on an ephemeral free port.
- **Process cleanup**: child `Rscript` process is terminated cleanly on window exit (`RunEvent::ExitRequested` / `Drop`).
- **CI matrix**: `.github/workflows/desktop-tauri.yml` is `workflow_dispatch`-gated for `windows-latest` (x64) and `macos-14` (arm64).
- **Non-AVX2 CPU note**: `BPCells` binary builds for older x86_64 CPUs require checking AVX2 flags in CI before shipping public installers.
- **Signing / Notarization**: OS code-signing secrets (`TAURI_SIGNING_PRIVATE_KEY`, Apple notarization) are strictly optional during review builds.

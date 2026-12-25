#!/usr/bin/env bash
# scripts/build_offline_seed.sh — Reproducible offline seed builder for Biomentat v2.0
# Targets portable R 4.6.2 + pre-compiled renv binary cache -> .tar.zst + .sha256
set -euo pipefail

R_VERSION="4.6.2"
DRY_RUN=0
OUT_DIR="dist/offline-seed"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run) DRY_RUN=1; shift ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
done

OS_NAME="$(uname -s | tr '[:upper:]' '[:lower:]')"
ARCH_NAME="$(uname -m)"
ARCHIVE_NAME="biomentat-offline-seed-r${R_VERSION}-${OS_NAME}-${ARCH_NAME}.tar.zst"
STAGE_DIR="$(mktemp -d)"
trap 'rm -rf "${STAGE_DIR}"' EXIT

mkdir -p "${OUT_DIR}"

cat > "${STAGE_DIR}/manifest.json" <<EOF
{
  "product": "biomentat-offline-seed",
  "r_version": "${R_VERSION}",
  "os": "${OS_NAME}",
  "arch": "${ARCH_NAME}",
  "offline_strict": true,
  "renv_lock_included": true,
  "created_at": "$(date -u +"%Y-%m-%dT%H:%M:%SZ")"
}
EOF

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "[DRY-RUN] Would create ${OUT_DIR}/${ARCHIVE_NAME} (R ${R_VERSION})"
  cat "${STAGE_DIR}/manifest.json"
  exit 0
fi

cp renv.lock "${STAGE_DIR}/renv.lock"
if [[ -d "renv/cache" ]]; then
  cp -R renv/cache "${STAGE_DIR}/renv_cache"
fi

if ! command -v zstd >/dev/null 2>&1; then
  echo "ERROR: zstd is required to compress ${ARCHIVE_NAME}." >&2
  exit 1
fi

tar -C "${STAGE_DIR}" -cf - . | zstd -T0 -9 -o "${OUT_DIR}/${ARCHIVE_NAME}"
sha256sum "${OUT_DIR}/${ARCHIVE_NAME}" > "${OUT_DIR}/${ARCHIVE_NAME}.sha256"
echo "Built ${OUT_DIR}/${ARCHIVE_NAME}"

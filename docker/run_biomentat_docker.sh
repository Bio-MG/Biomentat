#!/usr/bin/env bash
# =============================================================================
# docker/run_biomentat_docker.sh — 1-click Biomentat launcher (Linux / macOS)
# =============================================================================
# Runs Biomentat locally on 127.0.0.1:${PORT} with BIOMENTAT_OFFLINE_STRICT=1.
# Note: Do NOT pass --network=none here because Docker disables localhost port
# publishing when --network=none is set.
# =============================================================================
set -euo pipefail

IMAGE="${IMAGE:-ghcr.io/bio-mg/biomentat:latest}"
PORT="${PORT:-3838}"
CONTAINER_NAME="${CONTAINER_NAME:-biomentat-local}"
DATA_DIR="${DATA_DIR:-}"

MOUNT_ARGS=()
if [ -n "${DATA_DIR}" ]; then
  if [ ! -d "${DATA_DIR}" ]; then
    echo "ERROR: DATA_DIR does not exist: ${DATA_DIR}" >&2
    exit 1
  fi
  MOUNT_ARGS=(-v "${DATA_DIR}:/data:ro")
fi

echo "Starting Biomentat (${IMAGE}) at http://127.0.0.1:${PORT}/ (offline strict mode)..."
docker rm -f "${CONTAINER_NAME}" >/dev/null 2>&1 || true
exec docker run --rm --name "${CONTAINER_NAME}" \
  -p "127.0.0.1:${PORT}:3838" \
  -e BIOMENTAT_OFFLINE_STRICT=1 \
  "${MOUNT_ARGS[@]}" \
  "${IMAGE}"

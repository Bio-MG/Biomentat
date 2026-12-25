#!/usr/bin/env bash
# =============================================================================
# scripts/verify_bh01_docker.sh — Zero-cache Linux + Offline Strict Verification
# =============================================================================
# Proves:
#   - Gate #5: Zero-cache Linux renv::restore() from renv.lock
#   - Gate #2: Strict offline boot (--network=none, BIOMENTAT_OFFLINE_STRICT=1)
#              with outbound network verified blocked and headless Shiny HTTP 200
# =============================================================================
set -euo pipefail

R_IMAGE="${R_IMAGE:-rocker/r-ver:4.6.2}"
IMAGE_TAG="${IMAGE_TAG:-biomentat-bh01:verify}"
CONTAINER_NAME="${CONTAINER_NAME:-biomentat_bh01_smoke}"

echo "[BH-01 / Gate #5] Building zero-cache Docker image (${IMAGE_TAG}, base ${R_IMAGE})..."
docker build --no-cache --build-arg R_IMAGE="${R_IMAGE}" -f docker/Dockerfile.bh01 -t "${IMAGE_TAG}" .

echo "[BH-01 / Gate #2] Launching offline-strict container (--network=none)..."
docker rm -f "${CONTAINER_NAME}" >/dev/null 2>&1 || true
docker run -d --name "${CONTAINER_NAME}" --network=none \
  -e BIOMENTAT_OFFLINE_STRICT=1 "${IMAGE_TAG}"

cleanup() {
  docker rm -f "${CONTAINER_NAME}" >/dev/null 2>&1 || true
}
trap cleanup EXIT

echo "[BH-01 / Gate #2] Verifying outbound network is blocked inside container..."
if docker exec "${CONTAINER_NAME}" curl -sf --max-time 3 https://cloud.r-project.org >/dev/null 2>&1; then
  echo "[BH-01 / Gate #2] FAIL: Outbound network unexpectedly reachable under --network=none"
  exit 1
fi
echo "[BH-01 / Gate #2] PASS: Outbound network blocked as expected"

for i in $(seq 1 30); do
  CODE=$(docker exec "${CONTAINER_NAME}" curl -s -o /dev/null -w "%{http_code}" http://127.0.0.1:3838/ || true)
  if [ "${CODE}" = "200" ]; then
    echo "[BH-01] PASS: Headless offline Shiny returned HTTP 200 after ${i}s"
    exit 0
  fi
  sleep 1
done

echo "[BH-01] FAIL: Headless offline Shiny did not return HTTP 200 within 30s"
docker logs "${CONTAINER_NAME}" | tail -n 40
exit 1

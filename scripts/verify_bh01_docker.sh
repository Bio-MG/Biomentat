#!/usr/bin/env bash
# =============================================================================
# scripts/verify_bh01_docker.sh — Zero-cache Docker BH-01 verification
# =============================================================================
set -euo pipefail

IMAGE_TAG="biomentat-bh01:verify"
CONTAINER_NAME="biomentat_bh01_smoke"

echo "[BH-01] Building zero-cache Docker image (${IMAGE_TAG})..."
docker build --no-cache -f docker/Dockerfile.bh01 -t "${IMAGE_TAG}" .

echo "[BH-01] Launching headless Shiny smoke container..."
docker rm -f "${CONTAINER_NAME}" >/dev/null 2>&1 || true
docker run -d --name "${CONTAINER_NAME}" -p 3838:3838 "${IMAGE_TAG}"

cleanup() {
  docker rm -f "${CONTAINER_NAME}" >/dev/null 2>&1 || true
}
trap cleanup EXIT

for i in $(seq 1 30); do
  CODE=$(curl -s -o /dev/null -w "%{http_code}" http://127.0.0.1:3838/ || true)
  if [ "${CODE}" = "200" ]; then
    echo "[BH-01] PASS: Headless Shiny returned HTTP 200 after ${i}s"
    exit 0
  fi
  sleep 1
done

echo "[BH-01] FAIL: Headless Shiny did not return HTTP 200 within 30s"
docker logs "${CONTAINER_NAME}" | tail -n 40
exit 1

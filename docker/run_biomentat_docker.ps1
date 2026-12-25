# =============================================================================
# docker/run_biomentat_docker.ps1 — 1-click Biomentat launcher (Windows)
# =============================================================================
# Runs Biomentat locally on 127.0.0.1:$Port with BIOMENTAT_OFFLINE_STRICT=1.
# Note: Do NOT pass --network=none here because Docker disables localhost port
# publishing when --network=none is set.
# =============================================================================
param(
  [string]$Image = "ghcr.io/bio-mg/biomentat:latest",
  [int]$Port = 3838,
  [string]$ContainerName = "biomentat-local",
  [string]$DataDir = ""
)

$ErrorActionPreference = "Stop"

$DockerArgs = @(
  "run", "--rm", "--name", $ContainerName,
  "-p", "127.0.0.1:${Port}:3838",
  "-e", "BIOMENTAT_OFFLINE_STRICT=1"
)

if (-not [string]::IsNullOrWhiteSpace($DataDir)) {
  if (-not (Test-Path -LiteralPath $DataDir -PathType Container)) {
    throw "DataDir does not exist: $DataDir"
  }
  $Resolved = (Resolve-Path -LiteralPath $DataDir).Path
  $DockerArgs += @("-v", "${Resolved}:/data:ro")
}

$DockerArgs += $Image

Write-Host "Starting Biomentat ($Image) at http://127.0.0.1:$Port/ (offline strict mode)..."
docker rm -f $ContainerName 2>$null | Out-Null
& docker @DockerArgs

# scripts/build_offline_seed.ps1 — Reproducible offline seed builder for Biomentat v2.0 (Windows)
# Targets portable R 4.6.2 + pre-compiled renv binary cache -> .tar.zst + .sha256
param(
  [switch]$DryRun,
  [string]$OutDir = "dist\offline-seed"
)

$ErrorActionPreference = "Stop"
$RVersion = "4.6.2"
$ArchName = if ([Environment]::Is64BitOperatingSystem) { "x86_64" } else { "x86" }
$ArchiveName = "biomentat-offline-seed-r$RVersion-windows-$ArchName.tar.zst"
$ArchivePath = Join-Path $OutDir $ArchiveName

if (-not (Test-Path $OutDir)) {
  New-Item -ItemType Directory -Path $OutDir -Force | Out-Null
}

$Manifest = [ordered]@{
  product            = "biomentat-offline-seed"
  r_version          = $RVersion
  os                 = "windows"
  arch               = $ArchName
  offline_strict     = $true
  renv_lock_included = (Test-Path "renv.lock")
  created_at         = (Get-Date).ToUniversalTime().ToString("yyyy-MM-ddTHH:mm:ssZ")
}

if ($DryRun) {
  Write-Host "[DRY-RUN] Would create $ArchivePath (R $RVersion)"
  $Manifest | ConvertTo-Json -Depth 4
  exit 0
}

$StageDir = Join-Path ([System.IO.Path]::GetTempPath()) ("biomentat_seed_" + [Guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Path $StageDir -Force | Out-Null
try {
  $Manifest | ConvertTo-Json -Depth 4 | Set-Content -Path (Join-Path $StageDir "manifest.json") -Encoding UTF8
  if (Test-Path "renv.lock") {
    Copy-Item "renv.lock" (Join-Path $StageDir "renv.lock") -Force
  }
  if (Test-Path "renv\cache") {
    Copy-Item "renv\cache" (Join-Path $StageDir "renv_cache") -Recurse -Force
  }
  $TarPath = Join-Path $StageDir "seed.tar"
  tar -C $StageDir -cf $TarPath manifest.json renv.lock
  if (-not (Get-Command zstd -ErrorAction SilentlyContinue)) {
    throw "zstd is required on PATH to compress $ArchiveName."
  }
  zstd -T0 -9 $TarPath -o $ArchivePath
  $Hash = (Get-FileHash -Path $ArchivePath -Algorithm SHA256).Hash.ToLowerInvariant()
  "$Hash  $ArchiveName" | Set-Content -Path "$ArchivePath.sha256" -Encoding ASCII
  Write-Host "Built $ArchivePath"
} finally {
  if (Test-Path $StageDir) {
    Remove-Item -Path $StageDir -Recurse -Force -ErrorAction SilentlyContinue
  }
}

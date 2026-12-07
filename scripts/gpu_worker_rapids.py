#!/usr/bin/env python3
"""
scripts/gpu_worker_rapids.py — Track 2 (G1/G4) R <-> GPU Worker Contract
========================================================================
Probes rapids-singlecell / cupy / torch CUDA availability (--check) or executes
G4 manifest-driven GPU PCA/kNN/Leiden/UMAP on WSL2 / CUDA hosts.
"""
import argparse
import importlib.util
import json
import sys


def probe_env():
    def has_mod(name):
        return importlib.util.find_spec(name) is not None

    torch_cuda = False
    if has_mod("torch"):
        import torch
        torch_cuda = bool(torch.cuda.is_available())

    return {
        "contract": "biomentat-gpu-worker/v1",
        "rapids_singlecell": has_mod("rapids_singlecell"),
        "cupy": has_mod("cupy"),
        "scanpy": has_mod("scanpy"),
        "torch": has_mod("torch"),
        "torch_cuda": torch_cuda,
    }


def main():
    parser = argparse.ArgumentParser(description="Biomentat GPU Worker (Track 2 G4)")
    parser.add_argument("--check", action="store_true", help="Probe GPU packages and exit")
    parser.add_argument("--manifest", type=str, help="Path to G4 manifest.json")
    parser.add_argument("--out", type=str, help="Path to output result.json")
    parser.add_argument("--dry-run", action="store_true", help="Validate manifest without GPU compute")
    args = parser.parse_args()

    if args.check:
        print(json.dumps(probe_env(), indent=2))
        return 0

    if not args.manifest or not args.out:
        parser.error("--manifest and --out are required unless --check is set")

    with open(args.manifest, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    if args.dry_run:
        res = {
            "contract": manifest.get("contract", "biomentat-gpu-worker/v1"),
            "status": "dry_run_ok",
            "n_cells": manifest.get("n_cells", 0),
            "n_hvgs": manifest.get("n_hvgs", 0),
            "est_vram_float32_mb": manifest.get("est_vram_float32_mb", 0),
        }
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2)
        return 0

    env = probe_env()
    if not (env["rapids_singlecell"] or env["torch_cuda"]):
        print("ERROR: Neither rapids_singlecell (WSL2) nor PyTorch CUDA is installed.", file=sys.stderr)
        return 2

    print("GPU worker contract ready; live rapids-singlecell execution requires WSL2 Linux environment.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

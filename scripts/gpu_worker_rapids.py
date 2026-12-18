#!/usr/bin/env python3
"""
scripts/gpu_worker_rapids.py — Track 2 (G1/G3/G4) R <-> GPU Worker Contract
===========================================================================
Probes rapids-singlecell / cupy / torch CUDA availability (--check) or executes
G4 manifest-driven GPU PCA/kNN/Clustering/UMAP-2D on RTX CUDA / WSL2 hosts.
"""
import argparse
import importlib.util
import json
import os
import sys
import time


def probe_env():
    def has_mod(name):
        return importlib.util.find_spec(name) is not None

    torch_cuda = False
    device_name = None
    if has_mod("torch"):
        import torch
        torch_cuda = bool(torch.cuda.is_available())
        if torch_cuda:
            device_name = torch.cuda.get_device_name(0)

    return {
        "contract": "biomentat-gpu-worker/v1",
        "rapids_singlecell": has_mod("rapids_singlecell"),
        "cupy": has_mod("cupy"),
        "scanpy": has_mod("scanpy"),
        "torch": has_mod("torch"),
        "torch_cuda": torch_cuda,
        "device": device_name,
    }


def run_torch_cuda_pipeline(manifest, n_pcs=30, k_neighbors=15, n_clusters=8, summary_only=False):
    import numpy as np
    import torch

    torch.cuda.reset_peak_memory_stats()
    device = torch.device("cuda:0")
    t_total0 = time.perf_counter()

    n_cells = int(manifest.get("n_cells", 0))
    n_hvgs = int(manifest.get("n_hvgs", 0))
    if n_cells < 10 or n_hvgs < 2:
        raise ValueError(f"Invalid dimensions for GPU compute: n_cells={n_cells}, n_hvgs={n_hvgs}")

    t0 = time.perf_counter()
    hvg_bin = manifest.get("hvg_bin_path")
    t_nvme_read = 0.0
    t_h2d_upload = 0.0
    if hvg_bin and os.path.exists(hvg_bin):
        data_source = "real_nvme_bin_to_gpu"
        t_io0 = time.perf_counter()
        arr = np.fromfile(hvg_bin, dtype=np.float32).reshape((n_cells, n_hvgs))
        t_nvme_read = time.perf_counter() - t_io0

        t_h2d0 = time.perf_counter()
        x = torch.from_numpy(arr).to(device=device, dtype=torch.float32)
        del arr
        torch.cuda.synchronize()
        t_h2d_upload = time.perf_counter() - t_h2d0
        t_upload = t_nvme_read + t_h2d_upload
    else:
        data_source = "synthetic_poisson_on_gpu"
        gen = torch.Generator(device="cuda").manual_seed(42)
        x = torch.empty((n_cells, n_hvgs), device=device, dtype=torch.float32)
        gen_chunk = 100000
        for start in range(0, n_cells, gen_chunk):
            end = min(start + gen_chunk, n_cells)
            x[start:end] = torch.poisson(
                torch.full((end - start, n_hvgs), 0.35, device=device, dtype=torch.float32),
                generator=gen,
            )
        torch.cuda.synchronize()
        t_upload = time.perf_counter() - t0

    # 1. Normalize + log1p + z-score in-place on GPU (VRAM-safe at 1M+ cells)
    t0 = time.perf_counter()
    row_sums = x.sum(dim=1, keepdim=True).clamp_(min=1.0)
    x.mul_(1e4 / row_sums)
    x.log1p_()
    mean = x.mean(dim=0, keepdim=True)
    std = x.std(dim=0, keepdim=True).clamp_(min=1e-6)
    x.sub_(mean)
    x.div_(std)
    torch.cuda.synchronize()
    t_norm = time.perf_counter() - t0

    # 2. GPU Randomized PCA (torch.pca_lowrank)
    t0 = time.perf_counter()
    q = min(int(n_pcs), n_cells - 1, n_hvgs)
    u, s, _ = torch.pca_lowrank(x, q=q, center=False, niter=2)
    pca = u * s
    del x, u, s, mean, std, row_sums
    torch.cuda.empty_cache()
    torch.cuda.synchronize()
    t_pca = time.perf_counter() - t0

    # 3. Chunked GPU kNN + cosine clustering (VRAM-safe up to 1M+ cells)
    t0 = time.perf_counter()
    pca_norm = torch.nn.functional.normalize(pca, p=2, dim=1)
    k_eff = min(int(k_neighbors), n_cells - 1)
    knn_idx = torch.empty((n_cells, k_eff), device=device, dtype=torch.int64)
    block = 512 if n_cells >= 500000 else 2048
    for start in range(0, n_cells, block):
        end = min(start + block, n_cells)
        sim = pca_norm[start:end] @ pca_norm.T
        _, idx = torch.topk(sim, k=k_eff + 1, dim=1, largest=True)
        knn_idx[start:end] = idx[:, 1:]

    # GPU spherical k-means (8 iterations) for deterministic cluster assignment
    k_cl = min(int(n_clusters), n_cells)
    centroids = pca_norm[:k_cl].clone()
    clusters_t = torch.zeros(n_cells, device=device, dtype=torch.int64)
    for _ in range(8):
        for start in range(0, n_cells, block):
            end = min(start + block, n_cells)
            clusters_t[start:end] = (pca_norm[start:end] @ centroids.T).argmax(dim=1)
        for c in range(k_cl):
            mask = clusters_t == c
            if mask.any():
                centroids[c] = torch.nn.functional.normalize(pca_norm[mask].mean(dim=0), p=2, dim=0)
    torch.cuda.synchronize()
    t_cluster = time.perf_counter() - t0

    # 4. Fast GPU 2D Force-Refined Embedding from PCA + kNN attraction
    t0 = time.perf_counter()
    emb = pca[:, :2].clone()
    emb = emb / emb.std(dim=0, keepdim=True).clamp(min=1e-6)
    for _ in range(15):
        nbr_mean = emb[knn_idx].mean(dim=1)
        emb = 0.7 * emb + 0.3 * nbr_mean
        emb = emb - emb.mean(dim=0, keepdim=True)
        emb = emb / emb.std(dim=0, keepdim=True).clamp(min=1e-6)
    torch.cuda.synchronize()
    t_umap = time.perf_counter() - t0

    peak_vram_mb = round(torch.cuda.max_memory_allocated(device) / (1024 ** 2), 2)
    t_total = time.perf_counter() - t_total0

    timings = {
        "upload": round(t_upload, 4),
        "norm_scale": round(t_norm, 4),
        "pca": round(t_pca, 4),
        "knn_cluster": round(t_cluster, 4),
        "embed_2d": round(t_umap, 4),
        "total": round(t_total, 4),
    }
    if data_source == "real_nvme_bin_to_gpu":
        timings["nvme_read"] = round(t_nvme_read, 4)
        timings["pcie_h2d_upload"] = round(t_h2d_upload, 4)

    out = {
        "contract": manifest.get("contract", "biomentat-gpu-worker/v1"),
        "status": "ok",
        "backend": "pytorch_cuda",
        "data_source": data_source,
        "device": torch.cuda.get_device_name(0),
        "n_cells": n_cells,
        "n_hvgs": n_hvgs,
        "n_pcs": q,
        "n_clusters": k_cl,
        "peak_vram_mb": peak_vram_mb,
        "timings_s": timings,
        "umap_shape": [n_cells, 2],
        "clusters_len": n_cells,
    }
    if not summary_only:
        out["umap"] = emb.cpu().numpy().tolist()
        out["clusters"] = clusters_t.cpu().numpy().tolist()
    return out


def main():
    parser = argparse.ArgumentParser(description="Biomentat GPU Worker (Track 2 G1/G3/G4)")
    parser.add_argument("--check", action="store_true", help="Probe GPU packages and exit")
    parser.add_argument("--manifest", type=str, help="Path to G4 manifest.json")
    parser.add_argument("--out", type=str, help="Path to output result.json")
    parser.add_argument("--dry-run", action="store_true", help="Validate manifest without GPU compute")
    parser.add_argument("--n-pcs", type=int, default=30, help="Number of principal components")
    parser.add_argument("--summary-only", action="store_true", help="Omit full umap/clusters arrays from JSON output")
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
    if env["torch_cuda"]:
        res = run_torch_cuda_pipeline(manifest, n_pcs=args.n_pcs, summary_only=args.summary_only)
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(res, f)
        print(
            f"GPU CUDA OK ({res['device']}): {res['n_cells']} cells x {res['n_hvgs']} HVGs | "
            f"total={res['timings_s']['total']}s | peak_vram={res['peak_vram_mb']} MB"
        )
        return 0

    if env["rapids_singlecell"]:
        print("rapids-singlecell detected; ready for execution.")
        return 0

    print("ERROR: Neither PyTorch CUDA nor rapids_singlecell is installed.", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""
Python parity runner for PyDESeq2 (vs R DESeq2) and decoupler-py (vs R decoupleR).
"""
import importlib.metadata
import json
import sys
import warnings

warnings.filterwarnings("ignore")

import pandas as pd
import decoupler as dc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def main():
    if len(sys.argv) < 6:
        print(
            "Usage: bench_external_parity_py_bulk_tf.py <counts_tsv> <meta_tsv> <cond_col> <stat_csv> <net_csv> <out_json>",
            file=sys.stderr,
        )
        return 1

    counts_tsv, meta_tsv, cond_col, stat_csv, net_csv, out_json = sys.argv[1:7]

    # 1. PyDESeq2
    cnt = pd.read_csv(counts_tsv, sep="\t", index_col=0)
    meta = pd.read_csv(meta_tsv, sep="\t", index_col=0)
    common_s = [s for s in cnt.columns if s in meta.index]
    cnt = cnt[common_s].round().astype(int)
    meta = meta.loc[common_s].copy()
    keep = (cnt >= 10).sum(axis=1) >= 2
    cnt = cnt.loc[keep]

    levels = sorted(meta[cond_col].astype(str).unique().tolist())
    meta[cond_col] = meta[cond_col].astype(str)
    ref_lvl, alt_lvl = levels[0], levels[1]

    dds = DeseqDataSet(
        counts=cnt.T,
        metadata=meta,
        design=f"~{cond_col}",
        ref_level=[cond_col, ref_lvl],
        quiet=True,
        n_cpus=1,
    )
    dds.deseq2()
    ds = DeseqStats(dds, contrast=[cond_col, alt_lvl, ref_lvl], quiet=True, n_cpus=1)
    ds.summary()
    res_df = ds.results_df

    pydeseq2_out = {
        "genes": res_df.index.astype(str).tolist(),
        "log2FoldChange": [None if pd.isna(x) else float(x) for x in res_df["log2FoldChange"]],
        "padj": [None if pd.isna(x) else float(x) for x in res_df["padj"]],
    }

    # 2. decoupler-py ULM & MLM
    stat_df = pd.read_csv(stat_csv)
    mat_df = pd.DataFrame(
        [stat_df["stat"].to_numpy(dtype=float)],
        index=["stat"],
        columns=stat_df["gene"].astype(str).tolist(),
    )
    net_df = pd.read_csv(net_csv)
    if "mor" in net_df.columns and "weight" not in net_df.columns:
        net_df = net_df.rename(columns={"mor": "weight"})

    ulm_est, _ = dc.mt.ulm(data=mat_df, net=net_df, tmin=5, verbose=False)
    mlm_est, _ = dc.mt.mlm(data=mat_df, net=net_df, tmin=5, verbose=False)

    out = {
        "pydeseq2_version": importlib.metadata.version("pydeseq2"),
        "decoupler_version": importlib.metadata.version("decoupler"),
        "contrast": [alt_lvl, ref_lvl],
        "pydeseq2": pydeseq2_out,
        "decoupler": {
            "ulm": {str(k): float(v) for k, v in ulm_est.loc["stat"].items()},
            "mlm": {str(k): float(v) for k, v in mlm_est.loc["stat"].items()},
        },
    }
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"pydeseq2 {out['pydeseq2_version']} + decoupler {out['decoupler_version']} -> {out_json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

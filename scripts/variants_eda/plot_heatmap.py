#!/usr/bin/env python3
"""Plot genetic correlation heatmap from plink2 GRM (.rel / .rel.id) files."""

import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--rel", required=True, help="plink2 .rel file (lower-triangle GRM)")
    p.add_argument("--ids", required=True, help="plink2 .rel.id file (FID IID per line)")
    p.add_argument("--out", required=True, help="Output PNG path")
    return p.parse_args()

def load_grm(rel_path, ids_path):
    ids = pd.read_csv(ids_path, sep="\t", header=None, names=["FID", "IID"])
    n = len(ids)
    mat = np.zeros((n, n))
    with open(rel_path) as fh:
        for i, line in enumerate(fh):
            vals = list(map(float, line.strip().split()))
            mat[i, :len(vals)] = vals
            mat[:len(vals), i] = vals  # mirror
    return mat, ids["IID"].tolist()

def main():
    args = parse_args()
    mat, labels = load_grm(args.rel, args.ids)

    n = len(labels)
    fig_size = max(14, n * 0.18)
    fig, ax = plt.subplots(figsize=(fig_size, fig_size * 0.85))

    sns.heatmap(
        mat,
        xticklabels=labels,
        yticklabels=labels,
        cmap="RdYlBu_r",
        center=0,
        vmin=mat.min(),
        vmax=mat.max(),
        ax=ax,
        square=True,
        linewidths=0,
        cbar_kws={"label": "Genetic Relatedness", "shrink": 0.6},
    )

    ax.set_title(f"Genetic Correlation Heatmap ({n} samples, LD-pruned SNPs)", fontsize=14, pad=12)
    tick_fs = max(4, min(8, 120 // n))
    ax.set_xticklabels(ax.get_xticklabels(), rotation=90, fontsize=tick_fs)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=tick_fs)

    plt.tight_layout()
    plt.savefig(args.out, dpi=150, bbox_inches="tight")
    print(f"Heatmap saved to {args.out}")

if __name__ == "__main__":
    main()

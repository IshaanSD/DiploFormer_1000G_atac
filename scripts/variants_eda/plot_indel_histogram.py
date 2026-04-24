#!/usr/bin/env python3
"""Plot histogram of indel lengths from a file with one length-delta per line."""

import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--lengths", required=True, help="File with one indel net-length (ALT-REF bp) per line")
    p.add_argument("--out", required=True, help="Output PNG path")
    return p.parse_args()

def main():
    args = parse_args()

    lengths = []
    with open(args.lengths) as fh:
        for line in fh:
            v = line.strip()
            if v:
                lengths.append(int(v))

    lengths = np.array(lengths)
    insertions = lengths[lengths > 0]
    deletions  = lengths[lengths < 0]

    total      = len(lengths)
    n_ins      = len(insertions)
    n_del      = len(deletions)

    # Clip to ±50 bp for the main histogram; log-scale y-axis
    clip = 50
    clipped = np.clip(lengths, -clip, clip)

    bins = range(-clip - 1, clip + 2)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # Left: all indels together
    ax = axes[0]
    ax.hist(clipped, bins=bins, color="steelblue", edgecolor="none", alpha=0.85)
    ax.axvline(0, color="red", lw=1.2, linestyle="--")
    ax.set_yscale("log")
    ax.set_xlabel("Indel length (bp, clipped to ±50)", fontsize=12)
    ax.set_ylabel("Count (log scale)", fontsize=12)
    ax.set_title(
        f"Indel length distribution\n"
        f"Total={total:,}  Insertions={n_ins:,}  Deletions={n_del:,}",
        fontsize=11,
    )
    ax.set_xlim(-clip - 1, clip + 1)

    # Right: insertions vs deletions side-by-side
    ax2 = axes[1]
    ax2.hist(np.clip(insertions, 0, clip), bins=range(0, clip + 2),
             color="#2196F3", alpha=0.8, label=f"Insertions ({n_ins:,})", edgecolor="none")
    ax2.hist(np.clip(-deletions, 0, clip), bins=range(0, clip + 2),
             color="#F44336", alpha=0.7, label=f"Deletions ({n_del:,})", edgecolor="none")
    ax2.set_yscale("log")
    ax2.set_xlabel("Absolute indel length (bp, clipped to 50)", fontsize=12)
    ax2.set_ylabel("Count (log scale)", fontsize=12)
    ax2.set_title("Insertions vs Deletions by length", fontsize=11)
    ax2.legend(fontsize=10)
    ax2.set_xlim(0, clip + 1)

    plt.tight_layout()
    plt.savefig(args.out, dpi=150, bbox_inches="tight")
    print(f"Histogram saved to {args.out}")

    # Print summary statistics
    print(f"\nSummary:")
    print(f"  Total indels : {total:,}")
    print(f"  Insertions   : {n_ins:,}  ({100*n_ins/total:.1f}%)")
    print(f"  Deletions    : {n_del:,}  ({100*n_del/total:.1f}%)")
    print(f"  Median length: {int(np.median(np.abs(lengths)))} bp")
    print(f"  Mean length  : {np.mean(np.abs(lengths)):.2f} bp")
    print(f"  Max length   : {int(np.abs(lengths).max())} bp")

if __name__ == "__main__":
    main()

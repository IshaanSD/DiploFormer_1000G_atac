#!/usr/bin/env python3
"""
Process 5.5: Prepare DiploFormer training inputs.

1. Convert splits.csv train samples → samples_folds.csv via 5-fold CV.
   Test samples are NOT included — they are the final held-out evaluation set.
   Fold labels 0–4; use -f <fold> in finetune_multi_gene.py to pick val fold.

2. Extract heritability-stratified peak BED files from heritability_buckets.tsv.
   N peaks are sampled independently from each of three buckets:
   - high_hsq_peaks.bed : hsq >= hsq_high_threshold
   - mid_hsq_peaks.bed  : hsq_low_threshold < hsq < hsq_high_threshold
   - low_hsq_peaks.bed  : hsq <= hsq_low_threshold
   - all_peaks.bed      : concatenation of the three bucket files
"""

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import KFold


def setup_logging():
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
        handlers=[logging.StreamHandler(sys.stdout)],
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description="Prepare DiploFormer training inputs")
    parser.add_argument("--splits-csv",            required=True)
    parser.add_argument("--heritability-buckets",  required=True)
    parser.add_argument("--filtered-peaks",        required=True)
    parser.add_argument("--output-dir",            required=True)
    parser.add_argument("--n-folds",            type=int,   default=5)
    parser.add_argument("--random-seed",        type=int,   default=42)
    parser.add_argument("--hsq-high-threshold", type=float, default=0.1)
    parser.add_argument("--hsq-low-threshold",  type=float, default=0.05)
    parser.add_argument("-N", "--n-peaks-per-bucket", type=int, default=1000,
                        help="Sample up to this many peaks per bucket (high/mid/low). "
                             "all_peaks.bed is the concatenation of all three.")
    parser.add_argument("--chroms", default=None,
                        help="Comma-separated chromosomes to include, e.g. chr19,chr20,chr22. "
                             "Default: all chromosomes.")
    args = parser.parse_args(argv)

    setup_logging()
    logger = logging.getLogger("prepare_training_inputs")
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── 1. samples_folds.csv (train samples only, 5-fold CV) ────────────────
    splits = pd.read_csv(args.splits_csv, header=None, names=["sample_id", "split"])
    train_samples = splits.loc[splits["split"] == "train", "sample_id"].values
    n_train = len(train_samples)

    kf = KFold(n_splits=args.n_folds, shuffle=True, random_state=args.random_seed)
    fold_labels = np.empty(n_train, dtype=int)
    for fold_idx, (_, val_idx) in enumerate(kf.split(train_samples)):
        fold_labels[val_idx] = fold_idx

    samples_folds = pd.DataFrame({"sample_id": train_samples, "fold": fold_labels})
    samples_folds.to_csv(out_dir / "samples_folds.csv", index=False, header=False)

    logger.info(
        "samples_folds.csv: %d train samples across %d folds (seed=%d)",
        n_train, args.n_folds, args.random_seed,
    )
    for fold_idx in range(args.n_folds):
        n = (fold_labels == fold_idx).sum()
        logger.info("  fold %d: %d samples", fold_idx, n)

    # ── 2. Load filtered peaks for coordinate lookup ─────────────────────────
    peaks = pd.read_csv(
        args.filtered_peaks, sep="\t", header=None,
        names=["chr", "pos_left", "pos_right", "peak_id", "gc",
               "peak_height", "p_caqtl", "pmr", "p_eqtl_coloc"],
    )
    peaks["peak_id"] = peaks["peak_id"].astype(int)
    peaks["chr_str"] = peaks["chr"].astype(str).apply(
        lambda c: c if c.startswith("chr") else f"chr{c}"
    )
    peaks = peaks.set_index("peak_id")

    # ── Optional chromosome filter ───────────────────────────────────────────
    if args.chroms:
        keep_chroms = {c if c.startswith("chr") else f"chr{c}"
                       for c in args.chroms.split(",")}
        before = len(peaks)
        peaks = peaks[peaks["chr_str"].isin(keep_chroms)]
        logger.info("Chromosome filter %s: %d → %d peaks", keep_chroms, before, len(peaks))

    # ── 3. Heritability-stratified peak BED files ────────────────────────────
    buckets = pd.read_csv(args.heritability_buckets, sep="\t")
    buckets = buckets.dropna(subset=["hsq"])
    buckets["peak_id"] = buckets["peak_id"].astype(int)

    rng = np.random.default_rng(args.random_seed)

    def sample_and_write_bed(peak_ids, path):
        """Sample up to N peaks from peak_ids, write BED, return the sampled rows."""
        ids = [pid for pid in peak_ids if pid in peaks.index]
        if len(ids) > args.n_peaks_per_bucket:
            ids = rng.choice(ids, size=args.n_peaks_per_bucket, replace=False).tolist()
        rows = []
        for pid in ids:
            row = peaks.loc[pid]
            rows.append(f"{row['chr_str']}\t{row['pos_left']}\t{row['pos_right']}\t{pid}")
        with open(path, "w") as fh:
            fh.write("\n".join(rows) + ("\n" if rows else ""))
        logger.info("%s: %d peaks (sampled from %d)", Path(path).name, len(rows), len(peak_ids))
        return rows

    high_rows = sample_and_write_bed(
        buckets.loc[buckets["hsq"] >= args.hsq_high_threshold, "peak_id"].tolist(),
        out_dir / "high_hsq_peaks.bed",
    )
    mid_rows = sample_and_write_bed(
        buckets.loc[
            (buckets["hsq"] > args.hsq_low_threshold) &
            (buckets["hsq"] < args.hsq_high_threshold),
            "peak_id"
        ].tolist(),
        out_dir / "mid_hsq_peaks.bed",
    )
    low_rows = sample_and_write_bed(
        buckets.loc[buckets["hsq"] <= args.hsq_low_threshold, "peak_id"].tolist(),
        out_dir / "low_hsq_peaks.bed",
    )

    # all_peaks.bed = concatenation of the three bucket files (no dedup needed;
    # buckets are mutually exclusive by definition)
    all_rows = high_rows + mid_rows + low_rows
    with open(out_dir / "all_peaks.bed", "w") as fh:
        fh.write("\n".join(all_rows) + ("\n" if all_rows else ""))
    logger.info("all_peaks.bed: %d peaks (high=%d mid=%d low=%d)",
                len(all_rows), len(high_rows), len(mid_rows), len(low_rows))


if __name__ == "__main__":
    main()

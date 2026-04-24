#!/usr/bin/env python
"""
Prepare DiploFormer GVL inputs from ElasticNet pipeline outputs.

Reads:
  train_normalized.pkl + test_normalized.pkl  (peaks × samples DataFrames)
  filtered_peaks.bed                          (peak regions with metadata)

Writes to --output-dir:
  processed_expression.tsv  -- TargetID, Gene_Symbol, Chr, Coord, <samples...>
  peaks_gvl.bed             -- 4-col BED with chr-prefixed chrom and name=peak_id
"""

import argparse
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--train-normalized", required=True)
parser.add_argument("--test-normalized",  required=True)
parser.add_argument("--filtered-peaks",   required=True)
parser.add_argument("--output-dir",       required=True)
args = parser.parse_args()

outdir = Path(args.output_dir)
outdir.mkdir(parents=True, exist_ok=True)

# ── Load normalized phenotypes ────────────────────────────────────────────────
with open(args.train_normalized, "rb") as f:
    train_norm = pickle.load(f)   # DataFrame (n_peaks × n_train_samples)
with open(args.test_normalized, "rb") as f:
    test_norm  = pickle.load(f)   # DataFrame (n_peaks × n_test_samples)

# Merge all samples into one matrix
expr = pd.concat([train_norm, test_norm], axis=1)

# ── Load peak metadata ────────────────────────────────────────────────────────
peaks = pd.read_csv(
    args.filtered_peaks, sep="\t", comment="#", header=None,
    names=["chr", "pos_left", "pos_right", "peak_id", "gc",
           "peak_height", "p_caqtl", "pmr", "p_eqtl_coloc"],
)
peaks["center"] = (peaks["pos_left"] + peaks["pos_right"]) // 2
peaks = peaks.set_index("peak_id")

# ── Build expression TSV ──────────────────────────────────────────────────────
# Format: TargetID  Gene_Symbol  Chr  Coord  sample1  sample2  ...
# Chr uses chr-prefix (chrN) to match VCF filenames used by make_gvl_haps.py.
# Gene_Symbol reuses peak_id (ATAC peaks have no gene symbol).
meta_rows = []
kept_peak_ids = []
for peak_id in expr.index:
    if peak_id not in peaks.index:
        continue
    m = peaks.loc[peak_id]
    meta_rows.append({
        "TargetID":     str(peak_id),
        "Gene_Symbol":  str(peak_id),
        "Chr":          f"chr{m['chr']}",
        "Coord":        int(m["center"]),
    })
    kept_peak_ids.append(peak_id)

meta_df  = pd.DataFrame(meta_rows).set_index("TargetID")
expr_sub = expr.loc[kept_peak_ids]
expr_sub.index = meta_df.index  # string peak_ids

out_expr = pd.concat([meta_df, expr_sub], axis=1).reset_index()
out_expr.rename(columns={"index": "TargetID"}, inplace=True)

expr_path = outdir / "processed_expression.tsv"
out_expr.to_csv(expr_path, sep="\t", index=False)
print(
    f"Wrote expression TSV: {expr_path}  "
    f"({len(out_expr)} peaks × {expr.shape[1]} samples)",
    flush=True,
)

# ── Build GVL-compatible BED ──────────────────────────────────────────────────
# 4 columns, no header: chrom  chromStart  chromEnd  name
# chrom uses chr-prefix so make_gvl_haps.py <CHR> substitution resolves to
# the correct VCF filename (e.g. 1kGP_high_coverage_Illumina.chr1.filtered…).
bed_rows = [
    (f"chr{peaks.loc[pid, 'chr']}",
     int(peaks.loc[pid, "pos_left"]),
     int(peaks.loc[pid, "pos_right"]),
     str(pid))
    for pid in expr.index
    if pid in peaks.index
]
bed_df = pd.DataFrame(bed_rows, columns=["chrom", "chromStart", "chromEnd", "name"])
bed_df = bed_df.sort_values(["chrom", "chromStart"]).reset_index(drop=True)

bed_path = outdir / "peaks_gvl.bed"
bed_df.to_csv(bed_path, sep="\t", index=False, header=False)
print(f"Wrote GVL BED:        {bed_path}  ({len(bed_df)} peaks)", flush=True)

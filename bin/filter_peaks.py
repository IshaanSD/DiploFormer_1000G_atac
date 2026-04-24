#!/usr/bin/env python3
"""
Process 1: Filter peaks.

Reads peaks.bed, optionally filters peak centers against Enformer training
intervals, and writes filtered_peaks.bed + a log of counts.
"""

import argparse
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd


def setup_logging(log_path: str) -> None:
    fmt = "%(asctime)s %(levelname)s %(name)s: %(message)s"
    handlers = [
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(log_path, mode="w"),
    ]
    logging.basicConfig(level=logging.INFO, format=fmt, handlers=handlers)


def load_enformer_intervals(intervals_path: str) -> dict:
    """
    Load Enformer training intervals.

    Returns dict: chrom (with chr prefix) → sorted np.ndarray of (start, end) pairs.
    """
    df = pd.read_csv(intervals_path, sep="\t", header=None, names=["chr", "start", "end"])
    intervals = {}
    for chrom, group in df.groupby("chr"):
        # Normalise to chr-prefix regardless of source format
        key = str(chrom) if str(chrom).startswith("chr") else f"chr{chrom}"
        arr = group[["start", "end"]].values
        arr = arr[arr[:, 0].argsort()]
        intervals[key] = arr
    return intervals


def peak_center_in_intervals(center: int, chrom: str, intervals: dict) -> bool:
    """
    Check if a peak center (scalar int) falls within any interval on its chromosome.
    Uses binary search for efficiency.
    """
    chrom_key = chrom if chrom.startswith("chr") else f"chr{chrom}"
    if chrom_key not in intervals:
        return False
    arr = intervals[chrom_key]
    # Find intervals where start <= center
    idx = np.searchsorted(arr[:, 0], center, side="right") - 1
    if idx < 0:
        return False
    # Check if any of the preceding intervals extend past center
    # We only need to check idx (the last interval with start <= center)
    return bool(arr[idx, 1] >= center)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Filter peaks for DiploFormer pipeline")
    parser.add_argument("--peaks", required=True, help="Path to peaks.bed")
    parser.add_argument("--output", required=True, help="Output filtered_peaks.bed path")
    parser.add_argument("--log", required=True, help="Output log file path")
    parser.add_argument("--enformer-filter", action="store_true", default=False,
                        help="Filter peaks to those whose center falls in Enformer train intervals")
    parser.add_argument("--enformer-intervals", default=None,
                        help="Path to human_intervals_train.tsv")
    args = parser.parse_args(argv)

    setup_logging(args.log)
    logger = logging.getLogger("filter_peaks")
    t0 = time.time()

    # Read peaks.bed (tab-separated; first line is a header starting with #)
    peaks = pd.read_csv(
        args.peaks, sep="\t", comment="#",
        header=None,
        names=["chr", "pos_left", "pos_right", "peak_id", "gc",
               "peak_height", "p_caqtl", "pmr", "p_eqtl_coloc"],
    )
    n_before = len(peaks)
    logger.info("Loaded %d peaks from %s", n_before, args.peaks)

    # Compute peak centers
    peaks["center"] = (peaks["pos_left"] + peaks["pos_right"]) // 2

    if args.enformer_filter:
        if not args.enformer_intervals:
            logger.error("--enformer-intervals required when --enformer-filter is set")
            sys.exit(1)

        logger.info("Loading Enformer training intervals from %s", args.enformer_intervals)
        intervals = load_enformer_intervals(args.enformer_intervals)
        n_interval_chroms = len(intervals)
        logger.info("Loaded intervals for %d chromosomes", n_interval_chroms)

        mask = peaks.apply(
            lambda row: peak_center_in_intervals(row["center"], str(int(row["chr"])), intervals),
            axis=1,
        )
        peaks = peaks[mask]
        n_after = len(peaks)
        logger.info(
            "Enformer filter: %d peaks before → %d peaks after (removed %d)",
            n_before, n_after, n_before - n_after,
        )
    else:
        n_after = n_before
        logger.info("Enformer filter: disabled. Keeping all %d peaks.", n_after)

    # Write filtered peaks (same columns as input, no center column)
    out_cols = ["chr", "pos_left", "pos_right", "peak_id", "gc",
                "peak_height", "p_caqtl", "pmr", "p_eqtl_coloc"]
    peaks[out_cols].to_csv(args.output, sep="\t", index=False, header=False)
    logger.info("Written %d peaks to %s", n_after, args.output)
    logger.info("Wall time: %.1f s", time.time() - t0)

    # Write summary to log (also printed via logging)
    logger.info("SUMMARY n_before=%d n_after=%d enformer_filter=%s",
                n_before, n_after, args.enformer_filter)


if __name__ == "__main__":
    main()

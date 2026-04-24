#!/usr/bin/env python3
"""
Process 2: Extract cis-variants for all peaks on a single chromosome.

Runs 22 parallel Nextflow jobs, one per chromosome.
Writes per-peak pkl files to cis_variants/<peak_id>.pkl.
"""

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np


def setup_logging(log_path: str) -> None:
    fmt = "%(asctime)s %(levelname)s %(name)s: %(message)s"
    handlers = [
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(log_path, mode="w"),
    ]
    logging.basicConfig(level=logging.INFO, format=fmt, handlers=handlers)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Extract cis-variants for one chromosome")
    parser.add_argument("--chrom", required=True, help="Chromosome number, e.g. 22")
    parser.add_argument("--vcf", required=True, help="Path to chr*.vcf.gz")
    parser.add_argument("--peaks", required=True, help="Path to filtered_peaks.bed")
    parser.add_argument("--splits", required=True, help="Path to splits.csv")
    parser.add_argument("--output-dir", required=True, help="Output directory for pkl files")
    parser.add_argument("--log", required=True, help="Log file path")
    parser.add_argument("--L", type=int, default=49152, help="Cis-window size (bp)")
    parser.add_argument("--min-call-rate", type=float, default=0.95)
    parser.add_argument("--done-flag", required=True,
                        help="Path to touch on successful completion")
    args = parser.parse_args(argv)

    setup_logging(args.log)
    logger = logging.getLogger("extract_cis_variants")
    t0 = time.time()

    logger.info("Processing chromosome %s", args.chrom)
    logger.info("VCF: %s", args.vcf)
    logger.info("L=%d, min_call_rate=%.2f (MAF/snps_only applied downstream)",
                args.L, args.min_call_rate)

    from diploformer.variants import process_chromosome

    summary = process_chromosome(
        chrom=args.chrom,
        vcf_path=args.vcf,
        filtered_peaks_path=args.peaks,
        splits_csv_path=args.splits,
        output_dir=args.output_dir,
        L=args.L,
        min_call_rate=args.min_call_rate,
    )

    elapsed = time.time() - t0
    logger.info("chr%s complete in %.1f minutes", args.chrom, elapsed / 60)
    logger.info("Summary: %s", json.dumps(summary, indent=2))

    # Touch done flag for Nextflow dependency tracking
    Path(args.done_flag).touch()
    logger.info("Touched done flag: %s", args.done_flag)


if __name__ == "__main__":
    main()

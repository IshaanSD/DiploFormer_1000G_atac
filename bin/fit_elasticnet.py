#!/usr/bin/env python3
"""
Process 4: Fit ElasticNet models for all peaks.

Single SLURM job requesting 64 CPUs; joblib Parallel handles per-peak parallelism.
Depends on all 22 chr*_done.flag files (Process 2) and preprocessor output (Process 3).
"""

import argparse
import logging
import sys
import time
from pathlib import Path


def setup_logging(log_path: str) -> None:
    fmt = "%(asctime)s %(levelname)s %(name)s: %(message)s"
    handlers = [
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(log_path, mode="w"),
    ]
    logging.basicConfig(level=logging.INFO, format=fmt, handlers=handlers)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Fit ElasticNet models for all ATAC peaks")
    parser.add_argument("--train-normalized", required=True,
                        help="Path to phenotypes/train_normalized.pkl")
    parser.add_argument("--test-normalized", required=True,
                        help="Path to phenotypes/test_normalized.pkl")
    parser.add_argument("--filtered-peaks", required=True,
                        help="Path to filtered_peaks.bed")
    parser.add_argument("--cis-variants-dir", required=True,
                        help="Directory containing per-peak pkl files")
    parser.add_argument("--output-dir", required=True,
                        help="Output directory for results/")
    parser.add_argument("--log", required=True, help="Log file path")
    parser.add_argument("--alpha-min", type=float, default=0.001)
    parser.add_argument("--alpha-max", type=float, default=10.0)
    parser.add_argument("--n-alphas", type=int, default=20)
    parser.add_argument("--l1-ratio", type=float, default=0.5)
    parser.add_argument("--n-folds", type=int, default=5)
    parser.add_argument("--n-jobs", type=int, default=64)
    parser.add_argument("--random-seed", type=int, default=42)
    parser.add_argument("--min-maf", type=float, default=0.01)
    parser.add_argument("--snps-only", action="store_true", default=False)
    args = parser.parse_args(argv)

    setup_logging(args.log)
    logger = logging.getLogger("fit_elasticnet")
    t0 = time.time()

    logger.info("=== ElasticNet Fitting ===")
    logger.info("cis_variants_dir: %s", args.cis_variants_dir)
    logger.info("n_jobs=%d, n_folds=%d, n_alphas=%d, l1_ratio=%.2f",
                args.n_jobs, args.n_folds, args.n_alphas, args.l1_ratio)
    logger.info("alpha range: [%.4f, %.4f]", args.alpha_min, args.alpha_max)
    logger.info("min_maf=%.3f, snps_only=%s", args.min_maf, args.snps_only)

    from diploformer.workflows.elasticnet import run_elasticnet_workflow

    results_df = run_elasticnet_workflow(
        train_normalized_path=args.train_normalized,
        test_normalized_path=args.test_normalized,
        filtered_peaks_path=args.filtered_peaks,
        cis_variants_dir=args.cis_variants_dir,
        output_dir=args.output_dir,
        alpha_min=args.alpha_min,
        alpha_max=args.alpha_max,
        n_alphas=args.n_alphas,
        l1_ratio=args.l1_ratio,
        n_folds=args.n_folds,
        n_jobs=args.n_jobs,
        random_state=args.random_seed,
        min_maf=args.min_maf,
        snps_only=args.snps_only,
    )

    n_success = (results_df["status"] == "success").sum()
    logger.info("Fitting done: %d/%d peaks successful in %.1f minutes",
                n_success, len(results_df), (time.time() - t0) / 60)
    logger.info("Mean test Pearson r (successful): %.4f",
                results_df.loc[results_df["status"] == "success", "test_pearsonr"].mean())
    logger.info("Mean CV R² (successful): %.4f",
                results_df.loc[results_df["status"] == "success", "hsq"].mean())


if __name__ == "__main__":
    main()

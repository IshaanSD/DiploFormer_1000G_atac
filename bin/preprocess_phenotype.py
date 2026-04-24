#!/usr/bin/env python3
"""
Process 3: Preprocess phenotype (log-FPKM) data.

Applies genetic PC residualization → ATAC PC residualization → RINT
with all parameters fit on training samples only.

Outputs serialized normalized matrices and fitted preprocessor objects
that can be reloaded by the Enformer finetuning pipeline.
"""

import argparse
import logging
import pickle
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
    parser = argparse.ArgumentParser(description="Preprocess phenotype for DiploFormer pipeline")
    parser.add_argument("--log-fpkm", required=True, help="Path to log_fpkm.tsv")
    parser.add_argument("--filtered-peaks", required=True, help="Path to filtered_peaks.bed")
    parser.add_argument("--splits", required=True, help="Path to splits.csv")
    parser.add_argument("--output-dir", required=True, help="Output directory (phenotypes/)")
    parser.add_argument("--log", required=True, help="Log file path")
    parser.add_argument("--resid-gtpcs", type=int, default=0,
                        help="Number of genetic PCs to residualize (0 = skip)")
    parser.add_argument("--resid-pcs", type=int, default=0,
                        help="Number of ATAC PCs to residualize (0 = skip)")
    parser.add_argument("--plink-bfile", default=None,
                        help="PLINK bfile prefix for genetic PC computation")
    parser.add_argument("--sex-covariate", default=None,
                        help="TSV with sample_id and Sex columns (for ATAC PC residualization)")
    parser.add_argument("--done-flag", required=True,
                        help="Path to touch on successful completion")
    args = parser.parse_args(argv)

    setup_logging(args.log)
    logger = logging.getLogger("preprocess_phenotype")
    t0 = time.time()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    logger.info("=== Phenotype Preprocessing ===")
    logger.info("log_fpkm: %s", args.log_fpkm)
    logger.info("filtered_peaks: %s", args.filtered_peaks)
    logger.info("splits: %s", args.splits)
    logger.info("resid_gtpcs=%d, resid_pcs=%d", args.resid_gtpcs, args.resid_pcs)

    from diploformer.preprocessing import build_preprocessor

    result = build_preprocessor(
        log_fpkm_path=args.log_fpkm,
        filtered_peaks_path=args.filtered_peaks,
        splits_csv_path=args.splits,
        resid_gtpcs=args.resid_gtpcs,
        resid_pcs=args.resid_pcs,
        plink_bfile=args.plink_bfile,
        sex_covariate_path=args.sex_covariate,
    )

    # Save normalized matrices as pkl (preserves DataFrame with index/columns)
    train_path = out_dir / "train_normalized.pkl"
    test_path = out_dir / "test_normalized.pkl"
    with open(train_path, "wb") as f:
        pickle.dump(result["train_normalized"], f, protocol=4)
    with open(test_path, "wb") as f:
        pickle.dump(result["test_normalized"], f, protocol=4)
    logger.info("Saved train_normalized (%s peaks × %s samples) to %s",
                result["train_normalized"].shape[0],
                result["train_normalized"].shape[1],
                train_path)
    logger.info("Saved test_normalized (%s peaks × %s samples) to %s",
                result["test_normalized"].shape[0],
                result["test_normalized"].shape[1],
                test_path)

    # Save fitted preprocessor objects for Enformer finetuning pipeline
    preprocessor = {
        "genetic_pc": result["genetic_pc"],
        "atac_pc": result["atac_pc"],
        "rint": result["rint"],
        "train_samples": result["train_samples"],
        "test_samples": result["test_samples"],
        "peak_ids": result["peak_ids"],
    }
    import joblib
    preprocessor_path = out_dir / "preprocessor.pkl"
    joblib.dump(preprocessor, preprocessor_path, compress=3)
    logger.info("Saved preprocessor to %s", preprocessor_path)

    logger.info("Preprocessing complete in %.1f s", time.time() - t0)

    # Touch done flag
    Path(args.done_flag).touch()
    logger.info("Touched done flag: %s", args.done_flag)


if __name__ == "__main__":
    main()

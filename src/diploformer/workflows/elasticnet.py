"""
ElasticNet model fitting for personalized ATAC-seq accessibility prediction.

Follows conventions from alphagenome_eval/workflows/predixcan.py and
alphagenome_eval/utils/modeling.py, adapted for ATAC peaks with:
  - Alpha selection by mean per-fold Pearson r (not MSE)
  - Heritability bucket assignment by CV R²
  - Serialization of per-peak models and test predictions

The main entry point is run_elasticnet_workflow(), which uses joblib
Parallel across all peaks within a single SLURM job.
"""

import logging
import pickle
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from tqdm import tqdm
import warnings

from diploformer.utils.modeling import (
    assign_heritability_bucket,
    evaluate_predictions,
    select_alpha_by_cv_pearsonr,
)

warnings.filterwarnings("ignore", category=ConvergenceWarning)
logger = logging.getLogger(__name__)


def fit_one_peak(
    peak_id: int,
    train_normalized: pd.DataFrame,
    test_normalized: pd.DataFrame,
    cis_variants_dir: str,
    alphas: np.ndarray,
    l1_ratio: float = 0.5,
    n_folds: int = 5,
    max_iter: int = 2000,
    random_state: int = 42,
    min_maf: float = 0.01,
    snps_only: bool = False,
) -> Dict:
    """
    Fit ElasticNet for a single peak.

    Parameters
    ----------
    peak_id : int
        Peak identifier matching cis_variants_dir/<peak_id>.pkl
    train_normalized : pd.DataFrame
        RINT-normalized training phenotypes, shape (n_peaks, n_train).
    test_normalized : pd.DataFrame
        RINT-normalized test phenotypes, shape (n_peaks, n_test).
    cis_variants_dir : str
        Directory containing per-peak pkl files.
    alphas : np.ndarray
        Candidate alpha values for CV.
    l1_ratio, n_folds, max_iter, random_state : model params

    Returns
    -------
    dict with all per-peak metrics and fitted model.
    """
    pkl_path = Path(cis_variants_dir) / f"{peak_id}.pkl"

    # Load cis-variants
    try:
        with open(pkl_path, "rb") as f:
            var_data = pickle.load(f)
    except FileNotFoundError:
        return _null_result(peak_id, reason="no_pkl_file")

    dosage        = var_data["dosage"]       # (n_variants, n_samples)
    var_sample_ids = var_data["sample_ids"]
    maf_arr       = var_data.get("maf",    np.zeros(dosage.shape[0], dtype=np.float32))
    is_snp_arr    = var_data.get("is_snp", np.ones(dosage.shape[0],  dtype=bool))

    if dosage.shape[0] == 0:
        return _null_result(peak_id, reason="no_variants")

    # Apply pipeline-specific filters using pre-computed per-variant arrays
    keep = maf_arr >= min_maf
    if snps_only:
        keep = keep & is_snp_arr
    if not keep.any():
        return _null_result(peak_id, reason="no_variants_after_filter")
    dosage     = dosage[keep]
    maf_arr    = maf_arr[keep]
    is_snp_arr = is_snp_arr[keep]

    # Align sample order: dosage columns → phenotype columns
    train_samples = train_normalized.columns.tolist()
    test_samples = test_normalized.columns.tolist()

    var_sample_to_idx = {s: i for i, s in enumerate(var_sample_ids)}

    # Use intersection: VCF may not contain all samples (e.g. 91 of 100 GBR)
    train_samples_vcf = [s for s in train_samples if s in var_sample_to_idx]
    test_samples_vcf  = [s for s in test_samples  if s in var_sample_to_idx]

    if len(train_samples_vcf) < 5:
        return _null_result(peak_id, reason="too_few_train_samples")

    train_var_idx = [var_sample_to_idx[s] for s in train_samples_vcf]
    test_var_idx  = [var_sample_to_idx[s] for s in test_samples_vcf]

    X_train = dosage[:, train_var_idx].T.astype(np.float32)  # (n_train_vcf, n_variants)
    X_test  = dosage[:, test_var_idx].T.astype(np.float32)   # (n_test_vcf,  n_variants)

    y_train = train_normalized.loc[peak_id, train_samples_vcf].values.astype(float)
    y_test  = test_normalized.loc[peak_id, test_samples_vcf].values.astype(float)

    # 5-fold CV to select alpha by mean Pearson r
    best_alpha, cv_pearsonr, hsq, _ = select_alpha_by_cv_pearsonr(
        X_train=X_train,
        y_train=y_train,
        alphas=alphas,
        l1_ratio=l1_ratio,
        n_folds=n_folds,
        max_iter=max_iter,
        random_state=random_state,
    )

    # Refit on all training samples with selected alpha (scaler fit on train only)
    final_model = Pipeline([
        ("scaler", StandardScaler()),
        ("en", ElasticNet(
            alpha=best_alpha,
            l1_ratio=l1_ratio,
            max_iter=max_iter,
            random_state=random_state,
        )),
    ])
    final_model.fit(X_train, y_train)

    # Evaluate on test set (pipeline applies training scaler to X_test)
    test_pred = final_model.predict(X_test)
    test_metrics = evaluate_predictions(y_test, test_pred)

    coef = final_model.named_steps["en"].coef_
    n_nonzero = int(np.sum(np.abs(coef) > 1e-8))
    h2_enet = float(np.sum(coef ** 2))  # valid because X is standardized and Var(y_rint) ≈ 1

    return {
        "peak_id": peak_id,
        "status": "success",
        "selected_alpha": best_alpha,
        "n_variants": int(dosage.shape[0]),
        "n_nonzero_coef": n_nonzero,
        "h2_enet": h2_enet,
        "cv_pearsonr": cv_pearsonr,
        "hsq": hsq,
        "test_pearsonr": test_metrics["pearsonr"],
        "test_r2": test_metrics["r2"],
        "test_predictions": test_pred,
        "coef": coef,
        "model": final_model,
    }


def _null_result(peak_id: int, reason: str = "no_variants") -> Dict:
    return {
        "peak_id": peak_id,
        "status": reason,
        "selected_alpha": np.nan,
        "n_variants": 0,
        "n_nonzero_coef": 0,
        "cv_pearsonr": np.nan,
        "hsq": np.nan,
        "test_pearsonr": np.nan,
        "test_r2": np.nan,
        "test_predictions": None,
        "coef": None,
        "model": None,
    }


def run_elasticnet_workflow(
    train_normalized_path: str,
    test_normalized_path: str,
    filtered_peaks_path: str,
    cis_variants_dir: str,
    output_dir: str,
    alpha_min: float = 0.001,
    alpha_max: float = 10.0,
    n_alphas: int = 20,
    l1_ratio: float = 0.5,
    n_folds: int = 5,
    n_jobs: int = -1,
    max_iter: int = 2000,
    random_state: int = 42,
    min_maf: float = 0.01,
    snps_only: bool = False,
) -> pd.DataFrame:
    """
    Fit ElasticNet models for all peaks and save results.

    Mirrors run_predixcan_workflow() from predixcan.py.

    Returns
    -------
    pd.DataFrame with one row per peak (all metrics).
    """
    t0 = time.time()
    output_dir = Path(output_dir)
    (output_dir / "figures").mkdir(parents=True, exist_ok=True)
    (output_dir / "test_predictions").mkdir(exist_ok=True)
    (output_dir / "models").mkdir(exist_ok=True)

    # Load normalized phenotypes
    logger.info("Loading normalized phenotypes from %s and %s",
                train_normalized_path, test_normalized_path)
    with open(train_normalized_path, "rb") as f:
        train_norm = pickle.load(f)  # pd.DataFrame (n_peaks, n_train)
    with open(test_normalized_path, "rb") as f:
        test_norm = pickle.load(f)   # pd.DataFrame (n_peaks, n_test)

    # Load peak metadata
    peaks = pd.read_csv(
        filtered_peaks_path, sep="\t", comment="#",
        header=None,
        names=["chr", "pos_left", "pos_right", "peak_id", "gc",
               "peak_height", "p_caqtl", "pmr", "p_eqtl_coloc"],
    )
    peaks["center"] = (peaks["pos_left"] + peaks["pos_right"]) // 2
    peak_meta = peaks.set_index("peak_id")

    # Only process peaks present in both phenotype matrices
    peak_ids = [p for p in train_norm.index if p in test_norm.index]
    logger.info("Processing %d peaks with %d train / %d test samples",
                len(peak_ids), train_norm.shape[1], test_norm.shape[1])

    alphas = np.logspace(
        np.log10(alpha_min), np.log10(alpha_max), n_alphas
    )

    # Parallel fitting across peaks (single SLURM job, joblib manages CPU pool)
    logger.info("Starting joblib Parallel fitting with n_jobs=%d", n_jobs)
    results = Parallel(n_jobs=n_jobs, verbose=1)(
        delayed(fit_one_peak)(
            peak_id=peak_id,
            train_normalized=train_norm,
            test_normalized=test_norm,
            cis_variants_dir=cis_variants_dir,
            alphas=alphas,
            l1_ratio=l1_ratio,
            n_folds=n_folds,
            max_iter=max_iter,
            random_state=random_state,
        )
        for peak_id in peak_ids
    )

    logger.info("Fitting complete in %.1f minutes", (time.time() - t0) / 60)

    # Save per-peak test predictions and models
    for res in results:
        pid = res["peak_id"]
        if res["status"] == "success":
            if res["test_predictions"] is not None:
                np.save(output_dir / "test_predictions" / f"{pid}.npy", res["test_predictions"])
            if res["model"] is not None:
                import joblib
                joblib.dump(res["model"], output_dir / "models" / f"{pid}.joblib")

    # Build summary DataFrame
    rows = []
    for res in results:
        pid = res["peak_id"]
        meta = peak_meta.loc[pid] if pid in peak_meta.index else {}
        row = {
            "peak_id": pid,
            "chr": meta.get("chr", np.nan) if hasattr(meta, "get") else getattr(meta, "chr", np.nan),
            "center": meta.get("center", np.nan) if hasattr(meta, "get") else getattr(meta, "center", np.nan),
            "P_caQTL": meta.get("p_caqtl", np.nan) if hasattr(meta, "get") else getattr(meta, "p_caqtl", np.nan),
            "P_eQTL_Coloc": meta.get("p_eqtl_coloc", np.nan) if hasattr(meta, "get") else getattr(meta, "p_eqtl_coloc", np.nan),
            "status": res["status"],
            "selected_alpha": res["selected_alpha"],
            "n_variants": res["n_variants"],
            "n_nonzero_coef": res["n_nonzero_coef"],
            "h2_enet": res.get("h2_enet", np.nan),
            "cv_pearsonr": res["cv_pearsonr"],
            "hsq": res["hsq"],
            "test_pearsonr": res["test_pearsonr"],
            "test_r2": res["test_r2"],
        }
        rows.append(row)

    results_df = pd.DataFrame(rows)

    # Heritability buckets
    results_df["heritability_bucket"] = results_df["hsq"].apply(
        lambda x: assign_heritability_bucket(x) if np.isfinite(x) else "unfit"
    )

    # Log bucket counts
    bucket_counts = results_df["heritability_bucket"].value_counts()
    logger.info("Heritability bucket counts:\n%s", bucket_counts.to_string())

    # Save summary TSV
    summary_path = output_dir / "elasticnet_summary.tsv"
    results_df.drop(columns=["status"], errors="ignore").to_csv(summary_path, sep="\t", index=False)
    logger.info("Saved summary to %s", summary_path)

    # Save heritability buckets
    bucket_path = output_dir / "heritability_buckets.tsv"
    results_df[["peak_id", "chr", "center", "hsq", "heritability_bucket"]].to_csv(
        bucket_path, sep="\t", index=False
    )
    logger.info("Saved heritability buckets to %s", bucket_path)

    # Generate plots
    _make_plots(results_df, output_dir / "figures")

    return results_df


def _make_plots(results_df: pd.DataFrame, figures_dir: Path) -> None:
    """Generate and save distribution and scatter plots."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    success = results_df[results_df["status"] == "success"].copy()
    logger.info("Generating plots for %d successfully fitted peaks", len(success))

    def _save(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(figures_dir / f"{name}.{ext}", bbox_inches="tight", dpi=150)
        plt.close(fig)

    # Test Pearson r distribution
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(success["test_pearsonr"].dropna(), bins=50, edgecolor="k", linewidth=0.3)
    ax.set_xlabel("Test Pearson r")
    ax.set_ylabel("Number of peaks")
    ax.set_title("Test Pearson r distribution")
    _save(fig, "test_pearsonr_distribution")

    # CV Pearson r distribution
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(success["cv_pearsonr"].dropna(), bins=50, edgecolor="k", linewidth=0.3)
    ax.set_xlabel("CV Pearson r")
    ax.set_ylabel("Number of peaks")
    ax.set_title("CV Pearson r distribution")
    _save(fig, "cv_pearsonr_distribution")

    # CV r vs test r scatter
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(success["cv_pearsonr"], success["test_pearsonr"],
               s=2, alpha=0.3, rasterized=True)
    ax.set_xlabel("CV Pearson r")
    ax.set_ylabel("Test Pearson r")
    ax.set_title("CV vs test Pearson r")
    lim = [min(ax.get_xlim()[0], ax.get_ylim()[0]),
           max(ax.get_xlim()[1], ax.get_ylim()[1])]
    ax.plot(lim, lim, "r--", linewidth=1, alpha=0.7)
    _save(fig, "cv_vs_test_r_scatter")

    # Number of non-zero coefficients distribution
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(success["n_nonzero_coef"].dropna(), bins=50, edgecolor="k", linewidth=0.3)
    ax.set_xlabel("Number of non-zero coefficients")
    ax.set_ylabel("Number of peaks")
    ax.set_title("Non-zero coefficient count distribution")
    _save(fig, "n_nonzero_coef_distribution")

    logger.info("Plots saved to %s", figures_dir)

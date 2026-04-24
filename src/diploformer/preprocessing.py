"""
Preprocessing transformers for ATAC-seq log-FPKM data.

All classes implement fit(train_df) / transform(df) following sklearn conventions
so that fitted objects can be serialized with joblib and reloaded identically
by downstream pipelines (e.g. Enformer finetuning) without refitting.

Transformer pipeline order:
  1. GeneticPCResidualizer  (optional, resid_gtpcs > 0)
  2. ATACPCResidualizer      (optional, resid_pcs > 0)
  3. RINTNormalizer          (always applied)
"""

import logging
import warnings
from typing import List, Optional

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression

logger = logging.getLogger(__name__)


class GeneticPCResidualizer:
    """
    Residualize log-FPKM by genetic principal components.

    PCA fit on training sample genotypes only; linear regression fit on training
    samples only; predictions subtracted from both train and test.

    Parameters
    ----------
    n_pcs : int
        Number of genetic PCs to use. 0 = identity transform (no-op).
    plink_bfile : str, optional
        Path prefix for PLINK .bed/.bim/.fam files. Required if n_pcs > 0.
    """

    def __init__(self, n_pcs: int = 0, plink_bfile: Optional[str] = None):
        self.n_pcs = n_pcs
        self.plink_bfile = plink_bfile
        self.is_fitted_ = False

    def fit(self, train_df: pd.DataFrame, train_sample_ids: List[str],
            all_sample_ids: List[str]) -> "GeneticPCResidualizer":
        """
        Fit PCA on training genotypes and regression on training phenotypes.

        Parameters
        ----------
        train_df : pd.DataFrame
            Shape (n_peaks, n_train). Training log-FPKM values.
        train_sample_ids : list
            Sample IDs for training set.
        all_sample_ids : list
            All sample IDs (train + test), ordered as in genotype file.
        """
        if self.n_pcs == 0:
            self.is_fitted_ = True
            return self

        if self.plink_bfile is None:
            raise ValueError("plink_bfile required when n_pcs > 0")

        logger.info("GeneticPCResidualizer: loading genome-wide dosages from %s", self.plink_bfile)

        # Read genotypes using plink bed file via pandas_plink or manual reading
        X_all, sample_ids_in_file = _load_plink_dosages(self.plink_bfile, all_sample_ids)
        # X_all: (n_variants, n_matched_samples)

        # Align to all_sample_ids
        sample_to_col = {s: i for i, s in enumerate(sample_ids_in_file)}
        train_idx = [sample_to_col[s] for s in train_sample_ids if s in sample_to_col]

        X_train_geno = X_all[:, train_idx].T  # (n_train, n_variants)

        # PCA on train genotypes
        logger.info("Fitting PCA with %d components on %d training samples, %d variants",
                    self.n_pcs, X_train_geno.shape[0], X_train_geno.shape[1])
        self.pca_ = PCA(n_components=self.n_pcs, svd_solver="auto", random_state=42)
        self.pca_.fit(X_train_geno)

        # Project all samples onto train-derived loadings
        all_idx = [sample_to_col[s] for s in all_sample_ids if s in sample_to_col]
        X_all_geno = X_all[:, all_idx].T  # (n_all, n_variants)
        self.pc_scores_all_ = self.pca_.transform(X_all_geno)  # (n_all, n_pcs)

        # Fit regression: train PCs → train log-FPKM (peaks x samples)
        Y_train = train_df.values.T  # (n_train, n_peaks)
        X_pcs_train = self.pc_scores_all_[: len(train_idx)]

        self.regression_ = LinearRegression(fit_intercept=True)
        self.regression_.fit(X_pcs_train, Y_train)
        logger.info("GeneticPCResidualizer fitted.")

        self.all_sample_ids_ = all_sample_ids
        self.is_fitted_ = True
        return self

    def transform(self, df: pd.DataFrame, sample_ids: List[str]) -> pd.DataFrame:
        """
        Subtract genetic PC predictions from df.

        Parameters
        ----------
        df : pd.DataFrame
            Shape (n_peaks, n_samples).
        sample_ids : list
            Sample IDs corresponding to df columns.
        """
        if self.n_pcs == 0:
            return df

        # Get PC scores for requested samples
        all_to_idx = {s: i for i, s in enumerate(self.all_sample_ids_)}
        idx = [all_to_idx[s] for s in sample_ids]
        X_pcs = self.pc_scores_all_[idx]

        Y = df.values.T  # (n_samples, n_peaks)
        Y_hat = self.regression_.predict(X_pcs)  # (n_samples, n_peaks)
        Y_resid = Y - Y_hat  # (n_samples, n_peaks)

        return pd.DataFrame(Y_resid.T, index=df.index, columns=df.columns)


class ATACPCResidualizer:
    """
    Residualize log-FPKM by ATAC expression PCs and optional sex covariate.

    PCA fit on training peaks × training samples; linear regression fit on
    training samples only; predictions subtracted from both train and test.

    Parameters
    ----------
    n_pcs : int
        Number of ATAC PCs. 0 = identity transform (no-op).
    """

    def __init__(self, n_pcs: int = 0):
        self.n_pcs = n_pcs
        self.is_fitted_ = False

    def fit(self, train_df: pd.DataFrame,
            sex_covariate: Optional[np.ndarray] = None) -> "ATACPCResidualizer":
        """
        Parameters
        ----------
        train_df : pd.DataFrame
            Shape (n_peaks, n_train).
        sex_covariate : np.ndarray, optional
            Shape (n_train,) sex values for training samples.
        """
        if self.n_pcs == 0:
            self.is_fitted_ = True
            return self

        Y_train = train_df.values.T  # (n_train, n_peaks)

        logger.info("ATACPCResidualizer: fitting PCA with %d components on %d train samples, %d peaks",
                    self.n_pcs, Y_train.shape[0], Y_train.shape[1])
        self.pca_ = PCA(n_components=self.n_pcs, svd_solver="auto", random_state=0)
        self.pca_.fit(Y_train)

        # Project train onto components
        scores_train = self.pca_.transform(Y_train)  # (n_train, n_pcs)

        # Build covariate matrix
        if sex_covariate is not None:
            self.sex_covariate_ = sex_covariate
            X_cov_train = np.hstack([scores_train, sex_covariate[:, None]])
        else:
            self.sex_covariate_ = None
            X_cov_train = scores_train

        self.regression_ = LinearRegression(fit_intercept=True)
        self.regression_.fit(X_cov_train, Y_train)
        logger.info("ATACPCResidualizer fitted.")
        self.is_fitted_ = True
        return self

    def transform(self, df: pd.DataFrame,
                  sex_covariate: Optional[np.ndarray] = None) -> pd.DataFrame:
        if self.n_pcs == 0:
            return df

        Y = df.values.T  # (n_samples, n_peaks)
        scores = self.pca_.transform(Y)  # (n_samples, n_pcs)

        if self.sex_covariate_ is not None:
            if sex_covariate is None:
                raise ValueError("sex_covariate required for transform when fitted with sex")
            X_cov = np.hstack([scores, sex_covariate[:, None]])
        else:
            X_cov = scores

        Y_hat = self.regression_.predict(X_cov)
        Y_resid = Y - Y_hat
        return pd.DataFrame(Y_resid.T, index=df.index, columns=df.columns)


class RINTNormalizer:
    """
    Rank-inverse normal transformation (RINT) per peak.

    Training: Blom offset formula Φ⁻¹((rank - 3/8) / (n + 1/4)).
    Test: interpolate test values through training empirical CDF, then Φ⁻¹.

    Test-sample parameters are NEVER used during fitting.
    """

    def __init__(self):
        self.is_fitted_ = False

    def fit(self, train_df: pd.DataFrame) -> "RINTNormalizer":
        """
        Fit on training data (n_peaks, n_train).
        Stores sorted training values and corresponding RINT scores per peak.
        """
        Y = train_df.values  # (n_peaks, n_train)
        n = Y.shape[1]

        # Sort each peak's training values
        self.sorted_train_vals_ = np.sort(Y, axis=1)  # (n_peaks, n_train)

        # RINT scores for ranks 1..n (same for all peaks)
        ranks = np.arange(1, n + 1, dtype=float)
        self.train_rint_scores_ = norm.ppf((ranks - 3 / 8) / (n + 1 / 4))

        self.n_train_ = n
        self.peak_ids_ = train_df.index.tolist()
        self.is_fitted_ = True
        logger.info("RINTNormalizer fitted on %d peaks, %d training samples.", Y.shape[0], n)
        return self

    def transform_train(self, train_df: pd.DataFrame) -> pd.DataFrame:
        """Apply RINT to training data using training ranks."""
        Y = train_df.values  # (n_peaks, n_train)
        n = Y.shape[1]
        result = np.zeros_like(Y, dtype=float)
        for i in range(Y.shape[0]):
            r = rankdata(Y[i], method="average").astype(float)
            result[i] = norm.ppf((r - 3 / 8) / (n + 1 / 4))
        return pd.DataFrame(result, index=train_df.index, columns=train_df.columns)

    def transform_test(self, test_df: pd.DataFrame) -> pd.DataFrame:
        """
        Map test values through training empirical CDF, then Φ⁻¹.
        Uses np.interp with the sorted training values as x and RINT scores as y.
        Values outside the training range are clamped to boundary RINT scores.
        """
        Y = test_df.values  # (n_peaks, n_test)
        result = np.zeros_like(Y, dtype=float)
        for i in range(Y.shape[0]):
            result[i] = np.interp(
                Y[i],
                self.sorted_train_vals_[i],
                self.train_rint_scores_,
            )
        return pd.DataFrame(result, index=test_df.index, columns=test_df.columns)

    def transform(self, df: pd.DataFrame, is_train: bool) -> pd.DataFrame:
        """Convenience wrapper: dispatch to transform_train or transform_test."""
        if is_train:
            return self.transform_train(df)
        return self.transform_test(df)


def build_preprocessor(
    log_fpkm_path: str,
    filtered_peaks_path: str,
    splits_csv_path: str,
    resid_gtpcs: int = 0,
    resid_pcs: int = 0,
    plink_bfile: Optional[str] = None,
    sex_covariate_path: Optional[str] = None,
) -> dict:
    """
    Full preprocessing pipeline.  Returns a dict of fitted transformers and
    the normalized train/test DataFrames ready for ElasticNet fitting.

    Returns
    -------
    dict with keys:
        'train_normalized' : pd.DataFrame  (n_peaks, n_train)
        'test_normalized'  : pd.DataFrame  (n_peaks, n_test)
        'train_samples'    : list of str
        'test_samples'     : list of str
        'peak_ids'         : list
        'genetic_pc'       : GeneticPCResidualizer
        'atac_pc'          : ATACPCResidualizer
        'rint'             : RINTNormalizer
    """
    # --- Load data ---
    logger.info("Loading log_fpkm from %s", log_fpkm_path)
    fpkm = pd.read_csv(log_fpkm_path, sep="\t", index_col=0)
    # fpkm: rows = peak IDs (int), columns = sample IDs

    # Load filtered peaks
    peaks = pd.read_csv(
        filtered_peaks_path, sep="\t", comment="#",
        header=None,
        names=["chr", "pos_left", "pos_right", "peak_id", "gc",
               "peak_height", "p_caqtl", "pmr", "p_eqtl_coloc"],
    )
    filtered_peak_ids = peaks["peak_id"].tolist()

    # Load splits
    splits = pd.read_csv(splits_csv_path, header=None, names=["sample_id", "split"])
    train_samples = splits.loc[splits["split"] == "train", "sample_id"].tolist()
    test_samples = splits.loc[splits["split"] == "test", "sample_id"].tolist()
    logger.info("Splits: %d train, %d test samples", len(train_samples), len(test_samples))

    # Align: keep only filtered peaks present in fpkm
    peak_ids_in_fpkm = [p for p in filtered_peak_ids if p in fpkm.index]
    logger.info("Peaks: %d filtered, %d present in log_fpkm", len(filtered_peak_ids), len(peak_ids_in_fpkm))

    # Align samples present in fpkm
    train_samples = [s for s in train_samples if s in fpkm.columns]
    test_samples = [s for s in test_samples if s in fpkm.columns]
    logger.info("Samples in fpkm: %d train, %d test", len(train_samples), len(test_samples))

    fpkm = fpkm.loc[peak_ids_in_fpkm]
    train_df = fpkm[train_samples]  # (n_peaks, n_train)
    test_df = fpkm[test_samples]    # (n_peaks, n_test)

    # --- Step 2: Genetic PC residualization ---
    gpc_resid = GeneticPCResidualizer(n_pcs=resid_gtpcs, plink_bfile=plink_bfile)
    all_samples = train_samples + test_samples
    if resid_gtpcs > 0:
        logger.info("Step 2: Fitting genetic PC residualization (%d PCs)", resid_gtpcs)
        gpc_resid.fit(train_df, train_samples, all_samples)
        train_df = gpc_resid.transform(train_df, train_samples)
        test_df = gpc_resid.transform(test_df, test_samples)
        logger.info("Genetic PC residualization done.")
    else:
        gpc_resid.fit(train_df, train_samples, all_samples)
        logger.info("Step 2: Skipping genetic PC residualization (resid_gtpcs=0)")

    # --- Step 3: ATAC PC residualization ---
    sex_cov_train = None
    sex_cov_test = None
    if sex_covariate_path is not None and resid_pcs > 0:
        sex_df = pd.read_csv(sex_covariate_path, sep="\t", index_col=0)
        sex_cov_train = sex_df.loc[train_samples, "Sex"].values.astype(float)
        sex_cov_test = sex_df.loc[test_samples, "Sex"].values.astype(float)

    atac_resid = ATACPCResidualizer(n_pcs=resid_pcs)
    if resid_pcs > 0:
        logger.info("Step 3: Fitting ATAC PC residualization (%d PCs)", resid_pcs)
        atac_resid.fit(train_df, sex_covariate=sex_cov_train)
        train_df = atac_resid.transform(train_df, sex_covariate=sex_cov_train)
        test_df = atac_resid.transform(test_df, sex_covariate=sex_cov_test)
        logger.info("ATAC PC residualization done.")
    else:
        atac_resid.fit(train_df)
        logger.info("Step 3: Skipping ATAC PC residualization (resid_pcs=0)")

    # --- Step 4: RINT normalization ---
    logger.info("Step 4: Applying RINT normalization")
    rint = RINTNormalizer()
    rint.fit(train_df)
    train_norm = rint.transform_train(train_df)
    test_norm = rint.transform_test(test_df)
    logger.info("RINT normalization done.")

    return {
        "train_normalized": train_norm,
        "test_normalized": test_norm,
        "train_samples": train_samples,
        "test_samples": test_samples,
        "peak_ids": peak_ids_in_fpkm,
        "genetic_pc": gpc_resid,
        "atac_pc": atac_resid,
        "rint": rint,
    }


def _load_plink_dosages(bfile_prefix: str, sample_ids: List[str]):
    """
    Load genotype dosages from PLINK binary files.
    Returns (dosage_matrix, matched_sample_ids).
    dosage_matrix shape: (n_variants, n_matched_samples), float32.
    """
    try:
        from pandas_plink import read_plink1_bin
    except ImportError:
        raise ImportError("pandas_plink required for genetic PC residualization: pip install pandas-plink")

    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        G = read_plink1_bin(f"{bfile_prefix}.bed", f"{bfile_prefix}.bim",
                            f"{bfile_prefix}.fam", verbose=False)

    # G is a dask array shape (variants, samples)
    # Sample IDs are in G.sample dimension
    file_samples = G.sample.values.tolist()
    sample_set = set(sample_ids)
    matched = [s for s in file_samples if s in sample_set]
    matched_idx = [file_samples.index(s) for s in matched]

    logger.info("Plink file: %d total samples, %d matched to input", len(file_samples), len(matched))

    dosage = G.values[:, matched_idx].astype(np.float32)  # triggers dask compute
    # NaN for missing genotypes → impute with per-variant mean
    for i in range(dosage.shape[0]):
        row = dosage[i]
        nan_mask = np.isnan(row)
        if nan_mask.any():
            row[nan_mask] = np.nanmean(row)
            dosage[i] = row

    # MAF filter on matched samples (maf >= 0.05)
    freq = np.nanmean(dosage, axis=1) / 2
    maf = np.minimum(freq, 1 - freq)
    keep = maf >= 0.05
    logger.info("After MAF filter: %d/%d variants retained", keep.sum(), len(keep))
    dosage = dosage[keep]

    return dosage, matched

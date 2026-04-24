"""
VCF loading, quality control, and dosage encoding for cis-variants.

Designed for use in Process 2 (extract_cis_variants), called per-chromosome.
"""

import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

logger = logging.getLogger(__name__)


def load_vcf_samples(vcf_path: str) -> List[str]:
    """Return all sample IDs from VCF header."""
    import cyvcf2
    vcf = cyvcf2.VCF(str(vcf_path))
    samples = list(vcf.samples)
    vcf.close()
    return samples


def extract_peak_dosages(
    vcf_path: str,
    chrom: str,
    center: int,
    L: int,
    sample_ids: List[str],
    train_sample_ids: List[str],
    min_call_rate: float = 0.95,
) -> Optional[Dict]:
    """
    Extract and QC cis-variants for a single peak.

    MAF and SNP/indel classification are stored in the returned dict so that
    downstream pipelines (ElasticNet, DiploFormer) can apply their own filters
    without re-extracting from the VCF.

    Parameters
    ----------
    vcf_path : str
        Path to tabix-indexed VCF.
    chrom : str
        Chromosome with 'chr' prefix, e.g. 'chr22'.
    center : int
        Peak center position (0-based BED coordinates).
    L : int
        Cis-window size in bp; variants extracted from [center-L//2, center+L//2].
    sample_ids : list
        All sample IDs to extract (must be present in VCF).
    train_sample_ids : list
        Training sample IDs (for MAF computation).
    min_call_rate : float
        Minimum per-variant call rate across all samples. The only filter applied
        here — MAF and snps_only are delegated to downstream pipelines.

    Returns
    -------
    dict with keys:
        'dosage'       : np.ndarray float32 (n_variants, n_samples)
        'variant_ids'  : list of str
        'sample_ids'   : list of str  (same order as dosage columns)
        'maf'          : np.ndarray float32 (n_variants,)  MAF on training samples
        'is_snp'       : np.ndarray bool    (n_variants,)  True if REF and ALT are single bases
    Returns None if 0 variants pass call-rate QC.
    """
    import cyvcf2

    start = max(0, center - L // 2)
    end = center + L // 2

    vcf = cyvcf2.VCF(str(vcf_path), samples=sample_ids)
    vcf_samples = list(vcf.samples)

    # Map VCF sample order to requested sample_ids order
    vcf_sample_set = set(vcf_samples)
    matched_samples = [s for s in sample_ids if s in vcf_sample_set]
    vcf_to_out = [vcf_samples.index(s) for s in matched_samples]

    train_set = set(train_sample_ids)
    train_idx_in_out = [i for i, s in enumerate(matched_samples) if s in train_set]

    dosages = []
    variant_ids = []
    mafs = []
    is_snps = []

    region = f"{chrom}:{start}-{end}"
    try:
        records = vcf(region)
    except Exception as e:
        logger.warning("Failed to fetch region %s: %s", region, e)
        vcf.close()
        return None

    for variant in records:
        # Extract genotypes: shape (n_vcf_samples, 3), values -1 for missing
        gt = variant.genotype.array()
        dosage_all = (gt[:, 0] + gt[:, 1]).astype(float)
        dosage_all[dosage_all < 0] = np.nan

        # Reorder to matched_samples
        dosage = dosage_all[vcf_to_out]

        # Per-variant call rate — only filter applied at extraction time
        call_rate = np.mean(~np.isnan(dosage))
        if call_rate < min_call_rate:
            continue

        # Compute MAF on training samples (stored for downstream use)
        train_dosage = dosage[train_idx_in_out]
        valid_train = train_dosage[~np.isnan(train_dosage)]
        if len(valid_train) == 0:
            maf_val = 0.0
        else:
            freq = valid_train.mean() / 2.0
            maf_val = float(min(freq, 1.0 - freq))

        # Classify as SNP (stored for downstream use)
        is_snp = (
            len(variant.REF) == 1
            and len(variant.ALT) > 0
            and len(variant.ALT[0]) == 1
        )

        dosages.append(dosage)
        vid = f"{variant.CHROM}:{variant.POS}:{variant.REF}:{variant.ALT[0]}"
        variant_ids.append(vid)
        mafs.append(maf_val)
        is_snps.append(is_snp)

    vcf.close()

    if len(dosages) == 0:
        return None

    dosage_matrix = np.array(dosages, dtype=np.float32)

    # Mean-impute missing genotypes per variant
    for i in range(dosage_matrix.shape[0]):
        row = dosage_matrix[i]
        nan_mask = np.isnan(row)
        if nan_mask.any():
            row[nan_mask] = np.nanmean(row)
            dosage_matrix[i] = row

    return {
        "dosage":      dosage_matrix,
        "variant_ids": variant_ids,
        "sample_ids":  matched_samples,
        "maf":         np.array(mafs,    dtype=np.float32),
        "is_snp":      np.array(is_snps, dtype=bool),
    }


def process_chromosome(
    chrom: int,
    vcf_path: str,
    filtered_peaks_path: str,
    splits_csv_path: str,
    output_dir: str,
    L: int = 49152,
    min_call_rate: float = 0.95,
) -> Dict:
    """
    Process all peaks on a single chromosome.

    Writes one .pkl file per peak to output_dir/<peak_id>.pkl.
    Returns summary statistics dict.
    """
    import pickle
    import pandas as pd

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load splits
    splits = pd.read_csv(splits_csv_path, header=None, names=["sample_id", "split"])
    train_samples = splits.loc[splits["split"] == "train", "sample_id"].tolist()
    all_samples = splits["sample_id"].tolist()

    # Get VCF samples (subset to our 100 individuals)
    vcf_samples = load_vcf_samples(vcf_path)
    vcf_sample_set = set(vcf_samples)
    sample_ids = [s for s in all_samples if s in vcf_sample_set]
    train_sample_ids = [s for s in train_samples if s in vcf_sample_set]
    logger.info("chr%s: %d samples in VCF, %d train", chrom, len(sample_ids), len(train_sample_ids))

    # Load filtered peaks for this chromosome
    peaks = pd.read_csv(
        filtered_peaks_path, sep="\t", comment="#",
        header=None,
        names=["chr", "pos_left", "pos_right", "peak_id", "gc",
               "peak_height", "p_caqtl", "pmr", "p_eqtl_coloc"],
    )
    chr_peaks = peaks[peaks["chr"].astype(str) == str(chrom)].copy()
    chr_peaks["center"] = (chr_peaks["pos_left"] + chr_peaks["pos_right"]) // 2
    logger.info("chr%s: %d peaks to process", chrom, len(chr_peaks))

    vcf_chrom = f"chr{chrom}"
    n_variants_list = []
    n_skipped = 0

    for _, row in chr_peaks.iterrows():
        peak_id = int(row["peak_id"])
        center = int(row["center"])

        result = extract_peak_dosages(
            vcf_path=vcf_path,
            chrom=vcf_chrom,
            center=center,
            L=L,
            sample_ids=sample_ids,
            train_sample_ids=train_sample_ids,
            min_call_rate=min_call_rate,
        )

        if result is None:
            n_skipped += 1
            n_variants_list.append(0)
            # Write empty pkl so downstream can detect no-variant peaks
            pkl_path = output_dir / f"{peak_id}.pkl"
            with open(pkl_path, "wb") as f:
                pickle.dump({"dosage": np.zeros((0, len(sample_ids)), dtype=np.float32),
                             "variant_ids": [], "sample_ids": sample_ids,
                             "maf": np.zeros(0, dtype=np.float32),
                             "is_snp": np.zeros(0, dtype=bool)}, f)
        else:
            n_v = result["dosage"].shape[0]
            n_variants_list.append(n_v)
            pkl_path = output_dir / f"{peak_id}.pkl"
            with open(pkl_path, "wb") as f:
                pickle.dump(result, f, protocol=4)

    n_variants_arr = np.array(n_variants_list)
    summary = {
        "chrom": chrom,
        "n_peaks": len(chr_peaks),
        "n_peaks_with_variants": int((n_variants_arr > 0).sum()),
        "n_peaks_no_variants": n_skipped,
        "mean_variants": float(np.mean(n_variants_arr[n_variants_arr > 0])) if (n_variants_arr > 0).any() else 0.0,
        "median_variants": float(np.median(n_variants_arr[n_variants_arr > 0])) if (n_variants_arr > 0).any() else 0.0,
        "min_variants": int(n_variants_arr[n_variants_arr > 0].min()) if (n_variants_arr > 0).any() else 0,
        "max_variants": int(n_variants_arr.max()) if len(n_variants_arr) > 0 else 0,
    }
    logger.info(
        "chr%s done: %d peaks, %d with variants. variants/peak: mean=%.1f median=%.1f min=%d max=%d",
        chrom, summary["n_peaks"], summary["n_peaks_with_variants"],
        summary["mean_variants"], summary["median_variants"],
        summary["min_variants"], summary["max_variants"],
    )
    return summary

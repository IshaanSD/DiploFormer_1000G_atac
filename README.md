# DiploFormer 1000G ATAC

Nextflow pipeline for personalized chromatin accessibility prediction from
cis-genotypes for 100 LCL individuals from the 1000 Genomes GBR cohort.

Predicts RINT-normalized log-FPKM ATAC-seq accessibility using ElasticNet
regularized linear regression (following a PrediXcan-style workflow), and
builds GenVarLoader (GVL) haplotype sequence datasets for DiploFormer finetuning.

---

## Three-Pipeline Architecture

The workflow is split into three independent Nextflow pipelines:

```
┌──────────────────────────────────────────────────────────────────────────┐
│  preprocess.nf  (run once)                                               │
│                                                                          │
│  peaks.bed ──► [P1] filter_peaks                                         │
│                         │                                                │
│                         ├──► [P2] extract_cis_variants × 22 chroms      │
│                         │          ↓                                     │
│                         │    cis_variants/L{L}_enformer_filter_{T/F}/   │
│                         │                                                │
│                         └──► [P3] preprocess_phenotype                   │
│                                    ↓                                     │
│                               phenotypes/resid_pcs_{N}_resid_gtpcs_{N}/ │
└──────────────────────────────────────────────────────────────────────────┘
              │                              │
              ▼                              ▼
┌─────────────────────────┐   ┌──────────────────────────────────────────────┐
│  enet.nf                │   │  diploformer.nf                              │
│                         │   │                                              │
│  [P4] fit_elasticnet    │   │  [P5]   prepare_diploformer_inputs           │
│         ↓               │   │           ↓                                  │
│  results/{run_name}/    │   │  [P5.5] prepare_training_inputs             │
│    heritability_        │   │    ← reads any heritability_buckets.tsv     │
│    buckets.tsv          │   │    (--hsq_buckets full path)                │
└─────────────────────────┘   │           ↓                                  │
                              │  [P6]   train_diploformer × train_type       │
                              │           ↓                                  │
                              │  diploformer_gvl/{run_name}/models/          │
                              └──────────────────────────────────────────────┘
```

**Why three pipelines?**  
`preprocess.nf` is the expensive step (22 × 8 h chromosome jobs). Splitting it
out means you can re-run ElasticNet with different regularization settings, or
re-run DiploFormer GVL prep with a different MAF filter, without re-extracting
cis-variants from the VCFs. Results from different configurations land in
separate, named output directories so nothing overwrites anything.

`enet.nf` and `diploformer.nf` can be run **simultaneously** — each pipeline
runs from its own session directory (`.nf_sessions/`) so their Nextflow caches
don't conflict.

The output directories are automatically namespaced by the parameters that
determine their content:

| Output | Namespaced by |
|--------|---------------|
| `cis_variants/{name}/` | `L` and `enformer_filter` |
| `phenotypes/{name}/` | `resid_pcs` and `resid_gtpcs` |
| `results/{name}/` | `enet_run_name` |
| `diploformer_gvl/{name}/` | `gvl_run_name` |

---

## Quick Start

```bash
# 1. Run shared preprocessing (once per L / enformer_filter / resid_pcs combination)
bash run_preprocess.sh

# 2. Fit ElasticNet
bash run_enet.sh

# 3. Build GVL datasets + train DiploFormer
bash run_diploformer.sh
```

All scripts default to the `slurm` profile. Pass `local` as the first argument
for testing, or any Nextflow param overrides after that.

---

## Pipeline Details

### `preprocess.nf` — Shared Preprocessing

Runs once. Produces the cis-variant pkl files and normalized phenotype matrices
consumed by both `enet.nf` and `diploformer.nf`.

#### P1 · `filter_peaks`

Reads `peaks_bed` and optionally restricts peaks to those whose center falls
within Enformer training intervals. Writes `filtered_peaks.bed`.

#### P2 · `extract_cis_variants` (× 22 chromosomes, parallel)

For each chromosome, opens the phased WGS VCF and extracts all variants within
`±L/2` bp of each peak center. Only a call-rate filter (`min_call_rate`) is
applied at extraction time. MAF and SNP/indel classification are **stored** in
the pkl file so that `enet.nf` and `diploformer.nf` can apply their own
independent filters without re-extracting from the VCF.

Each pkl contains:
- `dosage` — float32 array `(n_variants, n_samples)`, mean-imputed
- `variant_ids` — list of `chr:pos:ref:alt` strings
- `sample_ids` — sample order matching dosage columns
- `maf` — float32 array `(n_variants,)`, computed on training samples
- `is_snp` — bool array `(n_variants,)`, True if REF and ALT are single bases

Output directory: `cis_variants/L{L}_enformer_filter_{true|false}/`

#### P3 · `preprocess_phenotype`

Applies a strict train-only preprocessing pipeline to the log-FPKM matrix:

1. **Load & align** — subset log_fpkm to filtered peaks and splits.csv samples.
2. **Genetic PC residualization** (`resid_gtpcs > 0`) — PCA on genome-wide
   training genotypes; regress training-derived PCs from both train and test.
   Requires `plink_bfile`.
3. **ATAC PC residualization** (`resid_pcs > 0`) — PCA on the training ATAC
   matrix; regress training-derived PCs from both splits.
4. **RINT normalization** — rank-inverse normal transform using Blom offset
   Φ⁻¹((rank − 3/8)/(n + 1/4)). Training ranks only; test samples mapped
   through the training empirical CDF by interpolation.

Output directory: `phenotypes/resid_pcs_{N}_resid_gtpcs_{N}/`  
Outputs: `train_normalized.pkl`, `test_normalized.pkl`, `preprocessor.pkl`

The fitted `preprocessor.pkl` is importable by the Enformer finetuning pipeline
so new samples can be normalized without refitting.

---

### `enet.nf` — ElasticNet Fitting

Reads `cis_variants/` and `phenotypes/` from `workDir` by absolute path.
Results go to `results/{enet_run_name}/`.

#### P4 · `fit_elasticnet`

For each peak (joblib-parallel across all peaks):
1. Load `cis_variants/{name}/{peak_id}.pkl`.
2. Apply `min_maf` and `snps_only` filters using the stored `maf` / `is_snp` arrays.
3. Align sample order between dosage matrix and phenotype vectors (VCF may have
   fewer samples than splits.csv; intersection is used).
4. Run 5-fold CV over a log-spaced alpha grid, selecting alpha by **mean
   Pearson r** across folds. StandardScaler is fit inside each fold.
5. Refit on all training samples with the selected alpha.
6. Evaluate on held-out test samples: Pearson r, R².
7. Compute `h2_enet = Σβ²` — valid because genotypes are standardized and
   `Var(y_RINT) ≈ 1`.

Outputs in `results/{enet_run_name}/`:
- `elasticnet_summary.tsv` — one row per peak (see column reference below)
- `heritability_buckets.tsv` — peak → CV R² → bucket
- `test_predictions/{peak_id}.npy` — test set predictions
- `models/{peak_id}.joblib` — fitted `Pipeline(StandardScaler, ElasticNet)`
- `figures/` — distribution and scatter plots

---

### `diploformer.nf` — DiploFormer GVL Preparation and Training

Reads `phenotypes/` and `filtered_peaks.bed` from `workDir` by absolute path.
Results go to `diploformer_gvl/{gvl_run_name}/`.

#### P5 · `prepare_diploformer_inputs`

1. **Export inputs** — merges train + test normalized pkl matrices and writes:
   - `processed_expression.tsv` — GEUVADiS-format expression file  
     (`TargetID, Gene_Symbol, Chr, Coord, sample1, sample2, ...`)
   - `peaks_gvl.bed` — 4-column BED (chr-prefixed, name = peak_id)
2. **VCF filtering** (if `min_maf_gvl > 0` or `snps_only_gvl = true`) —
   runs `bcftools view -q {min_maf_gvl}:minor [--type snps]` on each of the
   22 chromosome VCFs to produce filtered copies.
3. **Build GVL datasets** — runs `make_gvl_haps.py` to write one GVL
   sub-dataset per chromosome to `gvl/`.

Outputs in `diploformer_gvl/{gvl_run_name}/`:
- `processed_expression.tsv`
- `peaks_gvl.bed`
- `gvl/chr{N}/` — per-chromosome GVL haplotype sequence datasets

#### P5.5 · `prepare_training_inputs`

Prepares the inputs consumed by `finetune_multi_gene.py`:

1. **`samples_folds.csv`** — assigns train samples (test excluded) to 5 CV
   folds via KFold. Fold labels 0–4; pass `-f <fold>` to `finetune_multi_gene.py`
   to select which fold is validation.
2. **Heritability-stratified peak BED files** — reads `--hsq_buckets` (any TSV
   with `peak_id` and `hsq` columns) and writes:
   - `all_peaks.bed` — all peaks with finite hsq
   - `high_hsq_peaks.bed` — peaks with `hsq >= df_hsq_high_threshold`
   - `low_hsq_peaks.bed` — peaks with `hsq <= df_hsq_low_threshold`
   
   Up to `df_n_peaks_per_bucket` peaks are sampled per file.

The `--hsq_buckets` path can point to any source — the output of `enet.nf`,
a previous run, or a manually created file. It does not have to come from
`enet.nf` or match the current `enet_run_name`.

#### P6 · `train_diploformer` (× `df_train_types`, GPU)

Runs one SLURM GPU job per entry in `df_train_types` (comma-separated).
Each job calls `finetune_multi_gene.py` with the appropriate peak BED file:

| `train_type` | `--genes` / `--val-genes` argument |
|---|---|
| `trainall` | `--val-genes all_peaks.bed` (trains on all peaks; uses all for validation) |
| `trainhighhsq` | `--genes high_hsq_peaks.bed` |
| `trainlowhsq` | `--genes low_hsq_peaks.bed` |

Model output directory:
```
diploformer_gvl/{gvl_run_name}/models/multi_{train_type}_f{df_fold}_{df_mode}_PWL{df_pwl}_F{df_freeze}_{df_run_name}/
```

---

## Parameters Reference

All parameters live in `params.yaml` and `nextflow.config`. Override any on
the command line with `--param_name value`.

### Shared paths

| Parameter | Default | Description |
|-----------|---------|-------------|
| `workDir` | project dir | Root directory for all outputs |
| `vcf_dir` | 1000G WGS dir | Directory with `1kGP_high_coverage_Illumina.chr*.vcf.gz` |
| `peaks_bed` | 1000G ATAC | Peak BED file with columns `#Chr Pos_Left Pos_Right Peak GC Peak_Height P_caQTL PMR P_eQTL_Coloc` |
| `log_fpkm` | 1000G ATAC | Log-FPKM matrix: rows = peak IDs, columns = sample IDs |
| `splits_csv` | project dir | Two-column CSV `sample_id, train\|test` (80/20 split) |
| `plink_bfile` | 1000G plink | PLINK bfile prefix (required only if `resid_gtpcs > 0`) |
| `diploformer_dir` | DiploFormer repo | Path to DiploFormer repo (for `make_gvl_haps.py` and `finetune_multi_gene.py`) |

### `preprocess.nf` — Enformer filter

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enformer_filter` | `true` | Restrict peaks to Enformer training intervals |
| `enformer_intervals` | train intervals TSV | 3-column TSV: `chr start end`, no header |

**Effect on output path:** `cis_variants/L{L}_enformer_filter_{true|false}/`

### `preprocess.nf` — Variant extraction

| Parameter | Default | Description |
|-----------|---------|-------------|
| `L` | `49152` | Cis-window size in bp; variants extracted within ±L/2 of peak center |
| `min_call_rate` | `0.95` | Per-variant call rate threshold across all samples |

**Effect on output path:** `cis_variants/L{L}_enformer_filter_{true|false}/`  
MAF and snps_only are **not** applied here; they are stored per variant.

### `preprocess.nf` — Preprocessing

| Parameter | Default | Description |
|-----------|---------|-------------|
| `resid_pcs` | `16` | ATAC expression PCs to residualize. `0` = skip. |
| `resid_gtpcs` | `0` | Genetic PCs to residualize. `0` = skip. Requires `plink_bfile`. |

**Effect on output path:** `phenotypes/resid_pcs_{N}_resid_gtpcs_{N}/`  
`enet.nf` and `diploformer.nf` must be run with matching values to read the
correct phenotype directory.

### `enet.nf` — ElasticNet

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enet_run_name` | `"default"` | Output subdirectory: `results/{enet_run_name}/` |
| `min_maf` | `0.01` | MAF threshold applied to each peak's cis-variants before fitting |
| `snps_only` | `false` | If `true`, restrict to SNPs (skip indels and SVs) |
| `l1_ratio` | `0.5` | L1/L2 mixing (0 = Ridge, 1 = Lasso) |
| `alpha_min` | `0.001` | Minimum regularization strength in log-spaced grid |
| `alpha_max` | `10` | Maximum regularization strength |
| `n_alphas` | `20` | Number of alpha grid points |
| `n_folds` | `5` | CV folds for alpha selection |
| `random_seed` | `42` | Seed for fold assignments and ElasticNet |
| `n_jobs` | `64` | Joblib parallelism (should match SLURM `--cpus-per-task`) |

### `diploformer.nf` — GVL preparation (P5)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `gvl_run_name` | `"default"` | Output subdirectory: `diploformer_gvl/{gvl_run_name}/` |
| `min_maf_gvl` | `0` | MAF filter via `bcftools view -q N:minor` before GVL build. `0` = no filter |
| `snps_only_gvl` | `false` | If `true`, pass `--type snps` to bcftools (SNPs only) |
| `L_gvl` | `49152` | Sequence length for GVL windows passed to `make_gvl_haps.py -L` |
| `ref_fasta` | hg38 per-chr | Reference FASTA path; `<CHR>` is replaced by the chromosome name |

### `diploformer.nf` — Training inputs (P5.5)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `hsq_buckets` | `results/default/heritability_buckets.tsv` | Full path to any TSV with `peak_id` and `hsq` columns |
| `df_n_folds` | `5` | CV folds for sample assignment in `samples_folds.csv` |
| `df_n_peaks_per_bucket` | `1000` | Max peaks sampled per BED file (all / high / low) |
| `df_hsq_high_threshold` | `0.1` | `hsq >= threshold` → high-h² bucket |
| `df_hsq_low_threshold` | `0.05` | `hsq <= threshold` → low-h² bucket |

### `diploformer.nf` — DiploFormer training (P6)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `df_run_name` | `"r1"` | Run label embedded in the model output directory name |
| `df_train_types` | `"trainall,trainhighhsq,trainlowhsq"` | Comma-separated list; one GPU job per type |
| `df_fold` | `"1"` | Which fold (0–4) is the validation set |
| `df_mode` | `"HapEmb1"` | Model architecture mode passed to `finetune_multi_gene.py -m` |
| `df_freeze` | `1` | Number of Enformer trunk layers to freeze (`-F`) |
| `df_pwl` | `1` | Pairwise loss lambda (`--pairwise-loss-lambda`) |
| `df_epochs` | `50` | Max training epochs (`-E`) |
| `df_batch_size` | `8` | Batch size (`-B`) |
| `df_lr` | `"5e-6"` | Trunk learning rate (`-L`) |
| `df_head_lr` | `"1e-5"` | Head learning rate (`--head-lr`) |
| `df_accum` | `8` | Gradient accumulation steps (`--accum`) |
| `df_epoch_size` | `1920` | Optimizer steps per epoch (`--epoch-size`) |

---

## Output Directory Structure

```
DiploFormer_1000G_atac/
├── filtered_peaks.bed
│
├── cis_variants/
│   └── L49152_enformer_filter_true/        ← namespaced by L + enformer_filter
│       ├── 1001.pkl
│       └── ...
│
├── phenotypes/
│   └── resid_pcs_16_resid_gtpcs_0/         ← namespaced by resid_pcs + resid_gtpcs
│       ├── train_normalized.pkl
│       ├── test_normalized.pkl
│       └── preprocessor.pkl
│
├── results/
│   └── default/                            ← enet_run_name
│       ├── elasticnet_summary.tsv
│       ├── heritability_buckets.tsv
│       ├── test_predictions/<peak_id>.npy
│       ├── models/<peak_id>.joblib
│       └── figures/
│
├── diploformer_gvl/
│   └── default/                            ← gvl_run_name
│       ├── processed_expression.tsv
│       ├── peaks_gvl.bed
│       ├── gvl/
│       │   ├── chr1/
│       │   └── ...
│       ├── training_inputs/
│       │   ├── samples_folds.csv
│       │   ├── all_peaks.bed
│       │   ├── high_hsq_peaks.bed
│       │   └── low_hsq_peaks.bed
│       └── models/
│           ├── multi_trainall_f1_HapEmb1_PWL1_F1_r1/
│           ├── multi_trainhighhsq_f1_HapEmb1_PWL1_F1_r1/
│           └── multi_trainlowhsq_f1_HapEmb1_PWL1_F1_r1/
│
├── logs/
│   ├── enet_20260420_185456.log
│   └── diploformer_20260420_193000.log
│
└── .nf_sessions/
    ├── preprocess/    ← isolated Nextflow session cache for preprocess.nf
    ├── enet/          ← isolated Nextflow session cache for enet.nf
    └── diploformer/   ← isolated Nextflow session cache for diploformer.nf
```

### `elasticnet_summary.tsv` columns

| Column | Description |
|--------|-------------|
| `peak_id` | Integer peak identifier |
| `chr` | Chromosome |
| `center` | Peak center position |
| `P_caQTL` | caQTL p-value |
| `P_eQTL_Coloc` | eQTL colocalisation p-value |
| `selected_alpha` | Regularization strength chosen by 5-fold CV Pearson r |
| `n_variants` | Cis-variants passing MAF/snps_only filter |
| `n_nonzero_coef` | Non-zero ElasticNet coefficients |
| `h2_enet` | Σβ² (valid proxy for cis-heritability; genotypes standardized, Var(y) ≈ 1) |
| `cv_pearsonr` | Mean Pearson r across CV folds (alpha selection metric) |
| `hsq` | Cross-validated R² (heritability bucket assignment) |
| `test_pearsonr` | Pearson r on 20 held-out test samples |
| `test_r2` | R² on test samples |

### Heritability buckets (assigned from `hsq`)

| Bucket | CV R² range |
|--------|-------------|
| `near_zero` | < 0.1 |
| `low` | [0.1, 0.2) |
| `medium` | [0.2, 0.3) |
| `unassigned` | [0.3, 0.4) |
| `high` | ≥ 0.4 |

---

## Example Runs

### Running ElasticNet with different configs

```bash
# Default run (resid_pcs=16, min_maf=0.01)
bash run_enet.sh

# Different L1 ratio, separate output directory
bash run_enet.sh slurm --l1_ratio 0.9 --enet_run_name l1r0.9

# Stricter MAF filter
bash run_enet.sh slurm --min_maf 0.05 --enet_run_name maf05

# resid_pcs=0 (must match the preprocess.nf run that produced phenotypes/resid_pcs_0_resid_gtpcs_0/)
bash run_enet.sh slurm --resid_pcs 0 --enet_run_name resid_pcs0
```

Results land in separate `results/{enet_run_name}/` directories.
The expensive P2 cis-variant extraction is **not** rerun across any of these.

---

### Running DiploFormer training

```bash
# GVL + training with default params (uses heritability from results/old_results/)
bash run_diploformer.sh

# Use heritability from a different enet run
bash run_diploformer.sh slurm \
    --hsq_buckets /path/to/results/l1r0.9/heritability_buckets.tsv \
    --gvl_run_name l1r0.9_gvl

# Train only high-hsq and all peaks (skip low), different epoch size
bash run_diploformer.sh slurm \
    --df_train_types trainall,trainhighhsq \
    --df_epoch_size 960 \
    --df_run_name r2
```

`enet.nf` and `diploformer.nf` can run **simultaneously** — each pipeline uses
its own session directory under `.nf_sessions/` so their Nextflow caches don't
conflict.

---

### Running ElasticNet and DiploFormer in parallel

```bash
mkdir -p logs
nohup bash run_enet.sh slurm > logs/enet_$(date +%Y%m%d_%H%M%S).log 2>&1 &
nohup bash run_diploformer.sh slurm > logs/diploformer_$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

---

## Using the Preprocessor on New Data

The fitted `preprocessor.pkl` is serializable and importable so new samples
can be normalized using training-derived parameters without refitting.

```python
import joblib
import pandas as pd

pp = joblib.load("phenotypes/resid_pcs_16_resid_gtpcs_0/preprocessor.pkl")

# new_df: pd.DataFrame, shape (n_peaks, n_new_samples)
test_resid = pp["genetic_pc"].transform(new_df)
test_resid = pp["atac_pc"].transform(test_resid)
test_norm  = pp["rint"].transform_test(test_resid)
```

---

## SLURM Resources

| Process | CPUs | Memory | Time | Queue |
|---------|------|--------|------|-------|
| P1 `filter_peaks` | 2 | 4 GB | 1 h | shared |
| P2 `extract_cis_variants` (× 22) | 4 | 10 GB | 3 h | shared |
| P3 `preprocess_phenotype` | 8 | 32 GB | 2 h | shared |
| P4 `fit_elasticnet` | 64 | 128 GB | 24 h | shared |
| P5 `prepare_diploformer_inputs` | 8 | 64 GB | 12 h | shared |
| P5.5 `prepare_training_inputs` | 2 | 8 GB | 30 min | shared |
| P6 `train_diploformer` (× train_type) | 4 | 32 GB | 48 h | gpu-shared |

All jobs run under `--account=ddp412`.

---

## Code Structure

```
src/diploformer/
├── preprocessing.py      # GeneticPCResidualizer, ATACPCResidualizer, RINTNormalizer
├── variants.py           # VCF loading, QC, dosage encoding (stores maf + is_snp per variant)
├── utils/
│   └── modeling.py       # CV Pearson-r alpha selection, evaluate_predictions,
│                         # assign_heritability_bucket
└── workflows/
    └── elasticnet.py     # fit_one_peak, run_elasticnet_workflow, plots

bin/
├── filter_peaks.py           # P1 script
├── extract_cis_variants.py   # P2 script
├── preprocess_phenotype.py   # P3 script
├── fit_elasticnet.py         # P4 script
├── export_gvl_inputs.py      # P5 helper: writes expression TSV and peaks BED
└── prepare_training_inputs.py # P5.5 script
```

---

## Dependencies

Python dependencies are managed with [pixi](https://pixi.sh). See `pixi.toml`.

| Package | Purpose |
|---------|---------|
| `cyvcf2` | Fast VCF iteration with tabix region queries |
| `numpy`, `pandas`, `scipy`, `scikit-learn` | Core data science |
| `joblib` | Parallel fitting and model serialization |
| `matplotlib` | Plots |
| `tqdm` | Progress bars |
| `pandas-plink` | PLINK binary files (only if `resid_gtpcs > 0`) |
| `genvarloader` | GVL dataset construction (DiploFormer env) |
| Nextflow ≥ 22.10 | Pipeline orchestration |
| `bcftools` | VCF filtering in `diploformer.nf` |

```bash
# Install pixi (one-time)
curl -fsSL https://pixi.sh/install.sh | bash

# Install the project environment
pixi install

# Or just run — run_preprocess.sh installs automatically
bash run_preprocess.sh
```

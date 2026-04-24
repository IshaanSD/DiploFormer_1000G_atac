#!/bin/bash
#SBATCH --job-name=grm_missingness
#SBATCH --account=ddp412
#SBATCH --partition=shared
#SBATCH --qos=shared-normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=logs/grm_missingness_%j.out
#SBATCH --error=logs/grm_missingness_%j.err

set -euo pipefail

PLINK2=/home/i3gupta/tools/plink2
WORKDIR=/expanse/lustre/projects/ddp412/i3gupta/data/1000G/1000G_atac
PGEN_DIR=${WORKDIR}/pgen
RESULTS=${WORKDIR}/results

# mkdir -p "${RESULTS}"

# MERGED="${PGEN_DIR}/all_chroms"

# # --- Variant missingness report ---
# echo "[$(date)] Computing variant missingness"
# ${PLINK2} \
#     --pfile "${MERGED}" \
#     --missing \
#     --threads 8 \
#     --out "${RESULTS}/missingness"

# echo "[$(date)] Missingness report written to ${RESULTS}/missingness.vmiss and .smiss"

# # --- LD pruning for GRM ---
# echo "[$(date)] LD pruning (window=50, step=5, r2=0.2)"
# ${PLINK2} \
#     --pfile "${MERGED}" \
#     --maf 0.01 \
#     --geno 0.05 \
#     --hwe 1e-6 \
#     --indep-pairwise 50 5 0.2 \
#     --threads 8 \
#     --out "${RESULTS}/ld_pruned"

# echo "[$(date)] Variants kept after LD pruning:"
# wc -l "${RESULTS}/ld_pruned.prune.in"

# # --- Compute GRM (genetic relationship matrix) ---
# echo "[$(date)] Computing GRM"
# ${PLINK2} \
#     --pfile "${MERGED}" \
#     --extract "${RESULTS}/ld_pruned.prune.in" \
#     --make-rel \
#     --threads 8 \
#     --out "${RESULTS}/grm"

# echo "[$(date)] GRM written to ${RESULTS}/grm.rel and ${RESULTS}/grm.rel.id"

# --- Plot heatmap ---
echo "[$(date)] Plotting genetic correlation heatmap"
python3 /home/i3gupta/lustre/tools/DiploFormer_1000G_atac/scripts/variants_eda/plot_heatmap.py \
    --rel "${RESULTS}/grm.rel" \
    --ids "${RESULTS}/grm.rel.id" \
    --out "${RESULTS}/genetic_correlation_heatmap.png"

echo "[$(date)] Done"

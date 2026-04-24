#!/bin/bash
#SBATCH --job-name=merge_pgen
#SBATCH --account=ddp412
#SBATCH --partition=shared
#SBATCH --qos=shared-normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/merge_pgen_%j.out
#SBATCH --error=logs/merge_pgen_%j.err

set -euo pipefail

PLINK2=/home/i3gupta/tools/plink2
WORKDIR=/expanse/lustre/projects/ddp412/i3gupta/tools/DiploFormer_1000G_atac
PGEN_DIR=${WORKDIR}/pgen

echo "[$(date)] Building merge list"

MERGE_LIST="${PGEN_DIR}/merge_list.txt"
> "${MERGE_LIST}"
for CHR in $(seq 1 22); do
    echo "${PGEN_DIR}/chr${CHR}" >> "${MERGE_LIST}"
done

echo "[$(date)] Merging all chromosomes"

${PLINK2} \
    --pmerge-list "${MERGE_LIST}" \
    --make-pgen \
    --threads 8 \
    --out "${PGEN_DIR}/all_chroms"

echo "[$(date)] Merge complete. Variant count:"
wc -l "${PGEN_DIR}/all_chroms.pvar"

echo "[$(date)] Done"

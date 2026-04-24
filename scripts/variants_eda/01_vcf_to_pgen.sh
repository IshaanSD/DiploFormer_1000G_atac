#!/bin/bash
#SBATCH --job-name=vcf_to_pgen
#SBATCH --account=ddp412
#SBATCH --partition=shared
#SBATCH --qos=shared-normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=04:00:00
#SBATCH --output=logs/vcf_to_pgen_%A_%a.out
#SBATCH --error=logs/vcf_to_pgen_%A_%a.err

set -euo pipefail

PLINK2=/home/i3gupta/tools/plink2
VCF_DIR=/home/i3gupta/lustre/data/1000G/1000G_wgs/phased_wgs
SAMPLES=/home/i3gupta/lustre/data/1000G/1000G_atac/samples.txt
WORKDIR=/home/i3gupta/lustre/data/1000G/1000G_atac/
PGEN_DIR=${WORKDIR}/pgen

for CHR in {1..22}; do
VCF="${VCF_DIR}/1kGP_high_coverage_Illumina.chr${CHR}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
OUT="${PGEN_DIR}/chr${CHR}"

mkdir -p "${PGEN_DIR}"

echo "[$(date)] Converting chr${CHR} VCF to pgen"

${PLINK2} \
    --vcf "${VCF}" \
    --keep "${SAMPLES}" \
    --max-alleles 2 \
    --vcf-half-call missing \
    --make-pgen \
    --threads 4 \
    --out "${OUT}"

${PLINK2} \
    --vcf "${VCF}" \
    --keep "${SAMPLES}" \
    --max-alleles 2 \
    --vcf-half-call missing \
    --recode vcf \
    --threads 4 \
    --out "${OUT}"

echo "[$(date)] Done chr${CHR}"
done
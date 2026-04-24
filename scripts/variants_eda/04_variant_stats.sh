#!/bin/bash
#SBATCH --job-name=variant_stats
#SBATCH --account=ddp412
#SBATCH --partition=shared
#SBATCH --qos=shared-normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/variant_stats_%j.out
#SBATCH --error=logs/variant_stats_%j.err

set -euo pipefail

BCFTOOLS=/home/i3gupta/tools/bcftools/bcftools
VCF_DIR=/home/i3gupta/lustre/data/1000G/1000G_wgs/phased_wgs
SAMPLES=/home/i3gupta/lustre/data/1000G/1000G_atac/intersection_samples.txt
WORKDIR=/home/i3gupta/lustre/data/1000G/1000G_atac
RESULTS=${WORKDIR}/results

mkdir -p "${RESULTS}"

COUNTS_FILE="${RESULTS}/variant_counts.txt"
INDEL_LENGTHS="${RESULTS}/indel_lengths.txt"

echo "CHR SNPs INDELs CNVs_SVs" > "${COUNTS_FILE}"
> "${INDEL_LENGTHS}"

for CHR in $(seq 1 22); do
    VCF="${WORKDIR}/pgen/chr${CHR}.vcf"
    echo "[$(date)] Processing chr${CHR}"

    # Count SNPs (both REF and ALT are single nucleotides, no symbolic alleles)
    SNPS=$(${BCFTOOLS} view -s "$(paste -s -d',' ${SAMPLES})" \
        --type snps --max-alleles 2 --min-alleles 2 \
        "${VCF}" 2>/dev/null | grep -v "^#" | wc -l)

    # Count indels (insertion or deletion, non-symbolic)
    INDELS=$(${BCFTOOLS} view -s "$(paste -s -d',' ${SAMPLES})" \
        --type indels --max-alleles 2 --min-alleles 2 \
        "${VCF}" 2>/dev/null | grep -v "^#" | wc -l)

    # Count SVs/CNVs (symbolic alleles: <DEL>, <DUP>, <INV>, <CNV>, <INS:ME:...>, etc.)
    CNVS=$(${BCFTOOLS} view -s "$(paste -s -d',' ${SAMPLES})" \
        "${VCF}" 2>/dev/null | grep -v "^#" | \
        awk '$5 ~ /^</' | wc -l)

    echo "chr${CHR} ${SNPS} ${INDELS} ${CNVS}" >> "${COUNTS_FILE}"

    # Extract indel lengths (REF length - ALT length, skip symbolic)
    ${BCFTOOLS} view -s "$(paste -s -d',' ${SAMPLES})" \
        --type indels --max-alleles 2 --min-alleles 2 \
        "${VCF}" 2>/dev/null | grep -v "^#" | \
        awk '{
            ref=length($4); alt=length($5);
            print alt - ref
        }' >> "${INDEL_LENGTHS}"

    echo "[$(date)] chr${CHR}: SNPs=${SNPS}, INDELs=${INDELS}, SVs/CNVs=${CNVS}"
done

# Print genome-wide totals
echo "" >> "${COUNTS_FILE}"
echo "TOTAL $(awk 'NR>1 && NF==4 {s+=$2; i+=$3; c+=$4} END {print s, i, c}' ${COUNTS_FILE})" >> "${COUNTS_FILE}"

echo "[$(date)] Variant counts written to ${COUNTS_FILE}"
echo "[$(date)] Indel lengths written to ${INDEL_LENGTHS}"
cat "${COUNTS_FILE}"

# Plot indel length histogram
echo "[$(date)] Plotting indel length histogram"
python3 /home/i3gupta/lustre/tools/DiploFormer_1000G_atac/scripts/variants_eda/plot_indel_histogram.py \
    --lengths "${INDEL_LENGTHS}" \
    --out "${RESULTS}/indel_length_histogram.png"

echo "[$(date)] Done"

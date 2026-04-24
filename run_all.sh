#!/bin/bash
# Submit all jobs in dependency order.
# Usage: bash run_all.sh

set -euo pipefail

WORKDIR=/expanse/lustre/projects/ddp412/i3gupta/tools/DiploFormer_1000G_atac
cd "${WORKDIR}"

echo "=== Submitting 1000G pgen pipeline ==="

# Step 1: convert per-chromosome VCFs to pgen (array 1-22)
JID1=$(sbatch --parsable 01_vcf_to_pgen.sh)
echo "Step 1 (vcf_to_pgen array): job ${JID1}"

# Step 2: merge all per-chromosome pgens (wait for all array tasks)
JID2=$(sbatch --parsable --dependency=afterok:${JID1} 02_merge_pgen.sh)
echo "Step 2 (merge_pgen): job ${JID2}"

# Step 3: GRM + missingness (wait for merge)
JID3=$(sbatch --parsable --dependency=afterok:${JID2} 03_grm_missingness.sh)
echo "Step 3 (grm_missingness): job ${JID3}"

# Step 4: variant stats (SNPs/indels/CNVs + indel histogram) — runs in parallel with step 3
JID4=$(sbatch --parsable --dependency=afterok:${JID2} 04_variant_stats.sh)
echo "Step 4 (variant_stats): job ${JID4}"

echo ""
echo "All jobs submitted. Monitor with:"
echo "  squeue -u \$(whoami)"
echo ""
echo "Expected outputs in results/:"
echo "  missingness.vmiss            — per-variant missingness"
echo "  missingness.smiss            — per-sample missingness"
echo "  grm.rel / grm.rel.id         — genetic relationship matrix"
echo "  genetic_correlation_heatmap.png"
echo "  variant_counts.txt           — SNP/indel/CNV counts per chromosome + totals"
echo "  indel_lengths.txt            — raw indel length deltas"
echo "  indel_length_histogram.png"

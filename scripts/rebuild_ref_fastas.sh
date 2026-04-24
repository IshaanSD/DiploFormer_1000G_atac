#!/usr/bin/env bash
# Split GCA_000001405.15_GRCh38_no_alt_analysis_set.fna into per-chromosome
# fasta files for chr1-chr22, replacing existing chr${N}.fasta / .fai / .gvl.
#
# Usage: bash scripts/rebuild_ref_fastas.sh

set -euo pipefail

GCA="/home/i3gupta/lustre/data/reference_genomes/hg38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
REFDIR="/home/i3gupta/lustre/data/reference_genomes/hg38"

# Build a samtools-compatible .fai for a single-sequence fasta
build_fai() {
    local fasta="$1"
    awk '
    /^>/ {
        name = substr($1, 2)
        offset += length($0) + 1   # header line bytes + newline
        first = offset
        len = 0; lbases = 0; lbytes = 0; nlines = 0
        next
    }
    {
        nlines++
        if (nlines == 1) { lbases = length($0); lbytes = length($0) + 1 }
        len += length($0)
        offset += length($0) + 1
    }
    END { print name "\t" len "\t" first "\t" lbases "\t" lbytes }
    ' "$fasta" > "${fasta}.fai"
}

for CHR in $(seq 1 22) X Y M; do
    CHROM="chr${CHR}"
    OUT="${REFDIR}/${CHROM}.fasta"

    echo -n "  ${CHROM}: extracting ... "

    # Extract the chromosome: clean ">chrN" header, then sequence lines until next ">"
    awk -v chrom="${CHROM}" '
        /^>/ { printing = ($0 ~ "^>" chrom "( |$)"); if (printing) print ">" chrom; next }
        printing { print }
    ' "${GCA}" > "${OUT}"

    echo -n "indexing ... "
    build_fai "${OUT}"

    # Remove stale .gvl so GenVarLoader rebuilds on next use
    [[ -f "${OUT}.gvl" ]] && rm "${OUT}.gvl"

    NBASES=$(awk 'NR==1{print $2}' "${OUT}.fai")
    echo "done  (${NBASES} bp)"
done

echo "All chromosomes written."

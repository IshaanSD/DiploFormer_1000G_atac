#!/usr/bin/env python
"""
Split GCA_000001405.15_GRCh38_no_alt_analysis_set.fna into per-chromosome
fasta files, replacing the existing chr${N}.fasta files in the reference dir.

Also removes stale .gvl index files so GenVarLoader rebuilds them on next use.

Usage:
    pixi run --manifest-path ~/lustre/tools/DiploFormer_1000G_atac/pixi.toml \
        python scripts/rebuild_ref_fastas.py
"""

from pathlib import Path
import pysam

GCA = Path("/home/i3gupta/lustre/data/reference_genomes/hg38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna")
REFDIR = Path("/home/i3gupta/lustre/data/reference_genomes/hg38")
CHROMS = [f"chr{i}" for i in range(1, 23)]
LINE_WIDTH = 60

print(f"Source: {GCA}", flush=True)
fa = pysam.FastaFile(str(GCA))
available = set(fa.references)

for chrom in CHROMS:
    if chrom not in available:
        print(f"  WARNING: {chrom} not in GCA reference — skipping", flush=True)
        continue

    out_fasta = REFDIR / f"{chrom}.fasta"
    out_fai   = REFDIR / f"{chrom}.fasta.fai"
    out_gvl   = REFDIR / f"{chrom}.fasta.gvl"

    print(f"Writing {out_fasta} ...", end=" ", flush=True)
    seq = fa.fetch(chrom)

    with open(out_fasta, "w") as fh:
        fh.write(f">{chrom}\n")
        for i in range(0, len(seq), LINE_WIDTH):
            fh.write(seq[i : i + LINE_WIDTH] + "\n")

    # Rebuild .fai index
    pysam.faidx(str(out_fasta))

    # Remove stale .gvl so GenVarLoader rebuilds it on next use
    if out_gvl.exists():
        out_gvl.unlink()
        print(f"  (removed stale .gvl)", end=" ", flush=True)

    print(f"done  ({len(seq):,} bp)", flush=True)

print("All chromosomes written.", flush=True)

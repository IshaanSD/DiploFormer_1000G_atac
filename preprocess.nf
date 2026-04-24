#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * DiploFormer 1000G ATAC – Preprocessing Pipeline
 *
 * Shared preprocessing that must run once before enet.nf or diploformer.nf.
 *
 * Process topology:
 *   P0 filter_and_convert_vcf (×22) ─►  P2 extract_cis_variants (×22)
 *   P1 filter_peaks                 ─►  P2 extract_cis_variants
 *                                   ─►  P3 preprocess_phenotype
 *
 * P0 filters raw 1kGP WGS VCFs to the splits.csv sample list, keeps only
 * biallelic sites, converts half calls to missing, and emits both PGEN
 * (for GVL downstream) and bgzip+tabix'd VCF (for cis-variant extraction).
 *
 * Outputs:
 *   ${filtered_vcf_dir}/chr${N}.{pgen,psam,pvar,vcf.gz,vcf.gz.tbi}
 *   ${workDir}/filtered_peaks.bed
 *   ${workDir}/cis_variants/L${L}_enformer_filter_${enformer_filter}/<peak_id>.pkl
 *   ${workDir}/phenotypes/resid_pcs_${resid_pcs}_resid_gtpcs_${resid_gtpcs}/train_normalized.pkl
 *   ${workDir}/phenotypes/resid_pcs_${resid_pcs}_resid_gtpcs_${resid_gtpcs}/test_normalized.pkl
 *   ${workDir}/phenotypes/resid_pcs_${resid_pcs}_resid_gtpcs_${resid_gtpcs}/preprocessor.pkl
 */

def binDir = "${projectDir}/bin"
def pixi   = "pixi run --manifest-path ${projectDir}/pixi.toml python"


// ═══════════════════════════════════════════════════════════
// PROCESS 0: VCF → PGEN + filtered VCF (per chromosome)
//   - Keep samples present in splits.csv
//   - --max-alleles 2 (biallelic)
//   - --vcf-half-call missing
//   - Outputs PGEN (for GVL) and bgzip+tabix'd VCF (for cyvcf2).
//     pvar keeps chr-prefixed contigs, so plink2 pgen→vcf preserves them
//     (unlike vcf→vcf, which drops the 'chr' prefix).
// ═══════════════════════════════════════════════════════════
process filter_and_convert_vcf {
    tag "chr${chrom}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    val  chrom

    output:
    val  chrom,                                  emit: chrom
    path "filter_and_convert_chr${chrom}.log",   emit: log

    script:
    def raw_vcf    = "${params.vcf_dir}/1kGP_high_coverage_Illumina.chr${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    def out_prefix = "${params.filtered_vcf_dir}/chr${chrom}"
    """
    mkdir -p ${params.filtered_vcf_dir}

    # Derive keep list from splits.csv (sample ID is first column).
    awk -F, '{print \$1}' ${params.splits_csv} > keep_samples.txt

    # Pass 1: raw VCF → PGEN with sample / biallelic / half-call filter.
    ${params.plink2} \\
        --vcf "${raw_vcf}" \\
        --keep keep_samples.txt \\
        --max-alleles 2 \\
        --vcf-half-call missing \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out "${out_prefix}" \\
        2>&1 | tee filter_and_convert_chr${chrom}.log

    # Pass 2: PGEN → VCF (chr-prefixed contigs preserved from the pvar header).
    ${params.plink2} \\
        --pfile "${out_prefix}" \\
        --recode vcf \\
        --threads ${task.cpus} \\
        --out "${out_prefix}" \\
        2>&1 | tee -a filter_and_convert_chr${chrom}.log

    # Bgzip + tabix the VCF so cyvcf2 / bcftools can random-access by region.
    bgzip -f "${out_prefix}.vcf"
    tabix -p vcf -f "${out_prefix}.vcf.gz"
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 1: Filter peaks
// ═══════════════════════════════════════════════════════════
process filter_peaks {
    tag "filter_peaks"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"
    publishDir "${params.workDir}",      mode: "copy", pattern: "filtered_peaks.bed"

    input:
    path peaks_bed

    output:
    path "filtered_peaks.bed", emit: filtered_peaks
    path "filter_peaks.log",   emit: log

    script:
    def enformer_flag = params.enformer_filter
        ? "--enformer-filter --enformer-intervals ${params.enformer_intervals}"
        : ""
    """
    ${pixi} ${binDir}/filter_peaks.py \
        --peaks ${peaks_bed} \
        --output filtered_peaks.bed \
        --log filter_peaks.log \
        ${enformer_flag}
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 2: Extract cis-variants (scattered by chromosome)
// MAF and snps_only filters are NOT applied here — stored per
// variant for downstream pipelines to apply independently.
// ═══════════════════════════════════════════════════════════
process extract_cis_variants {
    tag "chr${chrom}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    val  chrom
    path filtered_peaks

    output:
    path "chr${chrom}_done.flag", emit: done_flag
    path "chr${chrom}.log",       emit: log

    script:
    // Filtered VCF produced by filter_and_convert_vcf (same-chrom dependency wired in workflow).
    def vcf_path    = "${params.filtered_vcf_dir}/chr${chrom}.vcf.gz"
    def cis_var_dir = "${params.workDir}/cis_variants/L${params.L}_enformer_filter_${params.enformer_filter}"
    """
    mkdir -p ${cis_var_dir}
    ${pixi} ${binDir}/extract_cis_variants.py \
        --chrom ${chrom} \
        --vcf ${vcf_path} \
        --peaks ${filtered_peaks} \
        --splits ${params.splits_csv} \
        --output-dir ${cis_var_dir} \
        --log chr${chrom}.log \
        --L ${params.L} \
        --min-call-rate ${params.min_call_rate} \
        --done-flag chr${chrom}_done.flag
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 3: Preprocess phenotype (runs in parallel with P2)
// ═══════════════════════════════════════════════════════════
process preprocess_phenotype {
    tag "preprocess_phenotype"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"
    publishDir "${params.workDir}/phenotypes/resid_pcs_${params.resid_pcs}_resid_gtpcs_${params.resid_gtpcs}",
        mode: "copy", pattern: "*.pkl"

    input:
    path filtered_peaks

    output:
    path "preprocess_phenotype_done.flag", emit: done_flag
    path "preprocess_phenotype.log",       emit: log
    path "train_normalized.pkl",           emit: train_normalized
    path "test_normalized.pkl",            emit: test_normalized
    path "preprocessor.pkl",              emit: preprocessor

    script:
    def gtpcs_flag  = params.resid_gtpcs > 0
        ? "--resid-gtpcs ${params.resid_gtpcs} --plink-bfile ${params.plink_bfile}"
        : ""
    def atpcs_flag  = params.resid_pcs > 0 ? "--resid-pcs ${params.resid_pcs}" : ""
    def pheno_dir   = "${params.workDir}/phenotypes/resid_pcs_${params.resid_pcs}_resid_gtpcs_${params.resid_gtpcs}"
    """
    mkdir -p ${pheno_dir}
    ${pixi} ${binDir}/preprocess_phenotype.py \
        --log-fpkm ${params.log_fpkm} \
        --filtered-peaks ${filtered_peaks} \
        --splits ${params.splits_csv} \
        --output-dir . \
        --log preprocess_phenotype.log \
        --done-flag preprocess_phenotype_done.flag \
        ${gtpcs_flag} \
        ${atpcs_flag}
    """
}


// ═══════════════════════════════════════════════════════════
// WORKFLOW
// ═══════════════════════════════════════════════════════════
workflow {

    peaks_bed_ch = Channel.fromPath(params.peaks_bed, checkIfExists: true)

    filter_peaks(peaks_bed_ch)

    // Value channel so all 22 chr jobs and P3 can consume it
    filtered_peaks_val = filter_peaks.out.filtered_peaks.first()

    // P0: filter + convert per chrom (parallel over 1..22)
    chroms_ch = Channel.from(1..22)
    filter_and_convert_vcf(chroms_ch)

    // P2: extract cis-variants, wired on the POST-filter chrom channel so
    // Nextflow schedules each chrom's extraction only after its VCF is ready.
    extract_cis_variants(filter_and_convert_vcf.out.chrom, filtered_peaks_val)

    // P3: independent of the chrom fan-out, runs in parallel with P0/P2.
    preprocess_phenotype(filtered_peaks_val)
}

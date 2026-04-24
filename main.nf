#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * DiploFormer 1000G ATAC – ElasticNet Nextflow Pipeline
 *
 * Predicts personalized ATAC-seq accessibility (log-FPKM) from cis-genotypes
 * for 100 LCL individuals from the 1000 Genomes GBR cohort using ElasticNet.
 *
 * Process topology:
 *   P1 filter_peaks  ──►  P2 extract_cis_variants (×22 chromosomes)  ─┐
 *                    ──►  P3 preprocess_phenotype                       ├─►  P4 fit_elasticnet
 *                                                                       ┘
 */

// ─────────────────────────────────────────────────────────
// Helper: resolve path to Python scripts bundled with pipeline
// ─────────────────────────────────────────────────────────
def binDir    = "${projectDir}/bin"
def pixi      = "pixi run --manifest-path ${projectDir}/pixi.toml python"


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
    path "filtered_peaks.bed",   emit: filtered_peaks
    path "filter_peaks.log",     emit: log

    script:
    def enformer_flag = params.enformer_filter ? "--enformer-filter --enformer-intervals ${params.enformer_intervals}" : ""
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
    def vcf_path = "${params.vcf_dir}/1kGP_high_coverage_Illumina.chr${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    def snps_flag = params.snps_only ? "--snps-only" : ""
    """
    mkdir -p ${params.workDir}/cis_variants
    ${pixi} ${binDir}/extract_cis_variants.py \
        --chrom ${chrom} \
        --vcf ${vcf_path} \
        --peaks ${filtered_peaks} \
        --splits ${params.splits_csv} \
        --output-dir ${params.workDir}/cis_variants \
        --log chr${chrom}.log \
        --L ${params.L} \
        --min-call-rate ${params.min_call_rate} \
        --min-maf ${params.min_maf} \
        --done-flag chr${chrom}_done.flag \
        ${snps_flag}
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 3: Preprocess phenotype (single task, runs in parallel with P2)
// ═══════════════════════════════════════════════════════════
process preprocess_phenotype {
    tag "preprocess_phenotype"
    publishDir "${params.workDir}/logs",       mode: "copy", pattern: "*.log"
    publishDir "${params.workDir}/phenotypes", mode: "copy", pattern: "*.pkl"

    input:
    path filtered_peaks

    output:
    path "preprocess_phenotype_done.flag", emit: done_flag
    path "preprocess_phenotype.log",       emit: log
    path "train_normalized.pkl",           emit: train_normalized
    path "test_normalized.pkl",            emit: test_normalized
    path "preprocessor.pkl",              emit: preprocessor

    script:
    def gtpcs_flag   = params.resid_gtpcs > 0 ? "--resid-gtpcs ${params.resid_gtpcs} --plink-bfile ${params.plink_bfile}" : ""
    def atpcpcs_flag = params.resid_pcs   > 0 ? "--resid-pcs ${params.resid_pcs}"   : ""
    """
    mkdir -p ${params.workDir}/phenotypes
    ${pixi} ${binDir}/preprocess_phenotype.py \
        --log-fpkm ${params.log_fpkm} \
        --filtered-peaks ${filtered_peaks} \
        --splits ${params.splits_csv} \
        --output-dir . \
        --log preprocess_phenotype.log \
        --done-flag preprocess_phenotype_done.flag \
        ${gtpcs_flag} \
        ${atpcpcs_flag}
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 4: Fit ElasticNet (single job, joblib-parallel across peaks)
// ═══════════════════════════════════════════════════════════
process fit_elasticnet {
    tag "fit_elasticnet"
    publishDir "${params.workDir}/logs",    mode: "copy", pattern: "*.log"
    publishDir "${params.workDir}/results", mode: "copy", pattern: "*.tsv"

    input:
    path all_chr_done_flags   // list of 22 done flags (collected)
    path train_normalized
    path test_normalized
    path filtered_peaks

    output:
    path "fit_elasticnet.log", emit: log

    script:
    """
    mkdir -p ${params.workDir}/results
    ${pixi} ${binDir}/fit_elasticnet.py \
        --train-normalized ${train_normalized} \
        --test-normalized  ${test_normalized} \
        --filtered-peaks   ${filtered_peaks} \
        --cis-variants-dir ${params.workDir}/cis_variants \
        --output-dir       ${params.workDir}/results \
        --log              fit_elasticnet.log \
        --alpha-min   ${params.alpha_min} \
        --alpha-max   ${params.alpha_max} \
        --n-alphas    ${params.n_alphas} \
        --l1-ratio    ${params.l1_ratio} \
        --n-folds     ${params.n_folds} \
        --n-jobs      ${params.n_jobs} \
        --random-seed ${params.random_seed}
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 5: Prepare DiploFormer GVL inputs
// ═══════════════════════════════════════════════════════════
process prepare_diploformer_inputs {
    tag "prepare_diploformer_inputs"
    publishDir "${params.workDir}/logs",            mode: "copy", pattern: "*.log"
    publishDir "${params.workDir}/diploformer_gvl", mode: "copy", pattern: "*.tsv"
    publishDir "${params.workDir}/diploformer_gvl", mode: "copy", pattern: "*.bed"

    input:
    path train_normalized
    path test_normalized
    path filtered_peaks

    output:
    path "processed_expression.tsv", emit: expression_tsv
    path "peaks_gvl.bed",            emit: gvl_bed
    path "prepare_diploformer.log",  emit: log

    script:
    def diploformer_pixi = "pixi run --manifest-path ${params.diploformer_dir}/pixi.toml python"
    def vcf_template = "${params.vcf_dir}/1kGP_high_coverage_Illumina.<CHR>.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    """
    # Step 1: export expression TSV and GVL BED from pkl outputs
    ${pixi} ${binDir}/export_gvl_inputs.py \
        --train-normalized ${train_normalized} \
        --test-normalized  ${test_normalized} \
        --filtered-peaks   ${filtered_peaks} \
        --output-dir       . \
        2>&1 | tee prepare_diploformer.log

    # Step 2: build GVL sub-datasets (one per chromosome)
    mkdir -p ${params.workDir}/diploformer_gvl/gvl
    ${diploformer_pixi} ${params.diploformer_dir}/src/make_gvl_haps.py \
        -b peaks_gvl.bed \
        -x processed_expression.tsv \
        -v "${vcf_template}" \
        -o ${params.workDir}/diploformer_gvl/gvl \
        -L ${params.L} \
        --make-new-gvl \
        2>&1 | tee -a prepare_diploformer.log
    """
}


// ═══════════════════════════════════════════════════════════
// WORKFLOW
// ═══════════════════════════════════════════════════════════
workflow {

    peaks_bed_ch = Channel.fromPath(params.peaks_bed, checkIfExists: true)

    // P1: filter peaks (single task)
    filter_peaks(peaks_bed_ch)

    // Convert to value channel so all 22 chromosome jobs + P3 + P4 can consume it
    filtered_peaks_val = filter_peaks.out.filtered_peaks.first()

    // P2: extract cis-variants, scattered by chromosome
    chroms_ch = Channel.from(1..22)
    extract_cis_variants(chroms_ch, filtered_peaks_val)

    // Collect all 22 done flags so P4 waits for all chromosomes
    all_done_ch = extract_cis_variants.out.done_flag.collect()

    // P3: preprocess phenotype (runs in parallel with P2)
    preprocess_phenotype(filtered_peaks_val)

    // P4: fit ElasticNet (waits for P2 + P3)
    fit_elasticnet(
        all_done_ch,
        preprocess_phenotype.out.train_normalized,
        preprocess_phenotype.out.test_normalized,
        filtered_peaks_val,
    )

    // P5: prepare DiploFormer GVL inputs (depends on P3 only; runs after P3)
    prepare_diploformer_inputs(
        preprocess_phenotype.out.train_normalized,
        preprocess_phenotype.out.test_normalized,
        filtered_peaks_val,
    )
}

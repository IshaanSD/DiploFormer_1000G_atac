#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * DiploFormer 1000G ATAC – ElasticNet Pipeline
 *
 * Requires preprocess.nf to have completed successfully.
 * Reads cis_variants/ and phenotypes/ from workDir by absolute path.
 *
 * Results → ${workDir}/results/${enet_run_name}/
 *
 * ElasticNet-specific params (can vary without re-running preprocess.nf):
 *   min_maf, snps_only, l1_ratio, alpha_*, n_folds, n_jobs, enet_run_name
 *
 * Usage:
 *   bash run_enet.sh [slurm|local] [--enet_run_name myrun --l1_ratio 0.9 ...]
 */

def binDir = "${projectDir}/bin"
def pixi   = "pixi run --manifest-path ${projectDir}/pixi.toml python"


// ═══════════════════════════════════════════════════════════
// PROCESS 4: Fit ElasticNet (single job, joblib-parallel)
// ═══════════════════════════════════════════════════════════
process fit_elasticnet {
    tag "enet_${params.enet_run_name}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    path train_normalized
    path test_normalized
    path filtered_peaks

    output:
    path "fit_elasticnet_${params.enet_run_name}.log", emit: log

    script:
    def snps_flag   = params.snps_only ? "--snps-only" : ""
    def out_dir     = "${params.workDir}/results/${params.enet_run_name}"
    def cis_var_dir = "${params.workDir}/cis_variants/L${params.L}_enformer_filter_${params.enformer_filter}"
    """
    mkdir -p ${out_dir}
    ${pixi} ${binDir}/fit_elasticnet.py \
        --train-normalized ${train_normalized} \
        --test-normalized  ${test_normalized} \
        --filtered-peaks   ${filtered_peaks} \
        --cis-variants-dir ${cis_var_dir} \
        --output-dir       ${out_dir} \
        --log              fit_elasticnet_${params.enet_run_name}.log \
        --alpha-min   ${params.alpha_min} \
        --alpha-max   ${params.alpha_max} \
        --n-alphas    ${params.n_alphas} \
        --l1-ratio    ${params.l1_ratio} \
        --n-folds     ${params.n_folds} \
        --n-jobs      ${params.n_jobs} \
        --random-seed ${params.random_seed} \
        --min-maf     ${params.min_maf} \
        ${snps_flag}
    """
}


// ═══════════════════════════════════════════════════════════
// WORKFLOW
// ═══════════════════════════════════════════════════════════
workflow {
    def pheno_dir = "${params.workDir}/phenotypes/resid_pcs_${params.resid_pcs}_resid_gtpcs_${params.resid_gtpcs}"
    train_ch  = Channel.fromPath("${pheno_dir}/train_normalized.pkl", checkIfExists: true)
    test_ch   = Channel.fromPath("${pheno_dir}/test_normalized.pkl",  checkIfExists: true)
    peaks_ch  = Channel.fromPath("${params.workDir}/filtered_peaks.bed", checkIfExists: true)

    fit_elasticnet(train_ch, test_ch, peaks_ch)
}

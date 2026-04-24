#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * DiploFormer 1000G ATAC – DiploFormer Pipeline
 *
 * Requires:
 *   preprocess.nf to have completed (phenotypes/, filtered_peaks.bed)
 *   enet.nf to have completed for heritability-stratified training
 *     (results/{enet_run_name}/heritability_buckets.tsv)
 *
 * Process topology:
 *   P5a export_gvl_inputs            → peaks_gvl.bed + processed_expression.tsv (once)
 *   P5b build_gvl_chrom × N          → per-chrom GVL sub-dataset (parallel over chroms)
 *   P5c combine_gvl                  → consolidated expression.npy, regions.parquet,
 *                                      samples.txt, metadata.json (fan-in)
 *   P5.5 prepare_training_inputs     → samples_folds.csv + peak BED files
 *   P6  train_diploformer × N        → trained models (scattered by train_type)
 *
 * Output directories:
 *   ${workDir}/diploformer_gvl/${gvl_run_name}/gvl/
 *   ${workDir}/diploformer_gvl/${gvl_run_name}/training_inputs/
 *   ${workDir}/diploformer_gvl/${gvl_run_name}/models/multi_{type}_f{fold}_{mode}_PWL{pwl}_F{freeze}_{df_run}/
 *
 * Usage:
 *   bash run_diploformer.sh [slurm|local] [nextflow overrides...]
 */

def binDir           = "${projectDir}/bin"
def pixi             = "pixi run --manifest-path ${projectDir}/pixi.toml python"
def diploformer_pixi = "pixi run -e cuda --manifest-path ${params.diploformer_dir}/pixi.toml python"


// ═══════════════════════════════════════════════════════════
// PROCESS 5a: Export GVL inputs (once)
//   Produces peaks_gvl.bed and processed_expression.tsv from the
//   preprocess phenotypes + filtered peaks.
// ═══════════════════════════════════════════════════════════
process export_gvl_inputs {
    tag "export_${params.gvl_run_name}"
    publishDir "${params.workDir}/diploformer_gvl/${params.gvl_run_name}", mode: "copy",
               pattern: "{peaks_gvl.bed,processed_expression.tsv}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    path train_normalized
    path test_normalized
    path filtered_peaks

    output:
    path "peaks_gvl.bed",             emit: peaks_bed
    path "processed_expression.tsv",  emit: expression_tsv
    path "export_gvl_inputs.log",     emit: log

    script:
    """
    ${pixi} ${binDir}/export_gvl_inputs.py \\
        --train-normalized ${train_normalized} \\
        --test-normalized  ${test_normalized} \\
        --filtered-peaks   ${filtered_peaks} \\
        --output-dir       . \\
        2>&1 | tee export_gvl_inputs.log
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 5b: Build per-chromosome GVL sub-dataset (parallel)
//   One SLURM job per chromosome. Writes only {outdir}/gvl/chr{N}/
//   and skips the consolidated companion files (--no-companion).
// ═══════════════════════════════════════════════════════════
process build_gvl_chrom {
    tag "gvl_chr${chrom}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    val  chrom
    path peaks_bed
    path expression_tsv

    output:
    val  chrom,                              emit: chrom
    path "build_gvl_chr${chrom}.log",        emit: log

    script:
    def out_dir        = "${params.workDir}/diploformer_gvl/${params.gvl_run_name}/gvl"
    // Filtered per-chrom pgen (produced by preprocess.nf::filter_and_convert_vcf).
    // The pvar already uses chr-prefixed contigs, matching the BED and ref FASTA.
    def variants_path  = "${params.filtered_vcf_dir}/chr${chrom}.pgen"
    // make_gvl_haps.py substitutes <CHR> with the BED chrom ('chr1'), so the template
    // resolves to the per-chrom pgen file when we pass the dir + prefix pattern.
    def variants_tpl   = "${params.filtered_vcf_dir}/<CHR>.pgen"
    """
    mkdir -p ${out_dir}

    ${diploformer_pixi} ${params.diploformer_dir}/src/make_gvl_haps.py \\
        -b ${peaks_bed} \\
        -x ${expression_tsv} \\
        -v "${variants_tpl}" \\
        -o ${out_dir} \\
        -L ${params.L_gvl} \\
        --select-chrom ${chrom} \\
        --make-new-gvl \\
        --no-companion \\
        2>&1 | tee build_gvl_chr${chrom}.log
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 5c: Combine per-chrom GVL sub-datasets (fan-in)
//   Reads every {outdir}/gvl/chr*/ sub-dataset that exists and
//   writes consolidated expression.npy, regions.parquet,
//   samples.txt, metadata.json at {outdir}/gvl/.
// ═══════════════════════════════════════════════════════════
process combine_gvl {
    tag "combine_${params.gvl_run_name}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    path peaks_bed
    path expression_tsv
    val  chroms_done   // list of chroms from build_gvl_chrom, ensures ordering

    output:
    path "combine_gvl.log", emit: log

    script:
    def out_dir = "${params.workDir}/diploformer_gvl/${params.gvl_run_name}/gvl"
    """
    ${diploformer_pixi} ${params.diploformer_dir}/src/make_gvl_haps.py \\
        -b ${peaks_bed} \\
        -x ${expression_tsv} \\
        -o ${out_dir} \\
        -L ${params.L_gvl} \\
        2>&1 | tee combine_gvl.log
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 5.5: Prepare training inputs
//   - 5-fold CV assignment for train samples (test excluded)
//   - Heritability-stratified peak BED files from enet results
// ═══════════════════════════════════════════════════════════
process prepare_training_inputs {
    tag "training_inputs_${params.gvl_run_name}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    path heritability_buckets

    output:
    path "prepare_training_inputs.log", emit: log

    script:
    def out_dir = "${params.workDir}/diploformer_gvl/${params.gvl_run_name}/training_inputs"
    """
    ${pixi} ${binDir}/prepare_training_inputs.py \
        --splits-csv            ${params.splits_csv} \
        --heritability-buckets  ${heritability_buckets} \
        --filtered-peaks        ${params.workDir}/filtered_peaks.bed \
        --output-dir            ${out_dir} \
        --n-folds               ${params.df_n_folds} \
        --random-seed           ${params.random_seed} \
        --hsq-high-threshold    ${params.df_hsq_high_threshold} \
        --hsq-low-threshold     ${params.df_hsq_low_threshold} \
        -N                      ${params.df_n_peaks_per_bucket} \
        ${params.df_chroms ? "--chroms ${params.df_chroms}" : ""} \
        2>&1 | tee prepare_training_inputs.log
    """
}


// ═══════════════════════════════════════════════════════════
// PROCESS 6: Train DiploFormer (scattered by train_type, GPU)
// ═══════════════════════════════════════════════════════════
process train_diploformer {
    tag "${train_type}_f${params.df_fold}"
    publishDir "${params.workDir}/logs", mode: "copy", pattern: "*.log"

    input:
    val  train_type
    path gvl_done       // combine_gvl log — ensures companions are built before training
    path training_done  // P5.5 log — ensures peak BEDs + samples_folds.csv are ready

    output:
    path "train_diploformer_${train_type}.log", emit: log

    script:
    def ti_dir  = "${params.workDir}/diploformer_gvl/${params.gvl_run_name}/training_inputs"
    def gvl_dir = "${params.workDir}/diploformer_gvl/${params.gvl_run_name}/gvl"
    def out_dir = "${params.workDir}/diploformer_gvl/${params.gvl_run_name}/models/" +
                  "multi_${train_type}_f${params.df_fold}_${params.df_mode}" +
                  "_PWL${params.df_pwl}_F${params.df_freeze}_${params.df_run_name}"
    def bed_name = train_type == "trainhighhsq" ? "high_hsq_peaks"
                 : train_type == "trainmidhsq"  ? "mid_hsq_peaks"
                 : "low_hsq_peaks"
    def genes_flag = train_type == "trainall"
        ? "--val-genes ${ti_dir}/all_peaks.bed"
        : "--genes ${ti_dir}/${bed_name}.bed"
    """
    module purge
    module load gpu
    module load slurm

    mkdir -p ${out_dir}
    nvidia-smi

    CUDA_LAUNCH_BLOCKING=1 ${diploformer_pixi} \
        ${params.diploformer_dir}/src/finetune_multi_gene.py \
        ${genes_flag} \
        --epoch-size ${params.df_epoch_size} \
        -v ${gvl_dir} \
        -r "${params.ref_fasta}" \
        -s ${ti_dir}/samples_folds.csv \
        -m ${params.df_mode} \
        --pairwise-loss-lambda ${params.df_pwl} \
        --wandb-project DiploFormer_ATAC_1000G_${train_type} \
        --gpus 1 \
        -B ${params.df_batch_size} \
        -E ${params.df_epochs} \
        -F ${params.df_freeze} \
        -L ${params.df_lr} \
        --head-lr ${params.df_head_lr} \
        -f ${params.df_fold} \
        --accum ${params.df_accum} \
        -o ${out_dir} \
        2>&1 | tee train_diploformer_${train_type}.log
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

    // P5a: export peaks_gvl.bed + processed_expression.tsv
    export_gvl_inputs(train_ch, test_ch, peaks_ch)

    // P5b: fan out one build_gvl_chrom job per chromosome.
    // If df_chroms is set (e.g. "chr19,chr20,chr22"), restrict to those; else all autosomes.
    def chrom_list = params.df_chroms?.trim()
        ? params.df_chroms.tokenize(',').collect { it.trim().replaceFirst('^chr', '') }
        : (1..22).collect { it.toString() }
    chroms_ch = Channel.from(chrom_list)
    build_gvl_chrom(
        chroms_ch,
        export_gvl_inputs.out.peaks_bed,
        export_gvl_inputs.out.expression_tsv,
    )

    // P5c: once every per-chrom job is done, combine companions.
    combine_gvl(
        export_gvl_inputs.out.peaks_bed,
        export_gvl_inputs.out.expression_tsv,
        build_gvl_chrom.out.chrom.collect(),
    )

    // P5.5: prepare training inputs
    // --hsq_buckets: any TSV with peak_id and hsq columns.
    // Pass the full path — it does not have to come from enet.nf at all.
    herit_ch = Channel.fromPath(params.hsq_buckets, checkIfExists: true)
    prepare_training_inputs(herit_ch)

    // P6: train DiploFormer, one job per train_type.
    // Gated on combine_gvl + prepare_training_inputs completing.
    train_types_ch = Channel.from(params.df_train_types.tokenize(","))
    train_diploformer(
        train_types_ch,
        combine_gvl.out.log.first(),
        prepare_training_inputs.out.log.first(),
    )
}
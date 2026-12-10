// plink2 --score on one chromosome of one validation population.
process COMPUTE_SCORES {
    label 'process_medium'
    tag "${val_pop}.chr${chromosome}"
    publishDir "${params.outdir}/plink_score_output/chromosome_separated_outputs", mode: params.publish_dir_mode

    input:
    tuple val(val_pop), val(chromosome), val(plink_flag), val(is_chr_separated), path(plink_files), path(keep_file), path(score_file)
    path(read_freq)

    output:
    tuple val(val_pop), path("${val_pop}.Apply_PGS_Output.chr${chromosome}.sscore"), path("${val_pop}.Apply_PGS_Output.chr${chromosome}.sscore.vars"), emit: scores
    path("${val_pop}.Apply_PGS_Output.chr${chromosome}.log"), emit: log

    script:
    def prefix = plink_files[0].baseName
    def modifiers = [params.dosage_transformation, params.no_mean_imputation, params.independent_se].findAll { it }.join(' ')
    def freq = read_freq ? "--read-freq ${read_freq}" : ''
    // a whole-genome fileset is scored one chromosome at a time
    def chr_filter = is_chr_separated ? '' : "--chr ${chromosome}"
    def mem_mb = task.memory ? (task.memory.toMega() * 0.9).intValue() : 4000
    """
    # weight columns are 3..N of the joined score file
    n_cols=\$(head -n1 ${score_file} | awk -F'\\t' '{print NF}')

    plink2 \\
        --${plink_flag} ${prefix} ${chr_filter} \\
        --score ${score_file} header-read ${modifiers} cols=+scoresums,-scoreavgs list-variants \\
        --score-col-nums 3-\${n_cols} \\
        --xchr-model ${params.xchr_model} \\
        --keep ${keep_file} ${freq} \\
        --rm-dup exclude-mismatch \\
        --threads ${task.cpus} \\
        --memory ${mem_mb} \\
        --out ${val_pop}.Apply_PGS_Output.chr${chromosome}
    """

    stub:
    """
    touch ${val_pop}.Apply_PGS_Output.chr${chromosome}.sscore ${val_pop}.Apply_PGS_Output.chr${chromosome}.sscore.vars ${val_pop}.Apply_PGS_Output.chr${chromosome}.log
    """
}

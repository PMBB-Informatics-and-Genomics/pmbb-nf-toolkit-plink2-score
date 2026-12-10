// One weights file x one validation population -> PLINK 2 --score input (ID, ALLELE, weight).
process MAKE_APPLY_PGS_INPUT {
    label 'process_medium'
    tag "${ancestry}.${pheno}.${val_pop}"
    publishDir "${params.outdir}/apply_pgs_input/${val_pop}", mode: params.publish_dir_mode

    input:
    tuple val(cohort), val(ancestry), val(pheno), path(score_file), val(val_pop), val(plink_flag), val(pop_id_format), path(var_files)
    val(cols)
    val(score_id_format)

    output:
    tuple val(val_pop), path("${ancestry}.${pheno}.${val_pop}.Apply_PGS_Input.txt"), emit: score_input

    script:
    """
    apply_pgs_input.py \\
        --val_pop '${val_pop}' \\
        --ancestry '${ancestry}' \\
        --pheno '${pheno}' \\
        --plink_flag ${plink_flag} \\
        --var_files ${var_files} \\
        --pop_id_format '${pop_id_format}' \\
        --score_id_format '${score_id_format}' \\
        --score_file '${score_file}' \\
        --chr_col '${cols.chr_colname}' \\
        --pos_col '${cols.pos_colname}' \\
        --id_col '${cols.variant_id_colname}' \\
        --a1_col '${cols.a1_colname}' \\
        --a2_col '${cols.a2_colname}' \\
        --pgs_col '${cols.pgs_colname}'
    """

    stub:
    """
    touch ${ancestry}.${pheno}.${val_pop}.Apply_PGS_Input.txt
    """
}

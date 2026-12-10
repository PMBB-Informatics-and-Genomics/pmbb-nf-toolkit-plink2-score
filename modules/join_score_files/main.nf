// All --score inputs of one validation population -> one score file, one weight column per score.
process JOIN_SCORE_FILES {
    label 'process_low'
    tag "${val_pop}"
    publishDir "${params.outdir}/combined_score_files", mode: params.publish_dir_mode

    input:
    tuple val(val_pop), path(score_inputs, stageAs: 'inputs/*')

    output:
    tuple val(val_pop), path("${val_pop}.combined_score_file_for_plink.txt"), emit: combined

    script:
    """
    join_score_files.py --val_pop '${val_pop}' --inputs ${score_inputs}
    """

    stub:
    """
    touch ${val_pop}.combined_score_file_for_plink.txt
    """
}

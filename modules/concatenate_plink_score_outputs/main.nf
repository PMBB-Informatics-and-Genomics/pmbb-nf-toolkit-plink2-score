// Per-chromosome scores of one validation population -> genome-wide sums and averages.
process CONCATENATE_PLINK_SCORE_OUTPUTS {
    label 'process_low'
    tag "${val_pop}"
    publishDir "${params.outdir}/plink_score_output/concatenated_outputs", mode: params.publish_dir_mode

    input:
    tuple val(val_pop), path(score_files, stageAs: 'sscore/*'), path(variant_lists, stageAs: 'vars/*')

    output:
    tuple val(val_pop), path("${val_pop}.all_computed_PGS_scores.txt"), path("${val_pop}.all_computed_PGS_scores.variant_list.txt"), emit: scores

    script:
    """
    cat_plink_score_outputs.py \\
        --val_pop '${val_pop}' \\
        --score_files ${score_files} \\
        --variant_lists ${variant_lists}
    """

    stub:
    """
    touch ${val_pop}.all_computed_PGS_scores.txt ${val_pop}.all_computed_PGS_scores.variant_list.txt
    """
}

// Box and density plots of the z-scored PGS, one pair per phenotype.
process MAKE_SUMMARY_PLOTS {
    label 'process_single'
    tag "${val_pop}"
    publishDir "${params.outdir}/Plots", mode: params.publish_dir_mode

    input:
    tuple val(val_pop), path(scores), path(variant_list)
    val(ancestry_list)
    val(pheno_list)

    output:
    path("${val_pop}.all_computed_PGS_scores.boxplots.*.png"), emit: boxplots
    path("${val_pop}.all_computed_PGS_scores.densityplots.*.png"), emit: densityplots

    script:
    """
    pgs_plotting.py \\
        --data ${scores} \\
        --population '${val_pop}' \\
        --ancestry_list ${ancestry_list.collect { "'${it}'" }.join(' ')} \\
        --phenotype_list ${pheno_list.collect { "'${it}'" }.join(' ')}
    """

    stub:
    """
    touch ${val_pop}.all_computed_PGS_scores.boxplots.stub.png ${val_pop}.all_computed_PGS_scores.densityplots.stub.png
    """
}

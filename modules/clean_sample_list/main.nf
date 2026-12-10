// Sample list -> plink2 --keep file of the population's samples (FID IID, no header).
process CLEAN_SAMPLE_LIST {
    label 'process_single'
    tag "${val_pop}"
    publishDir "${params.outdir}/sample_lists", mode: params.publish_dir_mode

    input:
    tuple val(val_pop), path(sample_list, stageAs: 'subset/*'), val(id_col), val(delim), path(fam_psam)

    output:
    tuple val(val_pop), path("${val_pop}.fam_format_sample_list.txt"), emit: keep

    script:
    // a real tab in the param (Groovy '\t') goes to the script as the escape '\t'
    def d = delim.toString().replace('\t', '\\t')
    """
    clean_sample_list.py \\
        --val_pop '${val_pop}' \\
        --sample_list '${sample_list}' \\
        --id_col '${id_col}' \\
        --delim '${d}' \\
        --fam_psam '${fam_psam}'
    """

    stub:
    """
    touch ${val_pop}.fam_format_sample_list.txt
    """
}

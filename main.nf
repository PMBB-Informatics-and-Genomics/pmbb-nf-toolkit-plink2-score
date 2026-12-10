#!/usr/bin/env nextflow
/*
 * pmbb-nf-toolkit-plink2-score
 *
 * Applies ready-made polygenic score weights to one or more genotyped populations
 * with plink2 --score. For each validation population:
 *   1. each weights file -> a plink2 score input, with variant IDs matched to the
 *      population's .pvar/.bim when the ID formats differ (MAKE_APPLY_PGS_INPUT)
 *   2. all score inputs -> one score file, one weight column per score (JOIN_SCORE_FILES)
 *   3. sample list -> plink2 --keep file (CLEAN_SAMPLE_LIST)
 *   4. plink2 --score per chromosome (COMPUTE_SCORES)
 *   5. per-chromosome sums -> genome-wide sums and averages (CONCATENATE_PLINK_SCORE_OUTPUTS)
 *   6. box and density plots per phenotype (MAKE_SUMMARY_PLOTS)
 * Making weights from summary statistics is a separate tool (GRS), not this pipeline.
 */

nextflow.enable.dsl = 2

include { validateParameters }              from 'plugin/nf-schema'

include { MAKE_APPLY_PGS_INPUT }            from './modules/make_apply_pgs_input/main.nf'
include { JOIN_SCORE_FILES }                from './modules/join_score_files/main.nf'
include { CLEAN_SAMPLE_LIST }               from './modules/clean_sample_list/main.nf'
include { COMPUTE_SCORES }                  from './modules/compute_scores/main.nf'
include { CONCATENATE_PLINK_SCORE_OUTPUTS } from './modules/concatenate_plink_score_outputs/main.nf'
include { MAKE_SUMMARY_PLOTS }              from './modules/make_summary_plots/main.nf'

// ── Validation population helpers ────────────────────────────────────────────

def plinkFlag(Map pop) { pop.plink_file_flag.toString().replaceAll(/^-+/, '') }

def isChrSeparated(Map pop) { pop.is_chr_separated == null ? true : pop.is_chr_separated as boolean }

// Fileset prefix for a chromosome: <plink_prefix><chr><plink_suffix>, or
// <plink_prefix><plink_suffix> for a whole-genome fileset (is_chr_separated: false)
def plinkPrefix(Map pop, chr) {
    "${pop.plink_prefix}${isChrSeparated(pop) ? chr : ''}${pop.plink_suffix ?: ''}"
}

def plinkFiles(Map pop, chr) {
    def exts = plinkFlag(pop) == 'bfile' ? ['.bed', '.bim', '.fam'] : ['.pgen', '.pvar', '.psam']
    exts.collect { ext -> file("${plinkPrefix(pop, chr)}${ext}") }
}

def varFile(Map pop, chr) { plinkFiles(pop, chr)[1] }

def samFile(Map pop, chr) { plinkFiles(pop, chr)[2] }

// Score file paths in the descriptor: '${launchDir}' is replaced (legacy configs), and a
// relative path is read relative to the descriptor's folder.
def resolveScoreFile(String p, descriptor) {
    def s = p.trim().replace('${launchDir}', "${workflow.launchDir}")
    (s.startsWith('/') || s.contains('://')) ? file(s) : descriptor.parent.resolve(s)
}

def checkInputs() {
    def errors = []
    def pops = params.validation_populations
    if (!(pops instanceof Map) || pops.isEmpty()) {
        errors << '--validation_populations must map population names to their settings'
    } else {
        def need = ['plink_prefix', 'plink_file_flag', 'population_subset_file', 'population_subset_file_id_col', 'variant_id_format']
        pops.each { name, pop ->
            def miss = need.findAll { pop[it] == null || pop[it].toString() == '' }
            if (miss) errors << "validation_populations.${name}: missing ${miss.join(', ')}"
            if (pop.plink_file_flag && !(plinkFlag(pop) in ['bfile', 'pfile'])) {
                errors << "validation_populations.${name}.plink_file_flag must be --bfile or --pfile (got ${pop.plink_file_flag})"
            }
            if (name.toString() =~ /[^A-Za-z0-9_.-]/) {
                errors << "validation_populations: name '${name}' may only use letters, digits, '_', '.' and '-'"
            }
        }
    }
    def needCols = ['chr_colname', 'pos_colname', 'a1_colname', 'a2_colname', 'variant_id_colname', 'pgs_colname']
    def missCols = needCols.findAll { !params.score_file_colnames?.get(it) }
    if (missCols) errors << "--score_file_colnames is missing ${missCols.join(', ')}"
    def needD = ['cohort_colname', 'ancestry_colname', 'phenotype_colname', 'pgs_weights_full_filpath_colname']
    def missD = needD.findAll { !params.input_descriptor_table_colnames?.get(it) }
    if (missD) errors << "--input_descriptor_table_colnames is missing ${missD.join(', ')}"
    if (errors) error "Invalid parameters:\n  " + errors.join('\n  ')
}

workflow {
    validateParameters()
    checkInputs()

    def pops     = params.validation_populations
    def chroms   = params.chromosome_list.collect { it.toString() }
    def dcols    = params.input_descriptor_table_colnames
    def readFreq = (params.read_freq && params.read_freq != 'auto') ? file(params.read_freq, checkIfExists: true) : []

    log.info """\
        PLINK2 SCORE  v${workflow.manifest.version}
        ==============================================
        descriptor             : ${params.input_descriptor_table_filename}
        validation populations : ${pops.keySet().join(', ')}
        chromosomes            : ${chroms.join(', ')}
        score variant ID format: ${params.score_variant_id_format}
        dosage transformation  : ${params.dosage_transformation ?: 'none'}
        no-mean-imputation     : ${params.no_mean_imputation ? 'yes' : 'no'}
        independent SE (se)    : ${params.independent_se ? 'yes' : 'no'}
        xchr model             : ${params.xchr_model}
        read freq              : ${readFreq ?: 'estimated from the data'}
        outdir                 : ${params.outdir}
        """.stripIndent()

    // Descriptor rows -> (cohort, ancestry, phenotype, weights file)
    def descriptor = file(params.input_descriptor_table_filename, checkIfExists: true)
    score_weights = Channel.fromPath(descriptor)
        .splitCsv(header: true, strip: true)
        .map { row ->
            def missing = dcols.values().findAll { !row.containsKey(it) }
            if (missing) error "${descriptor.name}: missing column(s) ${missing.join(', ')}"
            tuple(row[dcols.cohort_colname], row[dcols.ancestry_colname], row[dcols.phenotype_colname],
                  resolveScoreFile(row[dcols.pgs_weights_full_filpath_colname], descriptor))
        }

    // Per population: variant files of every chromosome (one file for a whole-genome fileset)
    pop_vars = Channel.fromList(pops.collect { name, pop ->
        def vars = isChrSeparated(pop) ? chroms.collect { varFile(pop, it) } : [varFile(pop, chroms[0])]
        tuple(name.toString(), plinkFlag(pop), pop.variant_id_format.toString(), vars)
    })

    // 1. one score input per (weights file, population)
    MAKE_APPLY_PGS_INPUT(
        score_weights.combine(pop_vars),
        params.score_file_colnames,
        params.score_variant_id_format
    )

    // 2. join per population (sorted, so the column order is stable)
    JOIN_SCORE_FILES(
        MAKE_APPLY_PGS_INPUT.out.score_input
            .groupTuple()
            .map { pop, files -> tuple(pop, files.sort { it.name }) }
    )

    // 3. --keep file per population, from the first chromosome's .fam/.psam
    CLEAN_SAMPLE_LIST(Channel.fromList(pops.collect { name, pop ->
        tuple(name.toString(), file(pop.population_subset_file.toString()), pop.population_subset_file_id_col.toString(),
              (pop.population_subset_file_delim ?: '\t').toString(), samFile(pop, chroms[0]))
    }))

    // 4. plink2 --score per population and chromosome
    plink_inputs = Channel.fromList(pops.collect { name, pop ->
            chroms.collect { chr -> tuple(name.toString(), chr, plinkFlag(pop), isChrSeparated(pop), plinkFiles(pop, chr)) }
        }.collectMany { it })
        .combine(CLEAN_SAMPLE_LIST.out.keep.join(JOIN_SCORE_FILES.out.combined), by: 0)
    COMPUTE_SCORES(plink_inputs, readFreq)

    // 5. add up the chromosomes
    CONCATENATE_PLINK_SCORE_OUTPUTS(
        COMPUTE_SCORES.out.scores
            .groupTuple(size: chroms.size())
            .map { pop, sscores, vars -> tuple(pop, sscores.sort { it.name }, vars.sort { it.name }) }
    )

    // 6. plots
    ancestry_list = score_weights.map { it[1] }.unique().toSortedList()
    pheno_list    = score_weights.map { it[2] }.unique().toSortedList()
    MAKE_SUMMARY_PLOTS(CONCATENATE_PLINK_SCORE_OUTPUTS.out.scores, ancestry_list, pheno_list)
}

// manifest.json per the I/O standard v0 (pmbb-geno-pheno-toolkit standards/v0/manifest.schema.json)
def writeRunManifest() {
    def outdir = file(params.outdir)
    def formatOf = { String rel ->
        def name = rel.tokenize('/').last().toLowerCase()
        def ext = name.endsWith('.gz') ? name.tokenize('.')[-2] : name.tokenize('.').last()
        ['tsv', 'csv', 'png', 'html'].contains(ext) ? ext : (ext == 'txt' ? 'tsv' : 'other')
    }
    def skip = ['manifest.json', 'pipeline_report.html', 'pipeline_timeline.html'] as Set
    def outputs = []
    outdir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
        def rel = outdir.relativize(f).toString()
        if (!skip.contains(rel)) outputs << [path: rel, format: formatOf(rel)]
    }
    outputs.sort { it.path }
    def manifest = [
        pipeline   : workflow.manifest.name,
        version    : workflow.manifest.version,
        io_standard: 'v0',
        started    : workflow.start.toString(),
        params     : new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) && !(k in ['help', 'helpFull', 'showHidden']) }),
        outputs    : outputs,
    ]
    outdir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest)) + '\n'
}

workflow.onComplete {
    if (workflow.success && !workflow.stubRun) writeRunManifest()
}

# PLINK2 Score

[![CI](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score/actions/workflows/ci.yml/badge.svg)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25071992.svg)](https://doi.org/10.5281/zenodo.25071992)

## Overview

A Nextflow DSL2 pipeline that applies ready-made polygenic score (PGS) weights to one or more genotyped populations with [PLINK 2](https://www.cog-genomics.org/plink/2.0/score) `--score`. Weights can come from the PGS Catalog, PRS-CSx, GRS or any file with chromosome, position, alleles and a weight. For each population the pipeline matches the score variants to the genotype variant IDs (by position and alleles when the ID formats differ), joins all scores into one `--score` file, scores each chromosome, and adds the chromosomes up. You get one table per population with a score sum and average per weights file, the list of variants used, and box and density plots per phenotype. Making weights from summary statistics is not part of this pipeline. Toolkit category: prs.

## Quick start

```bash
nextflow run PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score -r vX.Y.Z -profile docker -params-file params.yaml
```

`params.yaml`:

```yaml
input_descriptor_table_filename: descriptor.csv
score_variant_id_format: 'RSID'
chromosome_list: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22]
validation_populations:
  my_cohort:
    plink_prefix: /data/my_cohort.chr        # my_cohort.chr1.pgen/.pvar/.psam, ...
    plink_suffix: ''
    plink_file_flag: '--pfile'
    population_subset_file: /data/my_cohort.samples.txt
    population_subset_file_id_col: 'IID'
    population_subset_file_delim: "\t"
    variant_id_format: 'chr@:#:$r:$a'
outdir: results
```

`descriptor.csv` (relative weights paths are read from the descriptor's folder):

```
COHORT,ANCESTRY,PHENOTYPE,SCORE_FILEPATH
PGS_Catalog,EUR,LDL,PGS000123_hmPOS_GRCh38.txt
PRScsx,META,LDL,META.LDL.pmbb.PRScsx_output.txt
```

## Installation

- [Nextflow](https://www.nextflow.io/) >= 24.04.3
- Docker or Singularity/Apptainer. The container image is `pennbiobank/plink2-score:<version>`; the version matches the pipeline release tag. It holds PLINK 2 and the Python packages the scripts use.
- PLINK: v2.0.0-b.1.4 (bioconda `plink2=2.0.0b1.post4`, pinned in `docker/environment.yml`; image label `org.pmbb.plink.version`). CI and the LPC test runs use this version.

## Inputs

- **Descriptor CSV** (`--input_descriptor_table_filename`, required): one row per weights file with a cohort label, an ancestry label, a phenotype and the weights file path or URL. Column names are set by `input_descriptor_table_colnames`. A relative path is read relative to the descriptor's folder; the text `${launchDir}` is replaced by the launch directory (legacy configs). Each score is named `<ancestry>.<phenotype>`, so that pair must be unique.
- **Weights files**: tab-separated, all with the same column names (`score_file_colnames`): chromosome, position, effect allele (A1), other allele (A2), variant ID and weight. The defaults are the [PGS Catalog scoring file](https://www.pgscatalog.org/downloads/#dl_ftp_scoring) column names. `score_variant_id_format` says how the IDs are written, in plink2 `--set-all-var-ids` notation (`RSID`, `@:#`, `chr@:#`, `@:#:$r:$a`, `chr@:#:$r:$a`). Weights and genotypes must be on the same genome build.
- **Validation populations** (`--validation_populations`, required): a map of population name (letters, digits, `_`, `.`, `-`) to its settings:
  - `plink_prefix`, `plink_suffix`: the fileset of chromosome N is `<plink_prefix>N<plink_suffix>`. With `is_chr_separated: false` it is one whole-genome fileset `<plink_prefix><plink_suffix>`, scored one chromosome at a time with `--chr`.
  - `plink_file_flag`: `--pfile` (pgen/pvar/psam) or `--bfile` (bed/bim/fam).
  - `population_subset_file`, `population_subset_file_id_col`, `population_subset_file_delim`: the samples to score. The ID column is a column name (the file has a header) or a 0-based column number (no header). Delimiter: a tab, `\s+` (whitespace) or `,`. Samples not in the genotypes are dropped.
  - `variant_id_format`: how the population's variant IDs are written (same notation as `score_variant_id_format`). When it differs from the weights' format, score variants are matched by chromosome, position and alleles (either order) and take the population's IDs. Unmatched variants are skipped by plink2.
- **Chromosomes** (`--chromosome_list`, required): the chromosomes to score; scores are summed over them.
- **Allele frequencies** (`--read_freq`, optional): a plink frequency file used for mean imputation of missing genotypes instead of frequencies estimated from the scored samples.

## Parameters

<!-- params:start -->
### Scores

The weights files to apply and how to read them.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--input_descriptor_table_filename` | string |  | yes | CSV with one row per weights file: cohort, ancestry, phenotype and weights file path (columns named by `input_descriptor_table_colnames`). A relative weights path is read relative to the CSV's folder; `${launchDir}` is replaced by the launch directory. Output score columns are named `<ancestry>.<phenotype>.SCORE_SUM` / `_AVG`. |
| `--input_descriptor_table_colnames` | object | `{"cohort_colname": "COHORT", "ancestry_colname": "ANCESTRY", "phenotype_colname": "PHENOTYPE", "pgs_weights_full_filpath_colname": "SCORE_FILEPATH"}` |  | Column names of the descriptor CSV. Keys: `cohort_colname`, `ancestry_colname`, `phenotype_colname`, `pgs_weights_full_filpath_colname`. |
| `--score_file_colnames` | object | `{"chr_colname": "chr_name", "pos_colname": "chr_position", "a1_colname": "effect_allele", "a2_colname": "other_allele", "variant_id_colname": "rsID", "pgs_colname": "effect_weight"}` |  | Column names of the weights files (all files share them). Keys: `chr_colname`, `pos_colname`, `a1_colname` (effect allele), `a2_colname` (other allele), `variant_id_colname`, `pgs_colname` (weight). Defaults follow the PGS Catalog scoring file format. |
| `--score_variant_id_format` | string | `RSID` |  | Variant ID format of the weights files, in plink2 `--set-all-var-ids` notation: `RSID`, `@:#:$r:$a` (1:100:G:A), `chr@:#:$r:$a`, `@:#`, `chr@:#`. When it differs from a population's `variant_id_format`, variants are matched by chromosome, position and alleles (either order) and take the population's IDs. |

### Genotypes

The populations to score. All must be on the same genome build as the weights.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--validation_populations` | object |  | yes | Map of population name to its settings: `plink_prefix`, `plink_suffix`, `plink_file_flag`, `is_chr_separated`, `population_subset_file`, `population_subset_file_id_col`, `population_subset_file_delim`, `variant_id_format`. See the README. |
| `--chromosome_list` | array |  | yes | Chromosomes to score, e.g. `[1, 2, ..., 22]`. Scores are summed over them. |

### plink2 --score

Options passed to plink2 --score.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--dosage_transformation` | string | `""` |  | Dosage modifier. Empty = plain allele dosages; `variance-standardize`, `dominant` and `recessive` can't be used with chrX. |
| `--xchr_model` | ['integer', 'string'] | `2` |  | chrX dosage coding (`--xchr-model`): 0 skip chrX, 1 males 0..1 and females 0..2, 2 both 0..2 (plink2 default). |
| `--read_freq` | string |  |  | Allele frequency file for `--read-freq` (.afreq, .acount, .gcount, .freq, .frq, .frq.count, .frqx). Unset (or `auto`) = estimated from the scored samples. |
| `--no_mean_imputation` | string | `""` |  | `no-mean-imputation` drops missing genotypes instead of imputing them from allele frequencies. |
| `--independent_se` | string | `""` |  | `se` treats the weights as independent standard errors and reports standard errors of the sums (Gaussian approximation). |

### Output

Where results go.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--outdir` | string | `results` |  | Output directory. |
| `--publish_dir_mode` | string | `copy` |  | How outputs are written to `outdir` (Nextflow publishDir mode). |
<!-- params:end -->

## Outputs

Under `--outdir`:

| Path | Contents |
|---|---|
| `apply_pgs_input/<val_pop>/<ancestry>.<pheno>.<val_pop>.Apply_PGS_Input.txt` | Per weights file and population: `ID ALLELE <ancestry>.<pheno>.SCORE`, with the population's variant IDs |
| `combined_score_files/<val_pop>.combined_score_file_for_plink.txt` | The `--score` input: `ID ALLELE` and one weight column per score (0 where a score lacks the variant) |
| `sample_lists/<val_pop>.fam_format_sample_list.txt` | The `--keep` file: `FID IID` (or `IID`), no header |
| `plink_score_output/chromosome_separated_outputs/` | plink2 `.sscore`, `.sscore.vars` and `.log` per population and chromosome |
| `plink_score_output/concatenated_outputs/<val_pop>.all_computed_PGS_scores.txt` | Per sample: `ALLELE_CT`, `NAMED_ALLELE_DOSAGE_SUM`, then `<ancestry>.<pheno>.SCORE_AVG` and `_SUM` per score, summed over the chromosomes (AVG = SUM / ALLELE_CT) |
| `plink_score_output/concatenated_outputs/<val_pop>.all_computed_PGS_scores.variant_list.txt` | The variants used, sorted (`Variant_ID`) |
| `Plots/<val_pop>.all_computed_PGS_scores.{boxplots,densityplots}.<pheno>.png` | Box and density plots of the z-scored score sums per ancestry, one pair per phenotype |
| `pipeline_report.html`, `pipeline_timeline.html` | Nextflow report and timeline |

Machine-readable list: [`docs/outputs.json`](docs/outputs.json).

Every run also writes `manifest.json` to the output directory. It records the pipeline name and version, the I/O standard version, the start time, the parameters used and a list of the output files. Its format is defined by [`manifest.schema.json`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/manifest.schema.json).

## Profiles and platforms

- `docker`, `singularity`: run every process in `pennbiobank/plink2-score:<version>`.
- `test`: two synthetic weights files on the SAIGE example genotypes (chromosomes 1 and 2, 777 samples), read from the [`pmbb-nf-toolkit-test-data`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data) releases, with resources capped at 2 CPUs and 6 GB.
- `slurm`, `lsf`: generic executors with no queue or account set. Add your own in a config file passed with `-c`.

Default resources are in [`conf/base.config`](conf/base.config): matching weights to the genotypes and plink2 `--score` ask for 4 CPUs and 16 GB per job (`process_medium`); plink2 uses the task's CPUs and 90% of its memory.

Tested on: local Docker (GitHub Actions). PMBB/LPC settings live in the private `pmbb-nf-toolkit-site` repo.

## Testing

```bash
nextflow run . -profile test -stub-run --outdir /tmp/stub     # stub run
nf-test test --tag core                                         # pipeline tests (Docker)
pytest                                                          # unit tests of bin/ (pandas)
```

The genotypes and sample lists are release assets of `pmbb-nf-toolkit-test-data`, read by URL: the SAIGE example genotypes (`syn-saige-extdata-geno-v1`) and the 1000 Genomes GRCh38 core fixture (`core-1kg-hg38-panel-geno-v1`). The weights are synthetic and live in [`tests/data/`](tests/data/). Details and the feasibility entry are in [`tests/README.md`](tests/README.md).

## Upgrading

From the legacy `pmbb-nf-toolkit-plink2-score` (versions before v1.0.0, now archived as `pmbb-nf-toolkit-plink2-score-legacy`):

- This repository replaced the legacy one under the same name at v1.0.0. Nextflow keeps the old history in its cache, so run `nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score` once before `nextflow run ... -r v1.0.0`.
- If you ran `nextflow pull` before dropping, the pull fails and leaves merge conflicts in Nextflow's copy; after that every command, `nextflow drop` included, stops with "Project config file is malformed". Delete the copy and run again: `rm -rf ~/.nextflow/assets/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score` (or under `$NXF_HOME/assets/` if you set it).
- Pin a release with `-r vX.Y.Z`. The legacy tags remain in `pmbb-nf-toolkit-plink2-score-legacy`.
- `pennbiobank/plink2-score:latest` now points at this pipeline's image. Legacy runs that pulled `:latest` should pin `pennbiobank/plink2-score:2025-05-01` instead.

From the workbench `Plink2_Score/plink2_score.nf`:

- Run `nextflow run <repo>`; there is no `plink2_score.config` in the launch directory. Put the old params in a params file (`-params-file params.yaml`) or a config passed with `-c`. Results go to `--outdir` (default `results`), not the launch directory.
- Output paths: the per-score inputs moved from `<cohort>/` to `apply_pgs_input/<val_pop>/`, and the combined score file from the launch directory to `combined_score_files/`. `Summary/plink_score_params.json` is gone; the parameters are in `manifest.json`.
- `chromosome_list` is a list and `xchr_model` a number (`2`, not `'2'`; strings are still accepted). `read_freq` is unset by default (`'auto'` still means "estimate from the data").
- New: `is_chr_separated: false` in a population scores a whole-genome fileset one chromosome at a time; relative weights paths in the descriptor are read from the descriptor's folder; `--publish_dir_mode`.
- Removed: `my_python`, `my_plink2` and `max_chr_bed_size` (the tools come from the image; resources come from `conf/base.config` and your site config) and the workflow-stitching inputs.
- The container is `pennbiobank/plink2-score:<version>`, not `:latest`.
- Every successful run writes `manifest.json` to `--outdir`.

If this pipeline was moved to a new repository or reset (a "swap") and you previously pulled it with Nextflow, the cached copy may be stale. Clear it before running again:

```bash
nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score
```

## Citation

If you use this pipeline, cite it with the metadata in [CITATION.cff](CITATION.cff), and cite PLINK 2: Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ. Second-generation PLINK: rising to the challenge of larger and richer datasets. GigaScience 4, 7 (2015).

## Changelog

See [CHANGELOG.md](CHANGELOG.md) and the [GitHub releases](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score/releases).

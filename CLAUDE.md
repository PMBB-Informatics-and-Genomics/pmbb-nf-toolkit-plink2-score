# pmbb-nf-toolkit-plink2-score

## Contract
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Params: every param is in nextflow_schema.json with type + description. Output directory is `outdir`.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site.
- Docker build context is docker/ only. Never COPY pipeline code into the image.
- Image works under Singularity: tools on the image's ENV PATH (no entrypoint/activation), `procps` installed, and `docker/smoke.sh` checks every tool and package (CONVENTIONS.md, Image rule).
- manifest.version and process.container carry `// x-release-please-version`. Never edit versions by hand.

## Commands
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Tests: `nf-test test --tag core` (all: `nf-test test`)
- README tables: `python3 <actions>/actions/readme-tables/schema_to_md.py`
- Scrub: `pre-commit run --all-files`

## PRs
- Title is a Conventional Commit; use `!` for anything VERSIONING.md calls MAJOR.
- Update README prose in the same PR as behaviour/param changes.

## Pipeline notes
- Flow: descriptor CSV -> `MAKE_APPLY_PGS_INPUT` (per weights file x population; remaps score IDs to the population's when `score_variant_id_format` != `variant_id_format`) -> `JOIN_SCORE_FILES` (per population) + `CLEAN_SAMPLE_LIST` (`--keep` from the first chromosome's .psam/.fam) -> `COMPUTE_SCORES` (plink2 `--score` per population and chromosome) -> `CONCATENATE_PLINK_SCORE_OUTPUTS` (sum chromosomes, AVG = SUM / ALLELE_CT) -> `MAKE_SUMMARY_PLOTS`.
- Population fileset paths are built in `main.nf` (`plinkPrefix()`): `<plink_prefix><chr><plink_suffix>`, or one whole-genome fileset with `is_chr_separated: false` (scored with `--chr`). Paths may be URLs (tests read release assets).
- Score columns are named `<ancestry>.<phenotype>.SCORE`; channels are sorted before joining so column order and snapshots are stable.
- Tests: `conf/test.config` (SAIGE example genotypes, chr1-2, `chr@:#` -> RSID remap) and `tests/kg_panel.config` (1000G GRCh38 core fixture, whole-genome pgen, IDs kept). Weights are synthetic and in-repo (`tests/data/`); `tests/data/kg_panel/make_weights.py` rebuilds the kg_panel ones. Don't add PGS Catalog scores until their licence is settled (test-data TODO).

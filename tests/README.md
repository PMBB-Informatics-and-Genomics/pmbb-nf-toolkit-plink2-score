# Tests

| Layer | Command | Runs in CI |
|---|---|---|
| Pipeline tests, `core` tag: SAIGE example genotypes (per-chromosome pgen, rsIDs; score IDs `chr@:#` remapped by position and alleles) and the 1000 Genomes GRCh38 fixture (whole-genome pgen scored per chromosome, `chr@:#:$r:$a` IDs kept) | `nf-test test --tag core` | every PR |
| Unit tests of `bin/` (variant ID remapping, sample lists, joining, summing chromosomes) | `pytest` | every PR |
| Stub run | `nextflow run . -profile test -stub-run --outdir /tmp/stub` | every PR |

There are no extended (untagged) cases yet. plink2 `--score` is deterministic, so the score inputs, `--keep` files, summed scores and variant lists are snapshotted (`main.nf.test.snap`), and Groovy assertions check sample counts, allele counts, the variants used and the plots.

`conf/test.config` (the `test` profile) is the SAIGE case; [`kg_panel.config`](kg_panel.config) is the 1000 Genomes case. Both read genotypes and sample lists by URL.

## Test data feasibility (OVERHAUL_PLAN §7a)

| Item | Value |
|---|---|
| Datasets | `SYN_SAIGE_EXTDATA_GENO` (release `syn-saige-extdata-geno-v1`: `genotype_100markers_2chr.chr{1,2}.{pgen,pvar,psam}`), `CORE_1KG_HG38_PANEL_GENO` (release `core-1kg-hg38-panel-geno-v1`: `core_1kg_hg38_panel.{pgen,pvar,psam}`) and `SYN_COHORT_TABLES` (release `syn-cohort-tables-v1`: `saige_extdata.random_sample_list.txt`, `kg_panel.random_sample_list.txt`), all in `pmbb-nf-toolkit-test-data`, read by URL. `SYN_PGS_WEIGHTS`, the weights files, are in-repo under [`data/`](data/) (40 KB, used by this pipeline only) |
| Source and licence | Genotypes: SAIGE package example data (GPL-3, synthetic, fake positions) and open 1000 Genomes 30x GRCh38 genotypes (IGSR, redistribution OK). Weights: synthetic, ours (MIT). `data/saige_extdata/` are the legacy workbench test weights (random weights on the 100 synthetic SAIGE markers, fake positions 1..N; not from any real score). `data/kg_panel/` are made by [`data/kg_panel/make_weights.py`](data/kg_panel/make_weights.py) with a seeded RNG from the fixture's `.pvar`: APOE, PNPLA3 and APOL1 variants plus 60 random chr19/chr22 SNPs and one absent ID, with random weights. No PGS Catalog score is shipped (its licences vary per score) |
| Size | Core downloads about 15 MB (SAIGE chr1-2 pgen under 1 MB; 1000 Genomes fixture pgen/pvar/psam about 14 MB; sample lists a few KB). Weights 40 KB in-repo |
| CI runtime | `core` nf-test about 45 s locally (Docker, image prebuilt, 2 tests) |
| §7a option used | Option 1 (subset of public data: the shared core fixtures) for the genotypes; synthetic weights in-repo |

Not covered by CI: `--bfile` populations (the bim path of the ID remapping is unit-tested), `--read_freq`, the `dosage_transformation`, `no_mean_imputation` and `independent_se` modifiers, chrX (`xchr_model`), and two populations in one run.

#!/usr/bin/env python3
"""Build the synthetic weights files of the kg_panel test (deterministic).

Input: core_1kg_hg38_panel.pvar from the pmbb-nf-toolkit-test-data release
core-1kg-hg38-panel-geno-v1 (sha256 edbc0186...4cb9). Usage:
    python3 -I make_weights.py core_1kg_hg38_panel.pvar
Writes EUR.LDL.weights.txt and AFR.LDL.weights.txt next to this script.

Variants: the APOE (rs429358, rs7412), PNPLA3 I148M and APOL1 G1/G2 records of the
fixture, plus 20 chr19 and 40 chr22 SNPs picked with a seeded RNG, plus one ID that is
not in the fixture (plink2 must skip it). Weights are random (seeded): they are not
real effect sizes. EUR names the ALT allele as the effect allele; AFR names REF for
every other variant (other_allele = ALT), so both allele orders are scored.
"""
import random
import sys
from pathlib import Path

KEY = ['chr19:44908684:T:C', 'chr19:44908822:C:T', 'chr22:43928847:C:G',
       'chr22:36265860:A:G', 'chr22:36265988:T:G', 'chr22:36265995:AATAATT:A']
ABSENT = ('chr22', '1000', 'chr22:1000:A:G', 'A', 'G')


def main(pvar):
    rows = []
    with open(pvar) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            chrom, pos, vid, ref, alt = line.rstrip('\n').split('\t')[:5]
            rows.append((chrom, pos, vid, ref, alt))
    by_id = {r[2]: r for r in rows}
    rng = random.Random('nftk-plink2-score-v1')
    snps = [r for r in rows if len(r[3]) == 1 and len(r[4]) == 1 and r[2] not in KEY]
    pick = rng.sample([r for r in snps if r[0] == 'chr19'], 20) + rng.sample([r for r in snps if r[0] == 'chr22'], 40)
    chosen = [by_id[k] for k in KEY] + sorted(pick, key=lambda r: (r[0], int(r[1]))) + [ABSENT]
    out = Path(__file__).resolve().parent
    header = 'chr_name\tchr_position\tvariant_id\teffect_allele\tother_allele\teffect_weight\n'
    with open(out / 'EUR.LDL.weights.txt', 'w') as eur, open(out / 'AFR.LDL.weights.txt', 'w') as afr:
        eur.write(header)
        afr.write(header)
        for i, (chrom, pos, vid, ref, alt) in enumerate(chosen):
            c = chrom.replace('chr', '')
            w_eur = round(rng.uniform(-0.2, 0.2), 6)
            w_afr = round(rng.uniform(-0.2, 0.2), 6)
            eur.write(f'{c}\t{pos}\t{vid}\t{alt}\t{ref}\t{w_eur}\n')
            ea, oa = (ref, alt) if i % 2 else (alt, ref)
            afr.write(f'{c}\t{pos}\t{vid}\t{ea}\t{oa}\t{w_afr}\n')


if __name__ == '__main__':
    main(sys.argv[1])

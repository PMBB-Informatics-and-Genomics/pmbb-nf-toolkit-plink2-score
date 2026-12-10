#!/usr/bin/env python3
"""Turn one PGS weights file into a PLINK 2 --score input for one validation population.

Output columns: ID, ALLELE (effect allele), <ancestry>.<pheno>.SCORE (weight).

When the score file's variant ID format differs from the population's, score variants
are matched to the population's .pvar/.bim by chromosome, position and alleles, and take
the population's variant ID. A score variant whose effect allele is the population's REF
allele (the alleles are listed the other way round) still matches: it gets the
population's ID and keeps its own effect allele and weight, because plink2 counts
copies of the named allele. Unmatched score variants keep their ID; plink2 skips them.
"""
import argparse
import sys

import pandas as pd


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--val_pop', required=True, help='Validation population name')
    p.add_argument('--ancestry', required=True, help='Ancestry label of the score')
    p.add_argument('--pheno', required=True, help='Phenotype label of the score')
    p.add_argument('--plink_flag', required=True, choices=['bfile', 'pfile'], help='Genotype fileset type')
    p.add_argument('--var_files', required=True, nargs='+', help='.pvar or .bim files of the population')
    p.add_argument('--pop_id_format', required=True, help="Variant ID format of the population (e.g. 'RSID', 'chr@:#:$r:$a')")
    p.add_argument('--score_id_format', required=True, help='Variant ID format of the score file')
    p.add_argument('--score_file', required=True, help='PGS weights file')
    p.add_argument('--chr_col', required=True)
    p.add_argument('--pos_col', required=True)
    p.add_argument('--id_col', required=True)
    p.add_argument('--a1_col', required=True, help='Effect allele column')
    p.add_argument('--a2_col', required=True, help='Other allele column')
    p.add_argument('--pgs_col', required=True, help='Weight column')
    p.add_argument('--out', default=None, help='Output file (default <ancestry>.<pheno>.<val_pop>.Apply_PGS_Input.txt)')
    return p.parse_args(argv)


def norm_chr(s):
    """Chromosome labels compared without a 'chr' prefix."""
    return s.astype(str).str.replace(r'^chr', '', regex=True, case=False)


def read_variants(path, plink_flag, positions, chunksize=1_000_000):
    """CHR, POS, ID, ALT, REF of a .pvar or .bim, kept only at the given positions."""
    if plink_flag == 'bfile':
        # .bim: col 5 = A1 (usually ALT), col 6 = A2 (usually REF)
        names, skip = ['CHR', 'ID', 'CM', 'POS', 'ALT', 'REF'], 0
    else:
        skip, names = 0, None
        with open(path) as fh:
            for line in fh:
                if line.startswith('##'):
                    skip += 1
                    continue
                if line.startswith('#CHROM'):
                    names = line.lstrip('#').rstrip('\n').split('\t')
                    skip += 1
                break
        if names is None:  # headerless .pvar: CHROM POS ID REF ALT
            names = ['CHROM', 'POS', 'ID', 'REF', 'ALT']
        names = ['CHR' if n == 'CHROM' else n for n in names]
    keep = []
    reader = pd.read_csv(path, sep=r'\s+', header=None, names=names, skiprows=skip, dtype=str,
                         usecols=['CHR', 'POS', 'ID', 'REF', 'ALT'], chunksize=chunksize, engine='c')
    for chunk in reader:
        chunk = chunk[chunk['POS'].astype('int64').isin(positions)]
        if len(chunk):
            keep.append(chunk)
    if not keep:
        return pd.DataFrame(columns=['CHR', 'POS', 'ID', 'REF', 'ALT'])
    out = pd.concat(keep, ignore_index=True)
    out['POS'] = out['POS'].astype('int64')
    out['CHR'] = norm_chr(out['CHR'])
    return out


def remap_ids(score, variants, a):
    """Replace score variant IDs with population IDs, matching alleles in either order."""
    score = score.copy()
    key = norm_chr(score[a.chr_col]) + ':' + score[a.pos_col].astype('int64').astype(str)
    s_a1 = score[a.a1_col].astype(str).str.upper()
    s_a2 = score[a.a2_col].astype(str).str.upper()
    v = variants.drop_duplicates(subset=['CHR', 'POS', 'REF', 'ALT'], keep='first')
    vkey = v['CHR'] + ':' + v['POS'].astype(str)
    v_ref, v_alt = v['REF'].str.upper(), v['ALT'].str.upper()
    forward = dict(zip(vkey + ':' + v_alt + ':' + v_ref, v['ID']))   # effect allele = ALT
    backward = dict(zip(vkey + ':' + v_ref + ':' + v_alt, v['ID']))  # effect allele = REF
    k = key + ':' + s_a1 + ':' + s_a2
    fwd = k.map(forward)
    bwd = k.map(backward)
    new_id = fwd.fillna(bwd)
    print(f'Forward match (effect allele = ALT): {int(fwd.notna().sum()):,}')
    print(f'Backward match (effect allele = REF): {int((fwd.isna() & bwd.notna()).sum()):,}')
    print(f'Not matched (ID kept, plink2 skips it): {int(new_id.isna().sum()):,}')
    score[a.id_col] = new_id.fillna(score[a.id_col].astype(str))
    return score


def main(argv=None):
    a = parse_args(argv)
    score = pd.read_csv(a.score_file, sep=None, engine='python', dtype={a.id_col: str, a.a1_col: str, a.a2_col: str})
    missing = [c for c in [a.id_col, a.a1_col, a.pgs_col] if c not in score.columns]
    if missing:
        sys.exit(f'{a.score_file}: missing column(s) {missing}; has {list(score.columns)}')

    if a.pop_id_format == a.score_id_format:
        print(f'{a.score_file} and {a.val_pop} use the same variant ID format ({a.score_id_format}): IDs kept')
    else:
        print(f'{a.score_file} uses {a.score_id_format}, {a.val_pop} uses {a.pop_id_format}: '
              'matching variants by chromosome, position and alleles')
        missing = [c for c in [a.chr_col, a.pos_col, a.a2_col] if c not in score.columns]
        if missing:
            sys.exit(f'{a.score_file}: missing column(s) {missing} needed to match variant IDs')
        positions = set(score[a.pos_col].astype('int64'))
        variants = pd.concat([read_variants(f, a.plink_flag, positions) for f in a.var_files], ignore_index=True)
        score = remap_ids(score, variants, a)

    out = score[[a.id_col, a.a1_col, a.pgs_col]].copy()
    out.columns = ['ID', 'ALLELE', f'{a.ancestry}.{a.pheno}.SCORE']
    out_file = a.out or f'{a.ancestry}.{a.pheno}.{a.val_pop}.Apply_PGS_Input.txt'
    out.to_csv(out_file, sep='\t', index=False)
    print(f'Wrote {out_file} ({len(out):,} variants)')


if __name__ == '__main__':
    main()

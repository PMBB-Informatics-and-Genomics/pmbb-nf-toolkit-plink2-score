#!/usr/bin/env python3
"""Add up per-chromosome plink2 --score outputs of one validation population.

Writes <val_pop>.all_computed_PGS_scores.txt (ALLELE_CT, NAMED_ALLELE_DOSAGE_SUM, then
<score>_AVG and <score>_SUM per score, where AVG = SUM / ALLELE_CT) and
<val_pop>.all_computed_PGS_scores.variant_list.txt (variants used, sorted).
"""
import argparse

import pandas as pd

ID_SETS = [['#FID', 'IID'], ['#FID', '#IID'], ['#IID'], ['IID']]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--val_pop', required=True)
    p.add_argument('--score_files', required=True, nargs='+', help='*.sscore files')
    p.add_argument('--variant_lists', required=True, nargs='+', help='*.sscore.vars files')
    a = p.parse_args(argv)

    variants = []
    for f in sorted(a.variant_lists):
        v = pd.read_csv(f, sep='\t', header=None, names=['Variant_ID'], dtype=str)
        variants.append(v)
    var_df = pd.concat(variants).sort_values('Variant_ID', kind='stable')
    var_df.to_csv(f'{a.val_pop}.all_computed_PGS_scores.variant_list.txt', sep='\t', index=False)

    total = None
    for f in sorted(a.score_files):
        df = pd.read_csv(f, sep='\t', dtype={'#FID': str, 'IID': str, '#IID': str})
        ids = next((s for s in ID_SETS if all(c in df.columns for c in s)), None)
        if ids is None:
            raise ValueError(f'{f}: no sample ID columns (has {list(df.columns)})')
        df = df.set_index(ids)
        total = df if total is None else total.add(df, fill_value=0)

    sum_cols = sorted(c for c in total.columns if c.endswith('_SUM') and c != 'NAMED_ALLELE_DOSAGE_SUM')
    for c in sum_cols:
        total[c[:-len('_SUM')] + '_AVG'] = total[c] / total['ALLELE_CT']
    fixed = ['ALLELE_CT', 'NAMED_ALLELE_DOSAGE_SUM']
    rest = sorted(c for c in total.columns if c not in fixed)
    total = total[fixed + rest]
    total.to_csv(f'{a.val_pop}.all_computed_PGS_scores.txt', sep='\t', float_format='%.12g')
    print(f'{a.val_pop}: {len(total):,} samples, {len(sum_cols)} scores, {len(var_df):,} variants')


if __name__ == '__main__':
    main()

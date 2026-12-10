#!/usr/bin/env python3
"""Join the per-score PLINK 2 inputs of one validation population into one --score file.

Rows are (ID, ALLELE); one weight column per score. A variant missing from a score gets
weight 0 there. A variant listed twice with different effect alleles stays as two rows:
plink2 adds up both rows' contributions.
"""
import argparse

import pandas as pd


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--val_pop', required=True)
    p.add_argument('--inputs', required=True, nargs='+', help='*.Apply_PGS_Input.txt files')
    p.add_argument('--out', default=None)
    a = p.parse_args(argv)

    dfs = []
    for f in sorted(a.inputs):
        df = pd.read_csv(f, sep='\t', dtype={'ID': str, 'ALLELE': str}).set_index(['ID', 'ALLELE'])
        dfs.append(df[~df.index.duplicated(keep='first')])
    combined = pd.concat(dfs, axis=1).fillna(0)
    combined = combined.reindex(sorted(combined.columns), axis=1).sort_index()
    out = a.out or f'{a.val_pop}.combined_score_file_for_plink.txt'
    combined.to_csv(out, sep='\t')
    print(f'Wrote {out}: {len(combined):,} rows, {combined.shape[1]} score columns')


if __name__ == '__main__':
    main()

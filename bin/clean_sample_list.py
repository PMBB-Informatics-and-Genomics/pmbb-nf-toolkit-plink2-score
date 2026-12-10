#!/usr/bin/env python3
"""Write a plink2 --keep file: the samples of a .fam/.psam that are in a sample list.

The sample list is read with --id_col: a column name (the file has a header) or a
0-based column number (no header). Output: FID IID, or IID only when the .psam has no
FID column. No header.
"""
import argparse
import sys

import pandas as pd

DELIMS = {'\\t': '\t', 'tab': '\t', '\\s+': r'\s+', 'whitespace': r'\s+', 'space': ' ', 'comma': ','}


def read_fam_psam(path):
    """FID (or None) and IID columns of a .fam or .psam."""
    with open(path) as fh:
        first = fh.readline().rstrip('\n')
    if first.startswith('#FID') or first.startswith('#IID'):
        df = pd.read_csv(path, sep=r'\s+', dtype=str)
        df.columns = [c.lstrip('#') for c in df.columns]
        return df[['FID', 'IID']] if 'FID' in df.columns else df[['IID']]
    # .fam, or a headerless .psam (same column order)
    df = pd.read_csv(path, sep=r'\s+', header=None, usecols=[0, 1], names=['FID', 'IID'], dtype=str)
    return df


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--val_pop', required=True)
    p.add_argument('--sample_list', required=True)
    p.add_argument('--id_col', required=True, help='Column name, or 0-based column number if the file has no header')
    p.add_argument('--delim', default='\\t', help="Delimiter: '\\t', '\\s+', ',' ... (escapes accepted)")
    p.add_argument('--fam_psam', required=True)
    p.add_argument('--out', default=None)
    a = p.parse_args(argv)

    sep = DELIMS.get(a.delim, a.delim)
    if a.id_col.isdigit():
        sample = pd.read_csv(a.sample_list, sep=sep, engine='python', header=None, dtype=str)
        ids = sample[int(a.id_col)]
    else:
        sample = pd.read_csv(a.sample_list, sep=sep, engine='python', dtype=str)
        if a.id_col not in sample.columns:
            sys.exit(f'{a.sample_list}: no column {a.id_col!r}; has {list(sample.columns)}')
        ids = sample[a.id_col]

    fam = read_fam_psam(a.fam_psam)
    kept = fam[fam['IID'].isin(set(ids.dropna()))]
    if kept.empty:
        sys.exit(f'No sample of {a.sample_list} is in {a.fam_psam}')
    out = a.out or f'{a.val_pop}.fam_format_sample_list.txt'
    kept.to_csv(out, sep='\t', index=False, header=False)
    print(f'Wrote {out}: {len(kept):,} of {len(fam):,} samples kept')


if __name__ == '__main__':
    main()

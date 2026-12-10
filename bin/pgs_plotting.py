#!/usr/bin/env python3
"""Box and density plots of z-transformed scores, one pair of plots per phenotype.

Reads <val_pop>.all_computed_PGS_scores.txt and plots each <ancestry>.<pheno>.SCORE_SUM
column (z-scored), grouped by ancestry.
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from scipy.stats import zscore  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', required=True, help='all_computed_PGS_scores.txt')
    p.add_argument('--population', required=True)
    p.add_argument('--ancestry_list', required=True, nargs='+')
    p.add_argument('--phenotype_list', required=True, nargs='+')
    a = p.parse_args(argv)

    data = pd.read_csv(a.data, sep='\t')
    id_col = 'IID' if 'IID' in data.columns else '#IID'
    data = data.rename(columns={id_col: 'IID'}).set_index('IID')

    labels = {}
    for anc in a.ancestry_list:
        for pheno in a.phenotype_list:
            col = f'{anc}.{pheno}.SCORE_SUM'
            if col in data.columns:
                labels[col] = (anc, pheno)
    if not labels:
        raise SystemExit(f'No <ancestry>.<pheno>.SCORE_SUM columns in {a.data}')

    z = data[list(labels)].apply(zscore)
    long = z.reset_index().melt(id_vars='IID')
    long['ancestry_col'] = long['variable'].map(lambda c: labels[c][0])
    long['phenotype_col'] = long['variable'].map(lambda c: labels[c][1])
    ancestries = [x for x in a.ancestry_list if x in set(long['ancestry_col'])]
    long['ancestry_col'] = pd.Categorical(long['ancestry_col'], categories=ancestries, ordered=True)
    pal = sns.color_palette('deep', len(ancestries))

    for pheno, sub in long.groupby('phenotype_col'):
        sub = sub.copy()
        sub['ancestry_col'] = sub['ancestry_col'].cat.remove_unused_categories()
        n = sub['ancestry_col'].nunique()

        ax = sns.boxplot(data=sub, y='ancestry_col', x='value', hue='ancestry_col', palette=pal[:n], legend=False)
        ax.set_title(f'Z-Transformed PRS\nPopulation: {a.population}; Trait: {pheno}')
        ax.set_ylabel('Cohort')
        ax.set_xlabel('PRS (z-score)')
        plt.tight_layout()
        plt.savefig(f'{a.population}.all_computed_PGS_scores.boxplots.{pheno}.png')
        plt.close('all')

        sns.set_theme(style='white', rc={'axes.facecolor': (0, 0, 0, 0)})
        g = sns.FacetGrid(sub, row='ancestry_col', hue='ancestry_col', height=1.5, aspect=7, palette=pal[:n])
        g.map(sns.kdeplot, 'value', bw_adjust=.5, clip_on=False, fill=True, alpha=1, linewidth=1.5, warn_singular=False)
        g.map(sns.kdeplot, 'value', clip_on=False, color='w', lw=2, bw_adjust=.5, warn_singular=False)
        g.map(plt.axhline, y=0, lw=2, clip_on=False)

        def label(x, color, label):
            ax = plt.gca()
            ax.text(0, .2, label, fontweight='bold', color=color, ha='left', va='center', transform=ax.transAxes)

        g.map(label, 'value')
        g.figure.subplots_adjust(hspace=-.5)
        g.set_titles('')
        g.set(yticks=[], xlabel='PRS (Z-Score)', ylabel='')
        g.despine(bottom=True, left=True)
        plt.suptitle(f'PRS Scores by Cohort\nPopulation: {a.population}; Trait: {pheno}', y=0.98)
        plt.savefig(f'{a.population}.all_computed_PGS_scores.densityplots.{pheno}.png')
        plt.close('all')
        sns.reset_defaults()


if __name__ == '__main__':
    main()

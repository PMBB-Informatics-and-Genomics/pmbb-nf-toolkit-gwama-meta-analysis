#!/usr/bin/env python3
"""Combine the per-analysis outputs into the two run-level summary tables.

gwama_meta_all_suggestive.csv: every filtered row, sorted by chromosome, position,
analysis and phenotype. gwama_meta_analysis_sizes.csv: one row per analysis and phenotype.
"""
import argparse

import pandas as pd


def chrom_key(c):
    c = str(c)
    return (0, int(c), '') if c.isdigit() else (1, 0, c)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--filtered', nargs='+', required=True, help='*.meta_filtered.txt files')
    p.add_argument('--sizes', nargs='+', required=True, help='*.meta_n.tsv files')
    p.add_argument('--prefix', default='gwama_meta')
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    dfs = [pd.read_table(f, dtype={'chromosome': str}, low_memory=False) for f in sorted(args.filtered)]
    hits = pd.concat(dfs, ignore_index=True)
    hits['_k'] = hits['chromosome'].map(chrom_key)
    hits = hits.sort_values(by=['_k', 'base_pair_location', 'analysis', 'phenotype'], kind='mergesort')
    hits.drop(columns='_k').to_csv(f'{args.prefix}_all_suggestive.csv', index=False, na_rep='NA')

    sizes = pd.concat([pd.read_table(f, dtype=str, keep_default_na=False) for f in args.sizes], ignore_index=True)
    sizes = sizes.sort_values(by=['analysis', 'phenotype'], kind='mergesort')
    sizes.to_csv(f'{args.prefix}_analysis_sizes.csv', index=False)


if __name__ == '__main__':
    main()

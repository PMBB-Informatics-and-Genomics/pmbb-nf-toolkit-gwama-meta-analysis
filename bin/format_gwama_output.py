#!/usr/bin/env python3
"""Turn one GWAMA result file into GWAS-SSF summary statistics (I/O standard v0).

Adds chromosome and position (GWAMA drops them) from the CHR/POS/MARKERNAME table of the
munged inputs, renames the columns, derives beta and its standard error from the odds ratio
for binary traits, strips a `chr` prefix, drops variants without a p-value and sorts by
chromosome and position. Output is a gzipped TSV with a fixed gzip timestamp, so the same
input always gives the same bytes.
"""
import argparse
import gzip

import numpy as np
import pandas as pd

# GWAMA writes -9 or nan for values it can't compute (e.g. i2 with one study)
MISSING_OK = ['eaf', 'se', 'OR_se', 'p-value', 'q_statistic', 'q_p-value', 'i2', 'n_studies', 'n_samples']

SSF_FIRST = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'standard_error',
             'effect_allele_frequency', 'p_value', 'variant_id', 'n']
EXTRA = ['odds_ratio', 'ci_lower', 'ci_upper', 'z', 'q_statistic', 'q_p_value', 'i2', 'n_studies', 'effects']


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--gwama', required=True, help='GWAMA .out file')
    p.add_argument('--coords', required=True, help='TSV with CHR, POS, MARKERNAME')
    p.add_argument('--out', required=True, help='Output .gz path')
    return p.parse_args(argv)


def sig8(x):
    """Floats as strings with 8 significant digits ('NA' for missing)."""
    return x.map(lambda v: 'NA' if pd.isna(v) else f'{v:.8g}')


def chrom_key(c):
    c = str(c)
    return (0, int(c), '') if c.isdigit() else (1, 0, c)


def format_meta(meta, coords):
    for col in MISSING_OK:
        if col in meta.columns:
            meta[col] = pd.to_numeric(meta[col], errors='coerce').replace(-9, np.nan)

    coords = coords.drop_duplicates(subset='MARKERNAME', keep='first')
    df = meta.merge(coords, left_on='rs_number', right_on='MARKERNAME', how='left')

    out = pd.DataFrame({
        'chromosome': df['CHR'].astype(str).str.replace(r'^chr', '', regex=True, case=False),
        'base_pair_location': pd.to_numeric(df['POS'], errors='coerce').astype('Int64'),
        'effect_allele': df['reference_allele'],
        'other_allele': df['other_allele'],
    })
    if 'OR' in df.columns:
        beta = np.log(df['OR'])
        # np.log can differ in the last bit between CPUs; 8 significant digits keep the
        # output bytes the same everywhere (GWAMA's OR itself has only 6 decimals)
        out['beta'] = sig8(beta)
        out['standard_error'] = sig8((beta - np.log(df['OR_95L'])) / 1.96)
    else:
        out['beta'] = df['beta']
        out['standard_error'] = df['se']
    out['effect_allele_frequency'] = df['eaf']
    out['p_value'] = df['p-value']
    out['variant_id'] = df['rs_number']
    out['n'] = df['n_samples'].astype('Int64')
    if 'OR' in df.columns:
        out['odds_ratio'] = df['OR']
        out['ci_lower'] = df['OR_95L']
        out['ci_upper'] = df['OR_95U']
    else:
        out['ci_lower'] = df['beta_95L']
        out['ci_upper'] = df['beta_95U']
    out['z'] = df['z']
    out['q_statistic'] = df['q_statistic']
    out['q_p_value'] = df['q_p-value']
    out['i2'] = df['i2']
    out['n_studies'] = df['n_studies'].astype('Int64')
    out['effects'] = df['effects']

    out = out.dropna(subset=['p_value'])
    out['_k'] = out['chromosome'].map(chrom_key)
    out = out.sort_values(by=['_k', 'base_pair_location', 'variant_id'], kind='mergesort').drop(columns='_k')
    return out[[c for c in SSF_FIRST + EXTRA if c in out.columns]]


def main(argv=None):
    args = parse_args(argv)
    meta = pd.read_table(args.gwama, low_memory=False)
    coords = pd.read_table(args.coords, dtype={'CHR': str, 'MARKERNAME': str})
    out = format_meta(meta, coords)
    with gzip.GzipFile(args.out, mode='wb', mtime=0) as fh:
        out.to_csv(fh, sep='\t', index=False, na_rep='NA')


if __name__ == '__main__':
    main()

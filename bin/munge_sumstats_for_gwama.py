#!/usr/bin/env python3
"""Rename one cohort's summary statistics to GWAMA input columns and filter by allele frequency.

The column map is a JSON object {GWAMA column: input column}, for example
{"MARKERNAME": "variant_id", "EA": "effect_allele", ...}. Input columns are matched exactly
first, then case-insensitively. Binary traits get OR and its 95% CI from BETA and SE when
the input has no CI; quantitative traits need BETA and SE.

Writes <cohort>.<pheno>.munged.txt (tab-separated) in the output directory.
"""
import argparse
import json
import sys

import numpy as np
import pandas as pd

COL_ORDER = ['CHR', 'POS', 'MARKERNAME', 'EA', 'NEA', 'OR', 'OR_95L', 'OR_95U', 'BETA', 'SE', 'N', 'EAF']


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sumstats', required=True, help='Summary statistics file (tab-separated, may be gzipped)')
    p.add_argument('--cohort', required=True)
    p.add_argument('--pheno', required=True)
    p.add_argument('--trait_type', required=True, choices=['bin', 'quant'])
    p.add_argument('--colmap', required=True, help='JSON file: {GWAMA column: input column}')
    p.add_argument('--min_eaf', type=float, default=0.0,
                   help='Keep variants with min_eaf <= EAF <= 1 - min_eaf (when EAF is mapped)')
    p.add_argument('--out_dir', default='.')
    return p.parse_args(argv)


def resolve_columns(header, colmap):
    """Map input header names to GWAMA names: exact match first, then case-insensitive."""
    lower = {}
    for h in header:
        lower.setdefault(h.lower(), h)
    rename = {}
    for gwama_col, input_col in colmap.items():
        if input_col in header:
            rename[input_col] = gwama_col
        elif str(input_col).lower() in lower:
            rename[lower[str(input_col).lower()]] = gwama_col
    return rename


def munge(df, trait_type):
    if trait_type == 'quant':
        if 'BETA' not in df.columns or 'SE' not in df.columns:
            raise ValueError('A quantitative trait needs BETA and SE columns')
    else:
        if 'OR' in df.columns:
            if 'SE' in df.columns:
                # SE is the standard error of log(OR)
                df['BETA'] = np.log(df['OR'])
                df['OR_95L'] = np.exp(df['BETA'] - 1.96 * df['SE'])
                df['OR_95U'] = np.exp(df['BETA'] + 1.96 * df['SE'])
            elif 'OR_95L' not in df.columns or 'OR_95U' not in df.columns:
                raise ValueError('A binary trait needs OR with a confidence interval (OR_95L, OR_95U) or SE')
        elif 'BETA' in df.columns and 'SE' in df.columns:
            df['OR'] = np.exp(df['BETA'])
            df['OR_95L'] = np.exp(df['BETA'] - 1.96 * df['SE'])
            df['OR_95U'] = np.exp(df['BETA'] + 1.96 * df['SE'])
        else:
            raise ValueError('A binary trait needs OR plus a confidence interval, or BETA and SE')

    if 'N' not in df.columns and 'N_CASE' in df.columns and 'N_CTRL' in df.columns:
        df['N'] = df['N_CASE'] + df['N_CTRL']

    mandatory = ['CHR', 'POS', 'MARKERNAME', 'EA', 'NEA']
    mandatory += ['OR', 'OR_95L', 'OR_95U'] if trait_type == 'bin' else ['BETA', 'SE']
    missing = [c for c in mandatory if c not in df.columns]
    if missing:
        raise ValueError(f'Missing columns after munging: {missing}. Check input_col_names.')
    return df[[c for c in COL_ORDER if c in df.columns]]


def main(argv=None):
    args = parse_args(argv)
    with open(args.colmap) as fh:
        colmap = json.load(fh)
    header = pd.read_table(args.sumstats, nrows=0).columns.tolist()
    rename = resolve_columns(header, colmap)
    chunks = []
    for chunk in pd.read_table(args.sumstats, usecols=list(rename), chunksize=500_000, low_memory=False):
        chunk = chunk.rename(columns=rename)
        if 'EAF' in chunk.columns:
            chunk = chunk[chunk['EAF'].between(args.min_eaf, 1 - args.min_eaf)]
        chunks.append(chunk)
    df = pd.concat(chunks, ignore_index=True)
    out = munge(df, args.trait_type)
    out_file = f'{args.out_dir}/{args.cohort}.{args.pheno}.munged.txt'
    out.to_csv(out_file, sep='\t', na_rep='NA', index=False)
    print(f'{args.cohort} {args.pheno}: {len(out)} variants -> {out_file}', file=sys.stderr)


if __name__ == '__main__':
    main()

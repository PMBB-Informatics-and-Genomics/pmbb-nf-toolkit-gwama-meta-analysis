#!/usr/bin/env python3
"""Keep the variants of one meta-analysis with p_value <= a cutoff, and record its sample size.

Writes <analysis>.<pheno>.meta_filtered.txt (the passing rows with analysis and phenotype
columns in front) and <analysis>.<pheno>.meta_n.tsv (one row: analysis, phenotype,
n_cohorts, cohorts, n_samples = the largest n of any variant, or NA).
"""
import argparse

import pandas as pd


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sumstats', required=True, help='GWAS-SSF meta sumstats (.gz)')
    p.add_argument('--analysis', required=True)
    p.add_argument('--pheno', required=True)
    p.add_argument('--cohorts', required=True, help='Comma-separated cohorts in this meta-analysis')
    p.add_argument('--p_cutoff', type=float, required=True)
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    prefix = f'{args.analysis}.{args.pheno}'
    max_n = None
    kept = []
    for chunk in pd.read_table(args.sumstats, chunksize=400_000, dtype={'chromosome': str}, low_memory=False):
        chunk_n = chunk['n'].max()
        if pd.notna(chunk_n):
            max_n = chunk_n if max_n is None else max(max_n, chunk_n)
        kept.append(chunk[chunk['p_value'] <= args.p_cutoff])
    df = pd.concat(kept, ignore_index=True)
    df.insert(0, 'phenotype', args.pheno)
    df.insert(0, 'analysis', args.analysis)
    df.to_csv(f'{prefix}.meta_filtered.txt', sep='\t', index=False, na_rep='NA')

    cohorts = [c for c in args.cohorts.split(',') if c]
    pd.DataFrame([{
        'analysis': args.analysis,
        'phenotype': args.pheno,
        'n_cohorts': len(cohorts),
        'cohorts': ';'.join(cohorts),
        'n_samples': 'NA' if max_n is None else int(max_n),
    }]).to_csv(f'{prefix}.meta_n.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()

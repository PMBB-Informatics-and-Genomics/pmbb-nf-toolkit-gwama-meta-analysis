#!/usr/bin/env python3
"""Manhattan and QQ plots for one GWAS-SSF meta-analysis file (NEAT-Plots).

Writes <analysis>.<pheno>.manhattan.png, .qq.png and .qq.csv (the QQ points).
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from neat_plots.manhattan_plot import ManhattanPlot  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pheno', required=True)
    p.add_argument('--analysis', required=True)
    p.add_argument('--sumstats', required=True)
    p.add_argument('--out_dir', default='.')
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    prefix = f'{args.out_dir.rstrip("/")}/{args.analysis}.{args.pheno}'
    output_manhattan = f'{prefix}.manhattan.png'
    output_qq = f'{prefix}.qq.png'

    title = f'GWAMA Meta Manhattan for {args.analysis}: {args.pheno.replace("_", " ")}'
    mp = ManhattanPlot(args.sumstats, title=title)
    mp.load_data(delim='\t')
    mp.clean_data(col_map={'chromosome': '#CHROM', 'base_pair_location': 'POS', 'variant_id': 'ID', 'p_value': 'P'})
    mp.get_thinned_data()

    p = mp.thinned['P']
    annot_thresh = 1e-5 if (p < 1e-5).any() else np.nanquantile(p, 10 / len(mp.thinned))
    # Underscores confuse matplotlib's LaTeX-style text
    mp.thinned['ID'] = mp.thinned['ID'].astype(str).str.replace('_', ':')
    mp.update_plotting_parameters(vertical=True, merge_genes=True,
                                  sig=5e-8 if (p < 5e-8).any() else annot_thresh,
                                  sug=annot_thresh, annot_thresh=annot_thresh, ld_block=1e6)
    mp.full_plot(save=output_manhattan, extra_cols={})
    plt.clf()
    print(f'Saved Manhattan plot to: {output_manhattan}')

    mp.qq_plot(save=output_qq)
    print(f'Saved QQ plot to: {output_qq}')


if __name__ == '__main__':
    main()

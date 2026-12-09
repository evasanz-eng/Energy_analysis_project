#!/usr/bin/env python
"""
STEP 3 - Computational alanine scanning on the interface residues.

    ddG(X -> Ala) = - ( contribution of the side-chain atoms beyond CB )

The mutant is not built. As the alanine side chain is contained in that of every
other amino acid except glycine, it is enough to subtract the contribution of the
atoms that disappear on substitution (everything beyond CB; CB and its hydrogens
are kept, since alanine has them). Gly and Ala are excluded from the scan.

A positive ddG means the mutation destabilises the complex, i.e. the residue
contributes favourably to binding. The conventional hot-spot threshold is
ddG >= 2 kcal/mol.

The structure is not relaxed after the substitution, so this measures the direct
enthalpic contribution of the side chain in its crystallographic position, not a
full mutation free energy: absolute values overestimate experimental ones, while
the ranking between residues is considerably more robust.

Usage
-----
    python step3_alascan.py results --hot 2.0

Input
-----
The output folder of Step 2. Reads <pair>_atoms_iface.tsv (per-atom terms for the
interface residues) and <pair>_residues.tsv (per-residue totals).

Output (in the same folder unless --outdir is given)
-----------------------------------------------------
  <pair>_alascan.tsv       per-residue ddG with its elec / vdw / solv breakdown
  <pair>_alascan.png       bar chart, hot spots highlighted
  <pair>_dG_vs_ddG.png     direct interaction energy vs alanine-scan ddG
  summary_step3.txt        hot-spot tables and correlations
"""
import argparse
import glob
import os
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

COL = {'hot': '#2a78d6', 'muted': '#c3c2b7', 'grid': '#e6e5e0', 'text': '#3d3d3a'}
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': COL['muted'], 'axes.labelcolor': COL['text'],
                     'xtick.color': COL['text'], 'ytick.color': COL['text'],
                     'axes.spines.top': False, 'axes.spines.right': False})


def ala_scan(atoms):
    """ddG per residue from the per-atom table written by Step 2."""
    side = atoms[atoms['removed_on_ala']]
    g = side.groupby('res_id')
    out = pd.DataFrame({
        'elec_side': g['elec'].sum(),
        'vdw_side': g['vdw'].sum(),
        'solv_side': g['solv'].sum(),
    })
    out['ddG_ala'] = -(out['elec_side'] + out['vdw_side'] + out['solv_side'])
    return out


def plot_alascan(d, pair, path, hot):
    x = np.arange(len(d))
    is_hot = d['ddG_ala'] >= hot
    fig, ax = plt.subplots(figsize=(max(8, len(d) * 0.16), 4))
    ax.bar(x[~is_hot], d['ddG_ala'][~is_hot], width=0.7, color=COL['muted'],
           label=f'ddG < {hot}')
    ax.bar(x[is_hot], d['ddG_ala'][is_hot], width=0.7, color=COL['hot'],
           label=f'Hot spot (ddG >= {hot} kcal/mol)')
    ax.axhline(0, color=COL['muted'], lw=0.8)
    ax.axhline(hot, color=COL['hot'], lw=0.6, ls=':')
    for xi, (rid, v) in zip(x[is_hot], d.loc[is_hot, ['res_id', 'ddG_ala']].values):
        ax.annotate(rid, (xi, v), textcoords='offset points', xytext=(0, 3), ha='center',
                    fontsize=6, rotation=90, color=COL['text'])
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.25 * (hi - lo))
    ax.set_xticks(x)
    ax.set_xticklabels(d['res_id'], rotation=90, fontsize=6)
    ax.set_ylabel('ddG (X->Ala), kcal/mol')
    ax.set_title(f'Interface {pair}: alanine scanning (positive = destabilising)',
                 loc='left', fontsize=10, color=COL['text'])
    ax.grid(axis='y', color=COL['grid'], lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_dg_vs_ddg(d, pair, path, hot):
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(d['total'], d['ddG_ala'], s=30, color=COL['hot'], edgecolor='white', lw=1)
    lim = [min(d['total'].min(), -d['ddG_ala'].max()) - 1,
           max(d['total'].max(), -d['ddG_ala'].min()) + 1]
    ax.plot(lim, [-v for v in lim], color=COL['muted'], lw=0.8, ls='--',
            label='ddG = -dG_res')
    # label the residues furthest from the diagonal: those where the backbone carries
    # the interaction rather than the side chain
    dev = (d['ddG_ala'] + d['total']).abs()
    for rid, xv, yv in d.loc[dev.sort_values(ascending=False).index[:8],
                             ['res_id', 'total', 'ddG_ala']].values:
        ax.annotate(rid, (xv, yv), textcoords='offset points', xytext=(4, 2), fontsize=6,
                    color=COL['text'])
    r = np.corrcoef(d['total'], d['ddG_ala'])[0, 1] if len(d) > 2 else np.nan
    ax.set_xlabel('Residue interaction dG_res (kcal/mol)')
    ax.set_ylabel('Alanine-scan ddG (kcal/mol)')
    ax.set_title(f'{pair}: direct energy vs alanine scan (r = {r:.2f})', loc='left',
                 fontsize=10, color=COL['text'])
    ax.grid(color=COL['grid'], lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('step2dir', help='output folder of Step 2')
    ap.add_argument('--hot', type=float, default=2.0,
                    help='hot-spot threshold in kcal/mol (default 2.0, the conventional one)')
    ap.add_argument('--pairs', nargs='+',
                    help='chain pairs to process (default: all found in step2dir)')
    ap.add_argument('--outdir', help='output folder (default: the Step 2 folder)')
    args = ap.parse_args()
    outdir = args.outdir or args.step2dir
    os.makedirs(outdir, exist_ok=True)

    if args.pairs:
        pairs = [p.replace(':', '-') for p in args.pairs]
    else:
        pairs = sorted(re.sub(r'_atoms_iface\.tsv$', '', os.path.basename(f))
                       for f in glob.glob(os.path.join(args.step2dir, '*_atoms_iface.tsv')))
    if not pairs:
        ap.error(f'no *_atoms_iface.tsv found in {args.step2dir}; run step2_energy.py first')

    lines = []

    def log(msg=''):
        print(msg)
        lines.append(msg)

    log('STEP 3 - computational alanine scanning')
    log(f'Step 2 results: {args.step2dir}')
    log(f'Hot-spot threshold: ddG >= {args.hot} kcal/mol')

    corr = {}
    for pair in pairs:
        atoms = pd.read_csv(os.path.join(args.step2dir, f'{pair}_atoms_iface.tsv'), sep='\t')
        res = pd.read_csv(os.path.join(args.step2dir, f'{pair}_residues.tsv'), sep='\t')

        scan = ala_scan(atoms)
        d = res[res['interface']].set_index('res_id').join(scan, how='left')
        d['ddG_ala'] = d['ddG_ala'].fillna(0.0)
        # Gly and Ala have no side chain beyond CB: excluded from the scan
        d = d[~d['resname'].isin(['GLY', 'ALA'])].reset_index()

        log(f'\n=== Interface {pair}  ({len(d)} interface residues scanned, '
            f'Gly/Ala excluded) ===')
        hot = d[d['ddG_ala'] >= args.hot].sort_values('ddG_ala', ascending=False)
        log(f'  {len(hot)} hot spots (ddG >= {args.hot} kcal/mol)')
        if len(hot):
            log(f'    {"residue":12} {"ddG":>7} {"elec":>8} {"vdw":>8} {"solv":>8}')
            for r in hot.itertuples():
                log(f'    {r.res_id:12} {r.ddG_ala:7.2f} {r.elec_side:8.2f} '
                    f'{r.vdw_side:8.2f} {r.solv_side:8.2f}')

        d.sort_values('ddG_ala', ascending=False)[
            ['chain', 'resnum', 'resname', 'res_id', 'ddG_ala',
             'elec_side', 'vdw_side', 'solv_side', 'total']].to_csv(
            os.path.join(outdir, f'{pair}_alascan.tsv'), sep='\t', index=False,
            float_format='%.3f')

        plot_alascan(d, pair, os.path.join(outdir, f'{pair}_alascan.png'), args.hot)
        r = plot_dg_vs_ddg(d, pair, os.path.join(outdir, f'{pair}_dG_vs_ddG.png'), args.hot)
        corr[pair] = r
        log(f'  Correlation dG_res vs ddG: r = {r:.2f}')

    log('\n=== Summary ===')
    log(f'{"pair":6} {"r(dG,ddG)":>10}')
    for p, r in corr.items():
        log(f'{p:6} {r:10.2f}')
    with open(os.path.join(outdir, 'summary_step3.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()

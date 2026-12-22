#!/usr/bin/env python
"""
STEP 1b - Distance cutoff scan: the table that justifies choosing 7 A.

The total interaction energy does not depend on the cutoff: it is computed over
every atom pair. What the cutoff decides is which residues get called "interface
residues" and therefore enter the per-residue analysis and the alanine scanning.
So the question to answer is: from which distance on does adding more residues
stop adding interaction energy?

For each cutoff this script reports, per chain pair:
  n_res      residues within the cutoff of the partner chain
  E_iface    their electrostatic + van der Waals energy
  %E         that, as a fraction of the pair's total Eelec + Evdw
  %solv      the same for the desolvation term
  %dG        the same for the total

The energies are computed once and only the threshold changes, so the scan costs
little more than a single Step 2 run.

Usage
-----
    python step1b_cutoff_scan.py data/2VGB_final.pdbqt --vdw data/vdwprm \\
        --pairs A:B A:C --cutoffs 3.5 4 5 6 7 8 9 10 \\
        --asa naccess --naccess /abs/path/NACCESS/naccess --vdw_heavy \\
        --outdir results

Output
------
  cutoff_scan.tsv      the full table
  cutoff_scan.png      %E captured against cutoff, one line per interface
  cutoff_scan.txt      the same table as text, ready to paste into the report
"""
import argparse
import os

import numpy as np
import pandas as pd

import energy_lib as el


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdbqt', help='structure with hydrogens and charges')
    ap.add_argument('--vdw', default='data/vdwprm')
    ap.add_argument('--pairs', nargs='+', default=['A:B', 'A:C'])
    ap.add_argument('--cutoffs', nargs='+', type=float,
                    default=[3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0])
    ap.add_argument('--asa', choices=['shrake', 'naccess'], default='shrake')
    ap.add_argument('--naccess', help='absolute path to the naccess executable')
    ap.add_argument('--vdw_heavy', action='store_true',
                    help='vdW over heavy atoms only, as in Step 2')
    ap.add_argument('--outdir', default='results')
    args = ap.parse_args()
    if args.asa == 'naccess' and not args.naccess:
        ap.error('--asa naccess requires --naccess with an absolute path')

    os.makedirs(args.outdir, exist_ok=True)
    params = el.read_vdw_params(args.vdw)
    at = el.read_pdbqt(args.pdbqt, params, vdw_heavy_only=args.vdw_heavy)

    rows, lines = [], []

    def log(m=''):
        print(m)
        lines.append(m)

    log('STEP 1b - distance cutoff scan')
    log(f'  structure {args.pdbqt}')
    log(f'  vdW heavy atoms only: {args.vdw_heavy};  ASA: {args.asa}')

    for p in args.pairs:
        c1, c2 = p.split(':')
        pair = f'{c1}-{c2}'
        at1, at2 = at[at.chain == c1], at[at.chain == c2]
        if len(at1) == 0 or len(at2) == 0:
            log(f'  {pair}: chain missing, skipped')
            continue

        en = el.interchain_energies(at1, at2)
        d1, d2, asa = el.solvation_change(at1, at2, args.asa, args.naccess)

        atoms = pd.concat([at1, at2]).copy()
        atoms['elec'] = np.concatenate([en['elec1'], en['elec2']])
        atoms['vdw'] = np.concatenate([en['vdw1'], en['vdw2']])
        atoms['solv'] = pd.concat([d1, d2])

        g = atoms.groupby('res_id', sort=False)
        res = el.residue_table(atoms).set_index('res_id')
        res['ev'] = g['elec'].sum() + g['vdw'].sum()
        res['solv'] = g['solv'].sum()
        # Each residue's own interaction energy is counted once per chain, and
        # the elec/vdW arrays hold each pair's energy on both atoms, so the sum
        # over all residues is twice the pair total. The solvation term is not
        # doubled: it is a per-atom quantity.
        E_tot = en['elec1'].sum() + en['vdw1'].sum()
        S_tot = atoms['solv'].sum()
        G_tot = E_tot + S_tot

        from step2_energy import min_dist_to_partner
        res['min_dist'] = pd.concat([min_dist_to_partner(at1, at2),
                                     min_dist_to_partner(at2, at1)])

        log(f'\n=== {pair} ===')
        log(f'  Eelec+Evdw {E_tot:9.2f}   dGsolv {S_tot:8.2f}   dG {G_tot:9.2f} kcal/mol')
        log(f'  {"cutoff":>7} {"n_res":>6} {"E_iface":>10} {"%E":>7} {"%solv":>7} {"%dG":>7}')
        for cut in args.cutoffs:
            m = res['min_dist'] < cut
            e = res.loc[m, 'ev'].sum() / 2.0     # undo the double counting
            s = res.loc[m, 'solv'].sum()
            row = dict(pair=pair, cutoff=cut, n_res=int(m.sum()),
                       E_iface=e, pct_E=100*e/E_tot if E_tot else np.nan,
                       solv_iface=s, pct_solv=100*s/S_tot if S_tot else np.nan,
                       dG_iface=e+s, pct_dG=100*(e+s)/G_tot if G_tot else np.nan)
            rows.append(row)
            log(f'  {cut:7.1f} {row["n_res"]:6d} {e:10.2f} {row["pct_E"]:6.1f}% '
                f'{row["pct_solv"]:6.1f}% {row["pct_dG"]:6.1f}%')

    if not rows:
        return
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.outdir, 'cutoff_scan.tsv'), sep='\t', index=False,
              float_format='%.3f')

    log('\nHow to read it: a wider cutoff always captures a bit more energy, so')
    log('the question is what each extra residue buys. Cost against benefit from')
    log('the chosen cutoff to the widest one scanned:')
    ref = 7.0 if 7.0 in list(df.cutoff) else float(df.cutoff.median())
    for pair, sub in df.groupby('pair'):
        sub = sub.sort_values('cutoff').set_index('cutoff')
        if ref not in sub.index:
            continue
        a, b = sub.loc[ref], sub.iloc[-1]
        log(f'  {pair}: at {ref:.1f} A, {int(a.n_res)} residues capture {a.pct_E:.1f}% of '
            f'Eelec+Evdw and {a.pct_solv:.0f}% of the desolvation.')
        log(f'        widening to {sub.index[-1]:.1f} A adds '
            f'{100*(b.n_res-a.n_res)/a.n_res:.0f}% more residues for '
            f'{b.pct_E-a.pct_E:+.1f} points of energy.')
    log('\nNote the %solv column at the short cutoffs: below about 6 A the')
    log('desolvation term is not even captured correctly (values far from 100%),')
    log('because residues that lose surface on association sit further out than')
    log('the ones making direct contacts.')

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for pair, sub in df.groupby('pair'):
            sub = sub.sort_values('cutoff')
            ax[0].plot(sub.cutoff, sub.pct_E, 'o-', label=pair)
            ax[1].plot(sub.cutoff, sub.n_res, 'o-', label=pair)
        for a, yl in zip(ax, ['% of Eelec+Evdw captured', 'interface residues']):
            a.axvline(7.0, color='grey', ls='--', lw=1)
            a.set_xlabel('distance cutoff (Å)')
            a.set_ylabel(yl)
            a.legend(fontsize=8)
            a.grid(alpha=.3)
        ax[0].set_ylim(0, 102)
        fig.suptitle('Choice of the interface distance cutoff', fontsize=11)
        fig.tight_layout()
        fig.savefig(os.path.join(args.outdir, 'cutoff_scan.png'), dpi=200)
        log(f'\n  figure -> {os.path.join(args.outdir, "cutoff_scan.png")}')
    except Exception as exc:
        log(f'\n  (no figure: {exc})')

    with open(os.path.join(args.outdir, 'cutoff_scan.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()

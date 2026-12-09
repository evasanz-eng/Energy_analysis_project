#!/usr/bin/env python
"""
STEP 2 - Interaction energy between protein chains.

    dG(A-B) = dG_elec + dG_vdw + dG_solv(AB) - dG_solv(A) - dG_solv(B)

Computes the three energy terms for every requested chain pair, decomposes them
per residue, classifies the strongest residue-residue interactions, and compares
the distance-based interface with an energy-based one.

Usage
-----
    python step2_energy.py data/2vgb_amberff.pdbqt --vdw data/2vgb_amberff.vdwprm \\
        --pairs A:B A:C A:D C:D B:D B:C --cutoff 7.0 \\
        --vdw_heavy --asa naccess --naccess ../NACCESS/naccess --outdir results

Input
-----
PDBQT with hydrogens, partial charges and force-field atom types, plus the
matching vdW/solvation parameter file. Both come from Step 1.3 (either the
GROMACS/amber99sb-ildn route via prepare_files_from_gromacs.py, or
check_structure --add_charges CMIP with data/vdwprm).

Output (in --outdir, one set per chain pair)
--------------------------------------------
  <pair>_residues.tsv        per-residue Eelec, Evdw, dGsolv, dG, dASA, flags
  <pair>_atoms_iface.tsv     per-atom terms for interface residues (input to Step 3)
  <pair>_residue_pairs.tsv   strongest residue-residue interactions + type
  <pair>_clashes.tsv         atom pairs with Evdw above the clash threshold
  <pair>_energies.png        per-residue energy components
  summary_step2.txt          totals, interface checks, interaction tables
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import energy_lib as el

COL = {'elec': '#2a78d6', 'vdw': '#eb6834', 'solv': '#1baf7a', 'total': '#3d3d3a',
       'muted': '#c3c2b7', 'grid': '#e6e5e0', 'text': '#3d3d3a'}
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': COL['muted'], 'axes.labelcolor': COL['text'],
                     'xtick.color': COL['text'], 'ytick.color': COL['text'],
                     'axes.spines.top': False, 'axes.spines.right': False})

ACID = {'ASP': {'OD1', 'OD2'}, 'GLU': {'OE1', 'OE2'}}
BASE = {'LYS': {'NZ'}, 'ARG': {'NE', 'NH1', 'NH2'}, 'HIP': {'ND1', 'NE2'}}


# --------------------------------------------------------------------------- helpers
def min_dist_to_partner(at1, at2):
    """Minimum heavy-atom distance from each residue of at1 to any heavy atom of at2."""
    h1, h2 = at1[~at1.is_h], at2[~at2.is_h]
    d, _ = cKDTree(h2[['x', 'y', 'z']].values).query(h1[['x', 'y', 'z']].values)
    return pd.Series(d, index=h1.index).groupby(h1['res_id']).min()


def _charged(atoms, groups):
    return atoms[[n in groups.get(r, ()) for r, n in zip(atoms.resname, atoms.name)]]


def _mind(a, b):
    if len(a) == 0 or len(b) == 0:
        return np.inf
    return np.sqrt(((a[['x', 'y', 'z']].values[:, None] - b[['x', 'y', 'z']].values[None]) ** 2)
                   .sum(-1)).min()


def classify_pair(ra, rb, e_elec, e_vdw):
    """Geometric classification of a residue-residue interaction."""
    types = []
    acid_a, base_a = _charged(ra, ACID), _charged(ra, BASE)
    acid_b, base_b = _charged(rb, ACID), _charged(rb, BASE)
    d_ion = min(_mind(acid_a, base_b), _mind(base_a, acid_b))
    if d_ion <= 4.0:
        types.append('salt bridge')
    elif d_ion <= 7.0:
        types.append('ion pair (4-7 A)')
    if min(_mind(acid_a, acid_b), _mind(base_a, base_b)) <= 5.0:
        types.append('like-charge (repulsive)')
    pol_h = lambda r: r[r['type'].isin(['HN', 'HO', 'HD', 'H'])  & r['is_h']]
    acc = lambda r: r[r['element'].isin(['N', 'O'])]
    if min(_mind(pol_h(ra), acc(rb)), _mind(acc(ra), pol_h(rb))) <= 2.5:
        types.append('H-bond')
    if _mind(ra[ra.element == 'C'], rb[rb.element == 'C']) <= 4.5:
        types.append('hydrophobic/vdW contact')
    dmin = _mind(ra[~ra.is_h], rb[~rb.is_h])
    if not types:
        types.append('long-range electrostatic' if abs(e_elec) > abs(e_vdw) else 'weak')
    return '; '.join(types), dmin


def short(res_id):
    return res_id.split(':', 1)[1]


# --------------------------------------------------------------------------- plot
def plot_components(df, pair, path):
    d = df[df.interface].copy()
    x = np.arange(len(d))
    fig, axes = plt.subplots(4, 1, figsize=(max(8, len(d) * 0.16), 9), sharex=True)
    for ax, (col, title) in zip(axes, [('elec', 'Electrostatic'), ('vdw', 'van der Waals'),
                                       ('solv', 'Solvation (dASA)'), ('total', 'Total dG')]):
        ax.bar(x, d[col], width=0.7, color=COL[col])
        ax.axhline(0, color=COL['muted'], lw=0.8)
        ax.set_title(title, loc='left', fontsize=10, color=COL['text'])
        ax.set_ylabel('kcal/mol')
        ax.grid(axis='y', color=COL['grid'], lw=0.6)
        ax.set_axisbelow(True)
    chains = d['chain'].values
    split = np.argmax(chains != chains[0]) if (chains != chains[0]).any() else None
    for ax in axes:
        if split:
            ax.axvline(split - 0.5, color=COL['muted'], lw=0.8, ls='--')
    axes[-1].set_xticks(x)
    axes[-1].set_xticklabels([f'{c}:{short(r)}' for c, r in zip(d.chain, d.res_id)],
                             rotation=90, fontsize=6)
    fig.suptitle(f'Interface {pair}: per-residue interaction energy with the partner chain',
                 x=0.01, ha='left', fontsize=11, color=COL['text'])
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------- analysis
def analyse_pair(at, c1, c2, args, log):
    pair = f'{c1}-{c2}'
    at1 = at[at.chain == c1]
    at2 = at[at.chain == c2]
    log(f'\n=== Interface {pair}  ({len(at1)} + {len(at2)} atoms) ===')

    en = el.interchain_energies(at1, at2, vdw_cap=args.vdw_cap)
    d1, d2, asa = el.solvation_change(at1, at2, args.asa, args.naccess)

    cl = en['clashes']
    if len(cl):
        log(f'  WARNING: {len(cl)} atom pairs with Evdw > 2 kcal/mol '
            f'({cl.Evdw.sum():.1f} kcal/mol in total)')
        for r in cl.head(8).itertuples():
            log(f'    {r.res1:12} {r.atom1:4}  {r.res2:12} {r.atom2:4}  d={r.dist:4.2f} A  '
                f'Evdw={r.Evdw:7.1f}')
        cl.to_csv(os.path.join(args.outdir, f'{pair}_clashes.tsv'), sep='\t', index=False,
                  float_format='%.3f')

    atoms = pd.concat([at1, at2])
    atoms['elec'] = np.concatenate([en['elec1'], en['elec2']])
    atoms['vdw'] = np.concatenate([en['vdw1'], en['vdw2']])
    atoms['solv'] = pd.concat([d1, d2])
    atoms['asa_complex'] = asa['asa_complex']
    atoms['asa_free'] = asa['asa_free']

    E_elec, E_vdw = en['elec1'].sum(), en['vdw1'].sum()
    G_solv = atoms['solv'].sum()
    G_tot = E_elec + E_vdw + G_solv
    log(f'  Eelec            {E_elec:10.2f} kcal/mol')
    log(f'  Evdw             {E_vdw:10.2f} kcal/mol')
    log(f'  dGsolv(AB-A-B)   {G_solv:10.2f} kcal/mol')
    log(f'  dG(A-B) total    {G_tot:10.2f} kcal/mol')
    log(f'  Buried ASA       {(atoms.asa_free - atoms.asa_complex).sum():10.1f} A2')

    # ---- per-residue table
    g = atoms.groupby('res_id', sort=False)
    res = el.residue_table(atoms).set_index('res_id')
    res['elec'] = g['elec'].sum()
    res['vdw'] = g['vdw'].sum()
    res['solv'] = g['solv'].sum()
    res['total'] = res[['elec', 'vdw', 'solv']].sum(axis=1)
    res['dASA'] = g['asa_free'].sum() - g['asa_complex'].sum()
    mind = pd.concat([min_dist_to_partner(at1, at2), min_dist_to_partner(at2, at1)])
    res['min_dist'] = mind
    res['interface'] = res['min_dist'] < args.cutoff
    res['energy_iface'] = res['total'].abs() >= args.ethr

    # ---- does the distance-based interface capture the energy?
    i1 = res.index[res.interface & (res.chain == c1)]
    i2 = res.index[res.interface & (res.chain == c2)]
    e_if = en['res_elec'].loc[i1, i2].values.sum() + en['res_vdw'].loc[i1, i2].values.sum()
    s_if = res.loc[res.interface, 'solv'].sum()
    log(f'\n  Distance interface (< {args.cutoff} A): {len(i1)} residues in {c1}, '
        f'{len(i2)} in {c2}')
    log(f'    Eelec+Evdw between interface residues {e_if:9.2f}  of {E_elec + E_vdw:9.2f} '
        f'({100 * e_if / (E_elec + E_vdw):.0f} %)')
    log(f'    dGsolv of interface residues          {s_if:9.2f}  of {G_solv:9.2f} '
        f'({100 * s_if / G_solv:.0f} %)')

    # ---- distance vs energy criterion
    D, E = set(res.index[res.interface]), set(res.index[res.energy_iface])
    log(f'\n  Energy interface (|dG_res| >= {args.ethr} kcal/mol): {len(E)} residues')
    log(f'    in both: {len(D & E)}   distance only: {len(D - E)}   energy only: {len(E - D)}'
        f'   Jaccard = {len(D & E) / len(D | E):.2f}')
    far = res.loc[sorted(E - D, key=lambda r: res.loc[r, 'total'])]
    if len(far):
        log('    energy-only residues (outside the distance cutoff):')
        for rid, r in far.head(10).iterrows():
            log(f'      {rid:12} dG={r.total:7.2f}  elec={r.elec:7.2f}  dmin={r.min_dist:5.1f} A')

    # ---- strongest residue pairs
    pe = en['res_elec'].stack().rename('elec').to_frame()
    pe['vdw'] = en['res_vdw'].stack()
    pe['e_int'] = pe['elec'] + pe['vdw']
    pe = pe.reindex(pe['e_int'].abs().sort_values(ascending=False).index).head(args.top)
    rows = []
    for (ra, rb), r in pe.iterrows():
        kind, dmin = classify_pair(atoms[atoms.res_id == ra], atoms[atoms.res_id == rb],
                                   r.elec, r.vdw)
        rows.append((ra, rb, r.elec, r.vdw, r.e_int, dmin, kind))
    pairs = pd.DataFrame(rows, columns=['res1', 'res2', 'elec', 'vdw', 'E_int',
                                        'min_dist', 'type'])
    log(f'\n  Top {args.top} residue-residue interactions (kcal/mol)')
    log(f'    {"res1":12} {"res2":12} {"elec":>8} {"vdw":>8} {"E_int":>8} {"dmin":>5}  type')
    for r in pairs.itertuples():
        log(f'    {r.res1:12} {r.res2:12} {r.elec:8.2f} {r.vdw:8.2f} {r.E_int:8.2f} '
            f'{r.min_dist:5.1f}  {r.type}')

    # ---- outputs
    res_out = res.reset_index()[['chain', 'resnum', 'resname', 'res_id', 'min_dist', 'interface',
                                 'energy_iface', 'dASA', 'elec', 'vdw', 'solv', 'total']]
    res_out.to_csv(os.path.join(args.outdir, f'{pair}_residues.tsv'), sep='\t', index=False,
                   float_format='%.3f')
    pairs.to_csv(os.path.join(args.outdir, f'{pair}_residue_pairs.tsv'), sep='\t', index=False,
                 float_format='%.3f')

    # per-atom terms for the interface residues: this is what Step 3 reads
    iface_ids = set(res.index[res.interface])
    sub = atoms[atoms['res_id'].isin(iface_ids)].copy()
    sub['removed_on_ala'] = el.ala_removed_mask(sub)
    sub[['chain', 'resnum', 'resname', 'res_id', 'name', 'type',
         'elec', 'vdw', 'solv', 'removed_on_ala']].to_csv(
        os.path.join(args.outdir, f'{pair}_atoms_iface.tsv'), sep='\t', index=False,
        float_format='%.4f')

    plot_components(res.reset_index(), pair, os.path.join(args.outdir, f'{pair}_energies.png'))
    return dict(pair=pair, elec=E_elec, vdw=E_vdw, solv=G_solv, total=G_tot,
                buried=(atoms.asa_free - atoms.asa_complex).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdbqt', help='PDBQT with H, charges and force-field atom types')
    ap.add_argument('--vdw', default='data/vdwprm', help='vdW/solvation parameter file')
    ap.add_argument('--pairs', nargs='+', default=['A:B', 'A:C', 'A:D'],
                    help='chain pairs (default: the 3 D2-distinct interfaces)')
    ap.add_argument('--cutoff', type=float, default=7.0, help='interface distance cutoff (A)')
    ap.add_argument('--ethr', type=float, default=0.5,
                    help='|dG_res| threshold for the energy-based interface (kcal/mol)')
    ap.add_argument('--asa', choices=['shrake', 'naccess'], default='shrake',
                    help='surface method (naccess needs --naccess)')
    ap.add_argument('--naccess', help='path to the naccess executable')
    ap.add_argument('--vdw_heavy', action='store_true',
                    help='compute the vdW term over heavy atoms only; hydrogens keep their '
                         'charges but contribute no Lennard-Jones (see the report, Step 2)')
    ap.add_argument('--vdw_cap', type=float, default=None,
                    help='cap each atom-pair vdW energy at this value (sensitivity analysis)')
    ap.add_argument('--top', type=int, default=20, help='residue pairs to list')
    ap.add_argument('--outdir', default='results', help='output folder')
    args = ap.parse_args()
    if args.asa == 'naccess' and not args.naccess:
        ap.error('--asa naccess requires --naccess /path/to/naccess')

    os.makedirs(args.outdir, exist_ok=True)
    lines = []

    def log(msg=''):
        print(msg)
        lines.append(msg)

    params = el.read_vdw_params(args.vdw)
    at = el.read_pdbqt(args.pdbqt, params, vdw_heavy_only=args.vdw_heavy)
    log(f'STEP 2 - interaction energies')
    log(f'Structure : {args.pdbqt}  ({len(at)} atoms, chains {"".join(at.chain.unique())}, '
        f'total charge {at.charge.sum():.2f})')
    log(f'Parameters: {args.vdw}  ({len(params)} atom types)')
    log(f'Surfaces  : {args.asa}        vdW on heavy atoms only: {args.vdw_heavy}')
    for ch, q in at.groupby('chain')['charge'].sum().items():
        log(f'  chain {ch}: net charge {q:6.2f}')

    summary = [analyse_pair(at, *p.split(':'), args, log) for p in args.pairs]
    log('\n=== Summary (kcal/mol) ===')
    log(f'{"pair":6} {"Eelec":>9} {"Evdw":>9} {"dGsolv":>9} {"dG":>9} {"buriedASA":>10}')
    for s in summary:
        log(f'{s["pair"]:6} {s["elec"]:9.2f} {s["vdw"]:9.2f} {s["solv"]:9.2f} '
            f'{s["total"]:9.2f} {s["buried"]:10.1f}')
    pd.DataFrame(summary).to_csv(os.path.join(args.outdir, 'summary_step2.tsv'),
                                 sep='\t', index=False, float_format='%.3f')
    with open(os.path.join(args.outdir, 'summary_step2.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()

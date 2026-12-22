#!/usr/bin/env python
"""
STEP 5 - Effect of known sequence variants on the interaction energy.

For each variant, rebuilds the mutated side chain with biobb_structure_checking
(mutateside), regenerates the PDBQT with the same protocol used for the wild
type, re-evaluates the interaction energy of the requested interfaces, and
compares against the wild type.

Note on a homotetramer: a sequence variant is present in all four copies of the
chain, so by default the mutation is applied to every chain. Use --chains to
restrict it.

Usage:
    # 1. check which annotated variants fall inside an analysed interface
    python step5_variants.py --interfaces results/interface_7.0.tsv \\
        --variants R486W T384M G332S --list_only

    # 2. build the mutants and evaluate them
    python step5_variants.py data/2VGB_protein.pdb \\
        --variants R486W T384M --pairs A:B A:C \\
        --vdw data/vdwprm --charges CMIP \\
        --asa naccess --naccess ../NACCESS/naccess \\
        --wt results/summary_step2.tsv --outdir results_variants

Variants are given in one-letter form (R486W: Arg486 -> Trp) or three-letter
form (Arg486Trp). The wild-type residue is checked against the structure and a
mismatch stops that variant.

Output:
  <outdir>/<variant>.pdbqt - mutant structure
  <outdir>/<variant>/ - full Step 2 output for the mutant
  <outdir>/variants_summary.tsv - dG per interface, wild type vs each variant
  <outdir>/summary_step5.txt - log
"""
import argparse
import os
import re
import subprocess
import sys

import pandas as pd

import energy_lib as el

THREE = {'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys', 'Q': 'Gln', 'E': 'Glu',
         'G': 'Gly', 'H': 'His', 'I': 'Ile', 'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe',
         'P': 'Pro', 'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val'}
UPPER3 = {v.upper(): v for v in THREE.values()}


def parse_variant(text):
    """ 'R486W' or 'Arg486Trp' -> (wt3, resnum, mut3). Returns None if unparsable. """
    m = re.fullmatch(r'([A-Z])(\d+)([A-Z])', text.strip().upper())
    if m and m.group(1) in THREE and m.group(3) in THREE:
        return THREE[m.group(1)], int(m.group(2)), THREE[m.group(3)]
    m = re.fullmatch(r'([A-Za-z]{3})(\d+)([A-Za-z]{3})', text.strip())
    if m and m.group(1).upper() in UPPER3 and m.group(3).upper() in UPPER3:
        return UPPER3[m.group(1).upper()], int(m.group(2)), UPPER3[m.group(3).upper()]
    return None


def interface_positions(path):
    """ {resnum: set(pairs)} from the Step 1 interface TSV. """
    df = pd.read_csv(path, sep = '\t')
    out = {}
    for r in df.itertuples():
        out.setdefault(int(r.resnum), set()).add(r.pair)
    return out


def build_mutant(pdb_in, variant, chains, out_pdbqt, charges, extra_ops, dry_run = False):
    """ Run check_structure: mutateside + the wild-type preparation protocol. """
    wt3, num, mut3 = variant
    muts = ','.join(f'{c}:{wt3}{num}{mut3}' for c in chains)
    ops = (f'mutateside --mut {muts}; '
           f'{extra_ops}; '
           f'add_hydrogen --add_mode auto --add_charges {charges}')
    cmd = ['check_structure', '--non_interactive', '-i', pdb_in,
           '-o', out_pdbqt, '--output_format', 'pdbqt', 'command_list', '--list', ops]
    if dry_run:
        return ' '.join(cmd), None
    res = subprocess.run(cmd, capture_output = True, text = True)
    return ' '.join(cmd), res


def energies(pdbqt, params, pairs, asa, naccess, vdw_heavy):
    """ dG per interface for one structure. """
    at = el.read_pdbqt(pdbqt, params, vdw_heavy_only = vdw_heavy)
    out = {}
    for p in pairs:
        c1, c2 = p.split(':')
        at1, at2 = at[at.chain == c1], at[at.chain == c2]
        if len(at1) == 0 or len(at2) == 0:
            continue
        en = el.interchain_energies(at1, at2)
        d1, d2, _ = el.solvation_change(at1, at2, asa, naccess)
        e, v = en['elec1'].sum(), en['vdw1'].sum()
        s = d1.sum() + d2.sum()
        out[f'{c1}-{c2}'] = dict(elec = e, vdw = v, solv = s, total = e + v + s)
    return out


def main():
    ap = argparse.ArgumentParser(description = __doc__,
                                 formatter_class = argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdb', nargs='?', help = 'heteroatom-free PDB of the wild type')
    ap.add_argument('--variants', nargs = '+', required = True,
                    help = 'variants as R486W or Arg486Trp')
    ap.add_argument('--interfaces', help = 'Step 1 interface TSV, to report which variants '
                                         'fall inside an interface')
    ap.add_argument('--list_only', action = 'store_true',
                    help = 'only cross the variants with the interface list and stop')
    ap.add_argument('--chains', default = 'ABCD',
                    help = 'chains to mutate (default ABCD: in a homotetramer the variant '
                         'is present in every copy)')
    ap.add_argument('--pairs', nargs = '+', default = ['A:B', 'A:C'], help = 'interfaces to evaluate')
    ap.add_argument('--vdw', default = 'data/vdwprm', help = 'vdW/solvation parameter file')
    ap.add_argument('--charges', default = 'CMIP', choices = ['CMIP', 'ADT'],
                    help='charge set for check_structure (must match --vdw)')
    ap.add_argument('--prep_ops',
                    default = 'backbone --fix_atoms All --fix_chain none --add_caps none; '
                            'amide --fix All',
                    help = 'check_structure operations applied after the mutation, '
                         'identical to the wild-type protocol')
    ap.add_argument('--asa', choices = ['shrake', 'naccess'], default = 'shrake')
    ap.add_argument('--naccess', help = 'path to the naccess executable')
    ap.add_argument('--vdw_heavy', action = 'store_true',
                    help = 'vdW over heavy atoms only, as in Step 2')
    ap.add_argument('--wt', help = 'summary_step2.tsv of the wild type, to compare against '
                                 '(otherwise the wild type is recomputed)')
    ap.add_argument('--wt_pdbqt', help = 'wild-type PDBQT, used when --wt is not given')
    ap.add_argument('--outdir', default = 'results_variants')
    ap.add_argument('--dry_run', action = 'store_true', help = 'print the commands and stop')
    args = ap.parse_args()
    if args.asa == 'naccess' and not args.naccess:
        ap.error('--asa naccess requires --naccess /path/to/naccess')

    os.makedirs(args.outdir, exist_ok = True)
    lines = []

    def log(m = ''):
        print(m)
        lines.append(m)

    log('STEP 5 - sequence variants')

    parsed = {}
    for v in args.variants:
        p = parse_variant(v)
        if p is None:
            log(f'  !! could not parse "{v}", skipped')
            continue
        parsed[v] = p

    # Which variants sit in an interface
    if args.interfaces:
        pos = interface_positions(args.interfaces)
        log(f'\nVariants against {args.interfaces}:')
        log(f'  {"variant":10} {"position":>8}  interfaces')
        keep = {}
        for v, (wt3, num, mut3) in parsed.items():
            where = sorted(pos.get(num, []))
            log(f'  {v:10} {num:8}  {", ".join(where) if where else "-- not in any interface --"}')
            if where:
                keep[v] = parsed[v]
        if not args.list_only:
            parsed = keep
    if args.list_only:
        with open(os.path.join(args.outdir, 'summary_step5.txt'), 'w', encoding='utf-8') as fh:
            fh.write('\n'.join(lines) + '\n')
        return
    if not args.pdb:
        ap.error('the wild-type PDB is required unless --list_only is used')

    params = el.read_vdw_params(args.vdw)

    # Wild-type reference
    if args.wt and os.path.exists(args.wt):
        wt = pd.read_csv(args.wt, sep = '\t').set_index('pair')['total'].to_dict()
        log(f'\nWild type read from {args.wt}')
    elif args.wt_pdbqt:
        log(f'\nComputing the wild type from {args.wt_pdbqt}')
        wt = {k: v['total'] for k, v in energies(args.wt_pdbqt, params, args.pairs,
                                                 args.asa, args.naccess, args.vdw_heavy).items()}
    else:
        ap.error('give --wt summary_step2.tsv or --wt_pdbqt')
    for k, v in wt.items():
        log(f'  {k}: dG = {v:9.2f} kcal/mol')

    # Mutants
    rows = []
    for v, variant in parsed.items():
        wt3, num, mut3 = variant
        out_pdbqt = os.path.join(args.outdir, f'{v}.pdbqt')
        log(f'\n=== {v}  ({wt3}{num} -> {mut3}, chains {args.chains}) ===')
        cmd, res = build_mutant(args.pdb, variant, list(args.chains), out_pdbqt,
                                args.charges, args.prep_ops, args.dry_run)
        log(f'  $ {cmd}')
        if args.dry_run:
            continue
        if res.returncode != 0 or not os.path.exists(out_pdbqt):
            log(f'  !! check_structure failed:\n{(res.stderr or res.stdout)[-600:]}')
            continue
        if 'Unknown' in res.stdout or 'not found' in res.stdout:
            log(f'  note: check the log, check_structure reported something unexpected')

        en = energies(out_pdbqt, params, args.pairs, args.asa, args.naccess, args.vdw_heavy)
        for pair, e in en.items():
            d = e['total'] - wt.get(pair, float('nan'))
            rows.append(dict(variant = v, position = num, wt = wt3, mut = mut3, pair = pair,
                             elec = e['elec'], vdw = e['vdw'], solv = e['solv'],
                             dG = e['total'], dG_wt = wt.get(pair), ddG = d))
            log(f'  {pair}: dG = {e["total"]:9.2f}   wild type {wt.get(pair, float("nan")):9.2f}'
                f'   difference {d:+8.2f} kcal/mol')

    if rows:
        df = pd.DataFrame(rows)
        df.to_csv(os.path.join(args.outdir, 'variants_summary.tsv'), sep = '\t', index = False,
                  float_format = '%.3f')
        log('\n=== Summary (kcal/mol) ===')
        log(f'{"variant":10} {"pair":6} {"dG mutant":>10} {"dG wt":>10} {"difference":>11}')
        for r in df.itertuples():
            log(f'{r.variant:10} {r.pair:6} {r.dG:10.2f} {r.dG_wt:10.2f} {r.ddG:+11.2f}')
        log('\nA positive difference means the variant destabilises the interface.')

    with open(os.path.join(args.outdir, 'summary_step5.txt'), 'w', encoding = 'utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()

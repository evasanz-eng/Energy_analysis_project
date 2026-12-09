#!/usr/bin/env python
"""
Step 1 - Structure cleaning and distance-based interface definition.

  python step1_interface.py data/2VGB.pdb --cutoff 7.0 --clean data/2VGB_protein.pdb

* --clean   writes a copy of the structure without heteroatoms (ligands, ions, water)
* For every pair of chains, lists residues having at least one heavy atom closer
  than --cutoff to any heavy atom of the other chain.
* Writes results/interface_<cutoff>.tsv (chain pair, chain, residue, resname).
"""
import argparse
import os
from itertools import combinations

import numpy as np
from Bio.PDB import PDBParser, PDBIO, Select
from scipy.spatial import cKDTree


class ProteinOnly(Select):
    """Keep only standard residues (hetero flag ' '), i.e. drop ligands, ions and water."""
    def accept_residue(self, residue):
        return residue.id[0] == ' '


def heavy_atoms(chain):
    return [a for a in chain.get_atoms()
            if a.element not in ('H', 'D') and a.get_parent().id[0] == ' ']


def interface_residues(chain1, chain2, cutoff):
    """Return (set of residues in chain1, set in chain2) within cutoff (Å)."""
    at1, at2 = heavy_atoms(chain1), heavy_atoms(chain2)
    t1 = cKDTree(np.array([a.coord for a in at1]))
    t2 = cKDTree(np.array([a.coord for a in at2]))
    pairs = t1.query_ball_tree(t2, cutoff)
    res1, res2 = set(), set()
    for i, js in enumerate(pairs):
        if js:
            res1.add(at1[i].get_parent())
            for j in js:
                res2.add(at2[j].get_parent())
    return res1, res2


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdb', help='input PDB file')
    ap.add_argument('--cutoff', type=float, default=7.0, help='distance cutoff in Å (default 7.0)')
    ap.add_argument('--clean', help='write heteroatom-free structure to this file')
    ap.add_argument('--outdir', default='results', help='output folder (default results)')
    args = ap.parse_args()

    st = PDBParser(QUIET=True).get_structure('STR', args.pdb)
    model = st[0]

    if args.clean:
        io = PDBIO()
        io.set_structure(st)
        io.save(args.clean, ProteinOnly())
        n = sum(1 for _ in PDBParser(QUIET=True).get_structure('c', args.clean).get_atoms())
        print(f'Clean structure written to {args.clean} ({n} atoms)')

    os.makedirs(args.outdir, exist_ok=True)
    out = os.path.join(args.outdir, f'interface_{args.cutoff:.1f}.tsv')
    with open(out, 'w') as fh:
        fh.write('pair\tchain\tresnum\tresname\n')
        print(f'\nInterface residues (heavy atoms, cutoff {args.cutoff} Å)')
        print(f'{"Pair":6} {"n1":>4} {"n2":>4}')
        for c1, c2 in combinations(model, 2):
            r1, r2 = interface_residues(c1, c2, args.cutoff)
            pair = f'{c1.id}-{c2.id}'
            print(f'{pair:6} {len(r1):4d} {len(r2):4d}')
            for ch, rs in ((c1.id, r1), (c2.id, r2)):
                for r in sorted(rs, key=lambda r: r.id[1]):
                    fh.write(f'{pair}\t{ch}\t{r.id[1]}\t{r.get_resname()}\n')
    print(f'\nResidue lists written to {out}')


if __name__ == '__main__':
    main()

"""
energy_lib.py - Reusable functions for protein-protein interaction energies.

Energy model (kcal/mol), following the project statement:

  dG(A-B) = Eelec(A-B) + Evdw(A-B) + dGsolv(AB) - dGsolv(A) - dGsolv(B)

  * Eelec  = 332.16 qi qj / (eps(r) r)       Mehler-Solmajer distance-dependent dielectric
  * Evdw   = Ai Aj / r^12 - Ci Cj / r^6      Lennard-Jones with Good-Hope combination rule
             Ai = 2 sqrt(eps_i) sig_i^6 ;  Ci = 2 sqrt(eps_i) sig_i^3
  * dGsolv = sum_i fsrf_i * ASA_i            surface-based solvation, all atom types

Only inter-chain terms are needed: the structure is assumed rigid, so intra-chain
bonded / non-bonded terms cancel between bound and unbound states.
"""
import os
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import sparse

COULOMB = 332.16  # kcal mol-1 Å e-2

# Residue names written by biobb (protonation variants) -> standard names (NACCESS radii)
STANDARD_RESNAME = {'HIE': 'HIS', 'HID': 'HIS', 'HIP': 'HIS', 'CYX': 'CYS', 'CYM': 'CYS',
                    'LYN': 'LYS', 'ASH': 'ASP', 'GLH': 'GLU'}

# Atoms kept when a residue is "mutated" to Ala (everything beyond CB is removed)
ALA_ATOMS = {'N', 'CA', 'C', 'O', 'OXT', 'CB', 'H', 'H1', 'H2', 'H3', 'HA',
             'HB', 'HB1', 'HB2', 'HB3'}


# --------------------------------------------------------------------------- parameters
def read_vdw_params(path):
    """Read a CMIP-style vdwprm file -> DataFrame indexed by atom type
    with columns eps, sig, mass, fsrf. Comment lines (#) and lines whose
    numeric columns cannot be read (e.g. a header) are skipped."""
    rows = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            f = line.split()
            try:
                rows[f[0]] = [float(x) for x in f[1:5]]
            except (ValueError, IndexError):
                continue  # header or malformed line
    return pd.DataFrame.from_dict(rows, orient='index', columns=['eps', 'sig', 'mass', 'fsrf'])


# --------------------------------------------------------------------------- structure
def read_pdbqt(path, params, vdw_heavy_only=False):
    """Read ATOM/HETATM records of a PDBQT file (charges + atom types from biobb,
    CMIP settings). Returns a DataFrame with one row per atom, including the
    Good-Hope atomic coefficients A, C and the solvation factor fsrf."""
    recs = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(('ATOM', 'HETATM')):
                continue
            recs.append((line[12:16].strip(), line[17:20].strip(), line[21],
                         int(line[22:26]), line[26].strip(),
                         float(line[30:38]), float(line[38:46]), float(line[46:54]),
                         float(line[66:76]), line[76:].strip()))
    at = pd.DataFrame(recs, columns=['name', 'resname', 'chain', 'resnum', 'icode',
                                     'x', 'y', 'z', 'charge', 'type'])
    missing = set(at['type']) - set(params.index)
    if missing:
        raise ValueError(f'Atom types without vdW parameters: {sorted(missing)}')
    p = params.loc[at['type']]
    at['A'] = 2 * np.sqrt(p['eps'].values) * p['sig'].values ** 6
    at['C'] = 2 * np.sqrt(p['eps'].values) * p['sig'].values ** 3
    at['fsrf'] = p['fsrf'].values
    at['element'] = at['name'].str.lstrip('0123456789').str[0]
    at['is_h'] = at['element'] == 'H'
    if vdw_heavy_only:
        # Tratamiento de atomo unido: los hidrogenos no contribuyen al termino de
        # van der Waals (A = C = 0), pero conservan su carga para la electrostatica.
        # Necesario porque add_hydrogen coloca los H residuo a residuo, sin ver la
        # cadena vecina, y en las interfaces aparecen solapamientos H-H imposibles.
        at.loc[at['is_h'], ['A', 'C']] = 0.0
    at['res_id'] = at['chain'] + ':' + at['resname'] + at['resnum'].astype(str) + at['icode']
    return at


def residue_table(at):
    """Unique residues in file order (chain, resnum, icode, resname, res_id)."""
    return at.drop_duplicates('res_id')[['chain', 'resnum', 'icode', 'resname', 'res_id']] \
             .reset_index(drop=True)


# --------------------------------------------------------------------------- energy terms
def mehler_solmajer(r):
    """Mehler-Solmajer distance-dependent relative dielectric constant.
    eps(r) = 86.9525 / (1 + 7.7839 exp(-0.3153 r)) - 8.5525
    (eps -> ~1.35 at r=0 and -> 78.4 at long distance)."""
    return 86.9525 / (1.0 + 7.7839 * np.exp(-0.3153 * r)) - 8.5525


def elec_energy(qi, qj, r):
    """Coulomb energy with M-S dielectric (kcal/mol). Arrays broadcast."""
    return COULOMB * qi * qj / (mehler_solmajer(r) * r)


def vdw_energy(Ai, Aj, Ci, Cj, r):
    """Lennard-Jones energy using Good-Hope atomic coefficients (kcal/mol).
    Equivalent to 4 eps_ij[(sig_ij/r)^12 - (sig_ij/r)^6] with
    eps_ij = sqrt(eps_i eps_j), sig_ij = sqrt(sig_i sig_j)."""
    r6 = r ** 6
    return Ai * Aj / (r6 * r6) - Ci * Cj / r6


def _onehot(codes, n):
    return sparse.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)),
                             shape=(len(codes), n))


def interchain_energies(at1, at2, chunk=1500, vdw_cap=None, clash_thr=2.0):
    """All-pairs electrostatic and vdW energies between two atom sets.

    vdw_cap   : if set, each atom-pair vdW energy is limited to this value (kcal/mol).
                Used to damp artefactual clashes of modelled hydrogens.
    clash_thr : atom pairs with (uncapped) Evdw above this value are reported.

    Returns dict with
      elec1, vdw1 : per-atom energies of set 1 with the whole set 2  (len(at1))
      elec2, vdw2 : per-atom energies of set 2 with the whole set 1  (len(at2))
      res_elec, res_vdw : residue x residue matrices (DataFrames)
      clashes     : DataFrame of atom pairs with Evdw > clash_thr
    """
    x1 = at1[['x', 'y', 'z']].values
    x2 = at2[['x', 'y', 'z']].values
    q1, q2 = at1['charge'].values, at2['charge'].values
    A1, A2 = at1['A'].values, at2['A'].values
    C1, C2 = at1['C'].values, at2['C'].values

    r1_codes, r1_names = pd.factorize(at1['res_id'])
    r2_codes, r2_names = pd.factorize(at2['res_id'])
    R2 = _onehot(r2_codes, len(r2_names))

    out = {k: np.zeros(len(at1)) for k in ('elec1', 'vdw1')}
    out.update({k: np.zeros(len(at2)) for k in ('elec2', 'vdw2')})
    res_e = np.zeros((len(r1_names), len(r2_names)))
    res_v = np.zeros_like(res_e)
    clashes = []

    for s in range(0, len(at1), chunk):
        e = slice(s, s + chunk)
        d = np.sqrt(((x1[e, None, :] - x2[None, :, :]) ** 2).sum(-1))
        E = elec_energy(q1[e, None], q2[None, :], d)
        V = vdw_energy(A1[e, None], A2[None, :], C1[e, None], C2[None, :], d)
        for i, j in zip(*np.nonzero(V > clash_thr)):
            a, b = at1.iloc[s + i], at2.iloc[j]
            clashes.append((a.res_id, a['name'], b.res_id, b['name'], d[i, j], V[i, j]))
        if vdw_cap is not None:
            V = np.minimum(V, vdw_cap)
        out['elec1'][e] = E.sum(1)
        out['vdw1'][e] = V.sum(1)
        out['elec2'] += E.sum(0)
        out['vdw2'] += V.sum(0)
        R1 = _onehot(r1_codes[e], len(r1_names)).T
        res_e += R1 @ (R2.T @ E.T).T
        res_v += R1 @ (R2.T @ V.T).T

    out['res_elec'] = pd.DataFrame(res_e, index=r1_names, columns=r2_names)
    out['res_vdw'] = pd.DataFrame(res_v, index=r1_names, columns=r2_names)
    out['clashes'] = pd.DataFrame(clashes, columns=['res1', 'atom1', 'res2', 'atom2', 'dist', 'Evdw']) \
                       .sort_values('Evdw', ascending=False, ignore_index=True)
    return out


# --------------------------------------------------------------------------- surfaces
def _write_heavy_pdb(at, path):
    """Write heavy atoms of `at` as a plain PDB (standard residue names)."""
    with open(path, 'w') as fh:
        for i, a in enumerate(at[~at['is_h']].itertuples(), 1):
            name = a.name if len(a.name) == 4 else ' ' + a.name.ljust(3)
            resn = STANDARD_RESNAME.get(a.resname, a.resname)
            fh.write(f'ATOM  {i % 100000:5d} {name} {resn:>3} {a.chain}{a.resnum:4d}'
                     f'{a.icode or " ":1}   {a.x:8.3f}{a.y:8.3f}{a.z:8.3f}  1.00  0.00'
                     f'          {a.element:>2}\n')
        fh.write('END\n')


def atom_asa(at, method='shrake', naccess_bin=None):
    """Per-atom solvent accessible surface (Å^2) for the atoms in `at`, which are
    treated as an isolated system. Hydrogens get 0 (NACCESS ignores them by default).

    method: 'naccess' (requires naccess_bin, Linux/macOS) or 'shrake'
            (Biopython Shrake-Rupley, probe 1.4 Å, works everywhere)."""
    asa = pd.Series(0.0, index=at.index)
    heavy = at[~at['is_h']]
    keys = list(zip(heavy['chain'], heavy['resnum'], heavy['icode'], heavy['name']))
    tmp = tempfile.mkdtemp()
    try:
        pdb = os.path.join(tmp, 'sys.pdb')
        _write_heavy_pdb(at, pdb)
        values = {}
        if method == 'naccess':
            subprocess.run([naccess_bin, 'sys.pdb'], cwd=tmp, check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            with open(os.path.join(tmp, 'sys.asa')) as fh:
                for line in fh:
                    if line.startswith('ATOM'):
                        k = (line[21], int(line[22:26]), line[26].strip(), line[12:16].strip())
                        values[k] = float(line[54:62])
        else:
            from Bio.PDB import PDBParser
            from Bio.PDB.SASA import ShrakeRupley
            st = PDBParser(QUIET=True).get_structure('s', pdb)
            ShrakeRupley().compute(st[0], level='A')
            for a in st.get_atoms():
                r = a.get_parent()
                values[(r.get_parent().id, r.id[1], r.id[2].strip(), a.get_id())] = a.sasa
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    asa.loc[heavy.index] = [values.get(k, 0.0) for k in keys]
    return asa


def solvation_change(at1, at2, method='shrake', naccess_bin=None):
    """Per-atom solvation change on complex formation:
    fsrf * (ASA_in_complex - ASA_isolated). Sum = dGsolv(AB) - dGsolv(A) - dGsolv(B).
    Returns (dsolv1, dsolv2, asa table)."""
    both = pd.concat([at1, at2])
    asa_c = atom_asa(both, method, naccess_bin)
    asa_1 = atom_asa(at1, method, naccess_bin)
    asa_2 = atom_asa(at2, method, naccess_bin)
    d1 = at1['fsrf'] * (asa_c.loc[at1.index] - asa_1)
    d2 = at2['fsrf'] * (asa_c.loc[at2.index] - asa_2)
    asa = pd.DataFrame({'asa_complex': asa_c,
                        'asa_free': pd.concat([asa_1, asa_2])})
    return d1, d2, asa


# --------------------------------------------------------------------------- Ala scanning
AMINO_ACIDS = {'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'HIS', 'ILE', 'LEU', 'LYS', 'MET',
               'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'} | set(STANDARD_RESNAME)


def ala_removed_mask(at):
    """True for atoms that disappear when the residue is replaced by Ala
    (side-chain atoms beyond CB). Gly, Ala and non-amino-acid groups
    (e.g. ACE/NME caps) are never affected."""
    return ~at['name'].isin(ALA_ATOMS) & at['resname'].isin(AMINO_ACIDS)

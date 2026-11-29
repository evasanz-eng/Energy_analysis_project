
# STEP 1
# 1. Using pyMol inspect visually the structure and choose a suitable distance in the wa that all contact residues are included. Add 1-2 Å to that distance so the adjacent residues are also considered. 

#PyMOL>print(cmd.get_chains("2VGB")) --> ['A', 'B', 'C', 'D']
#PyMOL>color cyan, chain A
#PyMOL>color salmon chain B
#PyMOL>color red, chain B
#PyMOL>color yellow, chain C

# 2. Prepare a python script to define the list of interface residues on each chain.
from Bio.PDB import PDBParser
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

parser = PDBParser(QUIET=True)

structure = parser.get_structure(
    "LPKR", "2VGB.pdb"
)

model = structure[0]

# Inspect available chains
for chain in model:
    print(chain.id)

def get_heavy_atoms(chain):

    atoms = [
        atom for atom in chain.get_atoms()
        if atom.element not in ("H", "D") # we exclude Hydrogen aotms because 
        and atom.get_parent().id[0] == " "
    ]

    return atoms

def find_interface(chain_A, chain_B, cutoff=5.0):

    atoms_A = get_heavy_atoms(chain_A)
    atoms_B = get_heavy_atoms(chain_B)

    coords_A = np.array([atom.coord for atom in atoms_A])
    coords_B = np.array([atom.coord for atom in atoms_B])

    distances = cdist(coords_A, coords_B)

    # Find atom pairs below the cutoff
    contact_A, contact_B = np.where(distances < cutoff)

    # Identify residues
    residues_A = {
        atoms_A[i].get_parent().id[1]
        for i in contact_A
    }

    residues_B = {
        atoms_B[j].get_parent().id[1]
        for j in contact_B
    }

    return sorted(residues_A), sorted(residues_B)

interface_A, interface_B = find_interface(
    model["A"],
    model["B"],
    cutoff=5.0
)

print("Chain A:", interface_A)
print("Chain B:", interface_B)

from itertools import combinations

chains = list(model)

for chain_A, chain_B in combinations(chains, 2):

    residues_A, residues_B = find_interface(
        chain_A,
        chain_B,
        cutoff=7.0
    )

    print(
        f"{chain_A.id}-{chain_B.id}: "
        f"{len(residues_A)} residues in {chain_A.id}, "
        f"{len(residues_B)} residues in {chain_B.id}"
    )

# Part 3. Setup the initial protein structure as necessary
#1. Obtain the required structure from the PDB (2vgb)
#2. Check at PDB which is the composition of a “Biological assembly”. Identify the interfaces to analyze.
#3. Remove all heteroatoms.


# Heteroatoms: all non-protein atoms
from Bio.PDB import PDBParser, PDBIO, Select

parser = PDBParser(QUIET=True)
structure = parser.get_structure("LPKR", "2VGB.pdb")

class ProteinSelect(Select):

    def accept_atom(self, atom):
        return atom.get_parent().id[0] == " " # heteroatoms are classified as blank space in PDB

io = PDBIO()
io.set_structure(structure)
io.save("2VGB_protein.pdb", ProteinSelect())
#4. Perform a quality check on the structures, and add missing side-chains, hydrogen atoms and atom charges (use CMIP settings and prepare a PDBQT file), using the biobb_structure_checking module.

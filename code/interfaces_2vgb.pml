#  Step 1.1 - Visual inspection of 2VGB interfaces with PyMOL
#  Usage: pymol interfaces_2vgb.pml      (or, inside PyMOL:  @interfaces_2vgb.pml)

# loading and view preparation 
fetch 2vgb, async=0
remove solvent
hide everything
show cartoon, polymer

color grey80, chain A
color skyblue, chain B
color salmon,  chain C
color palegreen, chain D

# ligands only as a visual reference, they are not part of the analysis
show sticks, not polymer and not solvent
color yellow, not polymer and not solvent

bg_color white
set cartoon_transparency, 0.55
orient polymer

# distance sweep
# For each pair of chains, counts how many residues enter the interface at
# increasing distances. The appropriate cutoff is the one from which the
# number of residues stops growing appreciably: there all real contacts are
# already included and what gets added is surroundings.

python
from itertools import combinations

chains = cmd.get_chains('2vgb and polymer')
cutoffs = [3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0]

print('')
print('Interface residues per chain pair (heavy atoms, without waters or ligands)')
print('par    ' + ''.join(f'{c:>7}' for c in cutoffs))
print('-' * (7 + 7 * len(cutoffs)))

def n_residues(obj, a, b, d):
    # BEWARE: 'byres X and name CA' is interpreted by PyMOL as 'byres (X and name CA)',
    # which returns whole residues. You must create the selection and count on it.
    cmd.select('_tmp', f'byres ({obj} and polymer and chain {a} and not hydro '
                       f'within {d} of ({obj} and polymer and chain {b} and not hydro))')
    n = cmd.count_atoms('_tmp and name CA')
    cmd.delete('_tmp')
    return n

results = {}
for c1, c2 in combinations(chains, 2):
    row = [n_residues('2vgb', c1, c2, d) + n_residues('2vgb', c2, c1, d) for d in cutoffs]
    results[(c1, c2)] = fila
    print(f'{c1}-{c2}  ' + ''.join(f'{n:>7}' for n in row))

print('')
print('Residue increase when raising the cutoff (where it flattens, all are already included)')
print('par    ' + ''.join(f'{cutoffs[i]:>7}' for i in range(1, len(cutoffs))))
print('-' * (7 + 7 * (len(cutoffs) - 1)))
for pair, row in results.items():
    jumps = [row[i] - row[i - 1] for i in range(1, len(row))]
    print(f'{pair[0]}-{pair[1]}  ' + ''.join(f'{j:>7}' for j in jumps))
print('')
python end

# working selection
# Change CUT to the value you decide after looking at the table and structure.
# The prompt asks for: contact distance + 1-2 A to include adjacent residues.

set_name 2vgb, structure
python
CUT = 7.0
pairs = [('A', 'B'), ('A', 'C'), ('A', 'D')]   # the 3 distinct interfaces by D2 symmetry
for c1, c2 in pairs:
    for a, b in ((c1, c2), (c2, c1)):
        name = f'if_{a}{b}'
        cmd.select(name, f'byres (structure and polymer and chain {a} and not hydro '
                           f'within {CUT} of (structure and polymer and chain {b} and not hydro))')
        cmd.show('sticks', f'{name} and sidechain')
    print(f'{c1}-{c2}: {cmd.count_atoms(f"if_{c1}{c2} and name CA")} + '
          f'{cmd.count_atoms(f"if_{c2}{c1} and name CA")} residues at {CUT} A')
cmd.deselect()
python end

python
for name, col in (('AB', 'orange'), ('AC', 'red'), ('AD', 'purple')):
    for s_ in (f'if_{name[0]}{name[1]}', f'if_{name[1]}{name[0]}'):
        if s_ in cmd.get_names('selections'):
            cmd.color(col, s_)
python end

print('')
print('Selections created: if_AB if_BA if_AC if_CA if_AD if_DA')
print('To view an interface up close:   orient if_AB or if_BA')
print('To list its residues:           iterate if_AB and name CA, print(chain, resi, resn)')
print('')

# 
#  Figures of the 2VGB interfaces (Step 1.1 visual and Step 4)
#
#  Usage:   File > Run Script...   (STEP 4 of the assignment)     or in the PyMOL command line:
#           cd C:/Users/Ariadna Abad/Documents/LPKR_energy
#           @figures_2vgb.pml
#
#  Generates in the figures/ folder:
#     00_tetramere.png            overview showing the 3 different interfaces
#     01_AB.png ... 06_CD.png     one per chain pair, both complete chains
#     07_AB_details.png ...       close-up of each distinct interface
#     10_AB_surface.png ...    the partner fitted into the surface
#     10_AB_footprint.png ...        the footprint it leaves, without the partner
#
#  Rendering (ray) each image takes a few seconds. There are 16 figures:
#  allow a couple of minutes in total.

fetch 2vgb, async=0
remove solvent

# general style 
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
# if the camera cuts through the surface, fill with grey instead of black
set ray_interior_color, grey70
set specular, 0.15
set cartoon_transparency, 0.6
set stick_radius, 0.16
set surface_quality, 1
set transparency, 0.25
space cmyk

python
import numpy as np
import os

CUT = 7.0                      # cutoff selected after the distance sweep
WIDTH, HEIGHT = 1600, 1200     # image resolution

CHAIN_COLORS = {
    'A': 'grey70',
    'B': 'skyblue',
    'C': 'salmon',
    'D': 'palegreen'
}

# The 3 distinct pairs due to D2 symmetry, and their equivalents
CHAIN_PAIRS = [('A', 'B'), ('A', 'C'), ('A', 'D'),
               ('C', 'D'), ('B', 'D'), ('B', 'C')]

DISTINCT_PAIRS = [('A', 'B'), ('A', 'C'), ('A', 'D')]

INTERFACE_COLORS = {
    ('A', 'B'): 'orange',
    ('A', 'C'): 'red',
    ('A', 'D'): 'purple',
    ('C', 'D'): 'orange',
    ('B', 'D'): 'red',
    ('B', 'C'): 'purple'
}

os.makedirs('figures', exist_ok=True)

# interface selections 
def create_selections(cut):
    for chain_a, chain_b in CHAIN_PAIRS:
        for x, y in ((chain_a, chain_b), (chain_b, chain_a)):
            cmd.select(
                f'if_{x}{y}',
                f'byres (polymer and chain {x} and not hydro '
                f'within {cut} of (polymer and chain {y} and not hydro))'
            )
    cmd.deselect()


create_selections(CUT)

print('')
print(f'Interface residues at {CUT} A')

for chain_a, chain_b in CHAIN_PAIRS:
    count_a = cmd.count_atoms(f'if_{chain_a}{chain_b} and name CA')
    count_b = cmd.count_atoms(f'if_{chain_b}{chain_a} and name CA')
    print(f'  {chain_a}-{chain_b}:  {count_a:3d} in {chain_a}  +  {count_b:3d} in {chain_b}')

print('')


def base_view():
    """Clean view: the entire tetramer in cartoon, ligands as reference."""
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer')

    for chain, color in CHAIN_COLORS.items():
        cmd.color(color, f'chain {chain}')

    cmd.show('sticks', 'not polymer')
    cmd.color('yellow', 'not polymer')


def save_image(filename):
    cmd.ray(WIDTH, HEIGHT)
    cmd.png(f'figures/{filename}.png', dpi=300)
    print(f'  saved  figures/{filename}.png')


#00. overall view of the tetramer
print('Generating figures...')

base_view()

for pair in DISTINCT_PAIRS:
    chain_a, chain_b = pair
    cmd.show('sticks', f'(if_{chain_a}{chain_b} or if_{chain_b}{chain_a}) and sidechain')
    cmd.color(INTERFACE_COLORS[pair], f'if_{chain_a}{chain_b} or if_{chain_b}{chain_a}')

cmd.orient('polymer')
save_image('00_tetramere')


# 01-06. one figure per chain pair 
for i, (chain_a, chain_b) in enumerate(CHAIN_PAIRS, start=1):
    cmd.hide('everything')
    cmd.show('cartoon', f'polymer and chain {chain_a}+{chain_b}')
    cmd.color(CHAIN_COLORS[chain_a], f'chain {chain_a}')
    cmd.color(CHAIN_COLORS[chain_b], f'chain {chain_b}')
    cmd.show('sticks', f'(if_{chain_a}{chain_b} or if_{chain_b}{chain_a}) and sidechain')
    cmd.color(INTERFACE_COLORS[(chain_a, chain_b)],
              f'if_{chain_a}{chain_b} or if_{chain_b}{chain_a}')
    cmd.orient(f'polymer and chain {chain_a}+{chain_b}')
    save_image(f'{i:02d}_{chain_a}{chain_b}')


# 07-09. close-up of each distinct interface
for i, (chain_a, chain_b) in enumerate(DISTINCT_PAIRS, start=7):
    cmd.hide('everything')
    cmd.show('cartoon', f'polymer and chain {chain_a}+{chain_b}')
    cmd.color(CHAIN_COLORS[chain_a], f'chain {chain_a}')
    cmd.color(CHAIN_COLORS[chain_b], f'chain {chain_b}')
    cmd.show('sticks', f'(if_{chain_a}{chain_b} or if_{chain_b}{chain_a}) and sidechain')
    cmd.color(INTERFACE_COLORS[(chain_a, chain_b)],
              f'if_{chain_a}{chain_b} or if_{chain_b}{chain_a}')
    cmd.orient(f'if_{chain_a}{chain_b} or if_{chain_b}{chain_a}')
    cmd.zoom(f'if_{chain_a}{chain_b} or if_{chain_b}{chain_a}', 8)
    save_image(f'{i:02d}_{chain_a}{chain_b}_details')


# 10-12. contact surface 
# The chain shown as an opaque surface, with the interface patch colored:
# this is the figure that best conveys how much surface is buried upon association.
#
# Two things that need to be done correctly here, and which took a couple
# of attempts:
#
#  1) The surface is calculated on an object containing ONLY that chain.
#     If it is requested on a selection within the tetramer, PyMOL carves out
#     the gap left by the neighbouring chain, and a smooth grey plane is
#     displayed on screen instead of the patch.
#
#  2) The camera is manually positioned looking along the interface normal
#     (from the centre of the partner chain towards the patch). An 'orient'
#     on the patch followed by a blind 'turn y,180' leaves some interfaces
#     facing the camera and others viewed edge-on, depending on how the
#     patch's principal axis is oriented.

def view_interface_patch(patch_selection, chain_selection, partner_selection):
    """Position the camera looking directly at the patch from outside the interface."""
    chain_center = np.array(cmd.centerofmass(chain_selection))
    patch_center = np.array(cmd.centerofmass(patch_selection))
    normal = patch_center - np.array(cmd.centerofmass(partner_selection))
    normal /= np.linalg.norm(normal)

    auxiliary = np.array([0., 0., 1.]) if abs(normal[2]) < 0.9 else np.array([1., 0., 0.])
    u = np.cross(auxiliary, normal)
    u /= np.linalg.norm(u)
    w = np.cross(normal, u)

    rotation_matrix = np.vstack([u, w, -normal])  # third row = -normal => patch faces the camera

    radius = float(np.linalg.norm(cmd.get_coords(chain_selection) - chain_center, axis=1).max())
    distance = 2.6 * radius

    cmd.set_view(list(rotation_matrix.flatten()) + [0., 0., -distance] + list(chain_center) + [distance - 1.6*radius, distance + 1.6*radius, 0.])
    cmd.zoom(chain_selection, 3, complete=1)      # frame the chain without changing the direction

    view = list(cmd.get_view())                   # manually adjust the clipping planes:
    camera_distance = -view[11]                   # otherwise, the camera cuts through the surface

    view[15], view[16] = max(1.0, camera_distance - 1.8*radius), camera_distance + 1.8*radius
    cmd.set_view(view)


cmd.set('ray_interior_color', 'grey70')

for i, (chain_a, chain_b) in enumerate(DISTINCT_PAIRS, start=10):
    cmd.hide('everything')
    cmd.delete('solo')
    cmd.create('solo', f'polymer and chain {chain_a}')
    cmd.show('surface', 'solo')
    cmd.color('grey80', 'solo')

    interface_residues = sorted({
        atom.resi
        for atom in cmd.get_model(f'if_{chain_a}{chain_b} and name CA').atom
    })

    cmd.color(
        INTERFACE_COLORS[(chain_a, chain_b)],
        'solo and (' + ' or '.join(f'resi {residue}' for residue in interface_residues) + ')'
    )

    cmd.show('cartoon', f'2vgb and polymer and chain {chain_b}')
    cmd.color(CHAIN_COLORS[chain_b], f'2vgb and chain {chain_b}')
    cmd.set('cartoon_transparency', 0.7)

    view_interface_patch(
        f'if_{chain_a}{chain_b}',
        f'polymer and chain {chain_a}',
        f'polymer and chain {chain_b}'
    )

    save_image(f'{i:02d}_{chain_a}{chain_b}_surface')

    # Same view without the partner chain: the "footprint" it leaves upon association
    cmd.hide('cartoon', f'2vgb and chain {chain_b}')
    save_image(f'{i:02d}_{chain_a}{chain_b}_footprint')


cmd.delete('solo')

cmd.set('cartoon_transparency', 0.6)
base_view()
cmd.orient('polymer')

print('')
print('Done. The figures are in the figures/ folder.')
print('')

python end

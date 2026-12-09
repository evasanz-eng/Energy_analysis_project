# ===========================================================================
#  Figuras de las interfaces de 2VGB  (Paso 1.1 visual y Paso 4)
#
#  Uso:   File > Run Script...     o bien, en la linea de comandos de PyMOL:
#           cd C:/Users/Ariadna Abad/Documents/LPKR_energy
#           @figuras_2vgb.pml
#
#  Genera en la carpeta figuras/ :
#     00_tetramero.png            vision general con las 3 interfaces distintas
#     01_AB.png ... 06_CD.png     una por par de cadenas, las dos cadenas enteras
#     07_AB_detalle.png ...       primer plano de cada interfaz distinta
#     10_AB_superficie.png ...    el companero encajado en la superficie
#     10_AB_huella.png ...        la huella que deja, sin el companero
#
#  El trazado (ray) de cada imagen tarda unos segundos. Son 16 figuras:
#  cuenta un par de minutos en total.
# ===========================================================================

fetch 2vgb, async=0
remove solvent

# --- estilo general ---------------------------------------------------------
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set specular, 0.15
set cartoon_transparency, 0.6
set stick_radius, 0.16
set surface_quality, 1
set transparency, 0.25
space cmyk

python
import os

CUT = 7.0                      # <<< cutoff elegido tras el barrido de distancias
ANCHO, ALTO = 1600, 1200       # resolucion de las figuras

COL_CADENA = {'A': 'grey70', 'B': 'skyblue', 'C': 'salmon', 'D': 'palegreen'}

# los 3 pares distintos por simetria D2, y sus equivalentes
PARES = [('A', 'B'), ('A', 'C'), ('A', 'D'),
         ('C', 'D'), ('B', 'D'), ('B', 'C')]
DISTINTOS = [('A', 'B'), ('A', 'C'), ('A', 'D')]
COL_IFACE = {('A', 'B'): 'orange', ('A', 'C'): 'red',     ('A', 'D'): 'purple',
             ('C', 'D'): 'orange', ('B', 'D'): 'red',     ('B', 'C'): 'purple'}

os.makedirs('figuras', exist_ok=True)

# --- selecciones de interfaz -----------------------------------------------
def crear_selecciones(cut):
    for a, b in PARES:
        for x, y in ((a, b), (b, a)):
            cmd.select(f'if_{x}{y}',
                       f'byres (polymer and chain {x} and not hydro '
                       f'within {cut} of (polymer and chain {y} and not hydro))')
    cmd.deselect()

crear_selecciones(CUT)

print('')
print(f'Residuos de interfaz a {CUT} A')
for a, b in PARES:
    n1 = cmd.count_atoms(f'if_{a}{b} and name CA')
    n2 = cmd.count_atoms(f'if_{b}{a} and name CA')
    print(f'  {a}-{b}:  {n1:3d} en {a}  +  {n2:3d} en {b}')
print('')

def base():
    """Vista limpia: todo el tetramero en cartoon, ligandos como referencia."""
    cmd.hide('everything')
    cmd.show('cartoon', 'polymer')
    for ch, col in COL_CADENA.items():
        cmd.color(col, f'chain {ch}')
    cmd.show('sticks', 'not polymer')
    cmd.color('yellow', 'not polymer')

def guardar(nombre):
    cmd.ray(ANCHO, ALTO)
    cmd.png(f'figuras/{nombre}.png', dpi=300)
    print(f'  guardada  figuras/{nombre}.png')

# --- 00. vision general del tetramero ---------------------------------------
print('Generando figuras...')
base()
for par in DISTINTOS:
    a, b = par
    cmd.show('sticks', f'(if_{a}{b} or if_{b}{a}) and sidechain')
    cmd.color(COL_IFACE[par], f'if_{a}{b} or if_{b}{a}')
cmd.orient('polymer')
guardar('00_tetramero')

# --- 01-06. una figura por par de cadenas -----------------------------------
for i, (a, b) in enumerate(PARES, start=1):
    cmd.hide('everything')
    cmd.show('cartoon', f'polymer and chain {a}+{b}')
    cmd.color(COL_CADENA[a], f'chain {a}')
    cmd.color(COL_CADENA[b], f'chain {b}')
    cmd.show('sticks', f'(if_{a}{b} or if_{b}{a}) and sidechain')
    cmd.color(COL_IFACE[(a, b)], f'if_{a}{b} or if_{b}{a}')
    cmd.orient(f'polymer and chain {a}+{b}')
    guardar(f'{i:02d}_{a}{b}')

# --- 07-09. primer plano de cada interfaz distinta --------------------------
for i, (a, b) in enumerate(DISTINTOS, start=7):
    cmd.hide('everything')
    cmd.show('cartoon', f'polymer and chain {a}+{b}')
    cmd.color(COL_CADENA[a], f'chain {a}')
    cmd.color(COL_CADENA[b], f'chain {b}')
    cmd.show('sticks', f'(if_{a}{b} or if_{b}{a}) and sidechain')
    cmd.color(COL_IFACE[(a, b)], f'if_{a}{b} or if_{b}{a}')
    cmd.orient(f'if_{a}{b} or if_{b}{a}')
    cmd.zoom(f'if_{a}{b} or if_{b}{a}', 8)
    guardar(f'{i:02d}_{a}{b}_detalle')

# --- 10-12. superficie de contacto ------------------------------------------
# La cadena en superficie opaca, con el parche de interfaz coloreado: es la
# figura que mejor transmite cuanta superficie se entierra al asociarse.
cmd.set('cartoon_transparency', 0)
for i, (a, b) in enumerate(DISTINTOS, start=10):
    cmd.hide('everything')
    cmd.show('surface', f'polymer and chain {a}')
    cmd.color('grey80', f'chain {a}')
    cmd.color(COL_IFACE[(a, b)], f'if_{a}{b}')
    cmd.show('cartoon', f'polymer and chain {b}')
    cmd.color(COL_CADENA[b], f'chain {b}')
    cmd.set('cartoon_transparency', 0.7)
    cmd.orient(f'if_{a}{b}')
    cmd.turn('y', 180)          # mirar el parche de frente, desde fuera
    cmd.zoom(f'if_{a}{b}', 8)
    guardar(f'{i:02d}_{a}{b}_superficie')
    # misma vista sin la cadena compañera: la "huella" que deja al asociarse
    cmd.hide('cartoon', f'chain {b}')
    guardar(f'{i:02d}_{a}{b}_huella')

cmd.set('cartoon_transparency', 0.6)
base()
cmd.orient('polymer')
print('')
print('Listo. Las figuras estan en la carpeta  figuras/')
print('')
python end

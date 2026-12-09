# ===========================================================================
#  Figuras de las interfaces de 2VGB  (Paso 1.1 visual y Paso 4)
#
#  Uso:   File > Run Script...   (STEP 4 del enunciado)     o bien, en la linea de comandos de PyMOL:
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
# si la camara corta la superficie, relleno gris en vez de negro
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
#
# Dos cosas que hay que hacer bien aqui, y que costaron un par de intentos:
#
#  1) La superficie se calcula sobre un objeto que contenga SOLO esa cadena.
#     Si se pide sobre una seleccion dentro del tetramero, PyMOL excava el
#     hueco que deja la cadena vecina y en pantalla se ve un plano liso gris
#     en lugar del parche.
#  2) La camara se construye a mano mirando por la normal de la interfaz (del
#     centro de la cadena companera hacia el parche). Un 'orient' sobre el
#     parche mas un 'turn y,180' a ciegas deja unas interfaces de cara y otras
#     de canto, segun como caiga el eje principal del parche.
def mirar_parche(sel_parche, sel_cadena, sel_companera):
    """Situa la camara mirando el parche de frente, desde fuera de la interfaz."""
    c = np.array(cmd.centerofmass(sel_cadena))
    p = np.array(cmd.centerofmass(sel_parche))
    n = p - np.array(cmd.centerofmass(sel_companera))   # normal de la interfaz
    n /= np.linalg.norm(n)
    aux = np.array([0., 0., 1.]) if abs(n[2]) < 0.9 else np.array([1., 0., 0.])
    u = np.cross(aux, n); u /= np.linalg.norm(u)
    w = np.cross(n, u)
    R = np.vstack([u, w, -n])        # tercera fila = -n  =>  el parche, de cara
    r = float(np.linalg.norm(cmd.get_coords(sel_cadena) - c, axis=1).max())
    d = 2.6 * r
    cmd.set_view(list(R.flatten()) + [0., 0., -d] + list(c) + [d - 1.6*r, d + 1.6*r, 0.])
    cmd.zoom(sel_cadena, 3, complete=1)      # encuadra sin cambiar la direccion
    v = list(cmd.get_view())                 # y los planos de recorte, a mano:
    dist = -v[11]                            # si no, la camara corta la superficie
    v[15], v[16] = max(1.0, dist - 1.8*r), dist + 1.8*r
    cmd.set_view(v)

cmd.set('ray_interior_color', 'grey70')
for i, (a, b) in enumerate(DISTINTOS, start=10):
    cmd.hide('everything')
    cmd.delete('solo')
    cmd.create('solo', f'polymer and chain {a}')
    cmd.show('surface', 'solo')
    cmd.color('grey80', 'solo')
    resis = sorted({at.resi for at in cmd.get_model(f'if_{a}{b} and name CA').atom})
    cmd.color(COL_IFACE[(a, b)], 'solo and (' + ' or '.join(f'resi {r}' for r in resis) + ')')
    cmd.show('cartoon', f'2vgb and polymer and chain {b}')
    cmd.color(COL_CADENA[b], f'2vgb and chain {b}')
    cmd.set('cartoon_transparency', 0.7)
    mirar_parche(f'if_{a}{b}', f'polymer and chain {a}', f'polymer and chain {b}')
    guardar(f'{i:02d}_{a}{b}_superficie')
    # misma vista sin la cadena companera: la "huella" que deja al asociarse
    cmd.hide('cartoon', f'2vgb and chain {b}')
    guardar(f'{i:02d}_{a}{b}_huella')
cmd.delete('solo')

cmd.set('cartoon_transparency', 0.6)
base()
cmd.orient('polymer')
print('')
print('Listo. Las figuras estan en la carpeta  figuras/')
print('')
python end

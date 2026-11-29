# ===========================================================================
#  Paso 1.1 - Inspeccion visual de las interfaces de 2VGB con PyMOL
#  Uso:  pymol interfaces_2vgb.pml      (o, dentro de PyMOL:  @interfaces_2vgb.pml)
# ===========================================================================

# --- carga y preparacion de la vista ---------------------------------------
fetch 2vgb, async=0
remove solvent
hide everything
show cartoon, polymer

color grey80, chain A
color skyblue, chain B
color salmon,  chain C
color palegreen, chain D

# los ligandos solo como referencia visual, no entran en el analisis
show sticks, not polymer and not solvent
color yellow, not polymer and not solvent

bg_color white
set cartoon_transparency, 0.55
orient polymer

# --- barrido de distancias --------------------------------------------------
# Para cada par de cadenas cuenta cuantos residuos entran en la interfaz a
# distancias crecientes. El cutoff adecuado es aquel a partir del cual el
# numero de residuos deja de crecer apreciablemente: ahi ya estan todos los
# contactos reales y lo que se anade es entorno.

python
from itertools import combinations

chains = cmd.get_chains('2vgb and polymer')
cutoffs = [3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0]

print('')
print('Residuos de interfaz por par de cadenas (atomos pesados, sin aguas ni ligandos)')
print('par    ' + ''.join(f'{c:>7}' for c in cutoffs))
print('-' * (7 + 7 * len(cutoffs)))

def n_residuos(obj, a, b, d):
    # OJO: 'byres X and name CA' lo interpreta PyMOL como 'byres (X and name CA)',
    # que devuelve residuos enteros. Hay que crear la seleccion y contar sobre ella.
    cmd.select('_tmp', f'byres ({obj} and polymer and chain {a} and not hydro '
                       f'within {d} of ({obj} and polymer and chain {b} and not hydro))')
    n = cmd.count_atoms('_tmp and name CA')
    cmd.delete('_tmp')
    return n

resultados = {}
for c1, c2 in combinations(chains, 2):
    fila = [n_residuos('2vgb', c1, c2, d) + n_residuos('2vgb', c2, c1, d) for d in cutoffs]
    resultados[(c1, c2)] = fila
    print(f'{c1}-{c2}  ' + ''.join(f'{n:>7}' for n in fila))

print('')
print('Incremento de residuos al subir el cutoff (donde se aplana, ya estan todos)')
print('par    ' + ''.join(f'{cutoffs[i]:>7}' for i in range(1, len(cutoffs))))
print('-' * (7 + 7 * (len(cutoffs) - 1)))
for par, fila in resultados.items():
    saltos = [fila[i] - fila[i - 1] for i in range(1, len(fila))]
    print(f'{par[0]}-{par[1]}  ' + ''.join(f'{s:>7}' for s in saltos))
print('')
python end

# --- seleccion de trabajo ---------------------------------------------------
# Cambia CUT al valor que decidas tras mirar la tabla y la estructura.
# El enunciado pide: distancia de contacto + 1-2 A para incluir adyacentes.

set_name 2vgb, estructura
python
CUT = 7.0
pares = [('A', 'B'), ('A', 'C'), ('A', 'D')]   # las 3 interfaces distintas por simetria D2
for c1, c2 in pares:
    for a, b in ((c1, c2), (c2, c1)):
        nombre = f'if_{a}{b}'
        cmd.select(nombre, f'byres (estructura and polymer and chain {a} and not hydro '
                           f'within {CUT} of (estructura and polymer and chain {b} and not hydro))')
        cmd.show('sticks', f'{nombre} and sidechain')
    print(f'{c1}-{c2}: {cmd.count_atoms(f"if_{c1}{c2} and name CA")} + '
          f'{cmd.count_atoms(f"if_{c2}{c1} and name CA")} residuos a {CUT} A')
cmd.deselect()
python end

python
for nombre, col in (('AB', 'orange'), ('AC', 'red'), ('AD', 'purple')):
    for s_ in (f'if_{nombre[0]}{nombre[1]}', f'if_{nombre[1]}{nombre[0]}'):
        if s_ in cmd.get_names('selections'):
            cmd.color(col, s_)
python end

print('')
print('Selecciones creadas: if_AB if_BA if_AC if_CA if_AD if_DA')
print('Para mirar una interfaz de cerca:   orient if_AB or if_BA')
print('Para listar sus residuos:           iterate if_AB and name CA, print(chain, resi, resn)')
print('')

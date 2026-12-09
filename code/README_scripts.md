# LPKR / 2VGB — interface energy analysis: one script per step

Each script does one step of the project statement and nothing else. They talk to
each other through files, so you can re-run any single step without redoing the
rest.

```
step1_interfaces.py   Step 1  interface detection      -> interface_7.0.tsv, 2VGB_protein.pdb
step2_energy.py       Step 2  interaction energy       -> summary_step2.tsv, *_atoms_iface.tsv
step3_alascan.py      Step 3  alanine scanning         -> *_alascan.tsv, *.png
step4_figures.pml     Step 4  PyMOL figures            -> figuras/*.png
step5_variants.py     Step 5  sequence variants        -> variants_summary.tsv
energy_lib.py                 shared library (imported by steps 2, 3 and 5)
run_all.sh                    runs 1, 2, 3 and 5 in order
```

## What you need installed

```bash
conda activate biophysics        # the environment with biobb_structure_checking
pip install biobb_structure_checking biopython scipy pandas matplotlib
```

PyMOL separately (Step 4 only), and NACCESS compiled if you want Lee & Richards
surfaces instead of Biopython's Shrake-Rupley:

```bash
cd NACCESS && ./install.scr          # produces the `naccess` binary
```

Without NACCESS, drop `--asa naccess --naccess ...` and it falls back to
Shrake-Rupley. The buried surfaces change by a few per cent; the conclusions do
not.

## Running it

```bash
bash run_all.sh                      # everything except the figures
pymol step4_figures.pml              # figures, needs the GUI
```

Or step by step:

```bash
# Step 1 — which residues form each interface
python step1_interfaces.py data/2VGB.pdb --cutoff 7.0 \
       --pairs A:B A:C C:D B:D A:D B:C --clean data/2VGB_protein.pdb --outdir results

# Step 1b — add hydrogens and charges (once)
check_structure --non_interactive -i data/2VGB_protein.pdb \
       -o data/2VGB_final.pdbqt --output_format pdbqt \
       command_list --list "backbone --fix_atoms All --fix_chain none --add_caps none; \
                            amide --fix All; add_hydrogen --add_mode auto --add_charges CMIP"

# Step 2 — interaction energy
python step2_energy.py data/2VGB_final.pdbqt --vdw data/vdwprm \
       --pairs A:B A:C C:D B:D A:D B:C --cutoff 7.0 \
       --asa naccess --naccess NACCESS/naccess --vdw_heavy --outdir results

# Step 3 — alanine scanning (reads Step 2's folder, no recomputation)
python step3_alascan.py results --hot 2.0 --outdir results

# Step 5 — variants: first see which ones are in an interface at all
python step5_variants.py --interfaces results/interface_7.0.tsv \
       --variants R486W T384M K348N R510Q --list_only --outdir results
# then build and evaluate the ones that are
python step5_variants.py data/2VGB_protein.pdb --variants R486W K348N \
       --pairs A:B A:C --vdw data/vdwprm --charges CMIP \
       --asa naccess --naccess NACCESS/naccess --vdw_heavy \
       --wt results/summary_step2.tsv --outdir results/variants
```

Give NACCESS as an **absolute** path (`/home/.../NACCESS/naccess`). The energy
code runs it from a temporary directory, so a relative path is not found.

## Two flags that matter

**`--vdw_heavy`** — hydrogens contribute no van der Waals term, only charge.
`add_hydrogen` places hydrogens one chain at a time, blind to the neighbouring
chain, so some end up 1.3 Å from an atom of the partner chain. One such pair
(A:GLU347 HG2 — C:ALA423 HB2) contributed +417 kcal/mol on its own and turned the
A–C interface from −325 into +232. The flag removes the artefact without touching
the electrostatics. **Always use it.** The D2 symmetry of the tetramer is what
exposed the problem: A–C and B–D are the same interface and must give the same
number. Before the fix they differed by 240 %, after it by 5 %.

**`--vdw`** — which parameter set. `data/vdwprm` are the CMIP parameters, to be
used with `add_charges CMIP`. If you switch to the GROMACS/amber99sb-ildn route
(`prepare_files_from_gromacs.py`), pass the `.vdwprm` it writes and the matching
`.pdbqt`. The parameter file and the charge set must always come from the same
force field — mixing them is meaningless.

## Reading the output

`results/summary_step2.tsv` is the main table: one row per chain pair with
E_elec, E_vdw, ΔG_solv, ΔG and the buried surface. `results/summary_step3.txt`
lists the hot spots and the correlation between a residue's own interaction
energy and its ΔΔG on mutation to alanine — they should correlate strongly and
negatively (we get r ≈ −0.95), which is the internal check that the alanine
scanning is behaving.

In `variants_summary.tsv`, a **positive** difference means the variant
destabilises the interface.

## Step 4: what was wrong with the figures and what was changed

The three "footprint" figures (`10/11/12_*_huella.png`) used to come out wrong —
`11_AC_huella.png` showed no red patch at all. Two separate causes, both fixed:

1. **The surface was computed inside the tetramer.** Asking PyMOL for
   `show surface, polymer and chain A` while the other chains are loaded makes it
   carve out the volume the neighbouring chain occupies, so the interface region
   came out as a flat grey plate instead of a patch. The script now copies the
   chain into its own object (`cmd.create('solo', ...)`) and renders the surface
   of that.
2. **The camera.** The old code did `orient` on the patch and then a blind
   `turn y, 180`. That turn is right for some interfaces and wrong for others,
   and when the patch is elongated `orient` can leave it edge-on, which no 180°
   turn fixes. The camera is now built explicitly: it looks along the interface
   normal, taken as the vector from the partner chain's centre of mass to the
   patch's centre of mass, with the clipping planes set by hand so the surface
   is never cut.

## Old files in this folder

`step1_interface.py` (singular), the old combined `step2_energy.py` and
`figuras_2vgb.pml` are superseded by the set above and can be deleted.
`interfaces_2vgb.pml` is still useful — it is the distance scan that justifies
the 7 Å cutoff. `2vgb_setup_completo.ipynb` is the notebook that documents the
structure preparation.

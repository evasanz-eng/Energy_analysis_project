#!/usr/bin/env bash
# =============================================================================
#  LPKR / 2VGB  -  interface energy analysis  -  full pipeline
#  Run from the folder that contains this file:   bash run_all.sh
# =============================================================================
set -euo pipefail

PDB=data/2VGB.pdb            # raw structure downloaded from the PDB
PROT=data/2VGB_protein.pdb   # heteroatom-free, written by step 1
PDBQT=data/2VGB_final.pdbqt  # with hydrogens and CMIP charges
VDW=data/vdwprm              # CMIP vdW + solvation parameters
NACCESS=NACCESS/naccess      # compiled NACCESS binary (see README)
PAIRS="A:B A:C C:D B:D A:D B:C"
OUT=results

mkdir -p "$OUT"

# -----------------------------------------------------------------------------
echo "### STEP 1 - interfaces"
python step1_interfaces.py "$PDB" --cutoff 7.0 --pairs $PAIRS \
       --clean "$PROT" --outdir "$OUT"

# -----------------------------------------------------------------------------
echo
echo "### STEP 1b - structure preparation (hydrogens + charges)"
# Only needs running once; skipped if the PDBQT already exists.
if [ ! -f "$PDBQT" ]; then
  check_structure --non_interactive -i "$PROT" -o "$PDBQT" --output_format pdbqt \
    command_list --list "backbone --fix_atoms All --fix_chain none --add_caps none; \
                         amide --fix All; \
                         add_hydrogen --add_mode auto --add_charges CMIP"
else
  echo "    $PDBQT already there, skipped"
fi

# -----------------------------------------------------------------------------
echo
echo "### STEP 2 - interaction energy"
# --vdw_heavy is essential: without it, hydrogens placed chain-by-chain give
# spurious clashes (A-C came out at +232 kcal/mol instead of -325).
python step2_energy.py "$PDBQT" --vdw "$VDW" --pairs $PAIRS --cutoff 7.0 \
       --asa naccess --naccess "$NACCESS" --vdw_heavy --outdir "$OUT"

# -----------------------------------------------------------------------------
echo
echo "### STEP 3 - computational alanine scanning"
python step3_alascan.py "$OUT" --hot 2.0 --outdir "$OUT"

# -----------------------------------------------------------------------------
echo
echo "### STEP 4 - figures (needs the PyMOL GUI, run it by hand)"
echo "    pymol step4_figures.pml"

# -----------------------------------------------------------------------------
echo
echo "### STEP 5 - sequence variants"
# First check which annotated variants actually fall inside an interface.
python step5_variants.py --interfaces "$OUT/interface_7.0.tsv" \
       --variants R486W T384M K348N R510Q G332S --list_only --outdir "$OUT"
# Then build and evaluate them.
python step5_variants.py "$PROT" --variants R486W K348N --pairs A:B A:C \
       --vdw "$VDW" --charges CMIP --asa naccess --naccess "$NACCESS" --vdw_heavy \
       --wt "$OUT/summary_step2.tsv" --outdir "$OUT/variants"

echo
echo "Done. Everything is in  $OUT/"

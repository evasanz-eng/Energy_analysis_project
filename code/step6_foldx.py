#!/usr/bin/env python
"""
STEP 6 - Same analysis with FoldX, and comparison against our own numbers.

Covers objective 4 of the project statement and report question 6.

What it does
------------
1. RepairPDB on the structure (slow, done once, reused afterwards).
2. AnalyseComplex for each chain pair  -> FoldX interaction energy.
3. PositionScan to alanine on the hot spots found in Step 3  -> FoldX ddG.
4. Builds the comparison tables and the correlation plot.

FoldX is not free software: it needs an academic licence from
http://foldxsuite.crg.eu/ (free for academics, a couple of days to arrive).
This script does not include it and cannot download it.

Usage
-----
    # the full thing
    python step6_foldx.py data/2VGB_protein.pdb --foldx /path/to/foldx \\
        --pairs A,C A,B --ours results/summary_step2.tsv \\
        --alascan results --hotspots 12 --outdir results_foldx

    # only the complex energies, skipping the per-residue scan
    python step6_foldx.py data/2VGB_protein.pdb --foldx /path/to/foldx \\
        --pairs A,C A,B --ours results/summary_step2.tsv --outdir results_foldx

Notes
-----
* RepairPDB on a tetramer takes a long time (tens of minutes). It is skipped if
  the _Repair.pdb file is already there. Do not skip it the first time: without
  the repair, FoldX reports inflated energies from small clashes, the same class
  of artefact the hydrogen fix dealt with on our side.
* FoldX 4 needs rotabase.txt next to the binary; FoldX 5 bundles it.
* PositionScan is slow per position, which is why it is restricted to the hot
  spots instead of every interface residue.
* The .fxout parsers below are deliberately tolerant, because the column layout
  differs between FoldX versions. If a parse fails the script says which file
  and leaves it for you to look at rather than inventing a number.
"""
import argparse
import glob
import os
import re
import subprocess
import sys

import pandas as pd

ONE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E',
       'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F',
       'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
       'HID': 'H', 'HIE': 'H', 'HIP': 'H', 'CYX': 'C'}


def run(cmd, cwd, log, reparse=False):
    if reparse:
        log('  (--reparse: skipping ' + cmd[1].replace('--command=', '') + ')')
        return None
    log(f'  $ {" ".join(cmd)}')
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        log(f'  !! FoldX returned {r.returncode}')
        log('  ' + (r.stderr or r.stdout)[-800:])
    return r


def read_fxout(path):
    """Return the .fxout table. The file has a preamble of variable length, so
    the header is located by looking for the line that starts with 'Pdb'."""
    with open(path, encoding='utf-8', errors='replace') as fh:
        lines = fh.read().splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith('Pdb\t') or ln.startswith('Pdb '):
            head = re.split(r'\t+', ln.strip())
            rows = [re.split(r'\t+', x.strip()) for x in lines[i+1:] if x.strip()]
            rows = [r for r in rows if len(r) == len(head)]
            if rows:
                return pd.DataFrame(rows, columns=head)
    raise ValueError(f'no header found in {path}')


def interaction_energy(df):
    """Pull the interaction energy column, whatever FoldX called it."""
    for c in df.columns:
        if c.strip().lower().replace('_', ' ') in ('interaction energy',
                                                   'total interaction energy'):
            return float(df[c].iloc[0])
    raise ValueError(f'no interaction-energy column among {list(df.columns)}')


def parse_pssm(path, chains):
    """Pssm output: ddG of INTERACTION on mutation, for the chains analysed.

    The column layout differs between FoldX versions, so this reads tolerantly:
    it looks for a residue token (WT + chain + number [+ target]) and takes the
    last number on that line. If nothing parses, the caller reports the file
    instead of inventing values.
    """
    out = {}
    with open(path, encoding='utf-8', errors='replace') as fh:
        for ln in fh:
            toks = ln.replace('\t', ' ').split()
            if len(toks) < 2:
                continue
            m = re.match(r'^([A-Z]{1,3})([A-Za-z])(\d+)([A-Za-z]?)$', toks[0])
            if not m or m.group(2).upper() not in chains:
                continue
            nums = [t for t in toks[1:] if re.fullmatch(r'-?\d+(\.\d+)?([eE][-+]?\d+)?', t)]
            if nums:
                out[(m.group(2).upper(), int(m.group(3)))] = float(nums[-1])
    return out


def parse_positionscan(path, to='A'):
    """PS_*_scanning_output.txt: '<WT><chain><resnum><mut>\\t<ddG>' per line.

    With --positions=...a FoldX scans the position to EVERY amino acid, not only
    to alanine, so the file holds about twenty lines per position. Keep the one
    whose target residue is `to` (alanine by default); taking the last line of a
    position would silently report a different mutation.
    """
    out, allmut = {}, {}
    with open(path, encoding='utf-8', errors='replace') as fh:
        for ln in fh:
            parts = ln.split()
            if len(parts) < 2:
                continue
            m = re.fullmatch(r'([A-Z])([A-Za-z])(\d+)([A-Za-z])', parts[0])
            if not m:
                continue
            try:
                v = float(parts[1])
            except ValueError:
                continue
            key = (m.group(2).upper(), int(m.group(3)))
            allmut.setdefault(key, {})[m.group(4).upper()] = v
            if m.group(4).upper() == to.upper():
                out[key] = v
    return out, allmut


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdb', help='heteroatom-free structure (data/2VGB_protein.pdb)')
    ap.add_argument('--foldx', default='', help='path to the foldx executable '
                    '(not needed with --reparse)')
    ap.add_argument('--pairs', nargs='+', default=['A,C', 'A,B'],
                    help='chain groups for AnalyseComplex, comma separated (A,C)')
    ap.add_argument('--ours', help='summary_step2.tsv, to compare the complex energies')
    ap.add_argument('--alascan', help='Step 3 output folder, to compare the ddG')
    ap.add_argument('--hotspots', type=int, default=12,
                    help='how many positions per interface to scan (0 = skip)')
    ap.add_argument('--select', choices=['top', 'stratified'], default='stratified',
                    help="which interface residues to scan. 'top' takes the strongest "
                         "hot spots; 'stratified' spreads them across the whole ddG "
                         "range, which is what a correlation needs - comparing only "
                         "the top hot spots restricts the range and makes r "
                         "meaningless (we measured r = 0.15 that way).")
    ap.add_argument('--scan_command', choices=['Pssm', 'PositionScan'], default='Pssm',
                    help="Pssm gives the ddG of INTERACTION energy, which is what our "
                         "alanine scanning computes. PositionScan gives the ddG of "
                         "stability (folding), which is a different quantity.")
    ap.add_argument('--repaired', help='an existing _Repair.pdb, to skip RepairPDB')
    ap.add_argument('--outdir', default='results_foldx')
    ap.add_argument('--reparse', action='store_true',
                    help='do not run FoldX; only re-read the files already in --outdir '
                         'and rebuild the tables (use after fixing a parsing problem)')
    args = ap.parse_args()

    if not args.reparse and (not os.path.isfile(args.foldx) or not os.access(args.foldx, os.X_OK)):
        sys.exit(f'FoldX not found or not executable at {args.foldx}.\n'
                 f'It needs an academic licence from http://foldxsuite.crg.eu/')

    os.makedirs(args.outdir, exist_ok=True)
    out = os.path.abspath(args.outdir)
    lines = []

    def log(m=''):
        print(m)
        lines.append(m)

    log('STEP 6 - FoldX')

    # ---- 1. RepairPDB
    base = os.path.splitext(os.path.basename(args.pdb))[0]
    repaired = args.repaired or os.path.join(out, f'{base}_Repair.pdb')
    if os.path.exists(repaired):
        log(f'\nRepairPDB: reusing {repaired}')
    else:
        log('\nRepairPDB (this takes a long time on a tetramer)')
        import shutil
        shutil.copy(args.pdb, os.path.join(out, os.path.basename(args.pdb)))
        # FoldX 5 rejects an absolute Windows --output-dir with spaces in it, and
        # it writes into the working directory anyway, which is already `out`.
        run([args.foldx, '--command=RepairPDB', f'--pdb={os.path.basename(args.pdb)}'],
            cwd=out, log=log, reparse=args.reparse)
        if not os.path.exists(repaired):
            sys.exit(f'RepairPDB produced no {repaired}; check the log above.')
    rep_name = os.path.basename(repaired)

    # ---- 2. AnalyseComplex
    log('\nAnalyseComplex')
    rows = []
    for grp in args.pairs:
        tag = grp.replace(',', '-')
        run([args.foldx, '--command=AnalyseComplex', f'--pdb={rep_name}',
             f'--analyseComplexChains={grp}'], cwd=out, log=log, reparse=args.reparse)
        already = os.path.join(out, f'Interaction_{tag}.fxout')
        cands = ([already] if os.path.exists(already) else []) or sorted(
            glob.glob(os.path.join(out, f'*Interaction_{os.path.splitext(rep_name)[0]}*.fxout')))
        if not cands:
            log(f'  !! no Interaction .fxout for {tag}')
            continue
        try:
            e = interaction_energy(read_fxout(cands[-1]))
        except ValueError as exc:
            log(f'  !! could not parse {os.path.basename(cands[-1])}: {exc}')
            continue
        rows.append(dict(pair=tag, foldx=e))
        log(f'  {tag}: FoldX interaction energy = {e:9.2f} kcal/mol')
        if os.path.abspath(cands[-1]) != os.path.abspath(already):
            os.replace(cands[-1], already)

    df = pd.DataFrame(rows)
    if args.ours and os.path.exists(args.ours) and len(df):
        ours = pd.read_csv(args.ours, sep='\t')
        key = 'total' if 'total' in ours.columns else ours.columns[-1]
        ours = ours.set_index('pair')[key]
        df['ours'] = df['pair'].map(ours)
        df = df.dropna(subset=['ours'])
        log('\n=== Complex interaction energy (kcal/mol) ===')
        log(f'  {"pair":6} {"ours":>10} {"FoldX":>10}')
        for r in df.itertuples():
            log(f'  {r.pair:6} {r.ours:10.2f} {r.foldx:10.2f}')
        if len(df) >= 3:
            log(f'\n  Spearman rank correlation: {df["ours"].corr(df["foldx"], method="spearman"):.2f}')
        log('\n  The absolute values are not expected to agree: FoldX is an empirical')
        log('  function fitted to experimental ddG, with side-chain entropy and')
        log('  hydrogen-bond terms our three-term model does not have. What should')
        log('  agree is the ranking of the interfaces.')
    if len(df):
        df.to_csv(os.path.join(out, 'foldx_vs_ours_complex.tsv'), sep='\t',
                  index=False, float_format='%.3f')

    # ---- 3. PositionScan on the hot spots
    comp = []
    if args.alascan and args.hotspots:
        log('\nPositionScan to alanine on the Step 3 hot spots')
        for grp in args.pairs:
            tag = grp.replace(',', '-')
            f = os.path.join(args.alascan, f'{tag}_alascan.tsv')
            if not os.path.exists(f):
                log(f'  {tag}: no {os.path.basename(f)}, skipped')
                continue
            a = pd.read_csv(f, sep='\t')
            col = 'ddG_ala' if 'ddG_ala' in a.columns else a.columns[-1]
            a = a.reindex(a[col].abs().sort_values(ascending=False).index)
            if args.select == 'top':
                a = a.head(args.hotspots)
            else:
                # spread the picks evenly over the ddG range
                a = a.sort_values(col).iloc[
                    [round(i * (len(a) - 1) / max(args.hotspots - 1, 1))
                     for i in range(min(args.hotspots, len(a)))]]
            log(f'  {tag}: {len(a)} positions, {args.select}, '
                f'ddG from {a[col].min():.2f} to {a[col].max():.2f}')

            pos = []
            for r in a.itertuples():
                rid = str(getattr(r, 'res_id', ''))          # 'A:LYS348'
                m = re.fullmatch(r'([A-Za-z]):([A-Z]{3})(\d+)([A-Za-z]?)', rid)
                if not m or m.group(2) not in ONE:
                    continue
                # Uppercase target letter = that one mutation. Lowercase 'a' would
                # mean "all 20 amino acids", which is twenty times slower.
                pos.append((m.group(1), int(m.group(3)),
                            f'{ONE[m.group(2)]}{m.group(1)}{m.group(3)}A',
                            float(getattr(r, col))))
            if not pos:
                log(f'  {tag}: could not read the residue ids, skipped')
                continue
            poslist = ','.join(p[2] for p in pos)
            if args.scan_command == 'Pssm':
                run([args.foldx, '--command=Pssm', f'--pdb={rep_name}',
                     f'--analyseComplexChains={grp}', '--aminoacids=A',
                     f'--positions={poslist}'], cwd=out, log=log, reparse=args.reparse)
            else:
                run([args.foldx, '--command=PositionScan', f'--pdb={rep_name}',
                     f'--positions={poslist}'], cwd=out, log=log, reparse=args.reparse)
            if args.scan_command == 'Pssm':
                done = os.path.join(out, f'PSSM_{tag}.txt')
                # Pssm also writes PSSM_Clash_<pdb>.txt, which is usually empty.
                # Picking the last name alphabetically got that one instead of the
                # results. Take the non-empty file whose name has no 'Clash'.
                cand = [f for f in glob.glob(os.path.join(out, 'PSSM_*.txt'))
                        if 'Clash' not in os.path.basename(f)
                        and os.path.getsize(f) > 0]
                scan = ([done] if os.path.exists(done) else []) or sorted(
                    cand, key=os.path.getsize)
            else:
                done = os.path.join(out, f'PS_{tag}_scanning_output.txt')
                scan = ([done] if os.path.exists(done) else []) or sorted(
                    glob.glob(os.path.join(out, 'PS_*scanning_output.txt')))
            if not scan:
                log(f'  !! no PositionScan output for {tag}')
                continue
            if args.scan_command == 'Pssm':
                fx = parse_pssm(scan[-1], set(grp.replace(',', '')))
                # FoldX always writes the same name, so the next pair would
                # overwrite it: keep a copy under the pair's own name.
                if fx and os.path.abspath(scan[-1]) != os.path.abspath(done):
                    import shutil
                    shutil.copy(scan[-1], done)
                log(f'  {tag}: read {len(fx)} interaction ddG values from '
                    f'{os.path.basename(scan[-1])}')
            else:
                fx, fx_all = parse_positionscan(scan[-1])
                n = len(next(iter(fx_all.values()))) if fx_all else 0
                log(f'  {tag}: {len(fx_all)} positions, {n} mutations each; '
                    f'keeping the mutation to Ala')
            if not fx:
                log(f'  !! nothing parsed from {os.path.basename(scan[-1])}; '
                    f'send me that file instead of guessing')
                continue
            if os.path.abspath(scan[-1]) != os.path.abspath(done):
                os.replace(scan[-1], done)
            for ch, num, _, ours_ddg in pos:
                if (ch, num) in fx:
                    comp.append(dict(pair=tag, chain=ch, resnum=num,
                                     ours_ddG=ours_ddg, foldx_ddG=fx[(ch, num)]))

    if comp:
        c = pd.DataFrame(comp)
        c.to_csv(os.path.join(out, 'foldx_vs_ours_alascan.tsv'), sep='\t',
                 index=False, float_format='%.3f')
        log('\n=== Alanine ddG on the hot spots (kcal/mol) ===')
        log(f'  {"pair":6} {"residue":>10} {"ours":>9} {"FoldX":>9}')
        for r in c.itertuples():
            log(f'  {r.pair:6} {r.chain + str(r.resnum):>10} {r.ours_ddG:9.2f} {r.foldx_ddG:9.2f}')
        for pair, sub in c.groupby('pair'):
            if len(sub) >= 3:
                log(f'  {pair}: Pearson r = {sub["ours_ddG"].corr(sub["foldx_ddG"]):.2f}, '
                    f'Spearman = {sub["ours_ddG"].corr(sub["foldx_ddG"], method="spearman"):.2f}')
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(5.2, 5))
            for pair, sub in c.groupby('pair'):
                ax.scatter(sub.ours_ddG, sub.foldx_ddG, s=38, label=pair)
                for r in sub.itertuples():
                    ax.annotate(f'{r.chain}{r.resnum}', (r.ours_ddG, r.foldx_ddG),
                                fontsize=7, xytext=(3, 3), textcoords='offset points')
            lim = [min(c.ours_ddG.min(), c.foldx_ddG.min()) - 1,
                   max(c.ours_ddG.max(), c.foldx_ddG.max()) + 1]
            ax.plot(lim, lim, color='grey', ls='--', lw=1, label='y = x')
            ax.set_xlabel('our ddG (kcal/mol)')
            ax.set_ylabel('FoldX ddG (kcal/mol)')
            ax.set_title('Alanine scanning: our method vs FoldX')
            ax.legend(fontsize=8)
            ax.grid(alpha=.3)
            fig.tight_layout()
            fig.savefig(os.path.join(out, 'foldx_vs_ours_alascan.png'), dpi=200)
            log(f'  figure -> {os.path.join(out, "foldx_vs_ours_alascan.png")}')
        except Exception as exc:
            log(f'  (no figure: {exc})')

    with open(os.path.join(out, 'summary_step6.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Step 1: one PDB per system, ready for psfgen.

Same operation as the MuMi scheme's mutation step: keep the protein, delete the target residue's side chain
(CB included) and rename the residue; autopsf rebuilds the side chain in step 2. The WT systems are the
unmutated structure run through the identical pipeline.

Source PDBs are the cleaned ones (chain A, resid 1..N), so resid = res0 + 1.
Writes <work>/<pdb>/<system>/<system>.pdb for every row of inputs/systems.csv.
Usage: cts_mutate.py WORK_DIR [--only PDB]
"""
import argparse, csv, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BACKBONE = {'N', 'CA', 'C', 'O', 'OXT', 'OT1', 'OT2'}
AA1to3 = dict(A='ALA', R='ARG', N='ASN', D='ASP', C='CYS', Q='GLN', E='GLU', G='GLY', H='HIS', I='ILE',
              L='LEU', K='LYS', M='MET', F='PHE', P='PRO', S='SER', T='THR', W='TRP', Y='TYR', V='VAL')

ap = argparse.ArgumentParser(); ap.add_argument('work'); ap.add_argument('--only', default=None)
a = ap.parse_args()
with open(os.path.join(ROOT, 'inputs', 'systems.csv'), newline='') as f:
    S = list(csv.DictReader(f))                      # stdlib only: this runs on the Mac's default python3
if a.only:
    S = [r for r in S if r['pdb'] == a.only]

n = 0
for r in S:
    atoms = [l for l in open(os.path.join(ROOT, 'inputs', 'pdb', r['did'] + '.pdb')) if l.startswith('ATOM')]
    d = os.path.join(a.work, r['pdb'], r['system']); os.makedirs(d, exist_ok=True)
    out_path = os.path.join(d, r['system'] + '.pdb')
    if r['kind'] == 'wt':
        out = atoms
    else:
        resid = int(r['res0']) + 1
        present = {int(l[22:26]): l[17:20] for l in atoms}
        assert present[resid] == AA1to3[r['wt']], \
            f"{r['system']}: resid {resid} is {present[resid]}, systems.csv says {r['wt']}"
        mut3 = AA1to3[r['mut']]
        out = []
        for l in atoms:
            if int(l[22:26]) != resid:
                out.append(l); continue
            if l[12:16].strip() not in BACKBONE:
                continue                                   # side chain removed, CB included
            out.append(l[:17] + mut3 + l[20:])
    with open(out_path, 'w') as f:
        f.writelines(out + ['END\n'])
    n += 1
print(f'cts_mutate: wrote {n} system PDBs under {a.work}')

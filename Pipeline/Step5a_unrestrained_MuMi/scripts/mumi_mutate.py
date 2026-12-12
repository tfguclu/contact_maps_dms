#!/usr/bin/env python3
"""MuMi scheme, step 1 (mutation). Same operation as cell 5 of midstlab/MuMi_scheme (ProDy): keep the protein,
delete the side chain of the target residue, rename the residue to the mutant; psfgen/autopsf rebuilds the new
side chain in step 2. Implemented without ProDy so only Python 3 is needed on the cluster.
Writes one directory per system: <work>/<DMS_id>/<sys>/<sys>.pdb, where sys = protein_res{N}_{MUT}_mutated or
protein_wt (the unmutated reference, run through the identical pipeline).
Usage: mumi_mutate.py INPUTS_DIR DMS_ID WORK_DIR [--max N] [--all19]
  default: the DMS-measured substitutions in inputs/mutations/<DMS_id>.tsv; --all19: every residue x 19 (as in the scheme)."""
import sys, os, argparse
BACKBONE = {'N', 'CA', 'C', 'O', 'OXT', 'OT1', 'OT2'}
AA3 = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLU', 'GLN', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO',
       'SER', 'THR', 'TRP', 'TYR', 'VAL']
ap = argparse.ArgumentParser(); ap.add_argument('inputs'); ap.add_argument('did'); ap.add_argument('work')
ap.add_argument('--max', type=int, default=0); ap.add_argument('--all19', action='store_true'); a = ap.parse_args()
atoms = [l for l in open(os.path.join(a.inputs, 'pdb', a.did + '.pdb')) if l.startswith('ATOM')]
resname = {int(l[22:26]): l[17:20] for l in atoms}
if a.all19:
    muts = [(r, resname[r], m) for r in sorted(resname) for m in AA3 if m != resname[r]]
else:
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(a.inputs, 'mutations', a.did + '.tsv'))][1:]
    muts = [(int(r[0]), r[1], r[2]) for r in rows]
if a.max: muts = muts[:a.max]
def write(sysname, lines):
    d = os.path.join(a.work, a.did, sysname); os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, sysname + '.pdb'), 'w') as f: f.writelines(lines + ['END\n'])
write('protein_wt', atoms)
for r, wt, mut in muts:
    assert resname[r] == wt, f'{a.did} res {r}: structure has {resname[r]}, list says {wt}'
    out = []
    for l in atoms:
        if int(l[22:26]) != r: out.append(l); continue
        if l[12:16].strip() not in BACKBONE: continue          # side chain removed (CB included), as ProDy 'sidechain'
        out.append(l[:17] + mut + l[20:])
    write(f'protein_res{r}_{mut}_mutated', out)
print(a.did, 'systems written:', len(muts) + 1)

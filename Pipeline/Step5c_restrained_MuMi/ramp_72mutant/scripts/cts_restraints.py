#!/usr/bin/env python3
"""Write the Colvars configuration and the NAMD restraint PDBs for one (system, variant).

Restraints are flat-bottom walls on Cb-Cb distances (Ca for Gly), the same four groups the AF2 loss used, so the
two methods are asked for the same thing:
    form   (WT 0 -> target 1)                      upper wall at 6.5 A   (inside the 6.7 A contact cutoff)
    break  (WT 1 -> target 0)                      lower wall at 7.2 A
    keep   (WT 1, target 1)                        upper wall at 6.7 A
    absent (WT 0, target 0, crystal d <= 9.5 A)    lower wall at 6.7 A  (the contact cutoff itself: a
                                                   7.2 A wall would strain ~30 pairs per map that the crystal
                                                   already holds between 6.7 and 7.2 A)
Pairs are restricted to |i-j| >= 2. 'free' writes no Colvars file at all. 'cage' writes the keep/absent walls with no form/break walls, so that
subtracting it from an edited variant isolates the cost of the edits from the cost of the cage.

Every colvar is given width 1.0 so the wall constants are plain kcal/mol/A^2.

Also writes:
    fixed.pdb   B = 1 on protein atoms            (stage min0: relax solvent around the rebuilt side chain)
    bb.pdb      B = k_bb on protein N, CA, C, O   (stages min1/min2: hold the backbone near the crystal)

Usage: cts_restraints.py SYSTEM VARIANT SYSDIR OUTDIR [--k-edit 10] [--k-keep 2] [--k-bb 1]
"""
import argparse, os, sys
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AA3 = {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','HSD','HSE','HSP','ILE','LEU','LYS','MET',
       'PHE','PRO','SER','THR','TRP','TYR','VAL'}
BB = {'N', 'CA', 'C', 'O'}
RC, FORM_WALL, BREAK_WALL, KEEP_WALL, ABSENT_WALL, ABSENT_MAX = 6.7, 6.5, 7.2, 6.7, 6.7, 9.5

ap = argparse.ArgumentParser()
ap.add_argument('system'); ap.add_argument('variant'); ap.add_argument('sysdir'); ap.add_argument('outdir')
ap.add_argument('--k-edit', type=float, default=10.0)
ap.add_argument('--k-keep', type=float, default=2.0)
ap.add_argument('--k-bb', type=float, default=1.0)
ap.add_argument('--pdb-dir', default=None,
                help='where fixed.pdb / bb.pdb live (default: outdir). They are shared by all variants of a '
                     'system and are only written if missing.')
a = ap.parse_args()

S = pd.read_csv(os.path.join(ROOT, 'inputs', 'systems.csv')).set_index('system')
row = S.loc[a.system]
pdb_id, did, N = row.pdb, row.did, int(row.N)
solv = os.path.join(a.sysdir, f'{a.system}_autopsf_wb_ionized.pdb')
os.makedirs(a.outdir, exist_ok=True)

# ---- atom indices (1-based, in structure-file order, which is what Colvars atomNumbers uses) -------------
lines = [l for l in open(solv) if l.startswith(('ATOM', 'HETATM'))]
cb_index, prot_idx, bb_idx = {}, [], []
for i, l in enumerate(lines, start=1):
    resn, name = l[17:20].strip(), l[12:16].strip()
    if resn not in AA3:
        continue                      # resid is only parsed for protein atoms: a big box can overflow the column
    resid = int(l[22:26])
    prot_idx.append(i)
    if name in BB:
        bb_idx.append(i)
    if 1 <= resid <= N and (name == 'CB' or (name == 'CA' and resn == 'GLY')):
        cb_index.setdefault(resid, i)
if len(cb_index) != N:
    sys.exit(f'{a.system}: found {len(cb_index)} Cb/Ca sites, expected {N} (check autopsf resid numbering)')

# ---- restraint PDBs --------------------------------------------------------------------------------------
def bb_k_of(path):
    """Force constant already stored in an existing bb.pdb, or NaN."""
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')):
            try:
                b = float(l[60:66])
            except ValueError:
                continue
            if b > 0:
                return b
    return float('nan')


def write_marked(path, idx_set, value):
    keep = set(idx_set)
    with open(path, 'w') as f:
        for i, l in enumerate(lines, start=1):
            b = f'{value:6.2f}' if i in keep else '  0.00'
            f.write(l[:60] + b + l[66:])
        f.write('END\n')

pdb_dir = a.pdb_dir or a.outdir
os.makedirs(pdb_dir, exist_ok=True)
if not os.path.exists(os.path.join(pdb_dir, 'fixed.pdb')):
    write_marked(os.path.join(pdb_dir, 'fixed.pdb'), prot_idx, 1.0)
bb_path = os.path.join(pdb_dir, 'bb.pdb')
if not os.path.exists(bb_path) or abs(bb_k_of(bb_path) - a.k_bb) > 1e-9:
    write_marked(bb_path, bb_idx, a.k_bb)      # rewrite when --k-bb changed on a rerun

if a.variant == 'free':
    open(os.path.join(a.outdir, 'restraints.summary'), 'w').write('variant\tfree\nn_colvars\t0\n')
    print(f'{a.system} {a.variant}: no Colvars (free reference); wrote fixed.pdb, bb.pdb')
    raise SystemExit

# ---- pair groups -----------------------------------------------------------------------------------------
V = pd.read_csv(os.path.join(ROOT, 'inputs', 'variants.csv'))
vrow = V[(V.system == a.system) & (V.variant == a.variant)]
if vrow.empty:
    sys.exit(f'{a.system} {a.variant}: not in variants.csv')
wt = np.load(os.path.join(ROOT, 'inputs', 'wt_cmap', pdb_id + '.npy'))
mp = str(vrow.iloc[0]['map'])
target = wt.copy() if a.variant == 'cage' or not mp or mp == 'nan' \
    else np.load(os.path.join(ROOT, 'inputs', mp))
D = np.load(os.path.join(ROOT, 'inputs', 'invnet', did + '.npz'))['D']
assert target.shape == wt.shape == (N, N), f'{a.system}: map shape {target.shape} != ({N},{N})'

iu = np.triu_indices(N, k=2)
w, t, d = wt[iu].astype(bool), target[iu].astype(bool), D[iu]
groups = {
    'form':   (np.where(~w & t)[0],                      'upper', FORM_WALL,   a.k_edit),
    'break':  (np.where(w & ~t)[0],                      'lower', BREAK_WALL,  a.k_edit),
    'keep':   (np.where(w & t)[0],                       'upper', KEEP_WALL,   a.k_keep),
    'absent': (np.where(~w & ~t & (d <= ABSENT_MAX))[0], 'lower', ABSENT_WALL, a.k_keep),
}

out, names, summary = [], {}, []
out.append('# Colvars: flat-bottom Cb-Cb walls for %s / %s\n'
           'colvarsTrajFrequency 0\ncolvarsRestartFrequency 0\n' % (a.system, a.variant))
for g, (sel, side, wall, k) in groups.items():
    names[g] = []
    for n_, p in enumerate(sel):
        i, j = int(iu[0][p]), int(iu[1][p])
        cv = f'{g}_{i+1}_{j+1}'
        names[g].append(cv)
        out.append(f'colvar {{\n  name {cv}\n  width 1.0\n'
                   f'  distance {{\n    group1 {{ atomNumbers {cb_index[i+1]} }}\n'
                   f'    group2 {{ atomNumbers {cb_index[j+1]} }}\n  }}\n}}\n')
    summary.append((g, len(sel), side, wall, k))
for g, (sel, side, wall, k) in groups.items():
    if not names[g]:
        continue
    key = 'upperWalls' if side == 'upper' else 'lowerWalls'
    const = 'upperWallConstant' if side == 'upper' else 'lowerWallConstant'
    out.append(f'harmonicWalls {{\n  name w_{g}\n  colvars {" ".join(names[g])}\n'
               f'  {key} {" ".join([f"{wall}"] * len(names[g]))}\n  {const} {k}\n}}\n')

open(os.path.join(a.outdir, 'colvars.in'), 'w').write('\n'.join(out))
with open(os.path.join(a.outdir, 'restraints.summary'), 'w') as f:
    f.write('variant\t%s\nn_colvars\t%d\n' % (a.variant, sum(len(v) for v in names.values())))
    for g, n_, side, wall, k in summary:
        f.write(f'{g}\t{n_}\t{side}\t{wall}\t{k}\n')
print('%s %s: %d colvars (%s)' % (a.system, a.variant, sum(len(v) for v in names.values()),
                                  ', '.join(f'{g}={n_}' for g, n_, _, _, _ in summary)))

#!/usr/bin/env python3
"""Assemble the physics pipeline's inputs from the existing opt_set selection.

Source of truth:
  - structures : ../../benchmark_64/mumi/mn5_mumi/inputs/pdb/<DMS_id>.pdb   (cleaned, chain A, resid 1..N,
                 so resid = res_0idx + 1 and the sequence equals invnet/<DMS_id>.npz)
  - maps       : ../opt_set/<pdb>/<mutant>/{step3,step4a,step3_shuf,step4a_shuf}_cmap.npy  (already built
                 and score-checked by make_opt_set.py; nothing is recomputed here)
  - metadata   : ../opt_set/<pdb>/<mutant>/meta.json

Writes
  inputs/systems.csv   one row per solvated box to build: one per mutant, plus one WT box per protein.
  inputs/variants.csv  one row per minimisation: system x {free, cage, step3, step4a, step3_shuf, step4a_shuf}.
                       'free' has no contact restraints; 'cage' has the keep/absent walls but no edits, and is the baseline
                       the energy cost of the edits is measured against.
  inputs/maps/<pdb>/<mutant>/<variant>_cmap.npy   copied target maps.
  inputs/wt_cmap/<pdb>.npy                        crystal WT contact map (Cb 6.7 A, |i-j|>=2) from invnet.
Usage: python3 scripts/make_inputs.py [--opt-set ../opt_set] [--steps step3,step4a] [--no-shuf]
"""
import argparse, json, os, shutil, glob
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AA = "ARNDCQEGHILKMFPSTWYV"
RC = 6.7

ap = argparse.ArgumentParser()
ap.add_argument('--opt-set', default=os.path.join(ROOT, '..', 'opt_set'))
ap.add_argument('--steps', default='step3,step4a')
ap.add_argument('--no-shuf', action='store_true', help='skip the shuffled-ddG null')
a = ap.parse_args()
steps = a.steps.split(',')
variants = list(steps) + ([] if a.no_shuf else [s + '_shuf' for s in steps])

did_of = {os.path.basename(f)[:-4].split('_')[-1]: os.path.basename(f)[:-4]
          for f in glob.glob(os.path.join(ROOT, 'inputs', 'invnet', '*.npz'))}

sys_rows, var_rows = [], []
seen_wt = set()
for meta_path in sorted(glob.glob(os.path.join(a.opt_set, '*', '*', 'meta.json'))):
    m = json.loads(open(meta_path).read())
    pdb, mut_dir = m['pdb'], os.path.basename(os.path.dirname(meta_path))
    did = did_of[pdb]
    res0, label = int(m['res_0idx']), m['mutation_1idx']
    wt_aa, mut_aa = label[0], label[-1]

    if pdb not in seen_wt:                                   # one WT box per protein
        seen_wt.add(pdb)
        Z = np.load(os.path.join(ROOT, 'inputs', 'invnet', did + '.npz'))
        D, seq = Z['D'], Z['seq']
        L = len(seq)
        sep = np.abs(np.subtract.outer(np.arange(L), np.arange(L))) >= 2
        wt_cmap = ((D <= RC) & sep).astype(np.uint8)
        os.makedirs(os.path.join(ROOT, 'inputs', 'wt_cmap'), exist_ok=True)
        np.save(os.path.join(ROOT, 'inputs', 'wt_cmap', pdb + '.npy'), wt_cmap)
        sys_rows.append(dict(system=f'{pdb}__wt', did=did, pdb=pdb, kind='wt', mutant='', res0=-1,
                             wt='', mut='', N=L, y_exp=np.nan, s2=np.nan))
        for v0 in ('free', 'cage'):
            # WT sequence on the WT graph: no MJ difference to expect
            var_rows.append(dict(system=f'{pdb}__wt', variant=v0,
                                 map='', target_score=0.0 if v0 == 'cage' else np.nan,
                                 n_broken=0, n_formed=0, reached=True))

    system = f'{pdb}__{mut_dir}'
    sys_rows.append(dict(system=system, did=did, pdb=pdb, kind='mut', mutant=mut_dir, res0=res0,
                         wt=wt_aa, mut=mut_aa, N=int(m['N']), y_exp=float(m['y_exp']), s2=float(m['s2'])))
    # 'cage' holds the unedited WT graph with the mutant sequence, so the MJ score to expect from it is the
    # step-2 value s2 -- not zero. 'free' imposes no graph at all, so it has no target.
    for v0 in ('free', 'cage'):
        var_rows.append(dict(system=system, variant=v0, map='',
                             target_score=float(m['s2']) if v0 == 'cage' else np.nan,
                             n_broken=0, n_formed=0, reached=True))
    for v in variants:
        src = os.path.join(os.path.dirname(meta_path), v + '_cmap.npy')
        if not os.path.exists(src):
            print(f'  WARNING: {system} has no {v} map, skipped'); continue
        dst_dir = os.path.join(ROOT, 'inputs', 'maps', pdb, mut_dir)
        os.makedirs(dst_dir, exist_ok=True)
        shutil.copy2(src, os.path.join(dst_dir, v + '_cmap.npy'))
        st = m['steps'][v]
        var_rows.append(dict(system=system, variant=v,
                             map=f'maps/{pdb}/{mut_dir}/{v}_cmap.npy',
                             target_score=float(st['score']), n_broken=int(st['n_broken']),
                             n_formed=int(st['n_formed']), reached=bool(st['reached'])))

S = pd.DataFrame(sys_rows).drop_duplicates('system').sort_values('system')
V = pd.DataFrame(var_rows).sort_values(['system', 'variant'])
S.to_csv(os.path.join(ROOT, 'inputs', 'systems.csv'), index=False)
V.to_csv(os.path.join(ROOT, 'inputs', 'variants.csv'), index=False)
open(os.path.join(ROOT, 'inputs', 'proteins.txt'), 'w').write('\n'.join(sorted(S.pdb.unique())) + '\n')
print(f'systems.csv : {len(S)} boxes to build ({(S.kind == "mut").sum()} mutants + {(S.kind == "wt").sum()} WT)')
print(f'variants.csv: {len(V)} minimisations over {V.variant.nunique()} variants')
print(V.groupby('variant').size().to_string())

"""Step 3 cache: per domain, distance matrix (C-beta, C-alpha for Gly), sequence, and the step 2 mutant table.
Writes test_data/invnet/<DMS_id>.npz. Usage: python3 fold/invnet_prep.py"""
import sys, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path(__file__).parents[1] / 'pdz3'))
import abl, frozen as Fz
d = pd.read_csv(abl.TD / 'tsuboyama_singles_raw.csv'); d = d[~d.mutant.str.contains(':')]
M = pd.read_csv(abl.TD / 'physics_step2_mutants.csv')
for did, g in M.groupby('DMS_id'):
    s, _ = abl.load(did, d)
    np.savez(abl.TD / 'invnet' / f'{did}.npz', D=s.dists[1], seq=np.asarray(s.wt_seq), res=g.res.values,
             wt=np.array([Fz.AA.index(a) for a in g.wt]), mut=np.array([Fz.AA.index(a) for a in g.mut]),
             y=g.y.values, base=(g.b * g.E_vol + g.E_bb).values, step2=g.step2.values)
print(len(list((abl.TD / 'invnet').glob('*.npz'))))

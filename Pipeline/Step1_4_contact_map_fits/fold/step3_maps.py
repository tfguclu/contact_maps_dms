"""How different are the step 3 MUT contact maps from WT? Per mutant: changes, fraction of residue i's WT edges,
whole-map Jaccard, distances of broken/formed edges; agreement of changed edges between matrices.
Usage: python3 fold/step3_maps.py -> test_data/step3_map_diff.csv"""
import numpy as np, pandas as pd
from pathlib import Path
TD = Path(__file__).parent / 'test_data'; MATS = ['MIYS990106', 'BETM990101', 'RRCE20', 'ZK', 'FIT64_zeroprior']
nE, deg = {}, {}
for p in (TD / 'invnet').glob('*.npz'):
    if p.stem.count('.'): continue
    Z = np.load(p); D = Z['D']; N = len(D); A = (D <= 6.7) & (np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2)
    nE[p.stem] = A.sum() / 2; deg[p.stem] = A.sum(1)
parse = lambda s: [] if not isinstance(s, str) else [(int(x.split(':')[0]), float(x.split(':')[1])) for x in s.split()]
rows, sets = [], {}
for m in MATS:
    d = pd.read_csv(TD / f'step3_{m}_all.csv')
    for r in d.itertuples():
        br, fo = parse(r.broken), parse(r.formed); k = r.n_break + r.n_form; E = nE[r.DMS_id]; di = deg[r.DMS_id][r.res]
        rows.append(dict(mat=m, DMS_id=r.DMS_id, res=r.res, mut=r.mut, changes=k, frac_i=k / max(di, 1),
                         jacc=(E - r.n_break) / (E + r.n_form), deg_i=di,
                         d_break=np.mean([x[1] for x in br]) if br else np.nan, d_form=np.mean([x[1] for x in fo]) if fo else np.nan))
        sets[(m, r.DMS_id, r.res, r.mut)] = {('b', j) for j, _ in br} | {('f', j) for j, _ in fo}
R = pd.DataFrame(rows); R.to_csv(TD / 'step3_map_diff.csv', index=False)
q = lambda x: f'{np.nanmedian(x):.2f} [{np.nanpercentile(x, 10):.2f}-{np.nanpercentile(x, 90):.2f}]'
print(R.groupby('mat').agg(changes=('changes', q), frac_of_i_edges=('frac_i', q), map_jaccard=('jacc', q),
                           d_broken=('d_break', q), d_formed=('d_form', q), no_change=('changes', lambda x: f'{(x == 0).mean():.2f}')).to_string())
print('median WT degree of mutated residue:', np.median(R[R.mat == MATS[0]].deg_i), '; median WT edges per map:', np.median(list(nE.values())))
keys = [k[1:] for k in sets if k[0] == MATS[0]]
for a in MATS[1:]:
    j = [len(sets[(MATS[0],) + k] & sets[(a,) + k]) / max(len(sets[(MATS[0],) + k] | sets[(a,) + k]), 1) for k in keys
         if sets[(MATS[0],) + k] or sets[(a,) + k]]
    print(f'edit agreement MJ vs {a}: median Jaccard of changed edges {np.median(j):.2f}, mean {np.mean(j):.2f}')

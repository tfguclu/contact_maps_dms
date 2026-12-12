"""Step 2 with four contact-energy tables (MIYS990106, BETM990101, RRCE20, ZK = Zhang-Kim environment-dependent)
and two cutoffs (C-beta 6.7, 8.0 A). Reports median per-domain Spearman / Pearson for: network term alone,
network in place of hydrophobic transfer (step 2 form), network added to step 1. Usage: python3 fold/step2_mats.py"""
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import pearsonr, spearmanr, wilcoxon
import netlib as NL
TD = NL.TD; RT = 0.593
M = pd.read_csv(TD / 'physics_step2_mutants.csv')
rows = []
for did, g in M.groupby('DMS_id'):
    Z = np.load(TD / 'invnet' / f'{did}.npz'); D, seq = Z['D'], Z['seq']; N = len(seq)
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
    for name in ('MIYS990106', 'BETM990101', 'RRCE20', 'ZK'):
        T = NL.tables(name, did, seq)
        for cut in (6.7, 8.0):
            C = (D <= cut) & sep
            dn = np.array([(T[i][NL.AA.index(mu), C[i]] - T[i][NL.AA.index(w), C[i]]).sum() for i, w, mu in zip(g.res, g.wt, g.mut)])
            sc = dict(net=dn, inplace=RT * dn + g.b * g.E_vol + g.E_bb, added=g.step1 + RT * dn)
            r = dict(DMS_id=did, mat=name, cut=cut)
            for k, v in sc.items(): r['rho_' + k] = spearmanr(v, g.y)[0]; r['r_' + k] = pearsonr(v, g.y)[0]
            rows.append(r)
R = pd.DataFrame(rows); R.to_csv(TD / 'step2_matrices.csv', index=False)
print(R.groupby(['mat', 'cut']).median(numeric_only=True).round(3).to_string())
ref = R[(R.mat == 'MIYS990106') & (R.cut == 6.7)].set_index('DMS_id')
for (m, c), g in R.groupby(['mat', 'cut']):
    g = g.set_index('DMS_id'); d = g.r_inplace - ref.r_inplace; e = g.rho_inplace - ref.rho_inplace
    if m == 'MIYS990106' and c == 6.7: continue
    print(f'{m} {c}: vs MJ 6.7 step 2, d r {d.median():+.3f} ({(d>0).sum()}/64, p={wilcoxon(d).pvalue:.0e}); d rho {e.median():+.3f} ({(e>0).sum()}/64, p={wilcoxon(e).pvalue:.0e})')

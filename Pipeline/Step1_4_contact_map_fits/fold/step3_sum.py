"""Summarise step 3 (step3.py). Usage: python3 fold/step3_sum.py"""
import numpy as np, pandas as pd, glob
from scipy.stats import pearsonr, spearmanr
import netlib as NL, frozen as Fz
TD = NL.TD; f = lambda x: f'{np.median(x):.3f} ± {np.std(x):.3f}'
B = pd.read_csv(TD / 'physics_step2_mutants.csv')[['DMS_id', 'res', 'mut', 'b']]
out = []
for m in ('MIYS990106', 'BETM990101', 'RRCE20', 'ZK', 'FIT64_zeroprior'):
    d = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(str(TD / 'step3' / m / '*.csv'))))
    d = d.merge(B, on=['DMS_id', 'res', 'mut'])
    d['dV'] = [abs(Fz.VOL[b] - Fz.VOL[a]) for a, b in zip(d.wt, d.mut)]
    P = d.groupby('DMS_id').apply(lambda g: pd.Series(dict(r2=pearsonr(g.s2, g.y)[0], r3=pearsonr(g.s3, g.y)[0], mae2=(g.s2 - g.y).abs().mean(), mae3=(g.s3 - g.y).abs().mean(),
            rs_b=pearsonr(g.strain, g.b)[0], rs_dv=pearsonr(g.strain, g.dV)[0], rs_dev=pearsonr(g.strain, (g.target - g.s2).abs())[0])), include_groups=False)
    out.append(dict(matrix=m, step2=f(P.r2), step3=f(P.r3), MAE2=f(P.mae2), MAE3=f(P.mae3), reached=f'{d.reached.mean():.2f}',
                    strain_median=f'{d.strain.median():.2f}', breaks=f'{d.n_break.mean():.2f}', forms=f'{d.n_form.mean():.2f}',
                    r_strain_burial=f'{P.rs_b.median():+.2f}', r_strain_dV=f'{P.rs_dv.median():+.2f}', r_strain_gap=f'{P.rs_dev.median():+.2f}'))
    d.to_csv(TD / f'step3_{m}_all.csv', index=False)
print(pd.DataFrame(out).to_string(index=False))

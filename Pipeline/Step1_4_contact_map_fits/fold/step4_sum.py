"""Summarise step 4 (step4.py) for both shells. Usage: python3 fold/step4_sum.py -> test_data/step4_<matrix>_r<R>_all.csv"""
import numpy as np, pandas as pd, glob
from scipy.stats import pearsonr
from pathlib import Path
TD = Path(__file__).parent / 'test_data'; f = lambda x: f'{np.median(x):.3f} ± {np.std(x):.3f}'
out = []
for R in ('6.7', '12'):
    for m in ('MIYS990106', 'BETM990101', 'RRCE20', 'ZK', 'FIT64_zeroprior'):
        d = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(str(TD / 'step4' / f'{m}_r{R}' / '*.csv'))))
        d.to_csv(TD / f'step4_{m}_r{R}_all.csv', index=False)
        P = d.groupby('DMS_id').apply(lambda g: pd.Series(dict(r3=pearsonr(g.s3, g.y)[0], r4=pearsonr(g.s4, g.y)[0],
                                      mae3=(g.s3 - g.y).abs().mean(), mae4=(g.s4 - g.y).abs().mean())), include_groups=False)
        e = d[d.step == 4]
        out.append(dict(shell=R, matrix=m, step3=f(P.r3), step4=f(P.r4), MAE3=f'{P.mae3.median():.2f}', MAE4=f'{P.mae4.median():.2f}',
                        reached3=f'{d.reached.mean():.2f}', reached4=f'{d.reached4.mean():.2f}',
                        newly=f'{e.reached4.mean():.2f}', nb_changes=f'{(e.n_break_nb + e.n_form_nb).median():.0f}',
                        nb_break=f'{e.n_break_nb.mean():.1f}', nb_form=f'{e.n_form_nb.mean():.1f}',
                        strain4=f'{e.strain4.median():.1f}', ddG_step4=f'{e.y.median():.2f}'))
print(pd.DataFrame(out).to_string(index=False))

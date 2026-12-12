"""Sensitivity of step 3 (MJ) to the contact cutoff r_c (WT network and cost zero), the candidate range DMAX and the band PAD.
gamma needs no run: a uniform scale on every cost leaves the minimum-cost solution unchanged.
Usage: python3 fold/sens_step3.py -> test_data/step3_sensitivity.csv"""
import numpy as np, pandas as pd, glob
from scipy.stats import pearsonr
from pathlib import Path
TD = Path(__file__).parent / 'test_data'; M = 'MIYS990106'
rows = []
for lab, d in [('r_c 6.0', 'step3_rc6.0'), ('r_c 6.7 (main)', 'step3'), ('r_c 7.5', 'step3_rc7.5'), ('r_c 8.0', 'step3_rc8.0'),
               ('range 10 Å', 'step3_dmax10.0'), ('range 14 Å', 'step3_dmax14.0'), ('band ± 0.05', 'step3_pad0.05'), ('band ± 0.2', 'step3_pad0.2')]:
    a = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(str(TD / d / M / '*.csv')))); a['k'] = a.n_break + a.n_form
    P = a.groupby('DMS_id').apply(lambda g: pd.Series(dict(r2=pearsonr(g.s2, g.y)[0], r3=pearsonr(g.s3, g.y)[0], mae=(g.s3 - g.y).abs().mean())), include_groups=False)
    rows.append(dict(setting=lab, step2_r=f'{P.r2.median():.3f}', step3_r=f'{P.r3.median():.3f} ± {P.r3.std(ddof=0):.3f}', MAE=f'{P.mae.median():.2f}',
                     reached=f'{a.reached.mean():.2f}', cost=f'{a.strain.median():.2f}', links=f'{a.k.median():.0f}',
                     breaks_forms=f'{a.n_break.mean():.2f} / {a.n_form.mean():.2f}'))
R = pd.DataFrame(rows); R.to_csv(TD / 'step3_sensitivity.csv', index=False); print(R.to_string(index=False))

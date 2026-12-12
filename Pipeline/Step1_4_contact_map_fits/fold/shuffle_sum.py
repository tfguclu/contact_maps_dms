"""Shuffle control for steps 3-4 (MJ): experimental ddG permuted within each domain (seeds 1-3), same algorithm.
Compares real vs shuffled: Pearson after rewiring, MAE, fraction reached, cost, link changes, and the gap step 2 leaves.
Usage: python3 fold/shuffle_sum.py -> test_data/shuffle_control.csv"""
import numpy as np, pandas as pd, glob
from scipy.stats import pearsonr, wilcoxon
from pathlib import Path
TD = Path(__file__).parent / 'test_data'; M = 'MIYS990106'
def load(d3, d4a, d4b):
    a = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(str(TD / d3 / M / '*.csv'))))
    b = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(str(TD / d4a / f'{M}_r6.7' / '*.csv'))))
    c = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(str(TD / d4b / f'{M}_r12' / '*.csv'))))
    return a, b, c
rows, per = [], {}
for lab, suf in [('real', '')] + [(f'shuffle {s}', f'_shuf{s}') for s in (1, 2, 3)]:
    a, b, c = load('step3' + suf, 'step4' + suf, 'step4' + suf)
    a['gap'] = (a.y - a.s2).abs(); a['k'] = a.n_break + a.n_form
    P = a.groupby('DMS_id').apply(lambda g: pd.Series(dict(r2=pearsonr(g.s2, g.y)[0], r3=pearsonr(g.s3, g.y)[0], mae3=(g.s3 - g.y).abs().mean(),
                                  cost=g.strain.median(), reached=g.reached.mean())), include_groups=False)
    per[lab] = P
    e4a, e4b = b[b.step == 4], c[c.step == 4]
    rows.append(dict(data=lab, step2_r=f'{P.r2.median():.3f}', gap_median=f'{a.gap.median():.2f}', step3_r=f'{P.r3.median():.3f}', step3_MAE=f'{P.mae3.median():.2f}',
                     reached3=f'{a.reached.mean():.2f}', cost3_median=f'{a.strain.median():.2f}', cost3_reached=f'{a[a.reached].strain.median():.2f}',
                     links3=f'{a.k.median():.0f}', reached4a=f'{b.reached4.mean():.2f}', cost4a=f'{e4a.strain4.median():.1f}',
                     reached4b=f'{c.reached4.mean():.2f}', cost4b=f'{e4b.strain4.median():.2f}', nb4b=f'{(e4b.n_break_nb + e4b.n_form_nb).median():.0f}'))
R = pd.DataFrame(rows); R.to_csv(TD / 'shuffle_control.csv', index=False); print(R.T.to_string())
sh = sum(per[f'shuffle {s}'][['cost', 'reached', 'r3']] for s in (1, 2, 3)) / 3
for k in ('cost', 'reached', 'r3'):
    d = per['real'][k] - sh.loc[per['real'].index, k]
    print(f'per domain, real minus mean shuffle, {k}: median {d.median():+.3f}, real lower in {(d < 0).sum()}/64, p = {wilcoxon(d).pvalue:.0e}')

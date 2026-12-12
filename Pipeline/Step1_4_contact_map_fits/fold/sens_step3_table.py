"""SI Table S3C (v116): sensitivity of the MJ site-only fit (Step 3) to the contact cutoff and the tolerance.
Same runs as sens_step3.py; percentages within tolerance to one decimal, with mutant counts.
Usage: python3 fold/sens_step3_table.py -> test_data/step3_sensitivity_table.csv"""
import pandas as pd, glob
from scipy.stats import pearsonr
from pathlib import Path
TD = Path(__file__).parent / 'test_data'; M = 'MIYS990106'
rows = []
for lab, d in [('Cutoff 6.0 Å', 'step3_rc6.0'), ('Cutoff 6.7 Å (main analysis)', 'step3'), ('Cutoff 7.5 Å', 'step3_rc7.5'), ('Cutoff 8.0 Å', 'step3_rc8.0'),
               ('Tolerance ±0.05 kcal/mol', 'step3_pad0.05'), ('Tolerance ±0.2 kcal/mol', 'step3_pad0.2')]:
    a = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(str(TD / d / M / '*.csv')))); a['k'] = a.n_break + a.n_form
    P = a.groupby('DMS_id').apply(lambda g: pd.Series(dict(r2=pearsonr(g.s2, g.y)[0], r3=pearsonr(g.s3, g.y)[0], mae=(g.s3 - g.y).abs().mean())), include_groups=False)
    rows.append(dict(setting=lab, n=len(a), domains=a.DMS_id.nunique(), step2_r=P.r2.median(), step3_r=P.r3.median(), step3_sd=P.r3.std(ddof=0),
                     mae=P.mae.median(), reached_n=int(a.reached.sum()), reached_pct=100 * a.reached.mean(), cost=a.strain.median(),
                     edits=a.k.median(), breaks=a.n_break.mean(), forms=a.n_form.mean()))
R = pd.DataFrame(rows); R.to_csv(TD / 'step3_sensitivity_table.csv', index=False); print(R.round(4).to_string(index=False))

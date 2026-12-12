"""Rows for SI Table S15: structure models of this study, scored like the external predictors
(within-domain Pearson r and Spearman rho of the whole-protein MJ score with measured ddG; domain medians;
domains whose Pearson r exceeds the rigid network's)."""
import os, pandas as pd
from scipy.stats import pearsonr, spearmanr
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rig = pd.read_csv(os.path.join(R, 'benchmark_64/out/ext_zero_shot_vs_mj_per_domain.csv')).set_index('did')
sets = {}
u = pd.read_csv(os.path.join(R, 'benchmark_64/mumi/analysis/net_mj_all.csv'))
sets['Unconstrained MuMi (Step 5a)'] = u.rename(columns={'DMS_id': 'did', 'total': 'x', 'y': 'y'})[['did', 'x', 'y']]
m = pd.read_csv(os.path.join(R, 'contact_to_structure/contact_to_structure_mumi/full_mumi_k200/results/analysis_all64.csv'),
                usecols=['did', 'kind', 'variant', 'stage', 'mj_total', 'y_exp'])
m = m[m.kind == 'mut'].rename(columns={'mj_total': 'x', 'y_exp': 'y'})
sets['MuMi free control, min1'] = m[(m.variant == 'free') & (m.stage == 'min1')]
sets['Constrained MuMi, Step 4a, min1'] = m[(m.variant == 'step4a') & (m.stage == 'min1')]
sets['Constrained MuMi, Step 4a, min2'] = m[(m.variant == 'step4a') & (m.stage == 'min2')]
a = pd.read_csv(os.path.join(R, 'contact_to_structure/MN5_full_AF2_3_dec/analysis/af2_mj_shell_all64.csv'))
sets['AF2 pair bias, Step 4a'] = a[a.step == 'step4a'].rename(columns={'DMS_id': 'did', 'mj_total': 'x', 'y_exp': 'y'})
out = []
for k, d in sets.items():
    g = d.groupby('did')
    r = g.apply(lambda t: pearsonr(t.x, t.y)[0], include_groups=False)
    rho = g.apply(lambda t: spearmanr(t.x, t.y)[0], include_groups=False)
    above = int((r > rig.loc[r.index, 'r_s2']).sum())
    out.append((k, len(d), r.size, r.median(), rho.median(), above))
    print('%-34s n=%d dom=%d r=%.3f rho=%.3f above=%d' % out[-1])
print('rigid r=%.3f rho=%.3f' % (rig.r_s2.median(), rig.rho_s2.median()))
pd.DataFrame(out, columns=['model', 'n', 'domains', 'median_r', 'median_rho', 'above_rigid']).to_csv(
    os.path.join(R, 'benchmark_64/out/ext_structure_rows.csv'), index=False)

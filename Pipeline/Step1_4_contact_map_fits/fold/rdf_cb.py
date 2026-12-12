"""C-beta (C-alpha for Gly) pair distribution over the 64 test structures, pairs with |i-j| >= 2 (as the networks).
rho(r) = pair count in [r, r+dr) per residue / (4 pi r^2 dr), pooled over domains; also |i-j| >= 3 and >= 5.
Reports maxima/minima and the cumulative neighbour count n(r). Usage: python3 fold/rdf_cb.py
-> test_data/rdf_cb.csv, figures/rdf_cb.png"""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pathlib import Path
from scipy.signal import savgol_filter, argrelextrema
TD = Path(__file__).parent / 'test_data'; FD = Path(__file__).parent / 'figures'
dr = 0.1; edges = np.arange(0, 20 + dr, dr); r = edges[:-1] + dr / 2
H = {k: np.zeros(len(r)) for k in (2, 3, 5)}; nres = 0
for p in sorted((TD / 'invnet').glob('*.npz')):
    if p.stem.count('.'): continue
    D = np.load(p)['D']; N = len(D); nres += N
    iu = np.triu_indices(N, 1); sep = iu[1] - iu[0]; d = D[iu]
    for k in H: H[k] += 2 * np.histogram(d[sep >= k], edges)[0]          # both directions -> per residue after /nres
out = pd.DataFrame(dict(r=r))
for k in H:
    out[f'n_shell_sep{k}'] = H[k] / nres; out[f'rho_sep{k}'] = H[k] / nres / (4 * np.pi * r ** 2 * dr)
    out[f'ncum_sep{k}'] = np.cumsum(H[k]) / nres
out.to_csv(TD / 'rdf_cb.csv', index=False)
for k in H:
    y = savgol_filter(out[f'rho_sep{k}'].values, 11, 3); m = r > 3.5
    mx = r[argrelextrema(np.where(m, y, -1), np.greater, order=8)[0]]; mn = r[argrelextrema(np.where(m, y, 9), np.less, order=8)[0]]
    print(f'|i-j|>={k}: maxima {np.round(mx[mx < 16], 1)}, minima {np.round(mn[mn < 16], 1)}; '
          f'neighbours within 6.7 A {np.interp(6.7, r + dr / 2, out[f"ncum_sep{k}"]):.2f}, within 12 A {np.interp(12, r + dr / 2, out[f"ncum_sep{k}"]):.2f}')
fig, ax = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
col = {2: '#257de0', 3: '#f47230', 5: '#00b894'}
for k in H:
    ax[0].plot(r, savgol_filter(out[f'rho_sep{k}'], 11, 3), color=col[k], lw=2, label=f'|i−j| ≥ {k}')
    ax[1].plot(r, out[f'ncum_sep{k}'], color=col[k], lw=2, label=f'|i−j| ≥ {k}')
for a in ax:
    for x in (6.7, 12): a.axvline(x, color='#666666', lw=0.8, ls='--')
    a.set_xlim(2, 16); a.grid(color='#e6e6e6', lw=0.5); a.set_xlabel('C-beta – C-beta distance r (Å)'); a.legend(frameon=False)
ax[0].set_ylabel('pair density per residue (Å$^{-3}$)'); ax[1].set_ylabel('neighbours within r, per residue')
ax[1].set_ylim(0, 40)
fig.suptitle('C-beta pair distribution, 64 Tsuboyama domains (C-alpha for Gly); dashed: 6.7 Å and 12 Å', fontsize=11)
fig.savefig(FD / 'rdf_cb.png', dpi=140)

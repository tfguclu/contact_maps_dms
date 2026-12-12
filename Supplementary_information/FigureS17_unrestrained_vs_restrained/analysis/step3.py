"""Step 3: inverse network optimisation, per mutant (exact MILP).
Graph: nodes = residues (C-beta, C-alpha for Gly); WT edges = pairs within RC = 6.7 A, |i-j| >= 2; edge weight =
contact energy e(a_i, a_j) of the chosen matrix (netlib). Score = RT dE_net (network term only).
For mutant m at residue i, binary x_j (edge i-j present in MUT) over candidates j with |i-j| >= 2, d_ij <= DMAX:
  minimise  sum_j |x_j - A_ij| * 0.5 * GAMMA * (d_ij - RC)^2          (elastic-network spring cost; Tirion 1996, ANM)
  subject to |RT sum_j x_j e(mut, a_j) - RT sum_{j in WT} e(wt, a_j) - ddG_exp,m| <= PAD = 0.1 kcal/mol
Target = the measured ddG of the mutant, in kcal/mol (no rescaling). Matrix energies taken in RT units.
If the band is unreachable, a slack p (weight LAM) gives the closest solution; reached = False.
Edges not involving residue i are unchanged; i+-1 never in the graph. NOT scale-invariant: the matrix's absolute scale matters.
Usage: python3 fold/step3.py MATRIX [DMS_id ...]  -> test_data/step3/<MATRIX>/<DMS_id>.csv (resumable)"""
import sys, numpy as np, pandas as pd
from pathlib import Path
from scipy.optimize import milp, LinearConstraint, Bounds
import netlib as NL
import os
TD = NL.TD; RT, GAMMA, LAM = 0.593, 1.0, 1e4
# defaults = manuscript settings; env overrides for the sensitivity runs and the shuffle control
RC, DMAX, PAD = float(os.environ.get('RC', 6.7)), float(os.environ.get('DMAX', 12.0)), float(os.environ.get('PAD', 0.1))
SHUF = os.environ.get('SHUF')   # integer seed: permute experimental ddG within each domain (null control)
TAG = ''.join(f'_{k}{v}' for k, v in (('rc', RC), ('dmax', DMAX), ('pad', PAD)) if v != {'rc': 6.7, 'dmax': 12.0, 'pad': 0.1}[k]) + (f'_shuf{SHUF}' if SHUF else '')
mat = sys.argv[1]; OD = TD / ('step3' + TAG) / mat; OD.mkdir(parents=True, exist_ok=True)
ids = sys.argv[2:] or sorted(p.stem for p in (TD / 'invnet').glob('*.npz') if p.stem.count('.') == 0)
for did in ids:
    of = OD / f'{did}.csv'
    if of.exists(): continue
    Z = np.load(TD / 'invnet' / f'{did}.npz'); D, seq = Z['D'], Z['seq']; N = len(seq)
    res, wt, mut, y = Z['res'], Z['wt'], Z['mut'], Z['y']
    T = NL.tables(mat, did, seq)
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2; A = (D <= RC) & sep
    s2 = np.array([RT * (T[i][b, A[i]] - T[i][a, A[i]]).sum() for i, a, b in zip(res, wt, mut)])
    if SHUF: y = np.random.default_rng(int(SHUF) * 1000 + sum(map(ord, did))).permutation(y)
    tgt = y.copy(); eps = PAD                                          # target = measured ddG itself
    rows = []
    for m, (i, a, b) in enumerate(zip(res, wt, mut)):
        cj = np.flatnonzero(sep[i] & (D[i] <= DMAX)); Aj = A[i, cj].astype(float)
        cost = 0.5 * GAMMA * (D[i, cj] - RC) ** 2
        ew = RT * T[i][b, cj]; base = -RT * T[i][a, A[i]].sum()          # score = base + ew . x
        # flip variables z_j = |x_j - A_j|; x = A + (1 - 2A) z ; score = base + ew.A + (ew (1-2A)) . z
        s0 = base + ew @ Aj; dl = ew * (1 - 2 * Aj); n = len(cj)
        c = np.r_[cost, LAM]                                               # [z..., p]
        Acon = np.array([np.r_[dl, -1.0], np.r_[-dl, -1.0]])
        ub = np.array([tgt[m] - s0 + eps, -(tgt[m] - s0) + eps])
        r = milp(c, constraints=LinearConstraint(Acon, -np.inf, ub), integrality=np.r_[np.ones(n), 0],
                 bounds=Bounds(np.r_[np.zeros(n), 0], np.r_[np.ones(n), np.inf]))
        zz = np.round(r.x[:n]).astype(bool); sc = s0 + dl @ zz
        br = cj[zz & (Aj == 1)]; fo = cj[zz & (Aj == 0)]
        rows.append(dict(DMS_id=did, res=i, wt=NL.AA[a], mut=NL.AA[b], y=y[m], s2=s2[m], target=tgt[m], s3=sc,
                         reached=abs(sc - tgt[m]) <= eps + 1e-9, strain=float(cost[zz].sum()), n_break=len(br), n_form=len(fo),
                         broken=' '.join(f'{j}:{D[i, j]:.1f}' for j in br), formed=' '.join(f'{j}:{D[i, j]:.1f}' for j in fo)))
    pd.DataFrame(rows).to_csv(of, index=False); print(did, flush=True)

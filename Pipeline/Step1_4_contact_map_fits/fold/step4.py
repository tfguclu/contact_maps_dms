"""Step 4: as step 3, but for mutants step 3 could not bring within +-PAD of the measured ddG, the editable set is enlarged
to links among residue i's neighbours (local rearrangement / partial unfolding).
Editable links: (a) residue i's links, candidates |i-j| >= 2, d_ij <= DMAX (as step 3);
(b) links j-k between residues of the shell S(i) = {j: d_ij <= SHELL_R, |i-j| >= 2} (6.7 A first shell = first RDF minimum; 12 A second shell = end of second RDF peak, MD non-bonded cutoff), |j-k| >= 2, d_jk <= DMAX,
energy e(a_j, a_k) of the wild-type residues (netlib table T[j][seq[j], k]).
Each changed link costs 0.5*GAMMA*(d - RC)^2; minimise total cost s.t. |score - ddG_exp| <= PAD (slack if unreachable).
Mutants reached in step 3 keep their step 3 solution. 
Usage: python3 fold/step4.py MATRIX [DMS_id ...] -> test_data/step4/<MATRIX>_r<SHELL_R>/<DMS_id>.csv (resumable)"""
import sys, os, numpy as np, pandas as pd
from scipy.optimize import milp, LinearConstraint, Bounds
import netlib as NL
TD = NL.TD; RT, GAMMA, LAM = 0.593, 1.0, 1e4
RC, DMAX, PAD = float(os.environ.get('RC', 6.7)), float(os.environ.get('DMAX', 12.0)), float(os.environ.get('PAD', 0.1))
SHUF = os.environ.get('SHUF')
TAG = ''.join(f'_{k}{v}' for k, v in (('rc', RC), ('dmax', DMAX), ('pad', PAD)) if v != {'rc': 6.7, 'dmax': 12.0, 'pad': 0.1}[k]) + (f'_shuf{SHUF}' if SHUF else '')
SHR = float(os.environ.get('SHELL_R', RC))   # shell radius around i: 6.7 = first shell (step 4a), 12 = second shell (step 4b)
mat = sys.argv[1]; OD = TD / ('step4' + TAG) / f'{mat}_r{SHR:g}'; OD.mkdir(parents=True, exist_ok=True)
ids = sys.argv[2:] or sorted(p.stem for p in (TD / 'invnet').glob('*.npz') if p.stem.count('.') == 0)
for did in ids:
    of = OD / f'{did}.csv'
    if of.exists(): continue
    Z = np.load(TD / 'invnet' / f'{did}.npz'); D, seq = Z['D'], Z['seq']; N = len(seq)
    T = NL.tables(mat, did, seq)
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2; A = (D <= RC) & sep
    S3 = pd.read_csv(TD / ('step3' + TAG) / mat / f'{did}.csv'); rows = []
    for r in S3.itertuples():
        base = dict(r._asdict()); base.pop('Index')
        if r.reached:
            rows.append({**base, 's4': r.s3, 'reached4': True, 'strain4': r.strain, 'broken4': r.broken, 'formed4': r.formed, 'n_break_nb': 0, 'n_form_nb': 0, 'step': 3}); continue
        i, a, b = r.res, NL.AA.index(r.wt), NL.AA.index(r.mut)
        cj = np.flatnonzero(sep[i] & (D[i] <= DMAX)); Aj = A[i, cj].astype(float)
        sh = np.flatnonzero(sep[i] & (D[i] <= SHR))
        pj, pk = [], []
        for x in range(len(sh)):
            for y in range(x + 1, len(sh)):
                j, k = sh[x], sh[y]
                if abs(j - k) >= 2 and D[j, k] <= DMAX: pj.append(j); pk.append(k)
        pj, pk = np.array(pj, int), np.array(pk, int); Ap = A[pj, pk].astype(float) if len(pj) else np.zeros(0)
        ep = RT * np.array([T[j][seq[j], k] for j, k in zip(pj, pk)]) if len(pj) else np.zeros(0)
        ew = RT * T[i][b, cj]; s0 = -RT * T[i][a, A[i]].sum() + ew @ Aj         # neighbour links start as in WT
        dl = np.r_[ew * (1 - 2 * Aj), ep * (1 - 2 * Ap)]
        cost = np.r_[0.5 * GAMMA * (D[i, cj] - RC) ** 2, 0.5 * GAMMA * (D[pj, pk] - RC) ** 2 if len(pj) else np.zeros(0)]
        n = len(dl); c = np.r_[cost, LAM]
        Acon = np.array([np.r_[dl, -1.0], np.r_[-dl, -1.0]]); t = r.y
        res = milp(c, constraints=LinearConstraint(Acon, -np.inf, np.array([t - s0 + PAD, -(t - s0) + PAD])),
                   integrality=np.r_[np.ones(n), 0], bounds=Bounds(np.r_[np.zeros(n), 0], np.r_[np.ones(n), np.inf]))
        zz = np.round(res.x[:n]).astype(bool); sc = s0 + dl @ zz; ni = len(cj)
        zi, zp = zz[:ni], zz[ni:]
        rows.append({**base, 's4': sc, 'reached4': abs(sc - t) <= PAD + 1e-9, 'strain4': float(cost[zz].sum()),
                     'n_break': int((zi & (Aj == 1)).sum()), 'n_form': int((zi & (Aj == 0)).sum()),
                     'broken4': ' '.join(f'{j}:{D[i, j]:.1f}' for j in cj[zi & (Aj == 1)]),
                     'formed4': ' '.join(f'{j}:{D[i, j]:.1f}' for j in cj[zi & (Aj == 0)]),
                     'n_break_nb': int((zp & (Ap == 1)).sum()), 'n_form_nb': int((zp & (Ap == 0)).sum()), 'step': 4,
                     'nb_changed': ' '.join(f'{j}-{k}:{"b" if Ap[q] else "f"}:{D[j, k]:.1f}' for q, (j, k) in enumerate(zip(pj, pk)) if zp[q])})
    pd.DataFrame(rows).to_csv(of, index=False); print(did, flush=True)

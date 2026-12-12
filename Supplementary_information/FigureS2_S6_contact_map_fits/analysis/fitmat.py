"""Contact energies fitted from stability data (after Khatun, Khare & Dokholyan 2004): one symmetric 20 x 20 matrix
theta (210 parameters) shared by all domains, in the step 2 form on the PDB map (C-beta 6.7 A, |i-j| >= 2):
  ddG = a_domain + RT sum_j [theta(mut, a_j) - theta(wt, a_j)] + b E_vol + E_bb
Ridge toward a prior matrix P (MJ MIYS990106, or zero): min ||t_c - RT X_c theta||^2 + lam n ||theta - P||^2,
per-domain intercepts removed by centring within domain. Evaluation (median per-domain Pearson / Spearman):
  LODO = leave one domain out (transfer to an unseen protein); MUT = 5-fold over random mutants (global matrix,
  held-out mutants in seen proteins). Writes test_data/fitmat_cv.csv, data/potentials/FIT64_*.csv.
Usage: python3 fold/fitmat.py"""
import numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr
import netlib as NL
TD = NL.TD; RT, CUT = 0.593, 6.7; AA = NL.AA
iu = np.triu_indices(20); P_ID = -np.ones((20, 20), int); P_ID[iu] = np.arange(210); P_ID[iu[1], iu[0]] = np.arange(210)
M = pd.read_csv(TD / 'physics_step2_mutants.csv')
X = np.zeros((len(M), 210)); dom = M.DMS_id.values; k = 0
for did, g in M.groupby('DMS_id', sort=False):
    Z = np.load(TD / 'invnet' / f'{did}.npz'); D, seq = Z['D'], Z['seq']; N = len(seq)
    C = (D <= CUT) & (np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2)
    for idx, i, w, mu in zip(g.index, g.res, g.wt, g.mut):
        js = seq[C[i]]; np.add.at(X[idx], P_ID[AA.index(mu), js], 1); np.add.at(X[idx], P_ID[AA.index(w), js], -1)
t = (M.y - M.b * M.E_vol - M.E_bb).values; base = (M.b * M.E_vol + M.E_bb).values; y = M.y.values
def centre(A, groups):
    A = A.astype(float).copy()
    for gname in np.unique(groups):
        s = groups == gname; A[s] -= A[s].mean(0)
    return A
Xc, tc = centre(X, dom), centre(t[:, None], dom)[:, 0]
mj = NL.mat('MIYS990106')[iu]
def fit(sel, lam, prior):
    A = RT * Xc[sel]; n = sel.sum()
    return np.linalg.solve(A.T @ A + lam * n * np.eye(210), A.T @ tc[sel] + lam * n * prior)
def score(theta, sel): return RT * X[sel] @ theta + base[sel]
def per_dom(pred, sel):
    out = []
    for gname in np.unique(dom[sel]):
        s = dom[sel] == gname; out.append((pearsonr(pred[s], y[sel][s])[0], spearmanr(pred[s], y[sel][s])[0]))
    return np.array(out)
LAMS = [1e-4, 1e-3, 1e-2, 1e-1, 1.0]; rows = []
doms = np.unique(dom); fold = np.random.default_rng(0).permutation(len(y)) % 5
for pname, prior in (('MJ', mj), ('zero', np.zeros(210))):
    for lam in LAMS:
        pr = np.zeros(len(y))
        for d_ in doms:
            te = dom == d_; th = fit(~te, lam, prior); pr[te] = score(th, te)
        a = per_dom(pr, np.ones(len(y), bool))
        pm = np.zeros(len(y))
        for k_ in range(5):
            te = fold == k_; th = fit(~te, lam, prior); pm[te] = score(th, te)
        b_ = per_dom(pm, np.ones(len(y), bool))
        rows.append(dict(prior=pname, lam=lam, r_lodo=np.median(a[:, 0]), rho_lodo=np.median(a[:, 1]), r_mut=np.median(b_[:, 0]), rho_mut=np.median(b_[:, 1])))
        print(rows[-1], flush=True)
R = pd.DataFrame(rows); R.to_csv(TD / 'fitmat_cv.csv', index=False)
allsel = np.ones(len(y), bool)
for pname, prior in (('MJ', mj), ('zero', np.zeros(210))):
    lam = R[R.prior == pname].sort_values('r_lodo').lam.iloc[-1]; th = fit(allsel, lam, prior)
    F = np.zeros((20, 20)); F[iu] = th; F[iu[1], iu[0]] = th
    pd.DataFrame(F, index=list(AA), columns=list(AA)).to_csv(NL.PD / f'FIT64_{pname}prior.csv')
    cors = {m: np.corrcoef(th, NL.mat(m)[iu])[0, 1] for m in ('MIYS990106', 'BETM990101', 'RRCE20', 'ZHAC000106')}
    print(pname, 'lam', lam, 'corr with', {k: round(v, 2) for k, v in cors.items()})

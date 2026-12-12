#!/usr/bin/env python3
"""Truly leak-free nested cross-validation for the fitted 20x20 contact matrix (Section 2.3).

Differences from fold/fitmat.py:
  1. Within-domain mean centring (X_c, t_c) is computed STRICTLY inside each training fold
     (never touching held-out mutants in 5-fold random-mutant CV).
  2. Ridge penalty alpha in {1e-4, 1e-3, 1e-2, 1e-1, 1.0} is chosen strictly by nested
     inner CV: 5-fold domain-grouped inner CV inside each outer LODO fold, and 4-fold
     random-mutant inner CV inside each outer 5-fold random-mutant fold.
  3. Also checks downward grid extension alpha in {1e-5, 1e-6, 1e-7} for zero-prior LODO.

Outputs: fold/test_data/fitmat_nested_cv.csv
"""
import sys
import pathlib
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

FOLD_DIR = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(FOLD_DIR))
import netlib as NL

TD = NL.TD
RT, CUT = 0.593, 6.7
AA = NL.AA
iu = np.triu_indices(20)
P_ID = -np.ones((20, 20), int)
P_ID[iu] = np.arange(210)
P_ID[iu[1], iu[0]] = np.arange(210)

M = pd.read_csv(TD / "physics_step2_mutants.csv")
X = np.zeros((len(M), 210), dtype=np.float64)
dom = M.DMS_id.values
for did, g in M.groupby("DMS_id", sort=False):
    Z = np.load(TD / "invnet" / f"{did}.npz")
    D, seq = Z["D"], Z["seq"]
    N = len(seq)
    C = (D <= CUT) & (np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2)
    for idx, i, w, mu in zip(g.index, g.res, g.wt, g.mut):
        js = seq[C[i]]
        np.add.at(X[idx], P_ID[AA.index(mu), js], 1.0)
        np.add.at(X[idx], P_ID[AA.index(w), js], -1.0)

t = (M.y - M.b * M.E_vol - M.E_bb).values.astype(np.float64)
base = (M.b * M.E_vol + M.E_bb).values.astype(np.float64)
y = M.y.values.astype(np.float64)
mj = NL.mat("MIYS990106")[iu]
doms = np.unique(dom)
dom_idx = np.searchsorted(doms, dom)
n_dom = len(doms)
EYE = np.eye(210, dtype=np.float64)

# Exact per-domain centred sufficient statistics for domain-grouped splits (LODO):
# Because each domain is kept intact in domain-grouped splits, summing per-domain
# (RT*Xc_d)^T (RT*Xc_d) and (RT*Xc_d)^T tc_d over training domains is algebraically
# identical to centring each training domain inside the fold.
G_dom = np.zeros((n_dom, 210, 210), dtype=np.float64)
b_dom = np.zeros((n_dom, 210), dtype=np.float64)
n_d = np.zeros(n_dom, dtype=np.int64)
dom_rows = [np.flatnonzero(dom_idx == d) for d in range(n_dom)]
for d, rows in enumerate(dom_rows):
    Xd = X[rows] - X[rows].mean(axis=0)
    td = t[rows] - t[rows].mean()
    Ad = RT * Xd
    G_dom[d] = Ad.T @ Ad
    b_dom[d] = Ad.T @ td
    n_d[d] = len(rows)


def solve_domain_subset(train_dom_mask, lam, prior):
    G = G_dom[train_dom_mask].sum(axis=0)
    b = b_dom[train_dom_mask].sum(axis=0)
    n = int(n_d[train_dom_mask].sum())
    return np.linalg.solve(G + (lam * n) * EYE, b + (lam * n) * prior)


def stats_mutant_subset(mask):
    """Compute exact train-only domain-centred Gram matrix and RHS over an arbitrary mutant mask."""
    G = np.zeros((210, 210), dtype=np.float64)
    b = np.zeros(210, dtype=np.float64)
    n = 0
    for d, rows in enumerate(dom_rows):
        sel = rows[mask[rows]]
        if len(sel) == 0:
            continue
        Xd = X[sel] - X[sel].mean(axis=0)
        td = t[sel] - t[sel].mean()
        Ad = RT * Xd
        G += Ad.T @ Ad
        b += Ad.T @ td
        n += len(sel)
    return G, b, n


def solve_from_stats(G, b, n, lam, prior):
    return np.linalg.solve(G + (lam * n) * EYE, b + (lam * n) * prior)


def score_rows(theta, rows):
    return RT * (X[rows] @ theta) + base[rows]


def median_dom_r(pred, dom_subset=None):
    it = range(n_dom) if dom_subset is None else dom_subset
    return float(np.median([pearsonr(pred[dom_rows[d]], y[dom_rows[d]])[0] for d in it]))


LAMS = [1e-4, 1e-3, 1e-2, 1e-1, 1.0]
mut_fold = np.random.default_rng(0).permutation(len(y)) % 5
dom_group = np.random.default_rng(0).permutation(n_dom) % 5

# Precompute train-only centred stats for outer and inner 5-fold random-mutant splits
mut_outer_stats = [stats_mutant_subset(mut_fold != f) for f in range(5)]
mut_inner_stats = {
    (f_out, f_val): stats_mutant_subset((mut_fold != f_out) & (mut_fold != f_val))
    for f_out in range(5)
    for f_val in range(5)
    if f_val != f_out
}
fold_rows = [np.flatnonzero(mut_fold == f) for f in range(5)]

results = []

for pname, prior in (("zero", np.zeros(210)), ("MJ", mj)):
    # 1. Leak-free nested LODO (5-fold domain-grouped inner CV on the 63 training domains)
    pr_lodo = np.zeros(len(y))
    chosen_lodo = []
    for d_out in range(n_dom):
        tr_doms = np.ones(n_dom, dtype=bool)
        tr_doms[d_out] = False
        tr_dom_ids = np.flatnonzero(tr_doms)
        inner_scores = []
        for lam in LAMS:
            pr_in = np.zeros(len(y))
            for g in range(5):
                val_doms = tr_doms & (dom_group == g)
                tr_in_doms = tr_doms & ~val_doms
                th = solve_domain_subset(tr_in_doms, lam, prior)
                for vd in np.flatnonzero(val_doms):
                    pr_in[dom_rows[vd]] = score_rows(th, dom_rows[vd])
            inner_scores.append(median_dom_r(pr_in, tr_dom_ids))
        best_lam = LAMS[int(np.argmax(inner_scores))]
        chosen_lodo.append(best_lam)
        th_out = solve_domain_subset(tr_doms, best_lam, prior)
        pr_lodo[dom_rows[d_out]] = score_rows(th_out, dom_rows[d_out])
    r_lodo_nested = median_dom_r(pr_lodo)

    # 2. Leak-free nested 5-fold random-mutant CV (4-fold inner CV, strict train-only centring)
    pr_mut = np.zeros(len(y))
    chosen_mut = []
    for f_out in range(5):
        other_folds = [f for f in range(5) if f != f_out]
        tr_mask = mut_fold != f_out
        inner_scores = []
        for lam in LAMS:
            pr_in = np.zeros(len(y))
            for f_val in other_folds:
                G_in, b_in, n_in = mut_inner_stats[(f_out, f_val)]
                th = solve_from_stats(G_in, b_in, n_in, lam, prior)
                pr_in[fold_rows[f_val]] = score_rows(th, fold_rows[f_val])
            # median per-domain r over the 4 training folds
            rs = [
                pearsonr(pr_in[dom_rows[d][tr_mask[dom_rows[d]]]], y[dom_rows[d][tr_mask[dom_rows[d]]]])[0]
                for d in range(n_dom)
            ]
            inner_scores.append(float(np.median(rs)))
        best_lam = LAMS[int(np.argmax(inner_scores))]
        chosen_mut.append(best_lam)
        G_o, b_o, n_o = mut_outer_stats[f_out]
        th_out = solve_from_stats(G_o, b_o, n_o, best_lam, prior)
        pr_mut[fold_rows[f_out]] = score_rows(th_out, fold_rows[f_out])
    r_mut_nested = median_dom_r(pr_mut)

    c_lodo = pd.Series(chosen_lodo).value_counts().to_dict()
    c_mut = pd.Series(chosen_mut).value_counts().to_dict()
    print(f"NESTED [{pname:4s}] LODO r = {r_lodo_nested:.4f} (chosen: {c_lodo})")
    print(f"NESTED [{pname:4s}] MUT5 r = {r_mut_nested:.4f} (chosen: {c_mut})")
    results.append(dict(prior=pname, eval="nested_lodo", lam="inner_cv", median_r=r_lodo_nested, detail=str(c_lodo)))
    results.append(dict(prior=pname, eval="nested_mut5", lam="inner_cv", median_r=r_mut_nested, detail=str(c_mut)))

# 3. Fixed-lambda leak-free grid (incl. downward extension 1e-5..1e-7 for zero-prior LODO)
for pname, prior, lams in (("zero", np.zeros(210), [1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]), ("MJ", mj, LAMS)):
    for lam in lams:
        pr_l = np.zeros(len(y))
        for d_out in range(n_dom):
            tr_doms = np.ones(n_dom, dtype=bool); tr_doms[d_out] = False
            pr_l[dom_rows[d_out]] = score_rows(solve_domain_subset(tr_doms, lam, prior), dom_rows[d_out])
        r_l = median_dom_r(pr_l)
        pr_m = np.zeros(len(y))
        for f_out in range(5):
            G_o, b_o, n_o = mut_outer_stats[f_out]
            pr_m[fold_rows[f_out]] = score_rows(solve_from_stats(G_o, b_o, n_o, lam, prior), fold_rows[f_out])
        r_m = median_dom_r(pr_m)
        print(f"FIXED  [{pname:4s}] lam={lam:<7g} LODO r={r_l:.4f}  MUT5(leak-free) r={r_m:.4f}")
        results.append(dict(prior=pname, eval="fixed_grid", lam=str(lam), median_r=r_l, detail=f"mut5={r_m:.4f}"))

out_csv = TD / "fitmat_nested_cv.csv"
pd.DataFrame(results).to_csv(out_csv, index=False)
print("Saved", out_csv)

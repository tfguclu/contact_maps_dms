"""Multi-protein extension (PDZ3_PLAN.md, Amendment 1): gate + network test.

python multi.py gate            # gate for GRB2-SH3 and GB1
python multi.py gb1 <target>    # network test on GB1; target in {resid, eps_ens}

MoCHI files are read from the VM scratch copy of the Lehner-lab Data.zip (GB1 model_data is
96 MB, so only derived results are written to the project folder).
"""
import os
import sys
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pipeline as P  # noqa: E402

# MoCHI fits: the in-folder copy (data/faure2022/mochi, GB1 kept 2026-11-27) first, else the VM scratch copy
_LOCAL = P.ROOT / 'data/faure2022/mochi'
_SCR = Path(os.path.expanduser('~/scratch/ex2/Data/mochi'))
SCRATCH = _LOCAL if (_LOCAL / 'GB1').exists() else _SCR
OUT = P.OUT
TAU_F2 = 0.02

GB1 = dict(
    name='GB1', mochi=SCRATCH / 'GB1/mochi__fit_tmodel_3state_sparse_dimsum128', offset=1,
    # states: (pdb, protein chain, partner chains); apo X-ray primary, NMR 2GB1 sensitivity
    states=[('1PGA', 'A', ''), ('1fcc', 'C', 'A')],
    states_alt=[('2gb1', 'A', ''), ('1fcc', 'C', 'A')],
    site_ref=('1fcc', 'C', 'A'))


# ---------------------------------------------------------------- data
def load(prot_dir):
    d = pd.read_csv(prot_dir / 'model_data.txt', sep='\t',
                    usecols=['fitness', 'SE', 'var', 'dataset_binding', 'mut_order', 'mut1', 'mut2', 'training_set'])
    p = pd.read_csv(prot_dir / 'predicted_fitness_0.txt', sep='\t', usecols=['seq', 'predicted_fitness'])
    assert (d['var'].values == p['seq'].values).all()
    d['pred'] = p.predicted_fitness.values
    w = pd.read_csv(prot_dir / 'model_weights_0.txt', sep='\t').set_index('id')
    return d, w


def gate():
    lines = []
    for prot in ('GRB2-SH3', 'GB1'):
        d, _ = load(SCRATCH / f'{prot}/mochi__fit_tmodel_3state_sparse_dimsum128')
        g = d[(d.dataset_binding == 1) & (d.mut_order == 2)]
        z = (np.abs(g.fitness - g.pred) / g.SE).replace([np.inf], np.nan).dropna()
        ok = z.median() > 1
        lines.append(f"{prot}: binding doubles n={len(z)}  median |r|/SE = {z.median():.2f}  "
                     f"frac > 2 = {np.mean(z > 2):.3f}  -> gate {'PASS' if ok else 'FAIL'}")
    lines.append("PSD95-PDZ3 (earlier run): median |r|/SE = 0.61, frac > 2 = 0.07 -> gate FAIL")
    txt = "\n".join(lines)
    print(txt)
    (OUT / 'gate_multi.txt').write_text(txt)


def doubles_table(cfg):
    d, w = load(cfg['mochi'])
    g = d[d.dataset_binding == 1]
    wt = g[g.mut_order == 0]
    f_wt, p_wt = wt.fitness.mean(), wt.pred.mean()
    s = g[g.mut_order == 1].drop_duplicates('mut1').set_index('mut1')
    dd = g[(g.mut_order == 2)].copy()
    dd = dd[dd.mut1.isin(s.index) & dd.mut2.isin(s.index) & dd.mut1.isin(w.index) & dd.mut2.isin(w.index)]
    pos = lambda m: m.str[1:-1].astype(int) + cfg['offset']  # noqa: E731
    out = pd.DataFrame(dict(
        a=dd.mut1.values, b=dd.mut2.values, pa=pos(dd.mut1).values, pb=pos(dd.mut2).values,
        se=dd.SE.values, resid=(dd.fitness - dd.pred).values,
        eps_ens=(dd.pred.values - s.loc[dd.mut1, 'pred'].values - s.loc[dd.mut2, 'pred'].values + p_wt),
        ddgf=(np.abs(w.loc[dd.mut1, 'folding_coefficient'].values) + np.abs(w.loc[dd.mut2, 'folding_coefficient'].values)),
        ddgb=(np.abs(w.loc[dd.mut1, 'binding_coefficient'].values) + np.abs(w.loc[dd.mut2, 'binding_coefficient'].values))))
    out = out[(out.pa != out.pb) & np.isfinite(out.se) & (out.se > 0)].reset_index(drop=True)
    return out


# ---------------------------------------------------------------- structures
def read_chain(code, chain, partner):
    A, Pca, Pheavy = {}, [], []
    for l in open(P.PDB / f'{code}.pdb'):
        if l.startswith('ENDMDL'):
            break
        if not l.startswith('ATOM') or l[16] not in ' A' or l[76:78].strip() == 'H':
            continue
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if l[21] == chain:
            A.setdefault(int(l[22:26]), {})[l[12:16].strip()] = xyz
        elif partner and l[21] in partner:
            Pheavy.append(xyz)
            if l[12:16].strip() == 'CA':
                Pca.append(xyz)
    return A, np.array(Pca).reshape(-1, 3), np.array(Pheavy).reshape(-1, 3)


def graph_mats(G, site):
    n = G.number_of_nodes()
    sp = np.full((n, n), 1e3)
    for i, dct in nx.all_pairs_dijkstra_path_length(G, weight='length'):
        for j, v in dct.items():
            sp[i, j] = v
    btw = nx.betweenness_centrality(G, weight='length', normalized=True)
    b = np.array([btw[i] for i in range(n)])
    return sp, b, sp[:, site].min(1)


def network_mats(states, res, site):
    corrs, edges = [], []
    for code, ch, partner in states:
        A, pca, _ = read_chain(code, ch, partner)
        ca = np.array([A[r]['CA'] for r in res])
        near = pca[np.min(np.linalg.norm(pca[:, None] - ca[None], axis=-1), axis=1) < 20] if len(pca) else None
        corrs.append(P.gnm_corr(ca, near))
        edges.append(P.contacts(A, res))
    S = [graph_mats(P.graph_from(c, e), site) for c, e in zip(corrs, edges)]
    cbar = np.mean(corrs, axis=0)
    alle = set().union(*edges)
    freq = {e: np.mean([e in E for E in edges]) for e in alle}
    E = graph_mats(P.graph_from(cbar, alle, freq), site)
    return S, E


def feats(m, i, j):
    sp, b, ds = m
    return np.column_stack([sp[i, j], b[i] * b[j], ds[i] + ds[j]])


# ---------------------------------------------------------------- fast scoring
def cv_pred(X, y, fa, fb, k=5):
    pred = np.full(len(y), np.nan)
    for f in range(k):
        te = (fa == f) & (fb == f)
        tr = (fa != f) & (fb != f)
        if not te.any():
            continue
        mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-12
        Xt = np.column_stack([np.ones(tr.sum()), (X[tr] - mu) / sd])
        beta = np.linalg.lstsq(Xt, y[tr], rcond=None)[0]
        pred[te] = np.column_stack([np.ones(te.sum()), (X[te] - mu) / sd]) @ beta
    return pred


def r2(y, p, idx):
    yy, pp = y[idx], p[idx]
    return 1 - np.sum((yy - pp) ** 2) / np.sum((yy - yy.mean()) ** 2)


def evaluate(y, base, F, pa, pb, n_boot=1000, n_perm=200, seed=0):
    rng = np.random.default_rng(seed)
    fold_of = P.position_folds(set(pa) | set(pb))
    fa, fb = np.vectorize(fold_of.get)(pa), np.vectorize(fold_of.get)(pb)
    pb_ = cv_pred(base, y, fa, fb)
    ok = np.flatnonzero(~np.isnan(pb_))
    positions = np.array(sorted(set(pa) | set(pb)))
    boots = [ok[np.isin(pa[ok], rng.choice(positions, len(positions)))] for _ in range(n_boot)]
    res = dict(n_test=len(ok), base=r2(y, pb_, ok))
    gains = {}
    for lab, X in F.items():
        pf = cv_pred(np.hstack([base, X]), y, fa, fb)
        rf = r2(y, pf, ok)
        g = np.array([r2(y, pf, b) - r2(y, pb_, b) for b in boots])
        null = [r2(y, cv_pred(np.hstack([base, X[rng.permutation(len(X))]]), y, fa, fb), ok) - res['base']
                for _ in range(n_perm)]
        f2 = (rf - res['base']) / (1 - rf)
        ci = (np.percentile(g, 2.5), np.percentile(g, 97.5))
        n95 = float(np.percentile(null, 95))
        res[lab] = dict(gain=rf - res['base'], ci=ci, f2=f2, null95=n95,
                        passed=bool(f2 >= TAU_F2 and ci[0] > 0 and rf - res['base'] > n95))
        gains[lab] = g
    d = gains['S'] - gains['E']
    res['S-E'] = (res['S']['gain'] - res['E']['gain'], (np.percentile(d, 2.5), np.percentile(d, 97.5)))
    return res


def run_gb1(target):
    cfg = GB1
    dbl = doubles_table(cfg)
    res_ids = list(range(1, 57))
    idx = {r: i for i, r in enumerate(res_ids)}
    A, pca, pheavy = read_chain(*cfg['site_ref'])
    site = [i for i, r in enumerate(res_ids)
            if np.min(np.linalg.norm(np.array(list(A[r].values()))[:, None] - pheavy[None], axis=-1)) <= 4.5]
    ca = np.array([A[r]['CA'] for r in res_ids])
    dpart = np.array([np.min(np.linalg.norm(pheavy - ca[k], axis=1)) for k in range(len(res_ids))])
    dbl = dbl[dbl.pa.isin(idx) & dbl.pb.isin(idx)].reset_index(drop=True)
    i_, j_ = dbl.pa.map(idx).values, dbl.pb.map(idx).values
    base = np.column_stack([np.linalg.norm(ca[i_] - ca[j_], axis=1), dpart[i_] + dpart[j_],
                            dbl.ddgf, dbl.ddgb, np.log10(dbl.se)])
    yv = dbl.resid if target == 'resid' else dbl.eps_ens
    y = np.log10(np.abs(yv.values) + 1e-4)
    lines = [f"GB1 binding doubles n={len(dbl)}; interface site (4.5 A to Fc, 1FCC): "
             f"{[res_ids[i] for i in site]}"]
    for lab, states in (('primary (1PGA apo + 1FCC bound)', cfg['states']),
                        ('sensitivity (2GB1 apo + 1FCC bound)', cfg['states_alt'])):
        S, E = network_mats(states, res_ids, site)
        fE = feats(E, i_, j_)
        fS = np.mean([feats(m, i_, j_) for m in S], axis=0)
        res = evaluate(y, base, {'E': fE, 'S': fS}, dbl.pa.values, dbl.pb.values,
                       n_perm=200 if lab.startswith('primary') else 50)
        lines.append(f"[{lab}] target log|{target}|\n" + P.fmt(res))
        print(lines[-1], flush=True)
    (OUT / f'gb1_{target}.txt').write_text("\n".join(lines))


if __name__ == '__main__':
    if sys.argv[1] == 'gate':
        gate()
    else:
        run_gb1(sys.argv[2])

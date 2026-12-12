"""PDZ3 pipeline — PDZ3_PLAN.md.

Stages:
  python pipeline.py data       residuals of doubles vs the three-state MoCHI model
  python pipeline.py singles    linear-response (PRS) null on singles
  python pipeline.py doubles    E vs S network features vs residual non-additivity
Outputs go to pdz3/out/.
"""
import sys
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
MOCHI = ROOT / 'data/faure2022/mochi/PSD95-PDZ3/mochi__fit_tmodel_3state_sparse_dimsum128'
PDB = ROOT / 'data/pdb'
OUT = Path(__file__).resolve().parent / 'out' / 'gnm'     # GNM/static-structure pipeline (+ shared doubles.csv)
OUT.mkdir(parents=True, exist_ok=True)
OFFSET = 310                     # Faure position k -> residue 310 + k
WT_SET = ['5HDY', '5HEB', '5HED']
ALL_SET = WT_SET + ['5HET', '5HEY', '5HF1', '5HF4', '5HFB', '5HFC', '5HFD', '5HFE', '5HFF']
SITE_REF = '5HEB'
TAU_F2 = 0.02


# ============================================================ data
def load_mochi():
    d = pd.read_csv(MOCHI / 'model_data.txt', sep='\t')
    p = pd.read_csv(MOCHI / 'predicted_fitness_0.txt', sep='\t')
    assert len(d) == len(p) and (d['var'].values == p['seq'].values).all()
    d['pred'] = p['predicted_fitness'].values
    d['phen'] = np.where(d.dataset_binding == 1, 'binding', 'abundance')
    w = pd.read_csv(MOCHI / 'model_weights_0.txt', sep='\t').set_index('id')
    return d, w


def pos_of(m):
    return int(m[1:-1])


def build_doubles():
    d, w = load_mochi()
    rows = []
    for phen, g in d.groupby('phen'):
        wt = g[g.mut_order == 0]
        f_wt_obs, f_wt_pred = wt.fitness.mean(), wt.pred.mean()
        s = g[g.mut_order == 1].set_index('mut1')
        for _, r in g[g.mut_order == 2].iterrows():
            a, b = r.mut1, r.mut2
            if a not in s.index or b not in s.index or a not in w.index or b not in w.index:
                continue
            sa, sb = s.loc[a], s.loc[b]
            sa = sa.iloc[0] if isinstance(sa, pd.DataFrame) else sa
            sb = sb.iloc[0] if isinstance(sb, pd.DataFrame) else sb
            rows.append(dict(
                phen=phen, a=a, b=b, pa=pos_of(a) + OFFSET, pb=pos_of(b) + OFFSET,
                obs=r.fitness, se=r.SE, pred=r.pred, resid=r.fitness - r.pred,
                eps_obs=r.fitness - sa.fitness - sb.fitness + f_wt_obs,
                eps_ens=r.pred - sa.pred - sb.pred + f_wt_pred,
                held_out=int(r.training_set == 0),
                ddgf_a=w.loc[a, 'folding_coefficient'], ddgf_b=w.loc[b, 'folding_coefficient'],
                ddgb_a=w.loc[a, 'binding_coefficient'], ddgb_b=w.loc[b, 'binding_coefficient']))
    out = pd.DataFrame(rows)
    out = out[out.pa != out.pb].reset_index(drop=True)
    out.to_csv(OUT / 'doubles.csv', index=False)
    for phen, g in out.groupby('phen'):
        z = np.abs(g.resid) / g.se
        print(f"{phen}: {len(g)} doubles | median |r| {np.median(np.abs(g.resid)):.3f} | "
              f"median SE {g.se.median():.3f} | median |r|/SE {z.median():.2f} | "
              f"frac |r|/SE>2 {np.mean(z > 2):.2f} | held-out {g.held_out.sum()} "
              f"(held-out median |r|/SE {np.median(z[g.held_out == 1]):.2f})")
    return out


# ============================================================ structures
def read_pdb(code):
    """Chain A heavy atoms (first altloc) by residue; chain B (peptide) heavy atoms.
    Peptide C-alpha atoms are stored in read_pdb.pep_ca[code]."""
    A, B, Bca = {}, [], []
    for l in open(PDB / f'{code}.pdb'):
        if not l.startswith('ATOM') or l[16] not in ' A' or l[76:78].strip() == 'H':
            continue
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if l[21] == 'A':
            A.setdefault(int(l[22:26]), {})[l[12:16].strip()] = xyz
        elif l[21] == 'B':
            B.append(xyz)
            if l[12:16].strip() == 'CA':
                Bca.append(xyz)
    read_pdb.pep_ca[code] = np.array(Bca) if Bca else np.zeros((0, 3))
    return A, np.array(B) if B else np.zeros((0, 3))


read_pdb.pep_ca = {}


def common_residues(codes):
    sets = [set(r for r, at in read_pdb(c)[0].items() if 'CA' in at) for c in codes]
    return sorted(set.intersection(*sets))


def gnm_corr(ca, extra=None, cutoff=7.3):
    X = ca if extra is None or len(extra) == 0 else np.vstack([ca, extra])
    d = np.linalg.norm(X[:, None] - X[None], axis=-1)
    K = -(d < cutoff).astype(float)
    np.fill_diagonal(K, 0)
    np.fill_diagonal(K, -K.sum(1))
    C = np.linalg.pinv(K)[:len(ca), :len(ca)]
    s = np.sqrt(np.diag(C))
    return C / np.outer(s, s)


def contacts(A, res, cut=4.5):
    pts = [np.array(list(A[r].values())) for r in res]
    E = set()
    for i in range(len(res)):
        if i + 1 < len(res) and res[i + 1] == res[i] + 1:
            E.add((i, i + 1))
        for j in range(i + 2, len(res)):
            dd = np.linalg.norm(pts[i][:, None] - pts[j][None], axis=-1)
            if dd.min() <= cut:
                E.add((i, j))
    return E


def structure_data(codes, res):
    out = {}
    for c in codes:
        A, _ = read_pdb(c)
        ca = np.array([A[r]['CA'] for r in res])
        out[c] = dict(ca=ca, corr=gnm_corr(ca, read_pdb.pep_ca[c]), edges=contacts(A, res))
    return out


def peptide_site(res):
    A, pep = read_pdb(SITE_REF)
    site = [i for i, r in enumerate(res)
            if np.min(np.linalg.norm(np.array(list(A[r].values()))[:, None] - pep[None], axis=-1)) <= 4.5]
    return site, pep


def graph_from(corr, edges, weight=None):
    G = nx.Graph()
    G.add_nodes_from(range(len(corr)))
    for (i, j) in edges:
        w = 1.0 if weight is None else max(weight[(i, j)], 1e-6)
        G.add_edge(i, j, length=-np.log(max(abs(corr[i, j]), 1e-6) * w))
    return G


def graph_summary(G, site):
    sp = dict(nx.all_pairs_dijkstra_path_length(G, weight='length'))
    btw = nx.betweenness_centrality(G, weight='length', normalized=True)
    dsite = np.array([min(sp[i].get(s, 1e3) for s in site) for i in range(G.number_of_nodes())])
    return sp, btw, dsite


def pair_features(summ, i, j):
    sp, btw, dsite = summ
    return np.array([sp[i].get(j, 1e3), btw[i] * btw[j], dsite[i] + dsite[j]])


def network_features(codes, res, site):
    sd = structure_data(codes, res)
    # S: per structure, equal weights
    S_summ = [graph_summary(graph_from(v['corr'], v['edges']), site) for v in sd.values()]
    # E: mean correlation, contact frequency as weight
    cbar = np.mean([v['corr'] for v in sd.values()], axis=0)
    alle = set().union(*[v['edges'] for v in sd.values()])
    freq = {e: np.mean([e in v['edges'] for v in sd.values()]) for e in alle}
    E_summ = graph_summary(graph_from(cbar, alle, freq), site)
    return S_summ, E_summ, sd


# ============================================================ scoring
def position_folds(positions, k=5, seed=0):
    rng = np.random.default_rng(seed)
    pos = np.array(sorted(positions))
    rng.shuffle(pos)
    return {p: i % k for i, p in enumerate(pos)}


def cv_pred(X, y, pa, pb, fold_of, k=5):
    pred = np.full(len(y), np.nan)
    fa = np.array([fold_of[p] for p in pa])
    fb = np.array([fold_of[p] for p in pb])
    for f in range(k):
        te = (fa == f) & (fb == f)
        tr = (fa != f) & (fb != f)
        if te.sum() == 0:
            continue
        if X.shape[1] == 0:
            pred[te] = y[tr].mean()
            continue
        sc = StandardScaler().fit(X[tr])
        m = LinearRegression().fit(sc.transform(X[tr]), y[tr])
        pred[te] = m.predict(sc.transform(X[te]))
    return pred


def r2(y, p, idx):
    yy, pp = y[idx], p[idx]
    return 1 - np.sum((yy - pp) ** 2) / np.sum((yy - yy.mean()) ** 2)


def evaluate(y, base, feats, pa, pb, n_boot=1000, n_perm=200, seed=0):
    rng = np.random.default_rng(seed)
    fold_of = position_folds(set(pa) | set(pb))
    pb_ = cv_pred(base, y, pa, pb, fold_of)
    ok = ~np.isnan(pb_)
    positions = np.array(sorted(set(pa) | set(pb)))
    boots = []
    for _ in range(n_boot):
        sel = set(rng.choice(positions, len(positions)))
        idx = np.flatnonzero(ok & np.isin(pa, list(sel)))
        boots.append(idx)
    res = {'n_test': int(ok.sum()), 'base': r2(y, pb_, ok)}
    gains = {}
    for lab, F in feats.items():
        pf = cv_pred(np.hstack([base, F]), y, pa, pb, fold_of)
        rf = r2(y, pf, ok)
        g = np.array([r2(y, pf, b) - r2(y, pb_, b) for b in boots])
        null = [r2(y, cv_pred(np.hstack([base, F[rng.permutation(len(F))]]), y, pa, pb, fold_of), ok)
                - res['base'] for _ in range(n_perm)]
        f2 = (rf - res['base']) / (1 - rf)
        ci = (np.percentile(g, 2.5), np.percentile(g, 97.5))
        n95 = float(np.percentile(null, 95))
        res[lab] = dict(gain=rf - res['base'], ci=ci, f2=f2, null95=n95,
                        passed=bool(f2 >= TAU_F2 and ci[0] > 0 and rf - res['base'] > n95))
        gains[lab] = g
    if 'S' in gains and 'E' in gains:
        d = gains['S'] - gains['E']
        res['S-E'] = (res['S']['gain'] - res['E']['gain'], (np.percentile(d, 2.5), np.percentile(d, 97.5)))
    return res


def fmt(res):
    lines = [f"  n_test={res['n_test']}  baseline R2={res['base']:.3f}"]
    for lab in ('E', 'S'):
        if lab in res:
            v = res[lab]
            lines.append(f"  +{lab}: gain {v['gain']:+.3f} [{v['ci'][0]:+.3f},{v['ci'][1]:+.3f}]  "
                         f"f2 {v['f2']:+.3f}  null95 {v['null95']:+.3f}  pass={v['passed']}")
    if 'S-E' in res:
        m, c = res['S-E']
        lines.append(f"  S-E: {m:+.3f} [{c[0]:+.3f},{c[1]:+.3f}]")
    return "\n".join(lines)


# ============================================================ stages
def stage_doubles():
    dbl = pd.read_csv(OUT / 'doubles.csv') if (OUT / 'doubles.csv').exists() else build_doubles()
    res_ids = common_residues(ALL_SET)
    idx = {r: i for i, r in enumerate(res_ids)}
    site, pep = peptide_site(res_ids)
    print(f"{len(res_ids)} common residues {res_ids[0]}-{res_ids[-1]}; peptide site: "
          f"{[res_ids[i] for i in site]}")
    report = []
    for set_name, codes in (('WT (primary)', WT_SET), ('all 12 (secondary)', ALL_SET)):
        S_summ, E_summ, sd = network_features(codes, res_ids, site)
        ca_ref = sd[SITE_REF]['ca'] if SITE_REF in sd else list(sd.values())[0]['ca']
        for phen in ('binding', 'abundance'):
            g = dbl[(dbl.phen == phen) & dbl.pa.isin(idx) & dbl.pb.isin(idx)].reset_index(drop=True)
            i_ = g.pa.map(idx).values
            j_ = g.pb.map(idx).values
            fE = np.array([pair_features(E_summ, i, j) for i, j in zip(i_, j_)])
            fS = np.mean([[pair_features(s, i, j) for i, j in zip(i_, j_)] for s in S_summ], axis=0)
            dpep = np.array([np.min(np.linalg.norm(pep - ca_ref[k], axis=1)) for k in range(len(res_ids))])
            base = np.column_stack([
                np.linalg.norm(ca_ref[i_] - ca_ref[j_], axis=1), dpep[i_] + dpep[j_],
                np.abs(g.ddgf_a) + np.abs(g.ddgf_b), np.abs(g.ddgb_a) + np.abs(g.ddgb_b),
                np.log10(g.se)])
            for tname, yv in (('|resid| (primary)' if phen == 'binding' else '|resid|', g.resid),
                              ('|eps_ens|', g.eps_ens)):
                y = np.log10(np.abs(yv.values) + 1e-4)
                ok = np.isfinite(y) & np.isfinite(base).all(1) & np.isfinite(fE).all(1) & np.isfinite(fS).all(1)
                res = evaluate(y[ok], base[ok], {'E': fE[ok], 'S': fS[ok]}, g.pa.values[ok], g.pb.values[ok])
                head = f"[{set_name}] {phen} {tname}"
                print(head + "\n" + fmt(res), flush=True)
                report.append(head + "\n" + fmt(res))
    (OUT / 'doubles_report.txt').write_text("\n\n".join(report))


def anm_hessian(ca, cutoff=13.0, gamma=1.0):
    n = len(ca)
    H = np.zeros((3 * n, 3 * n))
    for i in range(n):
        for j in range(i + 1, n):
            d = ca[j] - ca[i]
            r2_ = d @ d
            if r2_ > cutoff ** 2:
                continue
            blk = -gamma * np.outer(d, d) / r2_
            H[3 * i:3 * i + 3, 3 * j:3 * j + 3] = blk
            H[3 * j:3 * j + 3, 3 * i:3 * i + 3] = blk
            H[3 * i:3 * i + 3, 3 * i:3 * i + 3] -= blk
            H[3 * j:3 * j + 3, 3 * j:3 * j + 3] -= blk
    return H


def stage_singles(n_dir=50, seed=0):
    """PRS: unit random forces on residue i; mean response magnitude at peptide-site residues,
    normalised by the mean response over all residues (Atilgan & Atilgan style)."""
    rng = np.random.default_rng(seed)
    d, w = load_mochi()
    res_ids = common_residues(ALL_SET)
    site, pep = peptide_site(res_ids)
    w1 = w.drop(index='WT')
    w1 = w1.assign(pos=[pos_of(m) + OFFSET for m in w1.index])
    per_pos = w1.groupby('pos').agg(ddgb=('binding_coefficient', lambda x: np.mean(np.abs(x))),
                                    ddgf=('folding_coefficient', lambda x: np.mean(np.abs(x))))
    mcl = pd.read_csv(ROOT / 'proteingym/DLG4_RAT_McLaughlin_2012.csv')
    mcl['pos'] = mcl.mutant.map(pos_of)
    per_pos['mcl'] = mcl.groupby('pos').DMS_score.mean()
    lines = []
    sens_all = {}
    for c in WT_SET:
        A, _ = read_pdb(c)
        ca = np.array([A[r]['CA'] for r in res_ids])
        Hinv = np.linalg.pinv(anm_hessian(ca), rcond=1e-6)
        n = len(res_ids)
        S = np.zeros(n)
        for i in range(n):
            F = rng.standard_normal((n_dir, 3))
            F /= np.linalg.norm(F, axis=1, keepdims=True)
            dR = (Hinv[:, 3 * i:3 * i + 3] @ F.T).T.reshape(n_dir, n, 3)
            mag = np.linalg.norm(dR, axis=2)
            S[i] = np.mean(mag[:, site].mean(1) / mag.mean(1))
        sens_all[c] = S
    S = np.mean(list(sens_all.values()), axis=0)
    ca = np.array([read_pdb(SITE_REF)[0][r]['CA'] for r in res_ids])
    dpep = np.array([np.min(np.linalg.norm(pep - ca[k], axis=1)) for k in range(len(res_ids))])
    tab = pd.DataFrame({'pos': res_ids, 'prs': S, 'dist_pep': dpep}).set_index('pos').join(per_pos, how='inner')
    tab.to_csv(OUT / 'singles_prs.csv')
    for tgt in ('ddgb', 'ddgf', 'mcl'):
        t = tab.dropna(subset=[tgt])
        sgn = -1 if tgt == 'mcl' else 1         # McLaughlin: lower score = worse binding
        r_prs = spearmanr(t.prs, sgn * t[tgt]).statistic
        r_d = spearmanr(-t.dist_pep, sgn * t[tgt]).statistic
        # partial: PRS residualised on distance (rank-based)
        from scipy.stats import rankdata
        rp, rd, rt = rankdata(t.prs), rankdata(-t.dist_pep), rankdata(sgn * t[tgt])
        res_p = rp - np.polyval(np.polyfit(rd, rp, 1), rd)
        res_t = rt - np.polyval(np.polyfit(rd, rt, 1), rd)
        r_part = np.corrcoef(res_p, res_t)[0, 1]
        boots = []
        rng2 = np.random.default_rng(1)
        for _ in range(1000):
            k = rng2.integers(0, len(t), len(t))
            boots.append(spearmanr(t.prs.values[k], sgn * t[tgt].values[k]).statistic)
        lo, hi = np.percentile(boots, [2.5, 97.5])
        lines.append(f"{tgt:5s} n={len(t)}  rho(PRS)={r_prs:+.2f} [{lo:+.2f},{hi:+.2f}]  "
                     f"rho(-dist to peptide)={r_d:+.2f}  partial rho(PRS | dist)={r_part:+.2f}")
    txt = "\n".join(lines)
    print(txt)
    (OUT / 'singles_report.txt').write_text(txt)


if __name__ == '__main__':
    {'data': build_doubles, 'singles': stage_singles, 'doubles': stage_doubles}[sys.argv[1]]()

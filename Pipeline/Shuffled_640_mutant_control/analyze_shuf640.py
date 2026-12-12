#!/usr/bin/env python3
"""Part C paired real-versus-shuffled analysis on the 640-mutant control set (MuMi + AF2).

Reads:
  - contact_to_structure/shuffle_control_640/manifest_640.csv
  - contact_to_structure/shuffle_control_640/inputs/step4a_shuf1/<DMS_id>.csv
  - contact_to_structure/contact_to_structure_mumi/full_mumi_k200/results/analysis_all64.csv
  - contact_to_structure/contact_to_structure_mumi/full_mumi_k200/results_shuf640/analysis_shuf640.csv
  - contact_to_structure/contact_to_structure_mumi/full_mumi_k200/results_shuf640/<DMS_id>.structures.tar.gz
  - contact_to_structure/contact_to_structure_mumi/full_mumi_k200/results_shuf640/real_ref/<DMS_id>.real_ref.tar.gz
  - contact_to_structure/MN5_full_AF2_3_dec/results/<DMS_id>.summary.csv & _pdbs.tar.gz
  - contact_to_structure/MN5_full_AF2_3_dec/analysis/af2_mj_shell_all64.csv
  - contact_to_structure/MN5_full_AF2_3_dec/results_shuf640/<DMS_id>.summary.csv & _pdbs.tar.gz
  - contact_to_structure/MN5_full_AF2_3_dec/results_shuf640/af2_mj_shell_shuf640.csv

Writes CSV tables under contact_to_structure/shuffle_control_640/tables/:
  1. table_paired_summary.csv            (edits, satisfaction, retention, strain, pLDDT, unreq_flips, RMSD, MJ readback)
  2. table_ols_adjusted.csv              (MuMi strain min1/min2 & AF2 pLDDT/unreq_flips/RMSD OLS + cluster SE + bootstrap CI + domain FE)
  3. table_first_shell_enrichment.csv    (within-mutant stratified enrichment: Step 4a nb_changed specificity + general first-shell spillover)
  4. table_by_stratum.csv                (paired real vs shuffled metrics broken down by Step 3 / 4a / 4b reached)
  5. table_per_domain.csv                (per-domain counts and paired metrics across all 64 domains)
  6. table_common_ref_summary.csv        (common crystal-WT reference comparison for Table S4 replacement)
  7. merged_640_mumi.csv & merged_640_af2.csv (clean merged per-mutant datasets for downstream plotting/tables)
"""
import csv
import os
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure")
SHUF_DIR = ROOT / "shuffle_control_640"
MUMI_DIR = ROOT / "contact_to_structure_mumi/full_mumi_k200"
AF2_DIR = ROOT / "MN5_full_AF2_3_dec"
OUT_DIR = SHUF_DIR / "tables"

SEED = 20261210
N_BOOT = 10000
RC = 6.7

AA = "ARNDCQEGHILKMFPSTWYV"
AA1to3 = dict(
    A='ALA', R='ARG', N='ASN', D='ASP', C='CYS', Q='GLN', E='GLU', G='GLY', H='HIS', I='ILE',
    L='LEU', K='LYS', M='MET', F='PHE', P='PRO', S='SER', T='THR', W='TRP', Y='TYR', V='VAL',
)
T3 = dict(
    ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H',
    HSD='H', HSE='H', HSP='H', ILE='I', LEU='L', LYS='K', MET='M', PHE='F', PRO='P',
    SER='S', THR='T', TRP='W', TYR='Y', VAL='V',
)


def parse_site_list(val):
    if pd.isna(val) or not str(val).strip():
        return []
    return [int(tok.split(':')[0]) for tok in str(val).strip().split()]


def parse_nb_list(val):
    if pd.isna(val) or not str(val).strip():
        return []
    out = []
    for tok in str(val).strip().split():
        pair, kind, _ = tok.split(':')
        u, v = pair.split('-')
        out.append((int(u), int(v), kind))
    return out


def build_target_map(wt_cmap, res_i, row, map_type):
    t = wt_cmap.copy()
    if map_type == 'step3':
        for j in parse_site_list(row['broken']):
            t[res_i, j] = t[j, res_i] = False
        for j in parse_site_list(row['formed']):
            t[res_i, j] = t[j, res_i] = True
        return t
    if map_type == 'step4a':
        for j in parse_site_list(row['broken4']):
            t[res_i, j] = t[j, res_i] = False
        for j in parse_site_list(row['formed4']):
            t[res_i, j] = t[j, res_i] = True
        for u, v, kind in parse_nb_list(row['nb_changed']):
            t[u, v] = t[v, u] = (kind != 'b')
        return t
    raise ValueError(map_type)


def parse_ca_cb_bytes(raw_bytes: bytes, N: int):
    ca, cb = {}, {}
    for l in raw_bytes.decode('ascii', errors='ignore').splitlines():
        if not l.startswith(('ATOM', 'HETATM')):
            continue
        resn, name = l[17:20].strip(), l[12:16].strip()
        if resn not in T3:
            continue
        resid = int(l[22:26])
        if not 1 <= resid <= N:
            continue
        xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if name == 'CA':
            ca.setdefault(resid, xyz)
            if resn == 'GLY':
                cb.setdefault(resid, xyz)
        elif name == 'CB':
            cb[resid] = xyz
    if len(ca) != N or len(cb) != N:
        return None, None
    return np.array([ca[i] for i in range(1, N + 1)], dtype=np.float64), np.array([cb[i] for i in range(1, N + 1)], dtype=np.float64)


def parse_ca_cb_ordered_bytes(raw_bytes: bytes, N: int):
    """For AF2 PDBs (which are 1..N in chain order, matching compute_af2_mj_shell.py)."""
    res_atoms = {}
    res_order = []
    for line in raw_bytes.decode('ascii', errors='ignore').splitlines():
        if not line.startswith('ATOM  '):
            continue
        atom = line[12:16].strip()
        if atom not in ('CA', 'CB'):
            continue
        resseq = (line[21], line[22:27])
        if resseq not in res_atoms:
            res_atoms[resseq] = {}
            res_order.append(resseq)
        res_atoms[resseq][atom] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    assert len(res_order) == N, f"Expected {N} residues, got {len(res_order)}"
    ca = np.array([res_atoms[r]['CA'] for r in res_order], dtype=np.float64)
    cb = np.array([res_atoms[r]['CB'] if 'CB' in res_atoms[r] else res_atoms[r]['CA'] for r in res_order], dtype=np.float64)
    return ca, cb


def kabsch_rmsd(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    dsign = 1.0 if np.linalg.det(Vt.T @ U.T) >= 0 else -1.0
    R = Vt.T @ np.diag([1.0, 1.0, dsign]) @ U.T
    return float(np.sqrt((((P - pc) @ R.T - (Q - qc)) ** 2).sum(1).mean()))


def ols_cluster_and_boot(df, y_col, cov_cols, cluster_col='mutant_id', domain_fe=False,
                         n_boot=N_BOOT, seed=SEED):
    """OLS with CR1 cluster-robust SEs (matching statsmodels cov_type='cluster') + paired mutant bootstrap 95% CI."""
    sub = df.dropna(subset=[y_col, 'is_real'] + list(cov_cols)).copy()
    sub = sub.reset_index(drop=True)
    y = sub[y_col].values.astype(np.float64)
    clusters = sub[cluster_col].values

    if not domain_fe:
        X_list = [np.ones(len(sub)), sub['is_real'].values.astype(np.float64)]
        for c in cov_cols:
            X_list.append(sub[c].values.astype(np.float64))
        X = np.column_stack(X_list)
        n, k = X.shape
        XtX_inv = np.linalg.inv(X.T @ X)
        beta = XtX_inv @ (X.T @ y)
        resid = y - X @ beta
    else:
        # Domain fixed effects via dummy encoding (drop first domain; intercept absorbs reference domain)
        doms = sorted(sub['DMS_id'].unique())
        dom_dummies = np.column_stack([(sub['DMS_id'].values == d).astype(np.float64) for d in doms[1:]])
        X_list = [np.ones(len(sub)), sub['is_real'].values.astype(np.float64)]
        for c in cov_cols:
            X_list.append(sub[c].values.astype(np.float64))
        X_list.append(dom_dummies)
        X = np.column_stack(X_list)
        n, k = X.shape
        XtX_inv = np.linalg.inv(X.T @ X)
        beta = XtX_inv @ (X.T @ y)
        resid = y - X @ beta

    uniq_c, inv_c = np.unique(clusters, return_inverse=True)
    G = len(uniq_c)
    meat = np.zeros((k, k), dtype=np.float64)
    # Vectorized cluster score sums
    scores = X * resid[:, None]
    cluster_sums = np.zeros((G, k), dtype=np.float64)
    np.add.at(cluster_sums, inv_c, scores)
    meat = cluster_sums.T @ cluster_sums
    scale = (G / (G - 1)) * ((n - 1) / (n - k))
    V = scale * XtX_inv @ meat @ XtX_inv
    se = np.sqrt(np.diag(V))
    tval = beta[1] / se[1]
    pval_t = float(2.0 * stats.t.sf(abs(tval), df=G - 1))
    pval_z = float(2.0 * stats.norm.sf(abs(tval)))

    # Paired bootstrap over mutants (resampling clusters with replacement, keeping all rows of each mutant)
    # Using Frisch-Waugh-Lovell (FWL) within-domain demeaning when domain_fe=True makes 10,000 resamples <0.5s!
    # Wait: resampling mutants across domains changes domain counts slightly, so we must demean *inside* each
    # bootstrap draw (exact FWL with exact bootstrap domain means) — still super fast with bincount!
    rng = np.random.default_rng(seed)
    # Group row indices by cluster
    c_rows = [[] for _ in range(G)]
    for row_i, ci in enumerate(inv_c):
        c_rows[ci].append(row_i)
    # Check if balanced cluster sizes (usual case: 2 rows per mutant for step3/step4a, 4 for pooled)
    sizes = [len(r) for r in c_rows]
    balanced = (len(set(sizes)) == 1)

    cov_base = np.column_stack([sub['is_real'].values.astype(np.float64)] + [sub[c].values.astype(np.float64) for c in cov_cols])
    p_cov = cov_base.shape[1]
    _, dom_idx = np.unique(sub['DMS_id'].values, return_inverse=True)
    n_dom = int(dom_idx.max()) + 1

    boots = np.empty(n_boot, dtype=np.float64)
    if balanced:
        m_per_c = sizes[0]
        row_mat = np.array(c_rows, dtype=np.int64)  # (G, m_per_c)
        Y_c = y[row_mat]              # (G, m)
        C_c = cov_base[row_mat]       # (G, m, p)
        D_c = dom_idx[row_mat[:, 0]]  # (G,) domain of each mutant
        if not domain_fe:
            # Sufficient statistics per cluster: sum of [1, cov] outer products and [1, cov]^T y!
            ones_c = np.ones((G, m_per_c, 1), dtype=np.float64)
            X_c = np.concatenate([ones_c, C_c], axis=2)  # (G, m, 1+p)
            XtX_c = np.einsum('gmi,gmj->gij', X_c, X_c)  # (G, 1+p, 1+p)
            Xty_c = np.einsum('gmi,gm->gi', X_c, Y_c)    # (G, 1+p)
            for bi in range(n_boot):
                w = np.bincount(rng.integers(0, G, size=G), minlength=G).astype(np.float64)
                XtX_b = np.tensordot(w, XtX_c, axes=1)
                Xty_b = np.tensordot(w, Xty_c, axes=1)
                boots[bi] = np.linalg.solve(XtX_b, Xty_b)[1]
        else:
            # Exact within-domain FWL per bootstrap draw using per-mutant sums!
            # For each mutant g (belonging to domain D_c[g]), store sum_C (p,), sum_Y (), CtC (p,p), Cty (p,)
            sum_C = C_c.sum(axis=1)                       # (G, p)
            sum_Y = Y_c.sum(axis=1)                       # (G,)
            CtC_c = np.einsum('gmi,gmj->gij', C_c, C_c)   # (G, p, p)
            Cty_c = np.einsum('gmi,gm->gi', C_c, Y_c)     # (G, p)
            for bi in range(n_boot):
                w = np.bincount(rng.integers(0, G, size=G), minlength=G).astype(np.float64)
                # Totals across all rows
                CtC = np.tensordot(w, CtC_c, axes=1)
                Cty = np.tensordot(w, Cty_c, axes=1)
                # Subtract domain means: sum_d (1/N_d) * S_{C,d} S_{C,d}^T
                n_d = np.bincount(D_c, weights=w * m_per_c, minlength=n_dom)
                pos = n_d > 0
                S_Yd = np.bincount(D_c, weights=w * sum_Y, minlength=n_dom)[pos]
                S_Cd = np.column_stack([
                    np.bincount(D_c, weights=w * sum_C[:, j], minlength=n_dom)[pos]
                    for j in range(p_cov)
                ])
                inv_nd = 1.0 / n_d[pos]
                CtC_dm = CtC - (S_Cd * inv_nd[:, None]).T @ S_Cd
                Cty_dm = Cty - (S_Cd * inv_nd[:, None]).T @ S_Yd
                boots[bi] = np.linalg.solve(CtC_dm, Cty_dm)[0]
    else:
        # Unbalanced fallback (e.g. pooled deduplicated)
        # Precompute per-cluster sums
        X_full = np.column_stack([np.ones(len(sub)), cov_base])
        for bi in range(n_boot):
            idx_c = rng.integers(0, G, size=G)
            rows_b = np.concatenate([c_rows[ci] for ci in idx_c])
            if not domain_fe:
                Xb = X_full[rows_b]
                yb = y[rows_b]
                boots[bi] = np.linalg.lstsq(Xb, yb, rcond=None)[0][1]
            else:
                Cb = cov_base[rows_b]
                yb = y[rows_b]
                db = dom_idx[rows_b]
                n_d = np.bincount(db, minlength=n_dom).astype(np.float64)
                pos = n_d > 0
                S_Yd = np.bincount(db, weights=yb, minlength=n_dom)[pos]
                S_Cd = np.column_stack([np.bincount(db, weights=Cb[:, j], minlength=n_dom)[pos] for j in range(p_cov)])
                inv_nd = 1.0 / n_d[pos]
                CtC_dm = Cb.T @ Cb - (S_Cd * inv_nd[:, None]).T @ S_Cd
                Cty_dm = Cb.T @ yb - (S_Cd * inv_nd[:, None]).T @ S_Yd
                boots[bi] = np.linalg.solve(CtC_dm, Cty_dm)[0]

    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    out = dict(
        n_obs=n, n_clusters=G, domain_fe=domain_fe,
        beta_real=round(float(beta[1]), 4),
        se_cluster=round(float(se[1]), 4),
        t_stat=round(float(tval), 3),
        p_cluster_t=pval_t,
        p_cluster_z=pval_z,
        boot_mean=round(float(boots.mean()), 4),
        boot_se=round(float(boots.std(ddof=1)), 4),
        boot_ci_lo=round(float(ci_lo), 4),
        boot_ci_hi=round(float(ci_hi), 4),
    )
    for j, c in enumerate(cov_cols, start=2):
        out[f'beta_{c}'] = round(float(beta[j]), 4)
        out[f'se_{c}'] = round(float(se[j]), 4)
    return out


def process_domain_structures(args):
    """Per-domain worker for pair-level unrequested-change enrichment and common-reference scoring."""
    did, man_records = args
    Z = np.load(MUMI_DIR / "inputs/invnet" / f"{did}.npz")
    Dx, seq_idx = Z['D'], Z['seq']
    N = len(seq_idx)
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
    wt_cmap = (Dx <= RC) & sep
    iu = np.triu_indices(N, k=2)
    I, J = iu
    w_u, dx_u = wt_cmap[iu], Dx[iu]

    xtal_ca, _ = parse_ca_cb_bytes((MUMI_DIR / "inputs/pdb" / f"{did}.pdb").read_bytes(), N)

    # Load real and shuffled step4a tables for this domain
    df_real = pd.read_csv(MUMI_DIR / "inputs/step4a" / f"{did}.csv")
    real_map = {(int(r.res), str(r.mut)): r._asdict() for r in df_real.itertuples(index=False)}
    df_shuf = pd.read_csv(SHUF_DIR / "inputs/step4a_shuf1" / f"{did}.csv")
    shuf_map = {(int(r.res), str(r.mut)): r._asdict() for r in df_shuf.itertuples(index=False)}

    want_sys = {r['system']: r for r in man_records}
    want_muts = {r['mutation']: r for r in man_records}

    # Load MuMi real_ref PDBs (free, step3, step4a x min1, min2)
    mumi_coords = {}
    with tarfile.open(MUMI_DIR / "results_shuf640/real_ref" / f"{did}.real_ref.tar.gz", "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            parts = m.name.lstrip('./').split('/')
            # system/runs/variant/k200/stage_protein.pdb
            if len(parts) == 5 and parts[0] in want_sys and parts[4] in ('min1_protein.pdb', 'min2_protein.pdb'):
                st = parts[4].replace('_protein.pdb', '')
                ca, cb = parse_ca_cb_bytes(tf.extractfile(m).read(), N)
                mumi_coords[(parts[0], parts[2], st)] = (ca, cb)

    # Load MuMi shuffled PDBs (step3_shuf, step4a_shuf x min1, min2)
    with tarfile.open(MUMI_DIR / "results_shuf640" / f"{did}.structures.tar.gz", "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            parts = m.name.lstrip('./').split('/')
            if len(parts) == 5 and parts[0] in want_sys and parts[4] in ('min1_protein.pdb', 'min2_protein.pdb'):
                st = parts[4].replace('_protein.pdb', '')
                ca, cb = parse_ca_cb_bytes(tf.extractfile(m).read(), N)
                mumi_coords[(parts[0], parts[2], st)] = (ca, cb)

    # Load AF2 real PDBs (WT + step3, step4a)
    af2_coords = {}
    want_af2_real = {'WT.pdb'}
    for ml in want_muts:
        want_af2_real.add(f'{ml}_step3.pdb')
        want_af2_real.add(f'{ml}_step4a.pdb')
    with tarfile.open(AF2_DIR / "results" / f"{did}_pdbs.tar.gz", "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            bn = os.path.basename(m.name)
            if bn in want_af2_real:
                ca, cb = parse_ca_cb_ordered_bytes(tf.extractfile(m).read(), N)
                af2_coords[bn] = (ca, cb)

    # Load AF2 shuffled PDBs (step3_shuf, step4a_shuf)
    want_af2_shuf = set()
    for ml in want_muts:
        want_af2_shuf.add(f'{ml}_step3_shuf.pdb')
        want_af2_shuf.add(f'{ml}_step4a_shuf.pdb')
    with tarfile.open(AF2_DIR / "results_shuf640" / f"{did}_pdbs.tar.gz", "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            bn = os.path.basename(m.name)
            if bn in want_af2_shuf:
                ca, cb = parse_ca_cb_ordered_bytes(tf.extractfile(m).read(), N)
                af2_coords[bn] = (ca, cb)

    af2_wt_ca, af2_wt_cb = af2_coords['WT.pdb']
    A_af2_wt = (np.linalg.norm(af2_wt_cb[:, None, :] - af2_wt_cb[None, :, :], axis=-1) <= RC) & sep

    common_rows = []
    # Pair-level records for enrichment:
    # (1) Step 4a nb_changed specificity within first-shell candidate pool (d <= 12) + uniform whole-protein stats
    # (2) General first-shell spillover vs outside first-shell across ALL 640 mutants
    nb_pair_rows = []
    nb_uniform_rows = []
    shell_spill_strata = []  # pre-aggregated per (method, cond, map_type, mutant_id, w, dbin)

    BIN_EDGES_1A = np.array([0.0, 5.0, 6.0, 6.7, 7.5, 8.5, 9.5, 10.5, 12.0, 15.0, 999.0])

    for rec in man_records:
        sysname = rec['system']
        mut_lbl = rec['mutation']
        res_i = int(rec['res_0idx'])
        mut1 = rec['mut']
        mid = f"{did}__{mut_lbl}"

        # WT first-shell neighbors of res_i (excluding res_i itself, |j - res_i| >= 2, d <= 6.7)
        sh_set = set(np.where((Dx[res_i] <= RC) & (np.abs(np.arange(N) - res_i) >= 2))[0])
        is_shell_u = np.array([(u in sh_set and v in sh_set) for u, v in zip(I, J)], dtype=bool)
        is_site_u = (I == res_i) | (J == res_i)
        dbin_u = np.digitize(dx_u, BIN_EDGES_1A) - 1

        # Build all 4 target maps
        r_real = real_map[(res_i, mut1)]
        r_shuf = shuf_map[(res_i, mut1)]
        tmaps = {
            ('real', 'step3'): build_target_map(wt_cmap, res_i, r_real, 'step3'),
            ('real', 'step4a'): build_target_map(wt_cmap, res_i, r_real, 'step4a'),
            ('shuf', 'step3'): build_target_map(wt_cmap, res_i, r_shuf, 'step3'),
            ('shuf', 'step4a'): build_target_map(wt_cmap, res_i, r_shuf, 'step4a'),
        }

        # Reference contact maps for MuMi free (min1, min2)
        mumi_free_A = {}
        for st in ('min1', 'min2'):
            _, cb_f = mumi_coords[(sysname, 'free', st)]
            mumi_free_A[st] = (np.linalg.norm(cb_f[:, None, :] - cb_f[None, :, :], axis=-1) <= RC) & sep

        # Common-reference scoring against crystal WT (Table S4 parity)
        def score_common(method, stage_lbl, cond, map_type, ca, cb, ref_A, target):
            A = (np.linalg.norm(cb[:, None, :] - cb[None, :, :], axis=-1) <= RC) & sep
            a_u = A[iu]
            t_u = target[iu]
            r_u = ref_A[iu]
            edited_u = (w_u != t_u)
            br_u = w_u & ~t_u
            fo_u = ~w_u & t_u
            abs_br_sat = int((br_u & ~a_u).sum())
            abs_fo_sat = int((fo_u & a_u).sum())
            abs_req = int(edited_u.sum())
            abs_sat = abs_br_sat + abs_fo_sat
            unreq_xtal = int(((a_u != w_u) & ~edited_u).sum())
            unreq_ctrl = int(((a_u != r_u) & ~edited_u).sum())
            rmsd_xt = round(kabsch_rmsd(ca, xtal_ca), 3)
            common_rows.append(dict(
                DMS_id=did, mutation=mut_lbl, stratum=rec['stratum'],
                method=method, stage=stage_lbl, condition=cond, map_type=map_type,
                n_req=abs_req, n_req_break=int(br_u.sum()), n_req_form=int(fo_u.sum()),
                abs_sat=abs_sat, abs_break_sat=abs_br_sat, abs_form_sat=abs_fo_sat,
                rmsd_xtal=rmsd_xt, unreq_vs_xtal=unreq_xtal, unreq_vs_ctrl=unreq_ctrl,
            ))
            return a_u, r_u, edited_u

        # Score MuMi free, real, shuf at min1 & min2; and AF2 real & shuf
        A_u_store = {}
        for st in ('min1', 'min2'):
            for cond, v3, v4 in [('real', 'step3', 'step4a'), ('shuf', 'step3_shuf', 'step4a_shuf')]:
                for mtype, vname in [('step3', v3), ('step4a', v4)]:
                    ca, cb = mumi_coords[(sysname, vname, st)]
                    a_u, r_u, ed_u = score_common('MuMi', st, cond, mtype, ca, cb, mumi_free_A[st], tmaps[(cond, mtype)])
                    A_u_store[('MuMi', st, cond, mtype)] = (a_u, r_u, ed_u)

        for cond, s3, s4 in [('real', 'step3', 'step4a'), ('shuf', 'step3_shuf', 'step4a_shuf')]:
            for mtype, sname in [('step3', s3), ('step4a', s4)]:
                ca, cb = af2_coords[f'{mut_lbl}_{sname}.pdb']
                a_u, r_u, ed_u = score_common('AF2', 'opt', cond, mtype, ca, cb, A_af2_wt, tmaps[(cond, mtype)])
                A_u_store[('AF2', 'opt', cond, mtype)] = (a_u, r_u, ed_u)

        # (5B) General first-shell spillover across all 640 mutants (for step3 & step4a, MuMi min1/min2 & AF2)
        for (method, st, cond, mtype), (a_u, r_u, ed_u) in A_u_store.items():
            # Unedited non-site pairs (exclude site pairs & any edited pairs)
            elig = ~ed_u & ~is_site_u
            flips = (a_u != r_u)
            for w_val in (0, 1):
                m_w = elig & (w_u == w_val)
                for b in np.unique(dbin_u[m_w]):
                    m_wb = m_w & (dbin_u == b)
                    M = int(m_wb.sum())
                    K = int((m_wb & is_shell_u).sum())
                    F = int((m_wb & flips).sum())
                    X = int((m_wb & is_shell_u & flips).sum())
                    if M > 0:
                        shell_spill_strata.append((method, st, cond, mtype, mid, w_val, int(b), M, K, F, X))

        # (5A) Step 4a nb_changed specificity under site-only restraints (step3 / step3_shuf)
        for cond in ('real', 'shuf'):
            t3 = tmaps[(cond, 'step3')]
            t4 = tmaps[(cond, 'step4a')]
            if np.array_equal(t3, t4):
                continue
            t3_u, t4_u = t3[iu], t4[iu]
            ed3_u = (w_u != t3_u)
            # Step 4a chosen shell pairs: pairs among WT first-shell neighbors changed in t4 vs wt_cmap
            nb_chosen_u = is_shell_u & (t4_u != w_u)
            # Candidate first-shell pool: u,v in sh_set, |u-v|>=2, d_xtal <= 12.0 (matching exact 72-mutant definition!)
            cand_u = is_shell_u & (dx_u <= 12.0) & (~ed3_u)
            cand_idx = np.where(cand_u)[0]
            # Verify all nb_chosen are inside cand_u
            n_nb_total = int(nb_chosen_u.sum())
            n_nb_in_cand = int((nb_chosen_u & cand_u).sum())
            assert n_nb_total == n_nb_in_cand, f"{did} {mut_lbl} {cond}: nb outside cand ({n_nb_in_cand}/{n_nb_total})"

            for method, st in [('MuMi', 'min1'), ('MuMi', 'min2'), ('AF2', 'opt')]:
                a_u, r_u, _ = A_u_store[(method, st, cond, 'step3')]
                flips = (a_u != r_u)
                # Whole-protein uniform null
                uned_mask = ~ed3_u
                M_all = int(uned_mask.sum())
                F_all = int((uned_mask & flips).sum())
                K_nb = n_nb_total
                X_nb = int((nb_chosen_u & flips).sum())
                K_sh_all = int((uned_mask & is_shell_u).sum())
                X_sh_all = int((uned_mask & is_shell_u & flips).sum())
                nb_uniform_rows.append(dict(
                    method=method, stage=st, condition=cond, mutant_id=mid,
                    M_all=M_all, F_all=F_all, K_nb=K_nb, X_nb=X_nb,
                    exp_nb_uniform=(K_nb * F_all / M_all) if M_all > 0 else 0.0,
                    K_sh_all=K_sh_all, X_sh_all=X_sh_all,
                    exp_sh_uniform=(K_sh_all * F_all / M_all) if M_all > 0 else 0.0,
                ))
                # Pair-level candidate pool records
                for p in cand_idx:
                    nb_pair_rows.append((
                        method, st, cond, mid, int(w_u[p]), float(dx_u[p]),
                        int(nb_chosen_u[p]), int(flips[p]),
                    ))

    return common_rows, nb_pair_rows, nb_uniform_rows, shell_spill_strata


def stratified_hypergeom_test(df_strata, n_mc=N_BOOT, seed=SEED):
    """Exact stratified hypergeometric expectation, variance, CMH Z, and MC permutation p-value.
    df_strata has columns: M, K, F, X.
    """
    M = df_strata['M'].values.astype(np.int64)
    K = df_strata['K'].values.astype(np.int64)
    F = df_strata['F'].values.astype(np.int64)
    X = df_strata['X'].values.astype(np.int64)
    obs = int(X.sum())
    exp = float((K * F / M).sum())
    valid = M > 1
    var = float(((K[valid] * (M[valid] - K[valid]) * F[valid] * (M[valid] - F[valid])) /
                 (M[valid] * M[valid] * (M[valid] - 1))).sum())
    z = (obs - exp) / np.sqrt(var) if var > 0 else 0.0
    p_norm_2s = float(2.0 * stats.norm.sf(abs(z)))
    p_norm_1s = float(stats.norm.sf(z))

    # Exact Monte Carlo draw from sum of independent Hypergeometric(ngood=K, nbad=M-K, nsample=F)
    inf = (K > 0) & (K < M) & (F > 0) & (F < M)
    fixed_obs = int(X[~inf].sum())
    if inf.any():
        rng = np.random.default_rng(seed)
        K_i, B_i, F_i = K[inf], (M - K)[inf], F[inf]
        sim = np.full(n_mc, fixed_obs, dtype=np.int64)
        for ki, bi, fi in zip(K_i, B_i, F_i):
            sim += rng.hypergeometric(int(ki), int(bi), int(fi), size=n_mc)
        p_mc_hi = float((np.sum(sim >= obs) + 1) / (n_mc + 1))
        p_mc_2s = float((np.sum(np.abs(sim - exp) >= abs(obs - exp) - 1e-12) + 1) / (n_mc + 1))
    else:
        p_mc_hi, p_mc_2s = 1.0, 1.0
    return dict(
        n_pairs=int(M.sum()), n_target=int(K.sum()), n_flipped=int(F.sum()),
        obs=obs, exp=round(exp, 2), fold=round(obs / exp, 3) if exp > 0 else np.nan,
        sd=round(float(np.sqrt(var)), 3), z=round(float(z), 3),
        p_norm_2s=p_norm_2s, p_norm_1s=p_norm_1s, p_mc_hi=p_mc_hi, p_mc_2s=p_mc_2s,
    )


def summarize_mumi_block(df, stage, condition, map_type, label_dedup='all'):
    sub = df[df['stage'] == stage].copy()
    if label_dedup == 'dedup_within_cond':
        # Only used for pooled: keep step3 always + step4a only when distinct from step3
        pass
    n_mut = sub['mutant_id'].nunique()
    n_rows = len(sub)
    n_req = sub['n_broken'] + sub['n_formed']
    tot_req = int(n_req.sum())
    tot_needed = int(sub['n_needed'].sum())
    tot_sat = int(sub['edits_made'].sum())
    sat_pooled = tot_sat / tot_needed if tot_needed > 0 else np.nan

    # Per-domain correlations with y_exp and target_score
    def corr_stats(col, ref_col):
        v = sub[[col, ref_col, 'DMS_id']].dropna()
        r_pool = float(v[col].corr(v[ref_col])) if len(v) > 2 else np.nan
        mae_pool = float((v[col] - v[ref_col]).abs().mean()) if len(v) else np.nan
        dom_r = v.groupby('DMS_id').apply(lambda g: g[col].corr(g[ref_col]) if len(g) > 2 and g[col].std() > 0 and g[ref_col].std() > 0 else np.nan, include_groups=False)
        return round(r_pool, 3), round(float(dom_r.median()), 3), round(mae_pool, 3)

    r_site_y, dom_r_site_y, mae_site_y = corr_stats('mj_site', 'y_exp')
    r_sh_y, dom_r_sh_y, mae_sh_y = corr_stats('mj_shell', 'y_exp')
    r_tot_y, dom_r_tot_y, mae_tot_y = corr_stats('mj_total', 'y_exp')
    r_sh_tgt, _, mae_sh_tgt = corr_stats('mj_shell', 'target_score')
    r_tot_tgt, _, mae_tot_tgt = corr_stats('mj_total', 'target_score')

    persist_pooled = np.nan
    persist_mean = np.nan
    persist_pairs_sum = np.nan
    min1_made_sum = np.nan
    if stage == 'min2':
        # Join min1 edits_made for exact pooled retention = sum(persist_pairs) / sum(edits_made_min1)
        m1 = df[df['stage'] == 'min1'][['mutant_id', 'variant', 'edits_made']].rename(columns={'edits_made': 'edits_made_min1'})
        j2 = sub.merge(m1, on=['mutant_id', 'variant'], how='left')
        min1_made_sum = int(j2['edits_made_min1'].sum())
        persist_pairs_sum = int(j2['persist_pairs'].sum())
        persist_pooled = persist_pairs_sum / min1_made_sum if min1_made_sum > 0 else np.nan
        persist_mean = float(j2['persist_frac'].dropna().mean())

    return dict(
        method='MuMi', stage=stage, map_type=map_type, condition=condition, subset=label_dedup,
        n_rows=n_rows, n_mutants=n_mut,
        req_edits_sum=tot_req, req_edits_med=round(float(n_req.median()), 2), req_edits_mean=round(float(n_req.mean()), 2),
        n_broken_sum=int(sub['n_broken'].sum()), n_formed_sum=int(sub['n_formed'].sum()),
        n_needed_sum=tot_needed, n_needed_med=round(float(sub['n_needed'].median()), 2),
        n_newly_sat_sum=tot_sat, sat_pooled=round(sat_pooled, 4),
        persist_pairs_sum=persist_pairs_sum, min1_made_sum=min1_made_sum,
        persist_pooled=round(persist_pooled, 4) if pd.notna(persist_pooled) else np.nan,
        persist_mean=round(persist_mean, 4) if pd.notna(persist_mean) else np.nan,
        dE_vs_cage_med=round(float(sub['dE_vs_cage'].median()), 2),
        dE_vs_cage_iqr=round(float(sub['dE_vs_cage'].quantile(0.75) - sub['dE_vs_cage'].quantile(0.25)), 2),
        dE_vs_cage_mean=round(float(sub['dE_vs_cage'].mean()), 2),
        plddt_med=np.nan, plddt_iqr=np.nan, plddt_mean=np.nan,
        unreq_flips_med=round(float(sub['unreq_flips'].median()), 2),
        unreq_flips_mean=round(float(sub['unreq_flips'].mean()), 2),
        rmsd_ctrl_med=round(float(sub['rmsd_free'].median()), 3),
        rmsd_xtal_med=round(float(sub['rmsd_xtal'].median()), 3),
        mj_site_r_y=r_site_y, mj_shell_r_y=r_sh_y, mj_shell_dom_r_y=dom_r_sh_y, mj_shell_mae_y=mae_sh_y,
        mj_total_r_y=r_tot_y, mj_total_dom_r_y=dom_r_tot_y, mj_total_mae_y=mae_tot_y,
        mj_shell_r_tgt=r_sh_tgt, mj_shell_mae_tgt=mae_sh_tgt,
        mj_total_r_tgt=r_tot_tgt, mj_total_mae_tgt=mae_tot_tgt,
    )


def summarize_af2_block(sub, condition, map_type, label_dedup='all'):
    n_mut = sub['mutant_id'].nunique()
    n_rows = len(sub)
    n_req = sub['n_broken'] + sub['n_formed']
    tot_req = int(n_req.sum())
    tot_needed = int(sub['n_needed'].sum())
    tot_sat = int(sub['n_newly_sat'].sum())
    sat_pooled = tot_sat / tot_needed if tot_needed > 0 else np.nan

    def corr_stats(col, ref_col):
        v = sub[[col, ref_col, 'DMS_id']].dropna()
        r_pool = float(v[col].corr(v[ref_col])) if len(v) > 2 else np.nan
        mae_pool = float((v[col] - v[ref_col]).abs().mean()) if len(v) else np.nan
        dom_r = v.groupby('DMS_id').apply(lambda g: g[col].corr(g[ref_col]) if len(g) > 2 and g[col].std() > 0 and g[ref_col].std() > 0 else np.nan, include_groups=False)
        return round(r_pool, 3), round(float(dom_r.median()), 3), round(mae_pool, 3)

    r_site_y, _, _ = corr_stats('mj_site', 'y_exp')
    r_sh_y, dom_r_sh_y, mae_sh_y = corr_stats('mj_shell', 'y_exp')
    r_tot_y, dom_r_tot_y, mae_tot_y = corr_stats('mj_total', 'y_exp')
    r_sh_tgt, _, mae_sh_tgt = corr_stats('mj_shell', 'target_score')
    r_tot_tgt, _, mae_tot_tgt = corr_stats('mj_total', 'target_score')

    return dict(
        method='AF2', stage='opt', map_type=map_type, condition=condition, subset=label_dedup,
        n_rows=n_rows, n_mutants=n_mut,
        req_edits_sum=tot_req, req_edits_med=round(float(n_req.median()), 2), req_edits_mean=round(float(n_req.mean()), 2),
        n_broken_sum=int(sub['n_broken'].sum()), n_formed_sum=int(sub['n_formed'].sum()),
        n_needed_sum=tot_needed, n_needed_med=round(float(sub['n_needed'].median()), 2),
        n_newly_sat_sum=tot_sat, sat_pooled=round(sat_pooled, 4),
        persist_pairs_sum=np.nan, min1_made_sum=np.nan, persist_pooled=np.nan, persist_mean=np.nan,
        dE_vs_cage_med=np.nan, dE_vs_cage_iqr=np.nan, dE_vs_cage_mean=np.nan,
        plddt_med=round(float(sub['plddt'].median()), 3),
        plddt_iqr=round(float(sub['plddt'].quantile(0.75) - sub['plddt'].quantile(0.25)), 3),
        plddt_mean=round(float(sub['plddt'].mean()), 3),
        unreq_flips_med=round(float(sub['unreq_flips'].median()), 2),
        unreq_flips_mean=round(float(sub['unreq_flips'].mean()), 2),
        rmsd_ctrl_med=round(float(sub['rmsd_to_wt'].median()), 3),
        rmsd_xtal_med=np.nan,
        mj_site_r_y=r_site_y, mj_shell_r_y=r_sh_y, mj_shell_dom_r_y=dom_r_sh_y, mj_shell_mae_y=mae_sh_y,
        mj_total_r_y=r_tot_y, mj_total_dom_r_y=dom_r_tot_y, mj_total_mae_y=mae_tot_y,
        mj_shell_r_tgt=r_sh_tgt, mj_shell_mae_tgt=mae_sh_tgt,
        mj_total_r_tgt=r_tot_tgt, mj_total_mae_tgt=mae_tot_tgt,
    )


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    man = pd.read_csv(SHUF_DIR / "manifest_640.csv")
    assert len(man) == 640 and man['DMS_id'].nunique() == 64
    man['system'] = man.apply(lambda r: f"protein_res{int(r.res_0idx)+1}_{AA1to3[r.mut]}_mutated", axis=1)
    man['mutant_id'] = man['DMS_id'] + '__' + man['mutation']

    # Determine exact map distinctness (C3 != C4) for real and shuffled directly from step4a CSVs
    distinct_real, distinct_shuf = {}, {}
    for did, g in man.groupby('DMS_id'):
        Z = np.load(MUMI_DIR / "inputs/invnet" / f"{did}.npz")
        Dx = Z['D']
        N = len(Z['seq'])
        sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
        wt_cmap = (Dx <= RC) & sep
        df_r = pd.read_csv(MUMI_DIR / "inputs/step4a" / f"{did}.csv")
        rm = {(int(r.res), str(r.mut)): r._asdict() for r in df_r.itertuples(index=False)}
        df_s = pd.read_csv(SHUF_DIR / "inputs/step4a_shuf1" / f"{did}.csv")
        sm = {(int(r.res), str(r.mut)): r._asdict() for r in df_s.itertuples(index=False)}
        for r in g.itertuples(index=False):
            i, m = int(r.res_0idx), str(r.mut)
            distinct_real[r.mutant_id] = not np.array_equal(
                build_target_map(wt_cmap, i, rm[(i, m)], 'step3'),
                build_target_map(wt_cmap, i, rm[(i, m)], 'step4a'),
            )
            distinct_shuf[r.mutant_id] = not np.array_equal(
                build_target_map(wt_cmap, i, sm[(i, m)], 'step3'),
                build_target_map(wt_cmap, i, sm[(i, m)], 'step4a'),
            )
    man['real_distinct_4a'] = man['mutant_id'].map(distinct_real)
    man['shuf_distinct_4a'] = man['mutant_id'].map(distinct_shuf)
    print(f"Loaded manifest: 640 mutants, 64 domains | distinct step4a!=step3: real={man.real_distinct_4a.sum()}, shuf={man.shuf_distinct_4a.sum()}")

    # ---- 1. Load and merge MuMi real + shuffled ----
    mumi_real_all = pd.read_csv(MUMI_DIR / "results/analysis_all64.csv")
    mumi_real = mumi_real_all[mumi_real_all['variant'].isin(['step3', 'step4a'])].merge(
        man[['DMS_id', 'system', 'mutant_id', 'stratum', 'y_shuf', 'real_distinct_4a', 'shuf_distinct_4a']],
        left_on=['did', 'system'], right_on=['DMS_id', 'system'], how='inner'
    )
    mumi_real['y_target'] = mumi_real['y_exp']
    mumi_real['condition'] = 'real'
    mumi_real['map_type'] = mumi_real['variant']
    mumi_real['is_real'] = 1.0
    mumi_real['is_distinct_4a'] = mumi_real['real_distinct_4a']

    mumi_shuf = pd.read_csv(MUMI_DIR / "results_shuf640/analysis_shuf640.csv")
    mumi_shuf = mumi_shuf.merge(
        man[['DMS_id', 'system', 'mutant_id', 'stratum', 'y_shuf', 'real_distinct_4a', 'shuf_distinct_4a']],
        left_on=['did', 'system'], right_on=['DMS_id', 'system'], how='inner'
    )
    mumi_shuf['condition'] = 'shuf'
    mumi_shuf['map_type'] = mumi_shuf['variant'].str.replace('_shuf', '', regex=False)
    mumi_shuf['is_real'] = 0.0
    mumi_shuf['is_distinct_4a'] = mumi_shuf['shuf_distinct_4a']

    assert len(mumi_real) == 2560, f"Expected 2560 real MuMi rows, got {len(mumi_real)}"
    assert len(mumi_shuf) == 2560, f"Expected 2560 shuf MuMi rows, got {len(mumi_shuf)}"
    mumi = pd.concat([mumi_real, mumi_shuf], ignore_index=True)
    mumi['is_step4a'] = (mumi['map_type'] == 'step4a').astype(float)
    mumi.to_csv(OUT_DIR / "merged_640_mumi.csv", index=False)

    # Check MuMi clash/strain outliers (matching Supplementary S10.6)
    wt_free = mumi_real_all[(mumi_real_all['kind'] == 'wt') & (mumi_real_all['variant'] == 'free') & (mumi_real_all['stage'] == 'min1')][['did', 'gbis']].rename(columns={'gbis': 'wt_gbis_free'})
    mumi_m1 = mumi[mumi['stage'] == 'min1'].merge(wt_free, on='did', how='left')
    clash_muts = set(mumi_m1[mumi_m1['gbis_free'] - mumi_m1['wt_gbis_free'] > 500]['mutant_id'])
    extreme_strain_muts = set(mumi_m1[(mumi_m1['dE_vs_cage'] < -200) | (mumi_m1['dE_vs_cage'] > 1000)]['mutant_id'])
    print(f"MuMi merged: {len(mumi)} rows | VMD clash muts (>500): {len(clash_muts)}, extreme strain muts (<-200 or >1000): {len(extreme_strain_muts)}")

    # ---- 2. Load and merge AF2 real + shuffled ----
    af2_real_list = [pd.read_csv(AF2_DIR / "results" / f"{d}.summary.csv") for d in sorted(man['DMS_id'].unique())]
    af2_real_raw = pd.concat(af2_real_list, ignore_index=True)
    af2_real_sh = pd.read_csv(AF2_DIR / "analysis/af2_mj_shell_all64.csv")[['DMS_id', 'res', 'mutation', 'step', 'mj_site', 'mj_shell', 'mj_total']]
    af2_real = af2_real_raw.merge(af2_real_sh, on=['DMS_id', 'res', 'mutation', 'step'], how='left')
    af2_real = af2_real.merge(
        man[['DMS_id', 'res_0idx', 'mut', 'mutant_id', 'stratum', 'y_exp', 'y_shuf', 'real_distinct_4a', 'shuf_distinct_4a']],
        left_on=['DMS_id', 'res', 'mut'], right_on=['DMS_id', 'res_0idx', 'mut'], how='inner', suffixes=('_csv', '')
    )
    af2_real['y_target'] = af2_real['y_exp']
    af2_real['condition'] = 'real'
    af2_real['map_type'] = af2_real['step']
    af2_real['is_real'] = 1.0
    af2_real['is_distinct_4a'] = af2_real['real_distinct_4a']

    af2_shuf_list = [pd.read_csv(AF2_DIR / "results_shuf640" / f"{d}.summary.csv") for d in sorted(man['DMS_id'].unique())]
    af2_shuf_raw = pd.concat(af2_shuf_list, ignore_index=True)
    af2_shuf_sh = pd.read_csv(AF2_DIR / "results_shuf640/af2_mj_shell_shuf640.csv")[['DMS_id', 'res', 'mutation', 'step', 'mj_site', 'mj_shell', 'mj_total']]
    af2_shuf = af2_shuf_raw.merge(af2_shuf_sh, on=['DMS_id', 'res', 'mutation', 'step'], how='left')
    af2_shuf = af2_shuf.merge(
        man[['DMS_id', 'res_0idx', 'mut', 'mutant_id', 'stratum', 'y_exp', 'y_shuf', 'real_distinct_4a', 'shuf_distinct_4a']],
        left_on=['DMS_id', 'res', 'mut'], right_on=['DMS_id', 'res_0idx', 'mut'], how='inner', suffixes=('_csv', '')
    )
    af2_shuf['y_target'] = af2_shuf['y_shuf']
    af2_shuf['condition'] = 'shuf'
    af2_shuf['map_type'] = af2_shuf['step'].str.replace('_shuf', '', regex=False)
    af2_shuf['is_real'] = 0.0
    af2_shuf['is_distinct_4a'] = af2_shuf['shuf_distinct_4a']

    assert len(af2_real) == 1280, f"Expected 1280 real AF2 rows, got {len(af2_real)}"
    assert len(af2_shuf) == 1280, f"Expected 1280 shuf AF2 rows, got {len(af2_shuf)}"
    af2 = pd.concat([af2_real, af2_shuf], ignore_index=True)
    af2['is_step4a'] = (af2['map_type'] == 'step4a').astype(float)
    af2.to_csv(OUT_DIR / "merged_640_af2.csv", index=False)
    print(f"AF2 merged: {len(af2)} rows")

    # ---- 3. Paired summary table (Part C items 1, 2, 3-raw, 4-raw) ----
    sum_rows = []
    for cond in ('real', 'shuf'):
        mc = mumi[mumi['condition'] == cond]
        ac = af2[af2['condition'] == cond]
        for mtype in ('step3', 'step4a'):
            for st in ('min1', 'min2'):
                sum_rows.append(summarize_mumi_block(mc[mc['map_type'] == mtype], st, cond, mtype, 'all'))
            sum_rows.append(summarize_af2_block(ac[ac['map_type'] == mtype], cond, mtype, 'all'))
        # Pooled (all 1,280 rows = 640 step3 + 640 step4a)
        for st in ('min1', 'min2'):
            sum_rows.append(summarize_mumi_block(mc, st, cond, 'pooled', 'all'))
        sum_rows.append(summarize_af2_block(ac, cond, 'pooled', 'all'))
        # Pooled deduplicated (keep step3 + distinct step4a only)
        mc_dedup = mc[(mc['map_type'] == 'step3') | mc['is_distinct_4a']]
        ac_dedup = ac[(ac['map_type'] == 'step3') | ac['is_distinct_4a']]
        for st in ('min1', 'min2'):
            sum_rows.append(summarize_mumi_block(mc_dedup, st, cond, 'pooled_dedup', 'distinct_maps'))
        sum_rows.append(summarize_af2_block(ac_dedup, cond, 'pooled_dedup', 'distinct_maps'))

    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(OUT_DIR / "table_paired_summary.csv", index=False)
    print(f"Wrote table_paired_summary.csv ({len(df_sum)} rows)")

    # ---- 4. OLS adjusted models (Part C items 3 & 4) ----
    ols_rows = []
    # MuMi dE_vs_cage at min1 and min2
    for st in ('min1', 'min2'):
        ms = mumi[mumi['stage'] == st]
        for mtype, sub in [
            ('step3', ms[ms['map_type'] == 'step3']),
            ('step4a', ms[ms['map_type'] == 'step4a']),
            ('pooled', ms),
            ('pooled_dedup', ms[(ms['map_type'] == 'step3') | ms['is_distinct_4a']]),
        ]:
            for fe in (False, True):
                res = ols_cluster_and_boot(sub, 'dE_vs_cage', ['n_formed', 'n_broken'], domain_fe=fe)
                res.update(method='MuMi', stage=st, outcome='dE_vs_cage', map_type=mtype, filter='all640')
                ols_rows.append(res)
        # Outlier-excluded sensitivity (matching S10.6: drop clash_muts and extreme_strain_muts)
        clean_muts = set(man['mutant_id']) - clash_muts - extreme_strain_muts
        ms_clean = ms[ms['mutant_id'].isin(clean_muts)]
        for mtype, sub in [
            ('step3', ms_clean[ms_clean['map_type'] == 'step3']),
            ('step4a', ms_clean[ms_clean['map_type'] == 'step4a']),
            ('pooled', ms_clean),
        ]:
            for fe in (False, True):
                res = ols_cluster_and_boot(sub, 'dE_vs_cage', ['n_formed', 'n_broken'], domain_fe=fe)
                res.update(method='MuMi', stage=st, outcome='dE_vs_cage', map_type=mtype, filter='no_outliers')
                ols_rows.append(res)

    # AF2 pLDDT, unreq_flips, rmsd_to_wt
    for outcome in ('plddt', 'unreq_flips', 'rmsd_to_wt'):
        for mtype, sub in [
            ('step3', af2[af2['map_type'] == 'step3']),
            ('step4a', af2[af2['map_type'] == 'step4a']),
            ('pooled', af2),
            ('pooled_dedup', af2[(af2['map_type'] == 'step3') | af2['is_distinct_4a']]),
        ]:
            for fe in (False, True):
                res = ols_cluster_and_boot(sub, outcome, ['n_formed', 'n_broken'], domain_fe=fe)
                res.update(method='AF2', stage='opt', outcome=outcome, map_type=mtype, filter='all640')
                ols_rows.append(res)

    # Also MuMi unreq_flips & rmsd_free adjusted at min1
    ms1 = mumi[mumi['stage'] == 'min1']
    for outcome in ('unreq_flips', 'rmsd_free'):
        for mtype, sub in [('step3', ms1[ms1['map_type'] == 'step3']), ('step4a', ms1[ms1['map_type'] == 'step4a']), ('pooled', ms1)]:
            for fe in (False, True):
                res = ols_cluster_and_boot(sub, outcome, ['n_formed', 'n_broken'], domain_fe=fe)
                res.update(method='MuMi', stage='min1', outcome=outcome, map_type=mtype, filter='all640')
                ols_rows.append(res)

    df_ols = pd.DataFrame(ols_rows)
    df_ols.to_csv(OUT_DIR / "table_ols_adjusted.csv", index=False)
    print(f"Wrote table_ols_adjusted.csv ({len(df_ols)} rows, {time.time()-t0:.1f}s)")

    # ---- 5. Structural pair-level analysis (Part C item 5 + common-ref Table S4) ----
    tasks = [(did, g.to_dict('records')) for did, g in man.groupby('DMS_id')]
    n_workers = min(8, os.cpu_count() or 4)
    all_common, all_nb_pairs, all_nb_unif, all_spill = [], [], [], []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for cr, nbp, nbu, sp in ex.map(process_domain_structures, tasks):
            all_common.extend(cr)
            all_nb_pairs.extend(nbp)
            all_nb_unif.extend(nbu)
            all_spill.extend(sp)

    # 5A. Common-reference summary (for Table S4)
    df_comm = pd.DataFrame(all_common)
    comm_sum = []
    for (method, stage, cond, mtype), g in df_comm.groupby(['method', 'stage', 'condition', 'map_type']):
        comm_sum.append(dict(
            method=method, stage=stage, condition=cond, map_type=mtype, n=len(g),
            n_req=int(g['n_req'].sum()),
            n_req_break=int(g['n_req_break'].sum()), n_req_form=int(g['n_req_form'].sum()),
            abs_sat_frac=round(g['abs_sat'].sum() / g['n_req'].sum(), 4),
            abs_break_sat_frac=round(g['abs_break_sat'].sum() / max(g['n_req_break'].sum(), 1), 4),
            abs_form_sat_frac=round(g['abs_form_sat'].sum() / max(g['n_req_form'].sum(), 1), 4),
            rmsd_xtal_med=round(float(g['rmsd_xtal'].median()), 3),
            unreq_vs_xtal_med=round(float(g['unreq_vs_xtal'].median()), 2),
            unreq_vs_ctrl_med=round(float(g['unreq_vs_ctrl'].median()), 2),
        ))
    pd.DataFrame(comm_sum).to_csv(OUT_DIR / "table_common_ref_summary.csv", index=False)

    # 5B. First-shell unrequested-change enrichment
    enrich_rows = []
    df_nb_unif = pd.DataFrame(all_nb_unif)
    df_nb_pairs = pd.DataFrame(all_nb_pairs, columns=['method', 'stage', 'condition', 'mutant_id', 'w', 'd', 'chosen', 'flipped'])
    df_spill = pd.DataFrame(all_spill, columns=['method', 'stage', 'condition', 'map_type', 'mutant_id', 'w', 'dbin', 'M', 'K', 'F', 'X'])

    # Test 1: Step 4a nb_changed specificity under site-only restraints (matching 72-mutant S4.2 analysis)
    for (method, stage, cond), gu in df_nb_unif.groupby(['method', 'stage', 'condition']):
        # Naive whole-protein uniform null
        obs_nb = int(gu['X_nb'].sum())
        exp_nb = float(gu['exp_nb_uniform'].sum())
        obs_sh = int(gu['X_sh_all'].sum())
        exp_sh = float(gu['exp_sh_uniform'].sum())
        enrich_rows.append(dict(
            analysis='step4a_nb_vs_whole_protein_uniform',
            method=method, stage=stage, map_type='step3', condition=cond,
            stratification='none_whole_protein_uniform',
            n_mutants=len(gu), n_pairs=int(gu['M_all'].sum()), n_target=int(gu['K_nb'].sum()),
            n_flipped=int(gu['F_all'].sum()), obs=obs_nb, exp=round(exp_nb, 2),
            fold=round(obs_nb / exp_nb, 3) if exp_nb > 0 else np.nan,
            sd=np.nan, z=np.nan, p_norm_2s=np.nan, p_norm_1s=np.nan, p_mc_hi=np.nan, p_mc_2s=np.nan,
        ))
        enrich_rows.append(dict(
            analysis='all_first_shell_vs_whole_protein_uniform_distinct4a',
            method=method, stage=stage, map_type='step3', condition=cond,
            stratification='none_whole_protein_uniform',
            n_mutants=len(gu), n_pairs=int(gu['M_all'].sum()), n_target=int(gu['K_sh_all'].sum()),
            n_flipped=int(gu['F_all'].sum()), obs=obs_sh, exp=round(exp_sh, 2),
            fold=round(obs_sh / exp_sh, 3) if exp_sh > 0 else np.nan,
            sd=np.nan, z=np.nan, p_norm_2s=np.nan, p_norm_1s=np.nan, p_mc_hi=np.nan, p_mc_2s=np.nan,
        ))

        # Within candidate first-shell pool (d <= 12 A): various stratifications
        gp = df_nb_pairs[(df_nb_pairs['method'] == method) & (df_nb_pairs['stage'] == stage) & (df_nb_pairs['condition'] == cond)].copy()
        n_mut_p = gp['mutant_id'].nunique()
        for strat_name, b_edges in [
            ('mutant_only', None),
            ('mutant_x_wt_state', 'w_only'),
            ('mutant_x_wt_state_x_1A_bins', [0.0, 5.0, 6.0, 6.7, 7.5, 8.5, 9.5, 10.5, 12.01]),
            ('mutant_x_wt_state_x_coarse_bins', [0.0, 5.5, 6.7, 8.0, 9.5, 12.01]),
            ('mutant_x_wt_state_x_0.5A_bins', list(np.arange(0.0, 12.5, 0.5)) + [12.01]),
        ]:
            if b_edges is None:
                grp_cols = ['mutant_id']
            elif b_edges == 'w_only':
                grp_cols = ['mutant_id', 'w']
            else:
                gp['dbin'] = pd.cut(gp['d'], b_edges)
                grp_cols = ['mutant_id', 'w', 'dbin']
            st_df = gp.groupby(grp_cols, observed=True).agg(
                M=('chosen', 'size'), K=('chosen', 'sum'), F=('flipped', 'sum'),
                X=('chosen', lambda s: int(((s == 1) & (gp.loc[s.index, 'flipped'] == 1)).sum()))
            ).reset_index()
            res = stratified_hypergeom_test(st_df)
            res.update(
                analysis='step4a_nb_within_first_shell_pool',
                method=method, stage=stage, map_type='step3', condition=cond,
                stratification=strat_name, n_mutants=n_mut_p,
            )
            enrich_rows.append(res)

        # Also split WT=1 vs WT=0 raw flip rates in candidate pool
        for w_val in (1, 0):
            gw = gp[gp['w'] == w_val]
            c1 = gw[gw['chosen'] == 1]['flipped']
            c0 = gw[gw['chosen'] == 0]['flipped']
            a, b = int(c1.sum()), int((1 - c1).sum())
            c, d_ = int(c0.sum()), int((1 - c0).sum())
            orr, fp = stats.fisher_exact([[a, b], [c, d_]])
            enrich_rows.append(dict(
                analysis=f'step4a_nb_pool_raw_w{w_val}',
                method=method, stage=stage, map_type='step3', condition=cond,
                stratification=f'pooled_w{w_val}_fisher',
                n_mutants=n_mut_p, n_pairs=len(gw), n_target=len(c1), n_flipped=a + c,
                obs=a, exp=round(len(c1) * (a + c) / max(len(gw), 1), 2),
                fold=round((a / max(len(c1), 1)) / max(c / max(len(c0), 1), 1e-12), 3),
                sd=round(float(orr), 3),  # store OR in sd? better: note in column or separate
                z=round(float(a / max(len(c1), 1) - c / max(len(c0), 1)), 4),
                p_norm_2s=float(fp), p_norm_1s=np.nan, p_mc_hi=np.nan, p_mc_2s=np.nan,
            ))

    # Test 2: General first-shell spillover across ALL 640 mutants (unedited first-shell pairs vs rest of protein)
    for (method, stage, cond, mtype), gs in df_spill.groupby(['method', 'stage', 'condition', 'map_type']):
        # Unstratified within-mutant (all unedited non-site pairs)
        gs_m = gs.groupby('mutant_id', as_index=False)[['M', 'K', 'F', 'X']].sum()
        res_u = stratified_hypergeom_test(gs_m)
        res_u.update(
            analysis='all_first_shell_vs_non_shell_all640',
            method=method, stage=stage, map_type=mtype, condition=cond,
            stratification='mutant_only', n_mutants=len(gs_m),
        )
        enrich_rows.append(res_u)
        # Stratified by (mutant, w)
        gs_mw = gs.groupby(['mutant_id', 'w'], as_index=False)[['M', 'K', 'F', 'X']].sum()
        res_w = stratified_hypergeom_test(gs_mw)
        res_w.update(
            analysis='all_first_shell_vs_non_shell_all640',
            method=method, stage=stage, map_type=mtype, condition=cond,
            stratification='mutant_x_wt_state', n_mutants=gs['mutant_id'].nunique(),
        )
        enrich_rows.append(res_w)
        # Stratified by (mutant, w, 1A distance bin)
        res_wd = stratified_hypergeom_test(gs)
        res_wd.update(
            analysis='all_first_shell_vs_non_shell_all640',
            method=method, stage=stage, map_type=mtype, condition=cond,
            stratification='mutant_x_wt_state_x_1A_bins', n_mutants=gs['mutant_id'].nunique(),
        )
        enrich_rows.append(res_wd)

    df_enr = pd.DataFrame(enrich_rows)
    df_enr.to_csv(OUT_DIR / "table_first_shell_enrichment.csv", index=False)
    print(f"Wrote table_first_shell_enrichment.csv ({len(df_enr)} rows, {time.time()-t0:.1f}s)")

    # ---- 6. Results by stratum (Part C item 6) ----
    strat_rows = []
    for stratum in ('step3_reached', 'step4a_reached', 'step4b_reached'):
        ms = mumi[mumi['stratum'] == stratum]
        afs = af2[af2['stratum'] == stratum]
        for cond in ('real', 'shuf'):
            mc = ms[ms['condition'] == cond]
            ac = afs[afs['condition'] == cond]
            for mtype in ('step3', 'step4a', 'pooled'):
                m_sub = mc if mtype == 'pooled' else mc[mc['map_type'] == mtype]
                a_sub = ac if mtype == 'pooled' else ac[ac['map_type'] == mtype]
                for st in ('min1', 'min2'):
                    r = summarize_mumi_block(m_sub, st, cond, mtype, stratum)
                    r['stratum'] = stratum
                    strat_rows.append(r)
                ra = summarize_af2_block(a_sub, cond, mtype, stratum)
                ra['stratum'] = stratum
                strat_rows.append(ra)
    df_strat = pd.DataFrame(strat_rows)
    df_strat.to_csv(OUT_DIR / "table_by_stratum.csv", index=False)
    print(f"Wrote table_by_stratum.csv ({len(df_strat)} rows)")

    # ---- 7. Per-domain counts and paired metrics (Part C item 6) ----
    dom_rows = []
    for did in sorted(man['DMS_id'].unique()):
        mg = man[man['DMS_id'] == did]
        pdb = mg['pdb'].iloc[0]
        mm1 = mumi[(mumi['DMS_id'] == did) & (mumi['stage'] == 'min1')]
        mm2 = mumi[(mumi['DMS_id'] == did) & (mumi['stage'] == 'min2')]
        afg = af2[af2['DMS_id'] == did]

        row = dict(
            DMS_id=did, pdb=pdb, n_mutants=len(mg),
            n_step3_reached=int((mg['stratum'] == 'step3_reached').sum()),
            n_step4a_reached=int((mg['stratum'] == 'step4a_reached').sum()),
            n_step4b_reached=int((mg['stratum'] == 'step4b_reached').sum()),
            n_real_distinct_4a=int(mg['real_distinct_4a'].sum()),
            n_shuf_distinct_4a=int(mg['shuf_distinct_4a'].sum()),
        )
        for cond in ('real', 'shuf'):
            for mtype in ('step3', 'step4a'):
                g1 = mm1[(mm1['condition'] == cond) & (mm1['map_type'] == mtype)]
                g2 = mm2[(mm2['condition'] == cond) & (mm2['map_type'] == mtype)]
                ga = afg[(afg['condition'] == cond) & (afg['map_type'] == mtype)]
                pfx = f"{cond}_{mtype}"
                row[f"{pfx}_req_sum"] = int((g1['n_broken'] + g1['n_formed']).sum())
                row[f"{pfx}_mumi_needed"] = int(g1['n_needed'].sum())
                row[f"{pfx}_mumi_sat"] = round(g1['edits_made'].sum() / max(g1['n_needed'].sum(), 1), 3)
                row[f"{pfx}_mumi_persist"] = round(g2['persist_pairs'].sum() / max(g1['edits_made'].sum(), 1), 3)
                row[f"{pfx}_mumi_dE_min1_med"] = round(float(g1['dE_vs_cage'].median()), 2)
                row[f"{pfx}_mumi_dE_min2_med"] = round(float(g2['dE_vs_cage'].median()), 2)
                row[f"{pfx}_af2_needed"] = int(ga['n_needed'].sum())
                row[f"{pfx}_af2_sat"] = round(ga['n_newly_sat'].sum() / max(ga['n_needed'].sum(), 1), 3)
                row[f"{pfx}_af2_plddt_med"] = round(float(ga['plddt'].median()), 3)
                row[f"{pfx}_af2_rmsd_med"] = round(float(ga['rmsd_to_wt'].median()), 3)
                row[f"{pfx}_af2_flips_med"] = round(float(ga['unreq_flips'].median()), 1)
        dom_rows.append(row)

    df_dom = pd.DataFrame(dom_rows)
    df_dom.to_csv(OUT_DIR / "table_per_domain.csv", index=False)
    print(f"Wrote table_per_domain.csv ({len(df_dom)} rows)")
    print(f"ALL DONE in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()

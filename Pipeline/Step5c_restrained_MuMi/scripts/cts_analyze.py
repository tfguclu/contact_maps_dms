#!/usr/bin/env python3
"""Readouts for every (system, variant, stage) of the 64-domain K_EDIT=200 constrained MuMi run.

Reconstructs Step 3 / Step 4a target contact maps on the fly from inputs/step4a/<DMS_id>.csv
and inputs/invnet/<DMS_id>.npz.

Readouts per structure (Cb, Ca for Gly; contact = d <= 6.7 A, |i-j| >= 2):
  edits_made / n_needed  edits free does not already satisfy that this structure satisfies
  unreq_flips            contacts differing from free outside the requested edits
  rmsd_free, rmsd_xtal   Ca RMSD to free reference and to crystal
  mj_site                MJ ddG of residue i's contacts vs crystal WT graph
  mj_shell               MJ ddG of residue i + first-shell contacts vs crystal WT graph
  mj_total               MJ ddG of whole-protein contacts vs crystal WT graph
  wall_viol              1/2 k delta^2 over violated walls (Colvars convention, width 1 A)
  persist_pairs/frac     fraction of min1 edits_made pairs still satisfying target at min2
  dE_vs_cage (dE_gbis)   protein-only GBIS potential minus cage of same mutant
  dE_vs_free             protein-only GBIS potential minus free of same mutant

Usage:
  cts_analyze.py --only DMS_ID [--work work] [--results results] [--out results/DMS_ID.analysis.csv]
  cts_analyze.py [--work work] [--results results] [--out results/analysis_all.csv]
"""
import argparse
import csv
import glob
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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
RT, RC = 0.593, 6.7
FORM_WALL, BREAK_WALL, KEEP_WALL, ABSENT_WALL, ABSENT_MAX = 6.5, 7.2, 6.7, 6.7, 9.5


def load_mj():
    rd = list(csv.reader(open(os.path.join(ROOT, 'inputs', 'MIYS990106.csv'))))
    hdr = rd[0][1:]
    raw = {r[0]: {hdr[j]: float(r[j + 1]) for j in range(len(hdr))} for r in rd[1:]}
    return np.array([[raw[x][y] for y in AA] for x in AA], dtype=np.float64)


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


def build_target_map(wt_cmap, res_i, row, variant):
    t = wt_cmap.copy()
    if variant in ('free', 'cage'):
        return t
    if variant == 'step3':
        for j in parse_site_list(row['broken']):
            t[res_i, j] = t[j, res_i] = False
        for j in parse_site_list(row['formed']):
            t[res_i, j] = t[j, res_i] = True
        return t
    if variant == 'step4a':
        for j in parse_site_list(row['broken4']):
            t[res_i, j] = t[j, res_i] = False
        for j in parse_site_list(row['formed4']):
            t[res_i, j] = t[j, res_i] = True
        for u, v, kind in parse_nb_list(row['nb_changed']):
            val = (kind != 'b')
            t[u, v] = t[v, u] = val
        return t
    raise ValueError(variant)


def ca_cb(path, N):
    ca, cb = {}, {}
    for l in open(path):
        if not l.startswith(('ATOM', 'HETATM')):
            continue
        resn, name = l[17:20].strip(), l[12:16].strip()
        if resn not in T3:
            continue
        resid = int(l[22:26])
        if not 1 <= resid <= N:
            continue
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if name == 'CA':
            ca.setdefault(resid, xyz)
            if resn == 'GLY':
                cb.setdefault(resid, xyz)
        elif name == 'CB':
            cb[resid] = xyz
    if len(ca) != N or len(cb) != N:
        return None, None
    return np.array([ca[i] for i in range(1, N + 1)]), np.array([cb[i] for i in range(1, N + 1)])


def cmap_of(cb, sep):
    D = np.linalg.norm(cb[:, None, :] - cb[None, :, :], axis=-1)
    return (D <= RC) & sep, D


def read_constants(path):
    out = {}
    if os.path.exists(path):
        for l in open(path):
            f = l.rstrip('\n').split('\t')
            if len(f) == 5:
                try:
                    out[f[0]] = float(f[4])
                except ValueError:
                    pass
    return out


def kabsch_rmsd(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    dsign = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, dsign]) @ U.T
    return float(np.sqrt((((P - pc) @ R.T - (Q - qc)) ** 2).sum(1).mean()))


def wall_violation(D, groups):
    e = 0.0
    for _, idx, side, wall, k in groups:
        if len(idx[0]) == 0:
            continue
        d = D[idx]
        v = np.maximum(d - wall, 0.0) if side == 'upper' else np.maximum(wall - d, 0.0)
        e += float(0.5 * k * (v ** 2).sum())
    return round(e, 3)


def analyze_domain(did, work_dir, results_dir, MJ):
    dom_dir = os.path.join(work_dir, did)
    if not os.path.isdir(dom_dir):
        return pd.DataFrame()
    pdb_id = did.split('_')[-1]
    Z = np.load(os.path.join(ROOT, 'inputs', 'invnet', did + '.npz'))
    Dx, seq_idx = Z['D'], Z['seq']
    N = len(seq_idx)
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
    wt_cmap = (Dx <= RC) & sep
    iu = np.triu_indices(N, k=2)
    I, J = iu
    w_u, dx_u = wt_cmap[iu], Dx[iu]
    xtal_ca, _ = ca_cb(os.path.join(ROOT, 'inputs', 'pdb', did + '.pdb'), N)
    e_tot_wt = float(MJ[seq_idx[I], seq_idx[J]][w_u].sum())

    # Precompute first-shell pair masks per residue i
    shell_masks = {}
    for i in range(N):
        sh = set(np.where((Dx[i] <= RC) & (np.abs(np.arange(N) - i) >= 2))[0])
        shell_masks[i] = (I == i) | (J == i) | np.array([(u in sh and v in sh) for u, v in zip(I, J)])

    df4 = pd.read_csv(os.path.join(ROOT, 'inputs', 'step4a', did + '.csv'))
    sys_entries = [('protein_wt', 'wt', None)]
    for row in df4.to_dict('records'):
        sys_name = f"protein_res{int(row['res']) + 1}_{AA1to3[row['mut']]}_mutated"
        sys_entries.append((sys_name, 'mut', row))

    rows = []
    for system, kind, mrow in sys_entries:
        sysdir = os.path.join(dom_dir, system)
        if not os.path.isdir(sysdir):
            continue
        res_i = int(mrow['res']) if kind == 'mut' else -1
        mut_idx = seq_idx.copy()
        if res_i >= 0:
            mut_idx[res_i] = AA.index(mrow['mut'])
            e_site_wt = float(MJ[seq_idx[res_i], seq_idx[wt_cmap[res_i]]].sum())
            sh_mask = shell_masks[res_i]
            e_sh_wt = float(MJ[seq_idx[I[sh_mask]], seq_idx[J[sh_mask]]][w_u[sh_mask]].sum())
        else:
            e_site_wt, sh_mask, e_sh_wt = 0.0, None, 0.0

        # Load free reference per (k_edit, stage)
        ref = {}
        for fk in sorted(glob.glob(os.path.join(sysdir, 'runs', 'free', 'k[0-9][0-9][0-9]'))):
            kf = int(os.path.basename(fk)[1:])
            for stage in ('min1', 'min2'):
                p = os.path.join(fk, f'{stage}_protein.pdb')
                if os.path.exists(p):
                    c, b = ca_cb(p, N)
                    if c is not None:
                        Ab, _ = cmap_of(b, sep)
                        ref[(kf, stage)] = dict(ca=c, cb=b, A=Ab)

        variants = ('free', 'cage') if kind == 'wt' else ('free', 'cage', 'step3', 'step4a')
        for v in variants:
            kdirs = sorted(glob.glob(os.path.join(sysdir, 'runs', v, 'k[0-9][0-9][0-9]')))
            if not kdirs:
                continue
            target = build_target_map(wt_cmap, res_i, mrow, v)
            t_u = target[iu]
            n_broken = int((w_u & ~t_u).sum())
            n_formed = int((~w_u & t_u).sum())
            if v == 'free':
                t_score, reached = np.nan, True
            elif v == 'cage':
                t_score = float(mrow['s2']) if kind == 'mut' else 0.0
                reached = True
            elif v == 'step3':
                t_score, reached = float(mrow['s3']), bool(mrow['reached'])
            else:
                t_score, reached = float(mrow['s4']), bool(mrow['reached4'])

            base_groups = [
                ('form',   (I[~w_u & t_u], J[~w_u & t_u]), 'upper', FORM_WALL),
                ('break',  (I[w_u & ~t_u], J[w_u & ~t_u]), 'lower', BREAK_WALL),
                ('keep',   (I[w_u & t_u],  J[w_u & t_u]),  'upper', KEEP_WALL),
                ('absent', (I[~w_u & ~t_u & (dx_u <= ABSENT_MAX)], J[~w_u & ~t_u & (dx_u <= ABSENT_MAX)]),
                 'lower', ABSENT_WALL),
            ]
            edited = np.zeros((N, N), dtype=bool)
            edited[iu] = (w_u != t_u)
            edited |= edited.T

            for kdir in kdirs:
                k_edit = int(os.path.basename(kdir)[1:])
                ks = read_constants(os.path.join(kdir, 'restraints.summary'))
                gw = [(g, idx, side, wl, ks.get(g, float(k_edit) if g in ('form', 'break') else 2.0))
                      for g, idx, side, wl in base_groups]

                made_pairs, sat = {}, {}
                staged = []
                for stage in ('min1', 'min2'):
                    p = os.path.join(kdir, f'{stage}_protein.pdb')
                    if not os.path.exists(p):
                        continue
                    c, b = ca_cb(p, N)
                    if c is None:
                        continue
                    Ab, D = cmap_of(b, sep)
                    r = dict(
                        system=system, did=did, pdb=pdb_id, kind=kind, res0=res_i,
                        mutation=(f"{mrow['wt']}{res_i + 1}{mrow['mut']}" if kind == 'mut' else ''),
                        variant=v, k_edit=k_edit, stage=stage,
                        y_exp=(float(mrow['y']) if kind == 'mut' else np.nan),
                        s2=(float(mrow['s2']) if kind == 'mut' else np.nan),
                        target_score=t_score, reached=reached,
                        n_broken=n_broken, n_formed=n_formed,
                        rmsd_xtal=(round(kabsch_rmsd(c, xtal_ca), 3) if xtal_ca is not None else np.nan),
                        rmsd_free=np.nan, n_needed=np.nan, edits_made=np.nan, unreq_flips=np.nan,
                        wall_viol=wall_violation(D, gw),
                        mj_site=np.nan, mj_shell=np.nan,
                        mj_total=round(float(RT * (MJ[mut_idx[I], mut_idx[J]][Ab[iu]].sum() - e_tot_wt)), 3),
                        persist_pairs=np.nan, persist_frac=np.nan,
                    )
                    if (k_edit, stage) in ref:
                        R = ref[(k_edit, stage)]
                        r['rmsd_free'] = round(kabsch_rmsd(c, R['ca']), 3)
                        needed = edited & (R['A'] != target)
                        made = needed & (Ab == target)
                        r['n_needed'] = int(needed[iu].sum())
                        r['edits_made'] = int(made[iu].sum())
                        r['unreq_flips'] = int(((Ab != R['A']) & ~edited)[iu].sum())
                        made_pairs[stage] = set(zip(*np.where(np.triu(made, 2))))
                    sat[stage] = set(zip(*np.where(np.triu(edited & (Ab == target), 2))))
                    if res_i >= 0:
                        r['mj_site'] = round(float(RT * (MJ[mut_idx[res_i], seq_idx[Ab[res_i]]].sum() - e_site_wt)), 3)
                        e_sh_mut = float(MJ[mut_idx[I[sh_mask]], mut_idx[J[sh_mask]]][Ab[iu][sh_mask]].sum())
                        r['mj_shell'] = round(float(RT * (e_sh_mut - e_sh_wt)), 3)
                    staged.append(r)

                if 'min1' in made_pairs and 'min2' in sat:
                    keptn = len(made_pairs['min1'] & sat['min2'])
                    for r in staged:
                        if r['stage'] == 'min2':
                            r['persist_pairs'] = keptn
                            r['persist_frac'] = round(keptn / len(made_pairs['min1']), 3) if made_pairs['min1'] else np.nan
                rows.extend(staged)

    A_ = pd.DataFrame(rows)
    st_path = os.path.join(results_dir, f'{did}.status.tsv')
    if not A_.empty and os.path.exists(st_path):
        st = pd.read_csv(st_path, sep='\t')
        sp = st[['system', 'variant', 'k_edit', 'status', 'min1_POTENTIAL', 'min2_POTENTIAL']].copy()
        sp = sp[sp.status == 'ok'].drop(columns='status')
        sp = sp.drop_duplicates(['system', 'variant', 'k_edit'], keep='last')
        sp['k_edit'] = pd.to_numeric(sp.k_edit, errors='coerce')
        for c in ('min1_POTENTIAL', 'min2_POTENTIAL'):
            sp[c] = pd.to_numeric(sp[c], errors='coerce')
        sp = sp.dropna(subset=['k_edit'])
        sp['k_edit'] = sp.k_edit.astype('Int64')
        long = sp.melt(id_vars=['system', 'variant', 'k_edit'], var_name='stage', value_name='gbis')
        long['stage'] = long.stage.str.replace('_POTENTIAL', '', regex=False)
        A_['k_edit'] = pd.to_numeric(A_.k_edit, errors='coerce').astype('Int64')
        A_ = A_.merge(long, on=['system', 'variant', 'k_edit', 'stage'], how='left')
        for b in ('free', 'cage'):
            base = (A_[A_.variant == b][['system', 'stage', 'k_edit', 'gbis']]
                    .drop_duplicates(['system', 'stage', 'k_edit'])
                    .rename(columns={'gbis': f'gbis_{b}'}))
            A_ = A_.merge(base, on=['system', 'stage', 'k_edit'], how='left')
            A_[f'dE_vs_{b}'] = (A_.gbis - A_[f'gbis_{b}']).round(3)
        A_['dE_gbis'] = A_['dE_vs_cage']
    return A_


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default=None, help='analyze a single DMS_id')
    ap.add_argument('--work', default=os.path.join(ROOT, 'work'))
    ap.add_argument('--results', default=os.path.join(ROOT, 'results'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()

    MJ = load_mj()
    if a.only:
        dids = [a.only]
        out_path = a.out or os.path.join(a.results, f'{a.only}.analysis.csv')
    else:
        dids = [l.strip() for l in open(os.path.join(ROOT, 'inputs', 'domains.txt')) if l.strip()]
        out_path = a.out or os.path.join(a.results, 'analysis_all.csv')

    dfs = [analyze_domain(d, a.work, a.results, MJ) for d in dids]
    dfs = [d for d in dfs if not d.empty]
    A_ = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    tmp_path = out_path + '.part'
    A_.to_csv(tmp_path, index=False)
    os.replace(tmp_path, out_path)
    n_sys = A_.groupby(['did', 'system']).ngroups if len(A_) else 0
    print(f'{out_path}: {len(A_)} rows, {n_sys} systems')
    if len(A_):
        m = A_[(A_.kind == 'mut') & (A_.variant != 'free') & (A_.stage == 'min1')]
        if len(m):
            summary = []
            for (v, k), g in m.groupby(['variant', 'k_edit']):
                dE_med = g['dE_gbis'].median() if 'dE_gbis' in g.columns else np.nan
                summary.append(dict(
                    variant=v, k_edit=k, n=len(g),
                    sat=round(g.edits_made.sum() / max(g.n_needed.sum(), 1), 3),
                    flips=round(g.unreq_flips.median(), 1),
                    rmsd_free=round(g.rmsd_free.median(), 3),
                    dE=round(dE_med, 2) if pd.notna(dE_med) else np.nan,
                ))
            print(pd.DataFrame(summary).to_string(index=False))


if __name__ == '__main__':
    main()

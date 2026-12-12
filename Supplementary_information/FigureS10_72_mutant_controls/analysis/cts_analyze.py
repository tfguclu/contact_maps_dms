#!/usr/bin/env python3
"""Readouts for every (system, variant, stage). Mirrors the AF2 scan's definitions so the two methods are
scored the same way.

Per structure (Cb, Ca for Gly; contact = d <= 6.7 A, |i-j| >= 2):
  edits_made / n_needed  edits that the free reference of the SAME mutant does not already satisfy, and that
                         this structure does  (the free reference is the control, as in the AF2 pilot)
  unreq_flips            contacts differing from the free reference outside the requested edits
  rmsd_free, rmsd_xtal   Ca RMSD to the free reference and to the crystal
  mj_site, mj_total      MJ ddG read back from the structure against the crystal WT graph, directly comparable
                         to target_score (for step4a only mj_total is comparable: the target carries shell terms)
  dE_vs_cage             protein-only GBIS potential minus the 'cage' run of the same mutant (identical
                         keep/absent walls, no edit walls) = the price of the edits alone, in kcal/mol.
                         Reported as dE_gbis. dE_vs_free is the same against the unrestrained run.
  wall_viol              1/2 k delta^2 over violated walls (Colvars convention at width 1 A); 0 = all
                         satisfied. A geometry score: at min2 and for 'free' the walls are not in force.

Stages: min1 (walls on) and min2 (walls released), repeated at each rung of the K_EDIT ramp (k010/k050/k200;
'free' and 'cage' carry no edit walls and live under k000).
  persist_frac           of the pairs satisfied at min1, the fraction of THOSE SAME pairs still satisfying the
                         target in the released min2 structure (tested directly, with no free-control filter)
Usage: cts_analyze.py [--work work] [--results results] [--out results/analysis.csv]
"""
import argparse, csv, glob, os
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AA = "ARNDCQEGHILKMFPSTWYV"
T3 = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', HSD='H', HSE='H',
          HSP='H', ILE='I', LEU='L', LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V')
RT, RC = 0.593, 6.7
FORM_WALL, BREAK_WALL, KEEP_WALL, ABSENT_WALL, ABSENT_MAX = 6.5, 7.2, 6.7, 6.7, 9.5

ap = argparse.ArgumentParser()
ap.add_argument('--work', default=os.path.join(ROOT, 'work'))
ap.add_argument('--results', default=os.path.join(ROOT, 'results'))
ap.add_argument('--out', default=os.path.join(ROOT, 'results', 'analysis.csv'))
a = ap.parse_args()

def load_mj():
    rd = list(csv.reader(open(os.path.join(ROOT, 'inputs', 'MIYS990106.csv'))))
    hdr = rd[0][1:]
    raw = {r[0]: {hdr[j]: float(r[j + 1]) for j in range(len(hdr))} for r in rd[1:]}
    return np.array([[raw[x][y] for y in AA] for x in AA], dtype=np.float64)
MJ = load_mj()

def ca_cb(path, N):
    """Ca and Cb (Ca for Gly) of residues 1..N, in residue order."""
    ca, cb = {}, {}
    for l in open(path):
        if not l.startswith(('ATOM', 'HETATM')):
            continue
        resn, name, resid = l[17:20].strip(), l[12:16].strip(), int(l[22:26])
        if resn not in T3 or not 1 <= resid <= N:
            continue
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if name == 'CA':
            ca.setdefault(resid, xyz)
            if resn == 'GLY': cb.setdefault(resid, xyz)
        elif name == 'CB':
            cb[resid] = xyz
    if len(ca) != N or len(cb) != N:
        return None, None
    return (np.array([ca[i] for i in range(1, N + 1)]), np.array([cb[i] for i in range(1, N + 1)]))

def cmap_of(cb, N, sep):
    D = np.linalg.norm(cb[:, None, :] - cb[None, :, :], axis=-1)
    return ((D <= RC) & sep).astype(np.uint8), D

def read_constants(path):
    """Force constants actually used, from the variant's restraints.summary."""
    out = {}
    if os.path.exists(path):
        for l in open(path):
            f = l.rstrip('\n').split('\t')
            if len(f) == 5:
                try: out[f[0]] = float(f[4])
                except ValueError: pass
    return out


def kabsch_rmsd(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    dsign = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, dsign]) @ U.T
    return float(np.sqrt((((P - pc) @ R.T - (Q - qc)) ** 2).sum(1).mean()))

def wall_violation(D, groups):
    """Sum of 1/2 k delta^2 over violated walls, the Colvars convention at width = 1 A.

    This is a geometry score, not the energy Colvars applied: at min2 and for 'free' the walls are not in
    force at all, and it is reported there to show how far the released structure drifts from the target."""
    e = 0.0
    for g, idx, side, wall, k in groups:
        if len(idx[0]) == 0: continue
        d = D[idx]
        v = np.maximum(d - wall, 0) if side == 'upper' else np.maximum(wall - d, 0)
        e += float(0.5 * k * (v ** 2).sum())
    return round(e, 3)

S = pd.read_csv(os.path.join(ROOT, 'inputs', 'systems.csv')).set_index('system')
V = pd.read_csv(os.path.join(ROOT, 'inputs', 'variants.csv'))
status = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(os.path.join(a.results, '*.status.tsv'))],
                   ignore_index=True) if glob.glob(os.path.join(a.results, '*.status.tsv')) else pd.DataFrame()

rows = []
for system, srow in S.iterrows():
    sysdir = os.path.join(a.work, srow.pdb, system)
    if not os.path.isdir(sysdir):
        continue
    N = int(srow.N)
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
    Z = np.load(os.path.join(ROOT, 'inputs', 'invnet', srow.did + '.npz'))
    Dx, seq_idx = Z['D'], Z['seq']
    wt_cmap = np.load(os.path.join(ROOT, 'inputs', 'wt_cmap', srow.pdb + '.npy')).astype(bool)
    xtal_ca, _xcb = ca_cb(os.path.join(ROOT, 'inputs', 'pdb', srow.did + '.pdb'), N)
    mut_idx = seq_idx.copy()
    res_i = int(srow.res0) if srow.kind == 'mut' else -1
    if res_i >= 0:
        mut_idx[res_i] = AA.index(srow.mut)
    e_site_wt = MJ[seq_idx[res_i], seq_idx[wt_cmap[res_i]]].sum() if res_i >= 0 else 0.0
    iu = np.triu_indices(N, k=2)
    e_tot_wt = MJ[seq_idx[iu[0]], seq_idx[iu[1]]][wt_cmap[iu]].sum()

    # free reference first: it is the control for every other variant of this system
    ref = {}                       # (k_edit, stage) -> free reference at the same rung
    for fk in sorted(glob.glob(os.path.join(sysdir, 'runs', 'free', 'k[0-9][0-9][0-9]'))):
        kf = int(os.path.basename(fk)[1:])
        for stage in ('min1', 'min2'):
            p = os.path.join(fk, f'{stage}_protein.pdb')
            if os.path.exists(p):
                c, b = ca_cb(p, N)
                if c is not None:
                    A, _ = cmap_of(b, N, sep)
                    ref[(kf, stage)] = dict(ca=c, cb=b, A=A.astype(bool))
    for vrow in V[V.system == system].itertuples():
        v = vrow.variant
        target = (np.load(os.path.join(ROOT, 'inputs', str(vrow.map))).astype(bool)
                  if isinstance(vrow.map, str) and vrow.map else wt_cmap)
        w, t = wt_cmap[iu], target[iu]
        d_x = Dx[iu]
        groups = [('form', (iu[0][~w & t], iu[1][~w & t]), 'upper', FORM_WALL, None),
                  ('break', (iu[0][w & ~t], iu[1][w & ~t]), 'lower', BREAK_WALL, None),
                  ('keep', (iu[0][w & t], iu[1][w & t]), 'upper', KEEP_WALL, None),
                  ('absent', (iu[0][~w & ~t & (d_x <= ABSENT_MAX)], iu[1][~w & ~t & (d_x <= ABSENT_MAX)]),
                   'lower', ABSENT_WALL, None)]
        kdirs = sorted(glob.glob(os.path.join(sysdir, 'runs', v, 'k[0-9][0-9][0-9]')))
        for kdir in kdirs:
         k_edit = int(os.path.basename(kdir)[1:])
         ks = read_constants(os.path.join(kdir, 'restraints.summary'))
         gw = [(g, i, s, wl, ks.get(g, float(k_edit) if g in ('form', 'break') else 2.0))
               for g, i, s, wl, _ in groups]
         edited = np.zeros((N, N), bool)
         edited[iu] = (w != t); edited |= edited.T

         made_pairs, sat = {}, {}
         staged = []
         for stage in ('min1', 'min2'):
            p = os.path.join(kdir, f'{stage}_protein.pdb')
            if not os.path.exists(p):
                continue
            c, b = ca_cb(p, N)
            if c is None:
                continue
            A, D = cmap_of(b, N, sep)
            Ab = A.astype(bool)
            r = dict(system=system, pdb=srow.pdb, did=srow.did, kind=srow.kind, mutant=srow.mutant,
                     res0=srow.res0, mutation=(f'{srow.wt}{res_i+1}{srow.mut}' if res_i >= 0 else ''),
                     variant=v, k_edit=k_edit, stage=stage, y_exp=srow.y_exp, s2=srow.s2,
                     target_score=vrow.target_score, reached=vrow.reached,
                     n_broken=vrow.n_broken, n_formed=vrow.n_formed,
                     rmsd_xtal=np.nan, rmsd_free=np.nan, n_needed=np.nan, edits_made=np.nan,
                     unreq_flips=np.nan, wall_viol=wall_violation(D, gw))
            if xtal_ca is not None:
                r['rmsd_xtal'] = round(kabsch_rmsd(c, xtal_ca), 3)
            if (k_edit, stage) in ref:
                R = ref[(k_edit, stage)]
                r['rmsd_free'] = round(kabsch_rmsd(c, R['ca']), 3)
                needed = edited & (R['A'] != target)
                made = needed & (Ab == target)
                r['n_needed'] = int(needed[iu].sum())
                r['edits_made'] = int(made[iu].sum())
                r['unreq_flips'] = int(((Ab != R['A']) & ~edited)[iu].sum())
                made_pairs[stage] = set(zip(*np.where(np.triu(made, 2))))
            # pairs satisfying the target in THIS structure, with no free-control filter
            sat[stage] = set(zip(*np.where(np.triu(edited & (Ab == target), 2))))
            if res_i >= 0:
                r['mj_site'] = round(float(RT * (MJ[mut_idx[res_i], seq_idx[Ab[res_i]]].sum() - e_site_wt)), 3)
            else:
                r['mj_site'] = np.nan
            r['mj_total'] = round(float(RT * (MJ[mut_idx[iu[0]], mut_idx[iu[1]]][Ab[iu]].sum() - e_tot_wt)), 3)
            staged.append(r)
         # persistence: of the pairs satisfied at min1, how many of THOSE SAME pairs are still satisfied at min2
         if 'min1' in made_pairs and 'min2' in sat:
            keptn = len(made_pairs['min1'] & sat['min2'])
            for r in staged:
                if r['stage'] == 'min2':
                    r['persist_pairs'] = keptn
                    r['persist_frac'] = (round(keptn / len(made_pairs['min1']), 3)
                                         if made_pairs['min1'] else np.nan)
         rows.extend(staged)

A_ = pd.DataFrame(rows)
if not A_.empty and not status.empty:
    sp = status[['system', 'variant', 'k_edit', 'status', 'min1_POTENTIAL', 'min2_POTENTIAL']].copy()
    sp = sp[sp.status == 'ok'].drop(columns='status')          # failure rows carry '-' in k_edit
    sp = sp.drop_duplicates(['system', 'variant', 'k_edit'], keep='last')   # stray copied status file
    sp['k_edit'] = pd.to_numeric(sp.k_edit, errors='coerce')
    for c in ('min1_POTENTIAL', 'min2_POTENTIAL'):
        sp[c] = pd.to_numeric(sp[c], errors='coerce')
    sp = sp.dropna(subset=['k_edit'])
    sp['k_edit'] = sp.k_edit.astype(int)
    long = sp.melt(id_vars=['system', 'variant', 'k_edit'], var_name='stage', value_name='gbis')
    long['stage'] = long.stage.str.replace('_POTENTIAL', '', regex=False)
    A_['k_edit'] = pd.to_numeric(A_.k_edit, errors='coerce').astype('Int64')
    long['k_edit'] = long.k_edit.astype('Int64')
    A_ = A_.merge(long, on=['system', 'variant', 'k_edit', 'stage'], how='left')
    for b in ('free', 'cage'):
        base = (A_[A_.variant == b][['system', 'stage', 'k_edit', 'gbis']]
                .drop_duplicates(['system', 'stage', 'k_edit'])
                .rename(columns={'gbis': f'gbis_{b}'}))
        A_ = A_.merge(base, on=['system', 'stage', 'k_edit'], how='left')
        A_[f'dE_vs_{b}'] = (A_.gbis - A_[f'gbis_{b}']).round(3)
    # dE_vs_cage is the price of the edits alone: the cage carries the same keep/absent walls with no edits.
    # dE_vs_free also contains the cost of the cage itself.
    A_['dE_gbis'] = A_['dE_vs_cage']
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
A_.to_csv(a.out, index=False)
print(f'{a.out}: {len(A_)} rows, {A_.system.nunique() if len(A_) else 0} systems')
if len(A_):
    if 'dE_gbis' not in A_.columns:
        A_['dE_gbis'] = np.nan
    m = A_[(A_.variant != 'free') & (A_.stage == 'min1')]
    if len(m):
        print(m.groupby(['variant', 'k_edit']).apply(
            lambda g: pd.Series(dict(n=len(g), edits=g.edits_made.sum() / max(g.n_needed.sum(), 1),
                                     flips=g.unreq_flips.median(), rmsd_free=g.rmsd_free.median(),
                                     dE=g.dE_gbis.median())), include_groups=False).round(3).to_string())

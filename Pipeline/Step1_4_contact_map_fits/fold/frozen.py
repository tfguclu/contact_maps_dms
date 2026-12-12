"""FROZEN folding-DMS pipeline (see fold/TEST_PLAN.md). Single-structure cooperative ensemble.
System: one PDB chain; residues with CA; Q = 2 states (U, N). Contacts: C-beta (CA for Gly) <= 6.7 A,
|i-j| >= 2; backbone links (consecutive residues) always -eps_adj when both ordered, never 'formed'.
Energy: native contact -(eps0 - lam*E_MJ) when both ordered; field h_N = T*s; many-body g(phi)=phi^alpha.
Frozen constants: eps0=0.45, lam=0.8, eps_adj=1.5 (PDZ3 calibration), alpha=1, kappa=0, MJ = MIYS990106.
s bisected (no DMS) to <F> = 0.5 at T = 1. Sampling: 4 replicas (2 folded, 2 unfolded starts), tburn 1000, 12000 frames each.
Mutation energy: physics terms of fold/phys_dms.py (no MJ change), reweighting of WT frames.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, rankdata
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'fold')); sys.path.insert(0, str(ROOT / 'pdz3'))
import coop as C
import multibasin as MB

AA = 'ARNDCQEGHILKMFPSTWYV'
THREE = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L',
             LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V', MSE='M')
VOL = dict(A=88.6, R=173.4, N=114.1, D=111.1, C=108.5, Q=143.8, E=138.4, G=60.1, H=153.2, I=166.7,
           L=166.7, K=168.6, M=162.9, F=189.9, P=112.7, S=89.0, T=116.1, W=227.8, Y=193.6, V=140.0)
PI = dict(A=0.31, R=-1.01, N=-0.60, D=-0.77, C=1.54, Q=-0.22, E=-0.64, G=0.00, H=0.13, I=1.80,
          L=1.70, K=-0.99, M=1.23, F=1.79, P=0.72, S=-0.04, T=0.26, W=2.25, Y=0.96, V=1.22)
KT = 1.69
FROZEN = dict(eps0=0.45, lam=0.8, eps_adj=1.5, alpha=1.0, kappa=0.0, cut=6.7, nrep=4, tburn=1000.0, nsamp=12000)
E_MJ = MB.potential('MIYS990106')

def read_pdb(path, chain=None):
    """First model; returns chain id, list of (resnum, aa, {atom: xyz})."""
    res = {}; order = []; ch_seen = None
    for l in open(path):
        if l.startswith('ENDMDL'): break
        if not l.startswith(('ATOM', 'HETATM')): continue
        rn = l[17:20]; ch = l[21]; alt = l[16]
        if rn not in THREE or alt not in (' ', 'A'): continue
        if chain is None: chain = ch
        if ch != chain: continue
        key = (int(l[22:26]), l[26])
        if key not in res: res[key] = (THREE[rn], {}); order.append(key)
        res[key][1][l[12:16].strip()] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    out = [(k[0], res[k][0], res[k][1]) for k in order if 'CA' in res[k][1]]
    return chain, out

class System:
    def __init__(self, residues):
        self.N, self.Q = len(residues), 2
        self.resnum = [r[0] for r in residues]; self.seq_str = ''.join(r[1] for r in residues)
        self.wt_seq = np.array([AA.index(a) for a in self.seq_str], np.int32)
        cb = np.array([r[2].get('CB', r[2]['CA']) for r in residues]); self.atoms = [r[2] for r in residues]
        d = np.linalg.norm(cb[:, None] - cb[None], axis=-1); self.dists = {1: d}
        und = set()
        for i in range(self.N):
            for j in range(i + 1, self.N):
                if j == i + 1 or d[i, j] <= FROZEN['cut']: und.add((i, j))
        self.adj = {(i, i + 1) for i in range(self.N - 1)}
        self.maps = {1: {e for e in und if e not in self.adj}}
        nb = [[] for _ in range(self.N)]
        for (i, j) in und: nb[i].append(j); nb[j].append(i)
        off = [0]; idx = []; eu = []
        for i in range(self.N):
            for j in sorted(nb[i]): idx.append(j); eu.append(i)
            off.append(len(idx))
        self.graph = dict(nbr_off=np.array(off, np.int32), nbr_idx=np.array(idx, np.int32))
        self.edge_u, self.edge_v = np.array(eu), np.array(idx)
        self.e_is_adj = np.array([(min(a, b), max(a, b)) in self.adj for a, b in zip(eu, idx)])
        self.e_in_m = {1: np.array([(min(a, b), max(a, b)) in self.maps[1] for a, b in zip(eu, idx)])}
        self.burial = (d <= 10).sum(1) - 1.0
    def build(self, s_val, T=1.0):
        W = np.zeros((len(self.edge_u), 2, 2))
        e = E_MJ[self.wt_seq[self.edge_u], self.wt_seq[self.edge_v]]
        W[:, 1, 1] = np.where(self.e_is_adj, -FROZEN['eps_adj'], np.where(self.e_in_m[1], -(FROZEN['eps0'] - FROZEN['lam'] * e), 0.0))
        h = np.zeros((self.N, 2)); h[:, 1] = T * s_val
        return C.Model(self, W, h, 1.0 / T, FROZEN['alpha'], FROZEN['kappa'])
    def phi_angles(self):
        out = np.full(self.N, np.nan)
        for k in range(1, self.N):
            a0, a1 = self.atoms[k - 1], self.atoms[k]
            if self.resnum[k] - self.resnum[k - 1] == 1 and all(x in a0 for x in ['C']) and all(x in a1 for x in ['N', 'CA', 'C']):
                p0, p1, p2, p3 = a0['C'], a1['N'], a1['CA'], a1['C']
                b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2; b1 = b1 / np.linalg.norm(b1)
                v = b0 - b0.dot(b1) * b1; w = b2 - b2.dot(b1) * b1
                out[k] = np.degrees(np.arctan2(np.cross(b1, v).dot(w), v.dot(w)))
        return out

def pt_sample(sysm, s_ladder, nframes, chunk=5, tburn=200.0, seed=0):
    """Parallel tempering over the ordering field s (E = E_rest + s*N_ordered at T=1, so swap acceptance
    min(1, exp[(s_a - s_b)(N_a - N_b)])). Returns frames per rung (list of arrays) and swap acceptance."""
    r = np.random.default_rng(seed); K = len(s_ladder)
    models = [sysm.build(sv) for sv in s_ladder]
    q = [np.ones(sysm.N, np.int64) if k < K // 2 else np.zeros(sysm.N, np.int64) for k in range(K)]
    for k in range(K): q[k] = C.run(q[k], tburn, 1.0, 1, seed + k, *models[k].args())[-1].astype(np.int64)
    frames = [[] for _ in range(K)]; acc = np.zeros(K - 1); tri = np.zeros(K - 1); it = 0
    while len(frames[0]) * chunk < nframes:
        for k in range(K):
            out = C.run(q[k], 0.0, 1.0, chunk, int(seed + 1000 + it * K + k), *models[k].args())
            frames[k].append(out); q[k] = out[-1].astype(np.int64)
        for a in range((it % 2), K - 1, 2):
            b = a + 1; Na, Nb = (q[a] >= 1).sum(), (q[b] >= 1).sum(); tri[a] += 1
            if r.random() < np.exp(min(0.0, (s_ladder[a] - s_ladder[b]) * (Na - Nb))):
                q[a], q[b] = q[b], q[a]; acc[a] += 1
        it += 1
    return [np.vstack(f)[:nframes] for f in frames], acc / np.maximum(tri, 1)

def bisect_s(sysm, target=0.5, lo=-4.0, hi=6.0, it=12):
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        F = (np.vstack(C.sample(sysm.build(mid), nrep=2, tburn=300.0, nsamp=1500, seed=11)) >= 1).mean(1).mean()
        lo, hi = (mid, hi) if F > target else (lo, mid)
    return 0.5 * (lo + hi)

def partial(x, y, c):
    Cm = np.column_stack([rankdata(v) for v in np.atleast_2d(np.asarray(c).T)])
    A = np.column_stack([np.ones(len(x)), Cm])
    rx = rankdata(x) - A @ np.linalg.lstsq(A, rankdata(x), rcond=None)[0]
    ry = rankdata(y) - A @ np.linalg.lstsq(A, rankdata(y), rcond=None)[0]
    return float(np.corrcoef(rx, ry)[0, 1])

def boot_pos(x, y, c, pos, n=1000, seed=0):
    """Bootstrap over positions (all mutants of a resampled position are kept together)."""
    r = np.random.default_rng(seed); up = np.unique(pos); groups = {u: np.flatnonzero(pos == u) for u in up}; out = []
    for _ in range(n):
        ix = np.concatenate([groups[u] for u in r.choice(up, len(up))])
        try: out.append(partial(x[ix], y[ix], c[ix]))
        except Exception: pass
    return np.percentile(out, [2.5, 97.5])

def evaluate(sysm, muts, seed=101):
    """muts: list of (residue index, mutant aa letter, measured ddG destabilising-positive)."""
    # stage 1: coarse PT ladder to locate the midpoint (no DMS)
    s0 = bisect_s(sysm); lad = s0 + np.linspace(-0.6, 0.6, 9)
    Fr1, _ = pt_sample(sysm, lad, 3000, seed=seed)
    Fm = np.array([(f >= 1).mean() for f in Fr1])
    sm = float(np.interp(0.5, Fm[::-1], lad[::-1])) if Fm.max() > 0.5 > Fm.min() else s0
    # stage 2: production PT centred on the midpoint; frames from the centre rung
    lad = sm + np.linspace(-0.6, 0.6, 9)
    Fr2, acc = pt_sample(sysm, lad, FROZEN['nrep'] * FROZEN['nsamp'], seed=seed + 7)
    S = Fr2[4].astype(np.int64); m = sysm.build(sm)
    F = (S >= 1).mean(1); fold = F > 0.5; Nord = (S >= 1).sum(1).astype(float)
    # exact single-histogram reweighting in s to s* where weighted P(folded) = 0.5
    def pfold(ds):
        x = -ds * Nord; x -= x.max(); w = np.exp(x); return (w * fold).sum() / w.sum(), w
    lo, hi = -0.6, 0.6
    for _ in range(40):
        mid = 0.5 * (lo + hi); pf_, _ = pfold(mid)
        lo, hi = (mid, hi) if pf_ > 0.5 else (lo, mid)
    ds = 0.5 * (lo + hi); pf0, w0 = pfold(ds); w0 = w0 / w0.sum()
    half = len(F) // 2
    sw = [float((w0[:half] * fold[:half]).sum() / w0[:half].sum()), float((w0[half:] * fold[half:]).sum() / w0[half:].sum()),
          float(acc.min()), float(acc.mean()), float(1.0 / (w0 ** 2).sum() / len(w0))]
    lnK0 = np.log(pf0 / (1 - pf0))
    eu, ev = sysm.edge_u, sysm.edge_v
    qa, qb = S[:, eu], S[:, ev]
    formed = (qa == qb) & (qa >= 1) & m.inm[np.arange(len(eu))[None, :], qa]
    n = np.zeros((len(S), sysm.N)); np.add.at(n.T, eu, formed.T.astype(float))
    phi_t = n / m.dm[np.arange(sysm.N)[None, :], S]; ordered = S >= 1
    bur = sysm.burial; b = np.clip((bur - bur.min()) / (np.percentile(bur, 95) - bur.min()), 0, 1)
    phid = sysm.phi_angles(); rows = []
    for ri, mu, y in muts:
        wt = sysm.seq_str[ri]; dV = VOL[mu] - VOL[wt]
        Epack = b[ri] * (0.024 * abs(dV) + 1.36 * (PI[wt] - PI[mu]))
        Ebb = 0.0
        if mu == 'P' and not (np.isfinite(phid[ri]) and abs(phid[ri] + 63) <= 30): Ebb += 3.0
        if mu == 'G': Ebb += 1.0
        if wt == 'G' and np.isfinite(phid[ri]) and phid[ri] > 0: Ebb += 2.0
        dE = KT * ordered[:, ri] * (phi_t[:, ri] * Epack + Ebb)
        x = -m.beta * dE; x -= x.max(); w = w0 * np.exp(x); pf = w[fold].sum() / w.sum()
        pf = min(max(pf, 1e-12), 1 - 1e-12)
        rows.append((y, -(np.log(pf / (1 - pf)) - lnK0) / m.beta, Epack + Ebb, ri))
    A = np.array(rows); y = A[:, 0]
    res = dict(N=sysm.N, n_mut=len(A), n_pos=len(np.unique(A[:, 3])), s_mid=sm, F_mean_raw=float(F.mean()), s_star=float(sm + ds),
               pfold_halves_accmin_accmean_essfrac=sw, rho_static=float(spearmanr(A[:, 2], y)[0]), rho_ens=float(spearmanr(A[:, 1], y)[0]),
               gain=partial(A[:, 1], y, A[:, 2]))
    res['gain_ci'] = [float(v) for v in boot_pos(A[:, 1], y, A[:, 2], A[:, 3].astype(int))]
    return res, A

"""Per-residue descriptors of every MuMi mutant vs the MuMi WT of its domain (same definitions as mumi_struct.py):
  dRSA[k]  RSA of residue k, mutant - WT (residue type of each structure for the normalisation)
  dHB[k]   number of H-bonds residue k takes part in, mutant - WT
  dSS[k]   1 if residue k's DSSP state (H/E/C) differs from WT, else 0
  dLDDT[k] per-residue lDDT (mutant vs WT, heavy atoms common to both, residue i's side chain beyond CB excluded) - 1
Writes per_residue/<DMS_id>.npz: res, mut (1-letter), dRSA, dHB, dSS, dLDDT (n_mutants x N), dist (N x N C-beta, WT).
Usage: python3 mumi_perres.py DMS_ID [...]"""
import sys, os, re, tarfile, numpy as np
from mumi_struct import RES, MAXASA, HIS, load, analyse
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'per_residue'); os.makedirs(OUT, exist_ok=True)
A3 = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L', LYS='K', MET='M', PHE='F',
          PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V')
def rsa(T): return np.array([T['sasa'][k] / MAXASA['HIS' if n in HIS else n] for k, n in enumerate(T['rn'])])
def hbcount(T, N):
    c = np.zeros(N)
    for h in T['hb']: c[h[0]] += 1; c[h[2]] += 1 if h[2] != h[0] else 0
    return c
def keymap(T, i):
    k = {}
    for idx in np.flatnonzero(T['el'] != 'H'):
        r = T['res'][idx]
        if r == i and T['nm'][idx] not in ('N', 'CA', 'C', 'O', 'CB', 'OT1', 'OT2'): continue
        k[(r, T['nm'][idx])] = idx
    return k
def perres_lddt(Xr, Xm, rid, N):
    dr = np.linalg.norm(Xr[:, None] - Xr[None], axis=-1); dm = np.linalg.norm(Xm[:, None] - Xm[None], axis=-1)
    m = (dr < 15.0) & (rid[:, None] != rid[None]); sc = sum((np.abs(dr - dm) < t) for t in (0.5, 1, 2, 4)) / 4.0
    pa = np.where(m, sc, 0).sum(1) / np.maximum(m.sum(1), 1)
    return np.array([pa[rid == r].mean() for r in range(N)])
def run(did):
    S = {}
    with tarfile.open(os.path.join(RES, f'{did}.tar.gz'), 'r|gz') as tf:
        for m in tf:
            if m.name.endswith('_min_protein.pdb'): S[os.path.basename(m.name)[:-16]] = tf.extractfile(m).read().decode()
    W = analyse(load(S.pop('protein_wt'))); N = len(W['rn'])
    cb = np.array([W['X'][(W['res'] == r) & np.isin(W['nm'], ['CB'] if W['rn'][r] != 'GLY' else ['CA'])][0] for r in range(N)])
    rW, hW = rsa(W), hbcount(W, N); out = dict(res=[], mut=[], dRSA=[], dHB=[], dSS=[], dLDDT=[])
    for name, txt in S.items():
        g = re.match(r'protein_res(\d+)_([A-Z]+)_mutated', name); i = int(g.group(1)) - 1
        M = analyse(load(txt)); kw, km = keymap(W, i), keymap(M, i); c = sorted(set(kw) & set(km))
        Xr = W['X'][[kw[x] for x in c]]; Xm = M['X'][[km[x] for x in c]]; rid = np.array([x[0] for x in c])
        out['res'].append(i); out['mut'].append(A3[g.group(2)]); out['dRSA'].append(rsa(M) - rW); out['dHB'].append(hbcount(M, N) - hW)
        out['dSS'].append((M['ss'] != W['ss']).astype(np.int8)); out['dLDDT'].append(perres_lddt(Xr, Xm, rid, N) - 1)
    np.savez_compressed(os.path.join(OUT, f'{did}.npz'), **{k: np.array(v) for k, v in out.items()},
                        dist=np.linalg.norm(cb[:, None] - cb[None], axis=-1))
    return len(out['res'])
if __name__ == '__main__':
    for did in sys.argv[1:]:
        if os.path.exists(os.path.join(OUT, f'{did}.npz')): continue
        print(did, run(did), flush=True)

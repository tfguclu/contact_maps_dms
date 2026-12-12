"""Cooperative multibasin Potts model: pairwise Hamiltonian of pdz3/multibasin.py plus
  (1) many-body packing: each formed native contact k=(u,v) is scaled by g(phi_u) g(phi_v),
      g(phi) = phi**alpha, phi_i = formed contacts of i / contacts of i in its current basin map
      (Kaya & Chan 2000 many-body cooperativity; alpha = 0 recovers the pairwise model);
  (2) triangle term: -kappa x number of closed triangles of formed contacts
      (explicit-energy analogue of AlphaFold2 triangle updates; same form as Amendment 8 TriSampler).
A contact is formed when q_u == q_v = m >= 1 and the contact exists in basin m (backbone links excluded).
Dynamics: continuous-time Glauber single-flip kinetics by uniformisation (exact Gillespie with a rate
bound of 1 per move: events ~ Exp(M), M = N(Q-1); a proposed flip fires with prob 1/(1+exp(beta dE))).
Snapshots at fixed time intervals -> exact Boltzmann averages.
"""
import numpy as np
from numba import njit

class Model:
    def __init__(self, s, W_edge, h, beta, alpha, kappa):
        self.N, self.Q = s.N, s.Q
        self.off = s.graph['nbr_off'].astype(np.int64); self.nbr = s.graph['nbr_idx'].astype(np.int64)
        self.W = np.ascontiguousarray(W_edge, np.float64); self.h = np.ascontiguousarray(h, np.float64)
        self.beta, self.alpha, self.kappa = float(beta), float(alpha), float(kappa)
        inm = np.zeros((len(self.nbr), self.Q), np.bool_)
        for m, mask in s.e_in_m.items(): inm[:, m] = mask
        inm[s.e_is_adj.astype(bool), :] = False                 # backbone links never 'formed'
        self.inm = inm
        own = np.repeat(np.arange(self.N), np.diff(self.off))
        dm = np.zeros((self.N, self.Q))
        for m in range(1, self.Q): np.add.at(dm[:, m], own, inm[:, m].astype(float))
        self.dm = np.maximum(dm, 1.0)
        K = -np.ones((self.N, self.N), np.int64)
        for k in range(len(self.nbr)): K[own[k], self.nbr[k]] = k
        self.K = K
    def args(self):
        return (self.N, self.Q, self.off, self.nbr, self.W, self.h, self.inm, self.dm, self.K,
                self.beta, self.alpha, self.kappa)

@njit(cache=True)
def _formed(k, qa, qb, inm):
    return qa == qb and qa >= 1 and inm[k, qa]

@njit(cache=True)
def _nform(a, q, off, nbr, inm):
    c = 0
    for k in range(off[a], off[a + 1]):
        if _formed(k, q[a], q[nbr[k]], inm): c += 1
    return c

@njit(cache=True)
def _g(n, d, alpha):
    if alpha == 0.0: return 1.0
    return (n / d) ** alpha

@njit(cache=True)
def total_energy(q, N, Q, off, nbr, W, h, inm, dm, K, beta, alpha, kappa):
    n = np.zeros(N)
    for a in range(N): n[a] = _nform(a, q, off, nbr, inm)
    E = 0.0
    for a in range(N):
        E += h[a, q[a]]
        for k in range(off[a], off[a + 1]):
            b = nbr[k]
            if b < a: continue
            w = W[k, q[a], q[b]]
            if _formed(k, q[a], q[b], inm):
                w *= _g(n[a], dm[a, q[a]], alpha) * _g(n[b], dm[b, q[b]], alpha)
            E += w
    if kappa != 0.0:
        T = 0
        for a in range(N):
            for k1 in range(off[a], off[a + 1]):
                b = nbr[k1]
                if b <= a or not _formed(k1, q[a], q[b], inm): continue
                for k2 in range(off[a], off[a + 1]):
                    c = nbr[k2]
                    if c <= b or not _formed(k2, q[a], q[c], inm): continue
                    kc = K[b, c]
                    if kc >= 0 and _formed(kc, q[b], q[c], inm): T += 1
        E -= kappa * T
    return E

@njit(cache=True)
def _local(i, q, mark, n, N, Q, off, nbr, W, h, inm, dm, K, beta, alpha, kappa):
    """Energy of every term that can change when residue i flips (S = {i} + neighbours of i)."""
    # fresh formed-counts for S (state q as given); outside S use n (unchanged by a flip of i)
    E = h[i, q[i]]
    for a_ in range(off[i] - 1, off[i + 1]):
        a = i if a_ == off[i] - 1 else nbr[a_]
        na = _nform(a, q, off, nbr, inm)
        for k in range(off[a], off[a + 1]):
            b = nbr[k]
            if mark[b] and b < a: continue                     # count edges inside S once
            if (not mark[b]) and a != i and False: pass
            w = W[k, q[a], q[b]]
            if _formed(k, q[a], q[b], inm):
                nb = _nform(b, q, off, nbr, inm) if mark[b] else n[b]
                w *= _g(na, dm[a, q[a]], alpha) * _g(nb, dm[b, q[b]], alpha)
            E += w
    if kappa != 0.0 and q[i] >= 1:
        T = 0
        for k1 in range(off[i], off[i + 1]):
            b = nbr[k1]
            if not _formed(k1, q[i], q[b], inm): continue
            for k2 in range(k1 + 1, off[i + 1]):
                c = nbr[k2]
                if not _formed(k2, q[i], q[c], inm): continue
                kc = K[b, c]
                if kc >= 0 and _formed(kc, q[b], q[c], inm): T += 1
        E -= kappa * T
    return E

@njit(cache=True)
def dE_flip(i, qn, q, mark, n, N, Q, off, nbr, W, h, inm, dm, K, beta, alpha, kappa):
    mark[i] = True
    for k in range(off[i], off[i + 1]): mark[nbr[k]] = True
    e0 = _local(i, q, mark, n, N, Q, off, nbr, W, h, inm, dm, K, beta, alpha, kappa)
    qo = q[i]; q[i] = qn
    e1 = _local(i, q, mark, n, N, Q, off, nbr, W, h, inm, dm, K, beta, alpha, kappa)
    q[i] = qo
    mark[i] = False
    for k in range(off[i], off[i + 1]): mark[nbr[k]] = False
    return e1 - e0

@njit(cache=True)
def run(q0, tburn, dt, nsamp, seed, N, Q, off, nbr, W, h, inm, dm, K, beta, alpha, kappa):
    np.random.seed(seed)
    q = q0.copy(); mark = np.zeros(N, np.bool_)
    n = np.zeros(N)
    for a in range(N): n[a] = _nform(a, q, off, nbr, inm)
    M = N * (Q - 1); out = np.zeros((nsamp, N), np.uint8)
    t = 0.0; nxt = tburn; s = 0
    while s < nsamp:
        t += -np.log(np.random.random()) / M
        while s < nsamp and t >= nxt:
            out[s] = q; s += 1; nxt += dt
        i = np.random.randint(N); qn = np.random.randint(Q - 1)
        if qn >= q[i]: qn += 1
        d = dE_flip(i, qn, q, mark, n, N, Q, off, nbr, W, h, inm, dm, K, beta, alpha, kappa)
        x = beta * d
        if x > 40: continue
        if np.random.random() < 1.0 / (1.0 + np.exp(x)):
            q[i] = qn
            n[i] = _nform(i, q, off, nbr, inm)
            for k in range(off[i], off[i + 1]):
                b = nbr[k]; n[b] = _nform(b, q, off, nbr, inm)
    return out

def sample(model, nrep=4, tburn=600.0, dt=1.0, nsamp=8000, seed=0):
    S = []
    for r in range(nrep):
        q0 = (np.ones if r % 2 == 0 else np.zeros)(model.N, np.int64)
        S.append(run(q0, tburn, dt, nsamp, seed + r, *model.args()))
    return S

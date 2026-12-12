"""Multi-basin Potts contact-switching Gillespie model and calibration for PSD95-PDZ3.

Scientific Rationale & Literature Basis
-------------------------------------
Earlier PDZ3 lattice-gas modules (ising.py, mj.py) modeled a single native contact map
per crystal structure (ferromagnetic Gō lattice gas: Taketomi, Ueda & Gō 1975). Without
competing structural basins, binding simply stabilizes local native contacts monotonically
with distance from the ligand, producing no conformational reorganization and failing to
explain distal binding sensitivity beyond geometric distance (PDZ3_RESULTS.md).

Here we build a multi-basin residue Potts + ligand lattice-gas model:
  1. Residue states q_i in {0..Q-1}:
       0 = U  (unfolded / locally cracked; Muñoz & Eaton, PNAS 1999; WSME / COREX
               local unfolding; Miyashita, Onuchic & Wolynes, PNAS 2003;
               Whitford et al., J. Mol. Biol. 2007 "switching by cracking")
       1 = A  (apo basin, PDB 5HDY; Raman, White & Ranganathan, Cell 2016)
       2 = B1 (CRIPT-bound basin, PDB 5HEB; Raman et al. 2016)
       3 = B2 (T-2F-bound basin, PDB 5HED; Raman et al. 2016, 4-state mode)
  2. Ligand states L in {0..ML-1}:
       0 = unbound, 1 = CRIPT (cognate to B1), 2 = T-2F (cognate to B2).
       Implements conformational selection / ensemble allostery (Hilser & Thompson,
       PNAS 2007; Motlagh et al., Nature 2014).
  3. Contact geometry & sequence energetics:
       - Cβ–Cβ ≤ 6.7 Å (Cα for Gly): first coordination shell minimum of the radial
         distribution (Atilgan, Akan & Baysal, Biophys. J. 86:85, 2004).
       - Sequence-specific pair potentials: Miyazawa & Jernigan 1999 (Proteins 34:49,
         AAindex3 MIYS990106, water reference retaining hydrophobic transfer), with
         sensitivity options BETM990101 and MIYS990107.
       - Competing basins & domain-wall strain (Okazaki et al., PNAS 103:11844, 2006;
         Itoh & Sasai, PNAS 107:7775, 2010): basin-exclusive contacts break across
         basins (W = 0), while shared contacts incur a cross-basin strain penalty
         proportional to the crystal Cβ distance shift |D_m(i,j) - D_m'(i,j)|.
  4. Sampling:
       Continuous-time rejection-free BKL / Gillespie SSA with Glauber (1963) rates
       compiled in _potts.c. Multi-replica runs always support opposite-basin starts
       (all-A vs all-B1/B2) to verify ergodicity and guard against kinetic trapping.

Reuses PDB/DMS readers from pipeline.py and multi.py without touching those files.
"""
from __future__ import annotations

import ctypes
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import multi as M
import pipeline as P

# First coordination shell cutoff (Å) for Cβ–Cβ contacts (Atilgan, Akan & Baysal 2004).
CUT_CB = 6.7
POT_DIR = P.ROOT / 'data/potentials'

# Standard 20-amino-acid ordering matching AAindex3 CSV files in data/potentials/.
AA = 'ARNDCQEGHILKMFPSTWYV'
AIDX = {a: k for k, a in enumerate(AA)}
THREE = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I',
             LEU='L', LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V')


def potential(pot):
    """Load 20x20 symmetric contact energy matrix (negative = favorable contact)."""
    return pd.read_csv(POT_DIR / f'{pot}.csv', index_col=0).loc[list(AA), list(AA)].values


def chain_seq(code, chain):
    """Extract {pdb_resnum: one_letter_aa} for CA atoms of one chain from PDB file."""
    seq = {}
    for l in open(P.PDB / f'{code}.pdb'):
        if l.startswith('ENDMDL'):
            break
        if l.startswith('ATOM') and l[21] == chain and l[16] in ' A' and l[12:16].strip() == 'CA':
            seq[int(l[22:26])] = THREE.get(l[17:20], 'X')
    return seq


def partner_residues(code, partner):
    """Return [(one_letter_aa, Cb_xyz), ...] for every residue in bound partner chain(s)."""
    out = []
    for c in partner:
        A, sq = M.read_chain(code, c, '')[0], chain_seq(code, c)
        out += [(sq[r], cb_of(a)) for r, a in sorted(A.items()) if 'CA' in a and sq.get(r, 'X') != 'X']
    return out


def cb_of(atoms):
    """Return Cβ coordinates, falling back to Cα for Glycine."""
    return atoms['CB'] if 'CB' in atoms else atoms['CA']


def cb_contacts(cb, res, cut=CUT_CB):
    """Undirected contact set: all Cβ pairs ≤ cut Å plus sequence-adjacent backbone neighbors."""
    d = np.linalg.norm(cb[:, None] - cb[None], axis=-1)
    E = {(i, j) for i in range(len(res)) for j in range(i + 1, len(res)) if d[i, j] <= cut}
    E |= {(i, i + 1) for i in range(len(res) - 1) if res[i + 1] == res[i] + 1}
    return E


OUT = P.OUT.parent / 'multibasin'
OUT.mkdir(exist_ok=True)
_SO = HERE / '_potts.so'
_SRC = HERE / '_potts.c'

# Crystal structures from Raman, White & Ranganathan, Cell 166:468 (2016) series:
# WT apo (5HDY), WT + CRIPT peptide (5HEB), WT + class-switched T-2F peptide (5HED).
BASIN_PDBS = {
    1: ('5HDY', 'A', ''),     # A: apo
    2: ('5HEB', 'A', 'B'),    # B1: CRIPT
    3: ('5HED', 'A', 'B'),    # B2: T-2F
}


def _load_lib():
    """Compile _potts.c -> _potts.so if missing, stale, or wrong arch, then bind ctypes."""
    def _compile():
        subprocess.check_call(['gcc', '-O3', '-shared', '-fPIC', '-o', str(_SO), str(_SRC), '-lm'])

    if not _SO.exists() or _SO.stat().st_mtime < _SRC.stat().st_mtime:
        _compile()
    try:
        lib = ctypes.CDLL(str(_SO))
    except OSError:
        _compile()
        lib = ctypes.CDLL(str(_SO))
    P_i32 = np.ctypeslib.ndpointer(dtype=np.int32, flags='C_CONTIGUOUS')
    P_f64 = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
    P_u8 = np.ctypeslib.ndpointer(dtype=np.uint8, flags='C_CONTIGUOUS')
    c_vp = ctypes.c_void_p

    lib.run_potts.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        P_i32, P_i32, P_f64,
        P_f64, P_f64, P_f64,
        ctypes.c_int, P_i32,
        ctypes.c_double, ctypes.c_double, ctypes.c_long, ctypes.c_uint64, ctypes.c_int,
        P_i32, P_i32,
        P_f64, P_f64, P_f64, P_f64,
        c_vp, c_vp, c_vp,
    ]
    lib.run_potts_traj.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        P_i32, P_i32, P_f64,
        P_f64, P_f64, P_f64,
        ctypes.c_int, P_i32,
        ctypes.c_double, ctypes.c_double, ctypes.c_long, ctypes.c_uint64,
        P_i32, P_i32, P_u8,
    ]
    return lib


LIB = _load_lib()


# ------------------------------------------------------------------ raw C wrappers
def run_potts_c(graph, W_edge, h_res, mu_lig, W_lig, q_init, L_init,
                tburn=200.0, dt=1.0, nsamp=4000, beta=1.0, k_lig=10.0, seed=0,
                target_q=2, compute_pairs=False):
    """Run one continuous-time BKL/Gillespie trajectory via _potts.so.

    Returns accumulated ligand counts, per-residue state occupancies, global
    basin-fraction moments, optional pairwise co-occurrences (for covariances),
    and post-burn-in transition matrices (for cracking & detailed-balance checks).
    """
    N, Q, ML = graph['N'], graph['Q'], len(mu_lig)
    q = np.ascontiguousarray(q_init, dtype=np.int32).copy()
    L_arr = np.array([int(L_init)], dtype=np.int32)

    cnt = np.zeros(ML, dtype=np.float64)
    occ = np.zeros((ML, N, Q), dtype=np.float64)
    f_sum = np.zeros((ML, Q), dtype=np.float64)
    f_sq = np.zeros((ML, Q), dtype=np.float64)
    trans_mat = np.zeros((Q, Q), dtype=np.float64)
    trans_lig = np.zeros((ML, ML), dtype=np.float64)

    if compute_pairs:
        pair_out = np.zeros((ML, N, N), dtype=np.float64)
        pair_ptr = pair_out.ctypes.data_as(ctypes.c_void_p)
    else:
        pair_out = None
        pair_ptr = ctypes.c_void_p(0)

    LIB.run_potts(
        int(N), int(Q), int(ML), float(beta), float(k_lig),
        graph['nbr_off'], graph['nbr_idx'], np.ascontiguousarray(W_edge, dtype=np.float64),
        np.ascontiguousarray(h_res, dtype=np.float64),
        np.ascontiguousarray(mu_lig, dtype=np.float64),
        np.ascontiguousarray(W_lig, dtype=np.float64),
        int(len(graph['site_idx'])), graph['site_idx'],
        float(tburn), float(dt), int(nsamp), int(seed), int(target_q),
        q, L_arr, cnt, occ, f_sum, f_sq, pair_ptr,
        trans_mat.ctypes.data_as(ctypes.c_void_p),
        trans_lig.ctypes.data_as(ctypes.c_void_p),
    )
    return dict(
        cnt=cnt, occ=occ, f_sum=f_sum, f_sq=f_sq, pair_out=pair_out,
        trans_mat=trans_mat, trans_lig=trans_lig, q_end=q, L_end=int(L_arr[0]),
    )


def run_potts_traj_c(graph, W_edge, h_res, mu_lig, W_lig, q_init, L_init,
                     tburn=200.0, dt=1.0, nsamp=4000, beta=1.0, k_lig=10.0, seed=0):
    """Run one trajectory and return full snapshots (nsamp, N+1) uint8 for pathway analysis."""
    N, Q, ML = graph['N'], graph['Q'], len(mu_lig)
    q = np.ascontiguousarray(q_init, dtype=np.int32).copy()
    L_arr = np.array([int(L_init)], dtype=np.int32)
    out = np.zeros((nsamp, N + 1), dtype=np.uint8)
    LIB.run_potts_traj(
        int(N), int(Q), int(ML), float(beta), float(k_lig),
        graph['nbr_off'], graph['nbr_idx'], np.ascontiguousarray(W_edge, dtype=np.float64),
        np.ascontiguousarray(h_res, dtype=np.float64),
        np.ascontiguousarray(mu_lig, dtype=np.float64),
        np.ascontiguousarray(W_lig, dtype=np.float64),
        int(len(graph['site_idx'])), graph['site_idx'],
        float(tburn), float(dt), int(nsamp), int(seed),
        q, L_arr, out,
    )
    return out


# ------------------------------------------------------------------ exact enum (unit tests)
def exact_potts(N, Q, ML, edges, W_dict, h_res, mu_lig, W_lig, beta=1.0, target_q=2):
    """Exact Boltzmann enumeration for small test systems (Q^N * ML <= 60,000).

    Used exclusively by test_multibasin.py (invariants P1 and P2) to verify
    exact detailed balance of the C Gillespie kernel.
    """
    import itertools
    tot_states = (Q ** N) * ML
    assert tot_states <= 60000, f"Too large for exact enum: {tot_states}"
    Qs = np.array(list(itertools.product(range(Q), repeat=N)), dtype=np.int32)
    E_q = np.zeros(len(Qs), dtype=np.float64)
    for i in range(N):
        E_q += h_res[i, Qs[:, i]]
    for (i, j) in edges:
        W = W_dict[(i, j)]
        E_q += W[Qs[:, i], Qs[:, j]]

    E_all = []
    for l in range(ML):
        El = E_q - mu_lig[l]
        for i in range(N):
            El = El + W_lig[i, Qs[:, i], l]
        E_all.append(El)
    E_flat = np.concatenate(E_all)
    Emin = E_flat.min()
    w_blocks = [np.exp(-beta * (El - Emin)) for El in E_all]
    Z = sum(w.sum() for w in w_blocks)

    pL = np.array([w.sum() / Z for w in w_blocks])
    occ = np.zeros((ML, N, Q))
    f_mean = np.zeros((ML, Q))
    pair_t = np.zeros((ML, N, N))
    for l in range(ML):
        p = w_blocks[l] / max(w_blocks[l].sum(), 1e-300)
        for i in range(N):
            for qv in range(Q):
                occ[l, i, qv] = p[Qs[:, i] == qv].sum()
        for qv in range(Q):
            fq = (Qs[:, :] == qv).mean(1)
            f_mean[l, qv] = p @ fq
        T = (Qs == target_q).astype(float)
        pair_t[l] = (T * p[:, None]).T @ T
    return dict(pL=pL, occ=occ, f_mean=f_mean, pair_t=pair_t)


def build_csr_from_edges(N, Q, edges, W_dict, site_idx):
    """Convert undirected edge dict {(i,j): W_QxQ} into symmetric CSR arrays for _potts.c."""
    adj = [[] for _ in range(N)]
    for (i, j) in edges:
        assert i != j
        W = np.asarray(W_dict[(i, j)], dtype=np.float64)
        adj[i].append((j, W))
        adj[j].append((i, W.T.copy()))  # enforce W_ji(b, a) == W_ij(a, b)
    nbr_off = [0]
    nbr_idx = []
    W_list = []
    for i in range(N):
        adj[i].sort(key=lambda x: x[0])
        for j, W in adj[i]:
            nbr_idx.append(j)
            W_list.append(W)
        nbr_off.append(len(nbr_idx))
    W_edge = np.stack(W_list, axis=0) if W_list else np.zeros((0, Q, Q), dtype=np.float64)
    return dict(
        N=N, Q=Q,
        nbr_off=np.array(nbr_off, dtype=np.int32),
        nbr_idx=np.array(nbr_idx, dtype=np.int32),
        site_idx=np.ascontiguousarray(site_idx, dtype=np.int32),
    ), W_edge


# ------------------------------------------------------------------ PDZ3 system
class PDZ3MultiBasin:
    """Multi-basin contact-switching Potts model on PSD95-PDZ3 (residues 299-415).

    Static structural geometry (contact maps, Cβ distance shifts, partner-contact
    lists, and CSR edge topology) is precomputed once in __init__ so per-sequence
    parameter assembly in build_params() takes < 0.1 ms during evolutionary KMC.
    """

    def __init__(self, mode='3state', pot='MIYS990106', cb_cut=CUT_CB):
        assert mode in ('3state', '4state')
        self.mode = mode
        self.pot = pot
        self.Q = 3 if mode == '3state' else 4
        self.ML = 2 if mode == '3state' else 3
        self.cb_cut = cb_cut

        # Common 117 residues present in all 12 Raman et al. (2016) crystal structures (299..415)
        self.res = P.common_residues(P.ALL_SET)
        self.N = len(self.res)
        self.idx = {r: i for i, r in enumerate(self.res)}
        # Faure et al. (2022) DMS construct spans rat PSD95 positions 311..394 (84 positions)
        self.dms_res = list(range(311, 395))
        self.dms_idx = [self.idx[r] for r in self.dms_res]

        self.E_mat = potential(pot)

        # WT sequence from 5HEB chain A (previously verified 0 mismatches vs Faure DMS)
        sq = chain_seq('5HEB', 'A')
        self.wt_seq_str = ''.join(sq[r] for r in self.res)
        self.wt_seq = np.array([AIDX[sq[r]] for r in self.res], dtype=np.int32)

        # Build per-basin Cβ contact maps and pairwise Cβ distance matrices
        self.basins = [1, 2] if mode == '3state' else [1, 2, 3]
        self.maps = {}
        self.dists = {}
        for m in self.basins:
            code, ch, _ = BASIN_PDBS[m]
            cb = R_cbs(code, ch, self.res)
            self.maps[m] = cb_contacts(cb, self.res, cut=cb_cut)
            self.dists[m] = np.linalg.norm(cb[:, None] - cb[None], axis=-1)

        # Sequence-adjacent backbone bonds (i, i+1) are treated as sequence-independent
        # covalent links (PDZ3_PLAN Amendment 5 rationale: chain adjacency is not a
        # side-chain contact and mutations should not alter backbone connectivity).
        self.adj = {(i, i + 1) for i in range(self.N - 1) if self.res[i + 1] == self.res[i] + 1}
        self.all_edges = sorted(set().union(*self.maps.values()) | self.adj)

        # Partner Cβ contacts per ligand: l=1 -> 5HEB CRIPT (NYKQTSV), l=2 -> 5HED T-2F (KNYKQFSV)
        self.lig_contacts = {}
        site_set = set()
        for l in range(1, self.ML):
            m = l + 1
            code, ch, partner = BASIN_PDBS[m]
            cb = R_cbs(code, ch, self.res)
            prt = partner_residues(code, partner)
            prt_aidx = [AIDX[a] for a, _ in prt]
            pcb = np.array([x for _, x in prt]).reshape(-1, 3)
            dd = np.linalg.norm(cb[:, None] - pcb[None], axis=-1)
            lc = {}
            for i in range(self.N):
                hits = np.flatnonzero(dd[i] <= cb_cut)
                if len(hits):
                    lc[i] = np.array([prt_aidx[k] for k in hits], dtype=np.int32)
                    site_set.add(i)
            self.lig_contacts[l] = lc
        self.site_idx = np.array(sorted(site_set), dtype=np.int32)

        # Flatten undirected edges into symmetric CSR directed arrays (edge_u -> edge_v)
        dir_lists = [[] for _ in range(self.N)]
        for (i, j) in self.all_edges:
            dir_lists[i].append((i, j))
            dir_lists[j].append((j, i))
        nbr_off = [0]
        nbr_idx = []
        edge_u = []
        edge_v = []
        for i in range(self.N):
            dir_lists[i].sort(key=lambda x: x[1])
            for u, v in dir_lists[i]:
                nbr_idx.append(v)
                edge_u.append(u)
                edge_v.append(v)
            nbr_off.append(len(nbr_idx))

        self.edge_u = np.array(edge_u, dtype=np.int32)
        self.edge_v = np.array(edge_v, dtype=np.int32)
        self.E2 = len(self.edge_u)
        self.graph = dict(
            N=self.N, Q=self.Q,
            nbr_off=np.ascontiguousarray(nbr_off, dtype=np.int32),
            nbr_idx=np.ascontiguousarray(nbr_idx, dtype=np.int32),
            site_idx=self.site_idx,
        )

        # Precompute per-directed-edge masks and crystal Cβ distance differences |D_m1 - D_m2|
        self.e_is_adj = np.array([(min(u, v), max(u, v)) in self.adj for u, v in zip(edge_u, edge_v)], dtype=bool)
        self.e_in_m = {}
        for m in self.basins:
            mp = self.maps[m]
            self.e_in_m[m] = np.array([(min(u, v), max(u, v)) in mp for u, v in zip(edge_u, edge_v)], dtype=bool)
        self.e_ddist = {}
        for m1 in self.basins:
            for m2 in self.basins:
                if m1 != m2:
                    self.e_ddist[(m1, m2)] = np.abs(
                        self.dists[m1][self.edge_u, self.edge_v] - self.dists[m2][self.edge_u, self.edge_v]
                    )

        # Precompute residue-ligand MJ interaction sums per (ligand, residue, aa_idx)
        self.lig_mj_sum = np.zeros((self.ML, self.N, 20), dtype=np.float64)
        self.lig_n_cnt = np.zeros((self.ML, self.N), dtype=np.float64)
        for l, lc in self.lig_contacts.items():
            for i, p_aidx in lc.items():
                self.lig_mj_sum[l, i, :] = self.E_mat[:, p_aidx].sum(axis=1)
                self.lig_n_cnt[l, i] = float(len(p_aidx))

    def parse_mut(self, mid):
        """Parse Faure mutation ID (e.g. 'G20T' -> rat pos 330) into (res_idx, mut_aidx)."""
        w, k, m = mid[0], int(mid[1:-1]), mid[-1]
        r = k + P.OFFSET
        if r not in self.idx or m not in AIDX or w not in AIDX:
            return None
        return self.idx[r], AIDX[m]

    def mut_seq(self, muts, seq=None):
        """Return mutated integer sequence array after applying [(res_idx, aa_idx) | 'G20T', ...]."""
        sq = self.wt_seq.copy() if seq is None else np.asarray(seq, dtype=np.int32).copy()
        for item in muts:
            if isinstance(item, str):
                p = self.parse_mut(item)
                if p is not None:
                    sq[p[0]] = p[1]
            else:
                sq[item[0]] = item[1]
        return sq

    def build_params(self, seq, params, active_ligands=None, T=None):
        """Vectorized Hamiltonian construction for sequence `seq`.

        Energy terms (units k_B * T_ref, T_ref = 1.0):
          - Same folded basin (q_i = q_j = m >= 1):
              backbone adj: -eps_adj
              in map C_m  : -(eps0 - lam * E_MJ[a_i, a_j])  (E_MJ < 0 => stronger stabilization)
          - Cross-basin (q_i = m1 != q_j = m2, both >= 1):
              backbone adj: -eps_adj + gamma_adj  (chain domain-wall penalty)
              shared C_m1 & C_m2: w_nat + gamma * (0.25 + |D_m1(i,j) - D_m2(i,j)|)
              exclusive contact: 0  (basin-specific contact breaks across domain wall)
          - Unfolded (q = 0): zero interaction energy; h_res[:, 0] = 0.
          - Single-residue field for folded basins m >= 1:
              h_res[:, m] = T_eff * s + b_m  (so T * s acts as an entropic ordering cost
              like Muñoz & Eaton 1999 WSME, keeping fold stability temperature-sensitive).
          - Ligand coupling W_lig[i, m_cog, l]:
              sum_{p in P_l(i)} (-epsL0 + lam_L * E_MJ[a_i, a_p]) on cognate basin m_cog = l + 1.
        """
        seq = np.asarray(seq, dtype=np.int32)
        Q, ML = self.Q, self.ML
        eps0 = float(params['eps0'])
        lam = float(params['lam'])
        lam_L = float(params.get('lam_L', lam))
        gamma = float(params['gamma'])
        gamma_adj = float(params.get('gamma_adj', 0.85 * gamma))
        eps_adj = float(params.get('eps_adj', 1.5))
        epsL0 = float(params.get('epsL0', 0.80))
        alpha_wrong = float(params.get('alpha_wrong', 0.0))
        T_eff = float(params.get('T', 1.0) if T is None else T)
        beta = 1.0 / T_eff

        # Pairwise sequence-specific MJ contact term
        e_ij = self.E_mat[seq[self.edge_u], seq[self.edge_v]]
        w_nat = -(eps0 - lam * e_ij)

        W_edge = np.zeros((self.E2, Q, Q), dtype=np.float64)
        for m1 in self.basins:
            in1 = self.e_in_m[m1]
            w_same = np.where(self.e_is_adj, -eps_adj, np.where(in1, w_nat, 0.0))
            W_edge[:, m1, m1] = w_same
            for m2 in self.basins:
                if m2 <= m1:
                    continue
                both_nb = (~self.e_is_adj) & in1 & self.e_in_m[m2]
                strain = gamma * (0.25 + self.e_ddist[(m1, m2)])
                w_cross = np.where(
                    self.e_is_adj, -eps_adj + gamma_adj,
                    np.where(both_nb, w_nat + strain, 0.0)
                )
                W_edge[:, m1, m2] = w_cross
                W_edge[:, m2, m1] = w_cross

        # Single-site ordering fields (T*s = conformational entropy penalty of ordering residue i)
        h_res = np.zeros((self.N, Q), dtype=np.float64)
        s = float(params['s'])
        b2 = float(params.get('b2', 0.0))
        b3 = float(params.get('b3', 0.0))
        h_res[:, 1] = T_eff * s
        if Q >= 3:
            h_res[:, 2] = T_eff * s + b2
        if Q >= 4:
            h_res[:, 3] = T_eff * s + b3

        # Ligand couplings (conformational selection on cognate basin m_cog = l + 1)
        W_lig = np.zeros((self.N, Q, ML), dtype=np.float64)
        for l in range(1, ML):
            m_cog = l + 1
            w_cog = -epsL0 * self.lig_n_cnt[l] + lam_L * self.lig_mj_sum[l, np.arange(self.N), seq]
            W_lig[:, m_cog, l] = w_cog
            if alpha_wrong != 0.0:
                for m_other in self.basins:
                    if m_other != m_cog:
                        W_lig[:, m_other, l] = alpha_wrong * w_cog

        # Ligand chemical potentials; setting mu_l = -1e6 disables ligand l in single-ligand assays
        mu_lig = np.zeros(ML, dtype=np.float64)
        mu_lig[1] = float(params.get('mu1', -1e6))
        if ML >= 3:
            mu_lig[2] = float(params.get('mu2', -1e6))
        if active_ligands is not None:
            for l in range(1, ML):
                if l not in active_ligands:
                    mu_lig[l] = -1e6

        return W_edge, h_res, mu_lig, W_lig, beta

    def simulate(self, seq, params, active_ligands=None, T=None,
                 nrep=4, tburn=400.0, dt=1.0, nsamp=10000, k_lig=10.0, seed=0,
                 opposite_init=True, compute_pairs=False, target_q=2):
        """Run multi-replica Gillespie simulation with opposite-basin starts to check ergodicity.

        Observables returned:
          - pL: ligand state fractions [P(L=0), P(L=1), ...]
          - f_mean_L, f_mean_all: mean fraction of residues in each state q per ligand / pooled
          - occ_L, occ_all: per-residue state probabilities P(q_i = q | L)
          - fold_frac: 1 - <f_U>
          - H_conf: Shannon entropy of basin occupancy vector f_mean_all
          - crack_frac: share of inter-basin transitions routed via U:
              0.5 * N(A<->U, B1<->U) / (N(A<->B1) + 0.5 * N(A<->U, B1<->U))
            (each A -> U -> B1 cracking event involves two U hops per net A <-> B1 transition)
          - dG_bind: -T * ln(P(L=1) / P(L=0))  (positive = weaker binding)
          - switch_amp: <f_{m_cog} | L=l_act> - <f_{m_cog} | L=0>
          - se_pL, se_f: between-replica standard errors across opposite-basin starts
        """
        W_edge, h_res, mu_lig, W_lig, beta = self.build_params(seq, params, active_ligands, T=T)
        Q, ML = self.Q, self.ML
        eff_target_q = min(target_q, Q - 1)

        reps = []
        for r in range(nrep):
            if opposite_init:
                other_q = 0 if Q == 2 else 2
                q_init = np.full(self.N, 1 if (r % 2 == 0) else other_q, dtype=np.int32)
                if Q >= 4 and r % 3 == 2:
                    q_init[:] = 3
            else:
                q_init = np.ones(self.N, dtype=np.int32)
            L_init = 0
            if active_ligands and (r % 2 == 1):
                L_init = active_ligands[0]
            out = run_potts_c(
                self.graph, W_edge, h_res, mu_lig, W_lig, q_init, L_init,
                tburn=tburn, dt=dt, nsamp=nsamp, beta=beta, k_lig=k_lig,
                seed=seed + 1009 * r + 17, target_q=eff_target_q,
                compute_pairs=compute_pairs,
            )
            reps.append(out)

        cnt = sum(r['cnt'] for r in reps)
        occ = sum(r['occ'] for r in reps)
        f_sum = sum(r['f_sum'] for r in reps)
        f_sq = sum(r['f_sq'] for r in reps)
        trans_mat = sum(r['trans_mat'] for r in reps)
        trans_lig = sum(r['trans_lig'] for r in reps)

        tot_s = max(cnt.sum(), 1.0)
        pL = cnt / tot_s
        rep_pL = np.array([r['cnt'] / max(r['cnt'].sum(), 1.0) for r in reps])
        rep_f_all = np.array([r['f_sum'].sum(0) / max(r['cnt'].sum(), 1.0) for r in reps])
        se_pL = float(np.max(rep_pL.std(0, ddof=1) / np.sqrt(nrep))) if nrep > 1 else 0.0
        se_f = float(np.max(rep_f_all.std(0, ddof=1) / np.sqrt(nrep))) if nrep > 1 else 0.0

        f_mean_L = f_sum / np.maximum(cnt[:, None], 1.0)
        f_mean_all = f_sum.sum(0) / tot_s
        f_var_L = np.maximum(f_sq / np.maximum(cnt[:, None], 1.0) - f_mean_L ** 2, 0.0)
        occ_L = occ / np.maximum(cnt[:, None, None], 1.0)
        occ_all = occ.sum(0) / tot_s

        fold_frac = float(1.0 - f_mean_all[0])
        p_conf = np.clip(f_mean_all / max(f_mean_all.sum(), 1e-12), 1e-12, 1.0)
        H_conf = float(-np.sum(p_conf * np.log(p_conf)))

        tr = trans_mat
        ab_direct = tr[1, 2] + tr[2, 1] if Q >= 3 else 0.0
        u_hops = (tr[1, 0] + tr[0, 1] + tr[2, 0] + tr[0, 2]) if Q >= 3 else (tr[1, 0] + tr[0, 1])
        crack_frac = float(0.5 * u_hops / max(ab_direct + 0.5 * u_hops, 1.0))

        if active_ligands and len(active_ligands) == 1:
            l_act = active_ligands[0]
            c0 = max(cnt[0], 0.5)
            c1 = max(cnt[l_act], 0.5)
            dG_bind = float(-1.0 / beta * np.log(c1 / c0))
            m_cog = min(l_act + 1, Q - 1)
            switch_amp = float(f_mean_L[l_act, m_cog] - f_mean_L[0, m_cog]) if Q >= 3 else 0.0
        else:
            c0 = max(cnt[0], 0.5)
            c1 = max(cnt[1:].sum(), 0.5)
            dG_bind = float(-1.0 / beta * np.log(c1 / c0))
            switch_amp = float(f_mean_L[1, 2] - f_mean_L[0, 2]) if (ML >= 2 and Q >= 3) else 0.0

        res = dict(
            cnt=cnt, pL=pL, f_mean_L=f_mean_L, f_mean_all=f_mean_all, f_var_L=f_var_L,
            occ_L=occ_L, occ_all=occ_all, trans_mat=trans_mat, trans_lig=trans_lig,
            se_pL=se_pL, se_f=se_f, fold_frac=fold_frac, H_conf=H_conf,
            crack_frac=crack_frac, dG_bind=dG_bind, switch_amp=switch_amp,
        )
        if compute_pairs:
            pair_raw = sum(r['pair_out'] for r in reps)
            cov_L = np.zeros((ML, self.N, self.N))
            for l in range(ML):
                if cnt[l] > 0:
                    p_t = occ_L[l, :, eff_target_q]
                    cov_L[l] = pair_raw[l] / cnt[l] - np.outer(p_t, p_t)
            res['cov_L'] = cov_L
        return res

    def eval_sequence(self, seq, params, active_ligands=(1,), T=None,
                      tburn=150.0, dt=1.0, nsamp=4000, k_lig=10.0, seed=0, nrep=2):
        """Fast sequence evaluator (no O(N^2) pair matrix) for evolution and mutant scans."""
        sim_out = self.simulate(
            seq, params, active_ligands=active_ligands, T=T,
            nrep=nrep, tburn=tburn, dt=dt, nsamp=nsamp, k_lig=k_lig, seed=seed,
            opposite_init=(nrep >= 2), compute_pairs=False,
        )
        l_act = active_ligands[0] if active_ligands else 1
        fA_apo = float(sim_out['f_mean_L'][0, 1])
        fB1_apo = float(sim_out['f_mean_L'][0, 2]) if self.Q >= 3 else 0.0
        fB1_holo = float(sim_out['f_mean_L'][l_act, 2]) if (self.Q >= 3 and active_ligands) else 0.0
        p_bound = float(sim_out['pL'][l_act]) if active_ligands else 0.0
        ff = np.clip(sim_out['fold_frac'], 1e-4, 1.0 - 1e-4)
        T_eff = float(params.get('T', 1.0) if T is None else T)
        dG_fold = float(-T_eff * np.log(ff / (1.0 - ff)))
        return dict(
            fold_frac=sim_out['fold_frac'],
            dG_fold=dG_fold,
            p_bound=p_bound,
            dG_bind=sim_out['dG_bind'],
            f_A_apo=fA_apo,
            f_B1_apo=fB1_apo,
            f_B1_holo=fB1_holo,
            f_mean_all=sim_out['f_mean_all'],
            switch_amp=sim_out['switch_amp'],
            H_conf=sim_out['H_conf'],
            crack_frac=sim_out['crack_frac'],
            se_pL=sim_out['se_pL'],
            se_f=sim_out['se_f'],
            trans_mat=sim_out['trans_mat'],
        )


def R_cbs(code, ch, res):
    """Return (N, 3) array of Cβ (Cα for Gly) coordinates for residues `res`."""
    A = M.read_chain(code, ch, '')[0]
    return np.array([cb_of(A[r]) for r in res])


# ------------------------------------------------------------------ calibration
def _bisect(fn, target, lo, hi, decreasing, it=18):
    """Monotone 1D root finder for calibrating global chemical potentials (s, b2, b3, mu)."""
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        above = fn(mid) > target
        if above == decreasing:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _partial_spearman(a, b, c):
    """Rank-based partial correlation corr(a, b | c) controlling for covariate c."""
    Rk = np.column_stack([rankdata(a), rankdata(b), rankdata(c)])
    r = np.corrcoef(Rk.T)
    denom = np.sqrt(max((1 - r[0, 2] ** 2) * (1 - r[1, 2] ** 2), 1e-12))
    return float((r[0, 1] - r[0, 2] * r[1, 2]) / denom)


def load_faure_singles(sysm):
    """Load Faure et al. (2022) MoCHI single-mutant coefficients (1,567 mutants across 84 pos)."""
    _, w = M.load(P.MOCHI)
    w = w[w.index != 'WT']
    out = []
    for mid in w.index:
        p = sysm.parse_mut(mid)
        if p is None:
            continue
        df = w.loc[mid, 'folding_coefficient']
        db = w.loc[mid, 'binding_coefficient']
        if np.isfinite(df) and np.isfinite(db):
            out.append((mid, p[0], p[1], float(df), float(db)))
    return out


def _eval_calib_point(args):
    """Evaluate one (eps0, lam, gamma) grid point on WT switching, ergodicity, and singles."""
    eps0, lam, gamma, pot, sub_singles, d_sub, y_f, y_b = args
    sys3 = PDZ3MultiBasin(mode='3state', pot=pot)
    p_cur = dict(eps0=eps0, lam=lam, lam_L=lam, gamma=gamma, gamma_adj=0.85 * gamma,
                 eps_adj=1.5, epsL0=0.80, alpha_wrong=0.0, s=0.0, b2=0.0, mu1=-1e6)

    # 1. Calibrate ordering penalty s so WT apo folded fraction = 0.90
    def _fold_fn(s_val):
        p_cur['s'] = s_val
        r = sys3.simulate(sys3.wt_seq, p_cur, active_ligands=None, nrep=2, tburn=150.0, nsamp=1200, seed=10)
        return r['fold_frac']
    p_cur['s'] = _bisect(_fold_fn, 0.90, lo=-2.0, hi=5.0, decreasing=True, it=12)

    # 2. Calibrate apo-holo bias b2 so WT apo has ~22% pre-existing B1 population (conformational selection)
    def _b2_fn(b2_val):
        p_cur['b2'] = b2_val
        r = sys3.simulate(sys3.wt_seq, p_cur, active_ligands=None, nrep=2, tburn=200.0, nsamp=1500, seed=20)
        fA, fB = r['f_mean_all'][1], r['f_mean_all'][2]
        return fB / max(fA + fB, 1e-9)
    p_cur['b2'] = _bisect(_b2_fn, 0.22, lo=-2.0, hi=2.0, decreasing=True, it=12)

    p_cur['s'] = _bisect(_fold_fn, 0.90, lo=p_cur['s'] - 1.0, hi=p_cur['s'] + 1.0, decreasing=True, it=8)

    # 3. Calibrate ligand chemical potential mu1 so WT P(bound) = 0.50 (maximal response sensitivity)
    def _mu1_fn(mu_val):
        p_cur['mu1'] = mu_val
        r = sys3.simulate(sys3.wt_seq, p_cur, active_ligands=(1,), nrep=2, tburn=150.0, nsamp=1500, seed=30)
        return r['pL'][1]
    p_cur['mu1'] = _bisect(_mu1_fn, 0.50, lo=-20.0, hi=5.0, decreasing=False, it=12)

    # 4. Opposite-basin ergodicity + switching verification
    wt_sim = sys3.simulate(sys3.wt_seq, p_cur, active_ligands=(1,), nrep=4, tburn=300.0, nsamp=8000, seed=40)
    fA_apo = float(wt_sim['f_mean_L'][0, 1])
    fB1_apo = float(wt_sim['f_mean_L'][0, 2])
    fB1_hol = float(wt_sim['f_mean_L'][1, 2])

    # 5. Score stratified subset of 168 Faure singles (doubles and evolution remain untouched)
    pred_f = np.zeros(len(sub_singles))
    pred_b = np.zeros(len(sub_singles))
    for k, (_, ri, aa, _, _) in enumerate(sub_singles):
        sq = sys3.mut_seq([(ri, aa)])
        ev = sys3.eval_sequence(sq, p_cur, active_ligands=(1,), tburn=100.0, nsamp=2500, seed=100 + k, nrep=2)
        pred_f[k] = ev['dG_fold']
        pred_b[k] = ev['dG_bind']

    rho_f = float(spearmanr(pred_f, y_f)[0])
    rho_b = float(spearmanr(pred_b, y_b)[0])
    prho_b = _partial_spearman(pred_b, y_b, -d_sub)

    row_str = (
        f"{eps0:<5.2f} {lam:<5.2f} {gamma:<5.2f} | {p_cur['s']:+6.3f} {p_cur['b2']:+6.3f} {p_cur['mu1']:+6.2f} | "
        f"{wt_sim['fold_frac']:.3f}  {fA_apo:.3f}  {fB1_apo:.3f}   {fB1_hol:.3f}   {wt_sim['switch_amp']:+.3f}  "
        f"{wt_sim['crack_frac']:.3f}  {wt_sim['se_pL']:.3f}  {wt_sim['se_f']:.3f} | "
        f"{rho_f:+.3f}  {rho_b:+.3f}  {prho_b:+.3f}"
    )
    ergodic_ok = (wt_sim['se_pL'] < 0.025) and (wt_sim['se_f'] < 0.03)
    switch_ok = wt_sim['switch_amp'] >= 0.25
    score = prho_b + 0.5 * rho_f
    return dict(
        row_str=row_str, params=dict(p_cur), ergodic_ok=ergodic_ok, switch_ok=switch_ok,
        se_pL=wt_sim['se_pL'], se_f=wt_sim['se_f'], switch_amp=wt_sim['switch_amp'],
        crack_frac=wt_sim['crack_frac'], rho_f=rho_f, rho_b=rho_b, prho_b=prho_b, score=score,
    )


def calibrate_wt(pot='MIYS990106'):
    """Grid-search (eps0, lam, gamma) on WT conformational switching, ergodicity, and Faure singles."""
    from multiprocessing import Pool
    sys3 = PDZ3MultiBasin(mode='3state', pot=pot)
    singles = load_faure_singles(sys3)
    rng = np.random.default_rng(7)
    by_pos = {}
    for row in singles:
        by_pos.setdefault(row[1], []).append(row)
    sub_singles = []
    for pos_idx in sorted(by_pos):
        choices = by_pos[pos_idx]
        pick = rng.choice(len(choices), min(2, len(choices)), replace=False)
        for k in pick:
            sub_singles.append(choices[k])

    code, ch, partner = BASIN_PDBS[2]
    ca = np.array([M.read_chain(code, ch, '')[0][r]['CA'] for r in sys3.res])
    pcb = np.array([x for _, x in partner_residues(code, partner)])
    dpart = np.min(np.linalg.norm(ca[:, None] - pcb[None], axis=-1), axis=1)
    d_sub = np.array([dpart[r[1]] for r in sub_singles])
    y_f = np.array([r[3] for r in sub_singles])
    y_b = np.array([r[4] for r in sub_singles])

    grid = [
        (eps0, lam, gamma, pot, sub_singles, d_sub, y_f, y_b)
        for eps0 in (0.45, 0.55)
        for lam in (0.8, 1.2, 1.6)
        for gamma in (0.68, 0.75)
    ]

    lines = [
        f"PDZ3 multi-basin calibration ({pot}); N={sys3.N}, sub_singles={len(sub_singles)}",
        f"distance null rho(-d, ddGb) = {spearmanr(-d_sub, y_b)[0]:+.3f}",
        "eps0  lam   gam   |  s      b2     mu1   | fold   fA_apo fB1_apo fB1_hol sw_amp crack  se_pL  se_f  | rho_f  rho_b  prho_b"
    ]
    print("\n".join(lines), flush=True)

    with Pool(4) as pool:
        candidates = pool.map(_eval_calib_point, grid)
    for c in candidates:
        lines.append(c.pop('row_str'))
        print(lines[-1], flush=True)

    valid = [c for c in candidates if c['ergodic_ok'] and c['switch_ok']]
    pool = valid if valid else [c for c in candidates if c['ergodic_ok']] or candidates
    best = max(pool, key=lambda c: c['score'])

    # Extend selected parameter set to 4-state mode (5HED / T-2F minor basin B2)
    p4 = dict(best['params'])
    sys4 = PDZ3MultiBasin(mode='4state', pot=pot)
    p4['b3'] = 0.0
    p4['mu2'] = -1e6

    def _b3_fn(b3_val):
        p4['b3'] = b3_val
        r = sys4.simulate(sys4.wt_seq, p4, active_ligands=None, nrep=2, tburn=200.0, nsamp=2000, seed=50)
        return r['f_mean_all'][3]
    p4['b3'] = _bisect(_b3_fn, 0.12, lo=-1.5, hi=2.0, decreasing=True, it=14)

    def _mu2_fn(mu2_val):
        p4['mu2'] = mu2_val
        r = sys4.simulate(sys4.wt_seq, p4, active_ligands=(2,), nrep=2, tburn=150.0, nsamp=1500, seed=60)
        return r['pL'][2]
    p4['mu2'] = _bisect(_mu2_fn, 0.50, lo=-15.0, hi=5.0, decreasing=False, it=14)

    wt4_cript = sys4.simulate(sys4.wt_seq, p4, active_ligands=(1,), nrep=4, tburn=300.0, nsamp=5000, seed=70)
    wt4_t2f = sys4.simulate(sys4.wt_seq, p4, active_ligands=(2,), nrep=4, tburn=300.0, nsamp=5000, seed=71)

    lines.append(f"\nSelected 3-state (valid={len(valid)}/{len(candidates)}): {best}")
    lines.append(
        f"4-state extension: b3={p4['b3']:+.3f}, mu2={p4['mu2']:+.2f} | "
        f"CRIPT P(L1)={wt4_cript['pL'][1]:.3f} fB1(L1)={wt4_cript['f_mean_L'][1,2]:.3f} | "
        f"T2F P(L2)={wt4_t2f['pL'][2]:.3f} fB2(L2)={wt4_t2f['f_mean_L'][2,3]:.3f}"
    )
    print("\n".join(lines[-2:]), flush=True)

    out_obj = dict(pot=pot, params=p4, summary_best=best)
    (OUT / 'mb_params.json').write_text(json.dumps(out_obj, indent=2))
    (OUT / 'mb_calib.txt').write_text("\n".join(lines))
    return out_obj


def wt_check(pot='MIYS990106'):
    """Diagnostic printout of 3-state WT conformational ensemble at calibrated parameters."""
    cfg = json.loads((OUT / 'mb_params.json').read_text())
    params = cfg['params']
    sys3 = PDZ3MultiBasin(mode='3state', pot=pot)
    sim3 = sys3.simulate(sys3.wt_seq, params, active_ligands=(1,), nrep=4,
                         tburn=400.0, nsamp=15000, seed=1, compute_pairs=True)
    print("3-state WT:", {k: sim3[k] for k in ('pL', 'fold_frac', 'switch_amp', 'H_conf', 'crack_frac', 'se_pL', 'se_f')})
    print("f_mean_L:\n", sim3['f_mean_L'])
    print("trans_mat:\n", sim3['trans_mat'])


if __name__ == '__main__':
    cmd = sys.argv[1]
    {'calib': calibrate_wt, 'wt': wt_check}[cmd](*sys.argv[2:])

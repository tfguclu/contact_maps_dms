"""Contact-energy tables for the network term. T[i] is a 20 x N array: energy of residue type a at position i in
contact with the wild-type residue at j. Uniform matrices (MJ, BT, RRCE20): E[a, seq[j]]. Zhang-Kim (ZK): the matrix
for the secondary-structure pair (ss_i, ss_j), from test_data/ss.csv (rows = state of i)."""
import numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; PD = ROOT / 'data/potentials'; TD = ROOT / 'fold/test_data'
AA = 'ARNDCQEGHILKMFPSTWYV'
def mat(name): return pd.read_csv(PD / f'{name}.csv', index_col=0).loc[list(AA), list(AA)].values
ZKID = {('H', 'H'): '101', ('H', 'E'): '102', ('H', 'C'): '103', ('E', 'E'): '104', ('E', 'C'): '105', ('C', 'C'): '106'}
_ZK = None; _SS = None
def zk(si, sj):
    global _ZK
    if _ZK is None: _ZK = {k: mat('ZHAC000' + v) for k, v in ZKID.items()}
    return _ZK[(si, sj)] if (si, sj) in _ZK else _ZK[(sj, si)].T
def ss(did):
    global _SS
    if _SS is None: _SS = pd.read_csv(TD / 'ss.csv')
    return _SS[_SS.DMS_id == did].sort_values('pos').ss.values
def tables(name, did, seq):
    N = len(seq)
    if name != 'ZK':
        E = mat(name); return [E[:, seq] for _ in range(N)]
    s = ss(did); return [np.stack([zk(s[i], s[j])[:, seq[j]] for j in range(N)], 1) for i in range(N)]

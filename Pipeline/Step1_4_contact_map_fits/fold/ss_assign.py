"""Minimal DSSP-style secondary structure (Kabsch & Sander 1983) for the 64 structures: backbone H-bond energy
E = 0.084*332*(1/rON + 1/rCH - 1/rOH - 1/rCN) < -0.5 kcal/mol (H placed from the preceding C=O);
H = two consecutive 4-turns (residues i..i+3); E = any residue in a parallel or antiparallel bridge (|i-j| > 2);
C = everything else (3-10, pi, turns, bends counted as coil). Writes test_data/ss.csv. Usage: python3 fold/ss_assign.py"""
import sys, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path(__file__).parents[1] / 'pdz3'))
import abl
d = pd.read_csv(abl.TD / 'tsuboyama_singles_raw.csv'); d = d[~d.mutant.str.contains(':')]
rows = []
for did in sorted(abl.R):
    s, _ = abl.load(did, d); at = s.atoms; N = s.N
    ok = np.array([all(k in a for k in ('N', 'CA', 'C', 'O')) for a in at])
    H = [None] * N
    for i in range(1, N):
        if ok[i] and ok[i - 1] and s.resnum[i] - s.resnum[i - 1] == 1:
            co = at[i - 1]['C'] - at[i - 1]['O']; H[i] = at[i]['N'] + co / np.linalg.norm(co)
    hb = np.zeros((N, N), bool)          # hb[i, j]: C=O of i accepts H-bond from N-H of j
    for i in range(N):
        if not ok[i]: continue
        for j in range(N):
            if abs(i - j) < 2 or H[j] is None: continue
            O, C, Nj, Hj = at[i]['O'], at[i]['C'], at[j]['N'], H[j]
            r = [np.linalg.norm(O - Nj), np.linalg.norm(C - Hj), np.linalg.norm(O - Hj), np.linalg.norm(C - Nj)]
            if min(r) < 0.5: continue
            hb[i, j] = 0.084 * 332 * (1 / r[0] + 1 / r[1] - 1 / r[2] - 1 / r[3]) < -0.5
    ss = np.array(['C'] * N)
    t4 = np.array([i + 4 < N and hb[i, i + 4] for i in range(N)])
    for i in range(1, N):
        if t4[i - 1] and t4[i]: ss[i:i + 4] = 'H'
    g = lambda i, j: 0 <= i < N and 0 <= j < N and hb[i, j]
    for i in range(N):
        for j in range(N):
            if abs(i - j) <= 2: continue
            par = (g(i - 1, j) and g(j, i + 1)) or (g(j - 1, i) and g(i, j + 1))
            anti = (g(i, j) and g(j, i)) or (g(i - 1, j + 1) and g(j - 1, i + 1))
            if (par or anti) and ss[i] != 'H': ss[i] = 'E'
    for i in range(N): rows.append(dict(DMS_id=did, pos=i, aa=s.seq_str[i], ss=ss[i]))
R = pd.DataFrame(rows); R.to_csv(abl.TD / 'ss.csv', index=False)
f = R.groupby('DMS_id').ss.value_counts(normalize=True).unstack().fillna(0)
print(f.mean().round(3).to_string()); print(f.loc[[i for i in f.index if '1PSE' in i or '2RRU' in i or '1TUD' in i or '1A32' in i]].round(2))

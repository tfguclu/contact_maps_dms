#!/usr/bin/env python3
"""MuMi cross-check of the boundary split on the 72-mutant control set (sequential ramp, K_edit = 200, min1,
real first-shell maps), from full_results.tar.gz -> results/<PDB>.structures.tar.gz (extracted to $1)."""
import os, re, sys, tarfile, glob
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compute_af2_mj_shell import load_mj, parse_cb_from_pdb_bytes, DATA_DIR, AA, RT
RC = 6.7
src = sys.argv[1]; MJ = load_mj(); rows = []
doms = {os.path.basename(p).split("_")[-1][:-4]: os.path.basename(p)[:-4] for p in glob.glob(str(DATA_DIR / "invnet" / "*.npz"))}
for tz in sorted(glob.glob(os.path.join(src, "*.structures.tar.gz"))):
    pdb = os.path.basename(tz).split(".")[0]; did = doms[pdb]
    inv = np.load(DATA_DIR / "invnet" / f"{did}.npz"); seq = inv["seq"].astype(int); Dx = inv["D"]; N = len(seq)
    ar = np.arange(N); sep = np.abs(np.subtract.outer(ar, ar)) >= 2; I, J = np.triu_indices(N, k=2); wt = ((Dx <= RC) & sep)[I, J]
    with tarfile.open(tz) as tf:
        for m in tf:
            mm = re.search(r"__([A-Z])(\d+)([A-Z])_\w+/runs/step4a/k200/min1_protein\.pdb$", m.name)
            if not mm: continue
            i = int(mm[2]) - 1; assert AA[seq[i]] == mm[1], (pdb, mm[0])
            cb = parse_cb_from_pdb_bytes(tf.extractfile(m).read()); assert len(cb) == N
            D = np.sqrt(((cb[:, None] - cb[None]) ** 2).sum(-1))[I, J]
            mut = seq.copy(); mut[i] = AA.index(mm[3])
            d = RT * (MJ[mut[I], mut[J]] * (D <= RC) - MJ[seq[I], seq[J]] * wt)
            Sx = (Dx[i] <= RC) & (np.abs(ar - i) >= 2); hi = (I == i) | (J == i)
            loc = hi | (Sx[I] & Sx[J]); far = ~hi & ~Sx[I] & ~Sx[J]; bnd = ~loc & ~far
            rows.append(dict(pdb=pdb, mutation=f"{mm[1]}{mm[2]}{mm[3]}", local=d[loc].sum(), boundary=d[bnd].sum(), far=d[far].sum()))
pd.DataFrame(rows).to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "boundary", "mumi72_step4a_boundary_split.csv"), index=False)
print(len(rows))

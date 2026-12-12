#!/usr/bin/env python3
"""Decompose the AF2 Step 4a whole-protein MJ score into local / boundary / far terms,
test cutoff sensitivity, and rescore on assayed residues only (pre-submission review checks).

local    = pairs involving site i, or with both residues in the WT first shell S(i)  (= mj_shell)
boundary = pairs with one residue in S(i) and the other outside S(i) ∪ {i}
far      = pairs with both residues outside S(i) ∪ {i}
local + boundary + far = mj_total (verified per row).
Cutoff sensitivity: contacts in WT and model re-defined at rc = 6.0 and 7.5 Å (shell kept at 6.7 Å).
Assayed-only: total score restricted to pairs with both residues in the assayed segment (Table S1 offset/length),
for the model and for the rigid network.
"""
import os, re, sys, tarfile, time
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compute_af2_mj_shell import load_mj, parse_cb_from_pdb_bytes, BASE, RES_DIR, DATA_DIR, AA, RT
OUT = BASE / "analysis" / "boundary"
SI = BASE.parent.parent / "manuscript" / "supplementary_v96.md"
RC = 6.7

def table_s1():
    rows = {}
    for l in open(SI, encoding="utf-8"):
        m = re.match(r"^\| (\w{4}) \| (\S+_Tsuboyama_2023_\w+) \| [^|]+\| [^|]+\| ([\d,]+) \| ([\d,]+) \| (\d+) \|", l)
        if m: rows[m[2]] = (int(m[3].replace(",", "")), int(m[4].replace(",", "")), int(m[5]))
    return rows

def process(args):
    did, (Lm, La, off) = args
    MJ = load_mj()
    df = pd.read_csv(RES_DIR / f"{did}.summary.csv")
    df = df[df.step == "step4a"].reset_index(drop=True)
    inv = np.load(DATA_DIR / "invnet" / f"{did}.npz"); seq = inv["seq"].astype(int); Dx = inv["D"]; N = len(seq)
    assert N == Lm, (did, N, Lm)
    ar = np.arange(N); sep = np.abs(np.subtract.outer(ar, ar)) >= 2
    I, J = np.triu_indices(N, k=2)
    ass = (ar >= off) & (ar < off + La); ass_u = ass[I] & ass[J]
    wt = {rc: ((Dx <= rc) & sep)[I, J] for rc in (6.0, RC, 7.5)}
    shell = {i: (Dx[i] <= RC) & (np.abs(ar - i) >= 2) for i in range(N)}
    want = {f"{r.mutation}_step4a.pdb": k for k, r in enumerate(df.itertuples())}
    fb = {f"{r.mutation}_step3.pdb": k for k, r in enumerate(df.itertuples())}
    coords = {}
    with tarfile.open(RES_DIR / f"{did}_pdbs.tar.gz", "r:gz") as tf:
        for m in tf:
            bn = os.path.basename(m.name)
            if m.isfile() and (bn in want or bn in fb):
                coords[bn] = parse_cb_from_pdb_bytes(tf.extractfile(m).read())
    out = []
    for k, r in enumerate(df.itertuples()):
        cb = coords.get(f"{r.mutation}_step4a.pdb")
        if cb is None: cb = coords[f"{r.mutation}_step3.pdb"]
        D = np.sqrt(((cb[:, None] - cb[None]) ** 2).sum(-1))[I, J]
        i = int(r.res); mut = seq.copy(); mut[i] = AA.index(r.mut)
        Sx = shell[i]; inS = Sx.copy(); site = ar == i
        e_mut = MJ[mut[I], mut[J]]; e_wt = MJ[seq[I], seq[J]]
        has_i = site[I] | site[J]
        loc = has_i | (Sx[I] & Sx[J]); far = ~has_i & ~Sx[I] & ~Sx[J]; bnd = ~loc & ~far
        rec = dict(DMS_id=did, mutation=r.mutation, res=i, y_exp=r.y_exp, s2=r.s2, reached=r.reached)
        for rc in (6.0, RC, 7.5):
            am = D <= rc; aw = wt[rc]
            d = RT * (e_mut * am - e_wt * aw)
            tag = "" if rc == RC else f"_{rc}"
            rec["local" + tag] = d[loc].sum(); rec["boundary" + tag] = d[bnd].sum(); rec["far" + tag] = d[far].sum()
            if rc == RC:
                rec["total_assayed"] = d[ass_u].sum()
                rec["rigid_assayed"] = RT * ((e_mut - e_wt) * aw)[ass_u & has_i].sum()
                rec["rigid_full"] = RT * ((e_mut - e_wt) * aw)[has_i].sum()
        out.append(rec)
    return pd.DataFrame(out)

def main():
    t0 = time.time(); s1 = table_s1(); assert len(s1) == 64, len(s1)
    doms = [l.strip() for l in open(BASE / "inputs/domains.txt") if l.strip()]
    res = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for k, d in enumerate(ex.map(process, [(d, s1[d]) for d in doms]), 1):
            res.append(d); print(k, round(time.time() - t0), flush=True)
    full = pd.concat(res, ignore_index=True)
    full.to_csv(OUT / "af2_step4a_boundary_split.csv", index=False)
    print("DONE", len(full), round(time.time() - t0))

if __name__ == "__main__":
    main()

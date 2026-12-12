"""Per-residue descriptors of Constrained MuMi (full_mumi_k200) mutants at min1 and min2
for step3 and step4a, relative to the stage-matched WT structure (default: protein_wt free).

Uses the exact explicit-hydrogen CHARMM36 definitions from benchmark_64/mumi/analysis/mumi_perres.py:
  dRSA[k]  RSA of residue k, mutant - WT (Shrake-Rupley via mdtraj, Tien et al. 2013 max ASA)
  dHB[k]   number of H-bonds residue k takes part in, mutant - WT
           (explicit CHARMM H: H...A <= 2.5 A, D-H...A >= 120 deg; N/O donors, O & unprot His N acceptors)
  dSS[k]   1 if residue k's DSSP state (H/E/C, mdtraj) differs from WT, else 0
  dLDDT[k] per-residue lDDT (mutant vs WT, common heavy atoms, mutated residue i beyond CB excluded,
           15 A inclusion radius, 0.5/1/2/4 A thresholds) - 1
Also stores dsasa_total, dhb_total, and dist (N x N WT C-beta).
Automatically deduplicates byte-identical step4a == step3 PDBs within each (mutant, stage).

Writes:
  per_residue_min1_step3/<DMS_id>.npz
  per_residue_min1_step4a/<DMS_id>.npz
  per_residue_min2_step3/<DMS_id>.npz
  per_residue_min2_step4a/<DMS_id>.npz

Usage:
  python extract_mumi_cts_perres.py --structures-dir /path/to/structures_tars [--workers 16] [--only DMS_ID ...]
"""
import argparse
import glob
import hashlib
import os
import re
import tarfile
import time
from multiprocessing import Pool

import mdtraj as md
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_SRC = os.path.abspath(os.path.join(HERE, "..", "results"))

MAXASA = dict(
    ALA=129, ARG=274, ASN=195, ASP=193, CYS=167, GLN=225, GLU=223, GLY=104,
    HIS=224, ILE=197, LEU=201, LYS=236, MET=224, PHE=240, PRO=159, SER=155,
    THR=172, TRP=285, TYR=263, VAL=174,
)
HIS = {"HSD", "HSE", "HSP", "HIS"}
A3 = dict(
    ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G",
    HIS="H", HSD="H", HSE="H", HSP="H", ILE="I", LEU="L", LYS="K", MET="M",
    PHE="F", PRO="P", SER="S", THR="T", TRP="W", TYR="Y", VAL="V",
)
BB_KEEP = {"N", "CA", "C", "O", "CB", "OT1", "OT2", "OXT"}


def load_pdb_text(txt):
    fn = f"/tmp/_cts_perres_{os.getpid()}.pdb"
    with open(fn, "w") as f:
        f.write(txt)
    return md.load_pdb(fn, standard_names=False, no_boxchk=True)


def analyse_charmm(tr):
    top = tr.topology
    X = tr.xyz[0] * 10.0
    atoms = list(top.atoms)
    el = np.array([a.element.symbol if a.element else a.name[0] for a in atoms])
    res = np.array([a.residue.index for a in atoms])
    nm = np.array([a.name for a in atoms])
    rn = [r.name for r in top.residues]
    N = len(rn)

    sasa = md.shrake_rupley(tr, mode="residue")[0] * 100.0
    ss = md.compute_dssp(tr, simplified=True)[0]

    H = np.flatnonzero(el == "H")
    heavyNO = np.flatnonzero(np.isin(el, ["N", "O"]))
    d = np.linalg.norm(X[H][:, None] - X[heavyNO][None], axis=-1)
    j = d.argmin(1)
    ok = d[np.arange(len(H)), j] < 1.25
    Hd, D = H[ok], heavyNO[j[ok]]
    hisN = {(int(res[k]), str(nm[k])) for k in np.flatnonzero((el == "N") & np.isin(nm, ["ND1", "NE2"]))}
    protN = {(int(res[dd]), str(nm[dd])) for dd in D}
    acc = np.array(
        [k for k in np.flatnonzero(el == "O")]
        + [k for k in np.flatnonzero(el == "N") if (int(res[k]), str(nm[k])) in hisN - protN and rn[res[k]] in HIS],
        dtype=int,
    )
    dHA = np.linalg.norm(X[Hd][:, None] - X[acc][None], axis=-1)
    hb = set()
    for a, b in zip(*np.nonzero(dHA <= 2.5)):
        h, dn, ac = Hd[a], D[a], acc[b]
        if dn == ac:
            continue
        v1, v2 = X[dn] - X[h], X[ac] - X[h]
        n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
        if n1 < 1e-6 or n2 < 1e-6:
            continue
        ang = np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)))
        if ang >= 120.0:
            hb.add((int(res[dn]), str(nm[dn]), int(res[ac]), str(nm[ac])))

    hb_res = np.zeros(N, dtype=np.float32)
    for h_rec in hb:
        hb_res[h_rec[0]] += 1.0
        if h_rec[2] != h_rec[0]:
            hb_res[h_rec[2]] += 1.0

    rsa = np.array(
        [sasa[k] / MAXASA["HIS" if rn[k] in HIS else rn[k]] for k in range(N)],
        dtype=np.float32,
    )
    return dict(
        X=X, el=el, res=res, nm=nm, rn=rn,
        sasa=sasa, rsa=rsa, ss=ss, hb_res=hb_res, n_hb=len(hb),
    )


def keymap(T, i):
    k = {}
    for idx in np.flatnonzero(T["el"] != "H"):
        r = int(T["res"][idx])
        anm = T["nm"][idx]
        if r == i and anm not in BB_KEEP:
            continue
        k[(r, anm)] = idx
    return k


def perres_lddt(Xr, Xm, rid, N):
    dr = np.linalg.norm(Xr[:, None] - Xr[None], axis=-1)
    dm = np.linalg.norm(Xm[:, None] - Xm[None], axis=-1)
    m = (dr < 15.0) & (rid[:, None] != rid[None])
    dd = np.abs(dr - dm)
    sc = ((dd < 0.5).astype(np.float32) + (dd < 1.0) + (dd < 2.0) + (dd < 4.0)) * 0.25
    pa = np.where(m, sc, 0.0).sum(1) / np.maximum(m.sum(1), 1)
    return np.array([pa[rid == r].mean() for r in range(N)], dtype=np.float32)


def process_domain(task):
    did, tz, variants, stages, wt_variant, out_root = task
    out_paths = {
        (st, var): os.path.join(out_root, f"per_residue_{st}_{var}", f"{did}.npz")
        for st in stages
        for var in variants
    }
    if all(os.path.exists(p) for p in out_paths.values()):
        return (did, 0, 0, 0.0)

    t0 = time.time()
    want_variants = set(variants) | {wt_variant}
    wt_pdbs = {}
    mut_pdbs = {(st, var): {} for st in stages for var in variants}

    pat = re.compile(
        r"(?:^|/)(protein_wt|protein_res(\d+)_([A-Z]+)_mutated)/runs/([^/]+)/k200/(min[12])_protein\.pdb$"
    )
    with tarfile.open(tz, "r|gz") as tf:
        for m in tf:
            mm = pat.search(m.name)
            if not mm:
                continue
            sysname, r_str, mut3, var, st = mm.groups()
            if st not in stages or var not in want_variants:
                continue
            raw = tf.extractfile(m).read()
            if sysname == "protein_wt":
                if var == wt_variant:
                    wt_pdbs[st] = raw
            elif var in variants:
                mut_pdbs[(st, var)][(int(r_str) - 1, A3[mut3])] = raw

    n_computed = 0
    for st in stages:
        W = analyse_charmm(load_pdb_text(wt_pdbs[st].decode()))
        N = len(W["rn"])
        cb = np.array(
            [
                W["X"][(W["res"] == r) & np.isin(W["nm"], ["CB"] if W["rn"][r] != "GLY" else ["CA"])][0]
                for r in range(N)
            ],
            dtype=np.float32,
        )
        dist = np.linalg.norm(cb[:, None] - cb[None], axis=-1).astype(np.float32)
        wt_sasa_tot = float(W["sasa"].sum())

        cache = {}
        for var in variants:
            out = dict(res=[], mut=[], dRSA=[], dHB=[], dSS=[], dLDDT=[], dsasa_total=[], dhb_total=[])
            pdbs = mut_pdbs[(st, var)]
            for (i, mut_aa) in sorted(pdbs.keys()):
                raw = pdbs[(i, mut_aa)]
                h = hashlib.md5(raw).hexdigest()
                key = (i, mut_aa, h)
                if key in cache:
                    vals = cache[key]
                else:
                    M = analyse_charmm(load_pdb_text(raw.decode()))
                    kw, km = keymap(W, i), keymap(M, i)
                    common = sorted(set(kw) & set(km))
                    Xr = W["X"][[kw[c] for c in common]]
                    Xm = M["X"][[km[c] for c in common]]
                    rid = np.array([c[0] for c in common])
                    vals = (
                        (M["rsa"] - W["rsa"]).astype(np.float32),
                        (M["hb_res"] - W["hb_res"]).astype(np.float32),
                        (M["ss"] != W["ss"]).astype(np.int8),
                        (perres_lddt(Xr, Xm, rid, N) - 1.0).astype(np.float32),
                        np.float32(float(M["sasa"].sum()) - wt_sasa_tot),
                        np.float32(M["n_hb"] - W["n_hb"]),
                    )
                    cache[key] = vals
                    n_computed += 1
                drsa, dhb, dss, dlddt, dsasa_t, dhb_t = vals
                out["res"].append(i)
                out["mut"].append(mut_aa)
                out["dRSA"].append(drsa)
                out["dHB"].append(dhb)
                out["dSS"].append(dss)
                out["dLDDT"].append(dlddt)
                out["dsasa_total"].append(dsasa_t)
                out["dhb_total"].append(dhb_t)

            p = out_paths[(st, var)]
            os.makedirs(os.path.dirname(p), exist_ok=True)
            np.savez_compressed(
                p,
                res=np.array(out["res"], dtype=np.int64),
                mut=np.array(out["mut"], dtype="<U1"),
                dRSA=np.array(out["dRSA"], dtype=np.float32),
                dHB=np.array(out["dHB"], dtype=np.float32),
                dSS=np.array(out["dSS"], dtype=np.int8),
                dLDDT=np.array(out["dLDDT"], dtype=np.float32),
                dsasa_total=np.array(out["dsasa_total"], dtype=np.float32),
                dhb_total=np.array(out["dhb_total"], dtype=np.float32),
                dist=dist,
            )

    tmp_fn = f"/tmp/_cts_perres_{os.getpid()}.pdb"
    if os.path.exists(tmp_fn):
        os.remove(tmp_fn)
    n_mut = len(mut_pdbs[(stages[0], variants[0])])
    return (did, n_mut, n_computed, time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--structures-dir", default=DEFAULT_SRC)
    ap.add_argument("--out-dir", default=HERE)
    ap.add_argument("--variants", nargs="+", default=["step3", "step4a"])
    ap.add_argument("--stages", nargs="+", default=["min1", "min2"])
    ap.add_argument("--wt-variant", default="free", choices=["free", "cage"])
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()

    tars = sorted(glob.glob(os.path.join(args.structures_dir, "*.structures.tar.gz")))
    if args.only:
        want = set(args.only)
        tars = [t for t in tars if os.path.basename(t).replace(".structures.tar.gz", "") in want]
    if not tars:
        raise SystemExit(
            f"No *.structures.tar.gz files found in {args.structures_dir}.\n"
            "Download the 64 <DMS_id>.structures.tar.gz archives there (or pass --structures-dir)."
        )

    tasks = [
        (
            os.path.basename(t).replace(".structures.tar.gz", ""),
            t,
            args.variants,
            args.stages,
            args.wt_variant,
            args.out_dir,
        )
        for t in tars
    ]
    print(
        f"Processing {len(tasks)} Constrained MuMi domains ({args.stages} x {args.variants}, WT={args.wt_variant}) "
        f"with {args.workers} workers...",
        flush=True,
    )
    t_all = time.time()
    if args.workers <= 1 or len(tasks) == 1:
        for task in tasks:
            res = process_domain(task)
            print(f"  {res[0]}: n_mut={res[1]}, unique_eval={res[2]}, {res[3]:.1f}s", flush=True)
    else:
        with Pool(args.workers) as pool:
            for k, res in enumerate(pool.imap_unordered(process_domain, tasks), 1):
                print(
                    f"  [{k:2d}/{len(tasks)}] {res[0]}: n_mut={res[1]}, unique_eval={res[2]}, {res[3]:.1f}s",
                    flush=True,
                )
    print(f"Done in {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()

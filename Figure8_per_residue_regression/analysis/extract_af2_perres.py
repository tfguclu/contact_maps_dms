"""Per-residue descriptors of every AF2 mutant (step3 and step4a) vs the AF2 WT.pdb of its domain.
Matches benchmark_64/mumi/analysis/mumi_perres.py definitions:
  dRSA[k]  RSA of residue k, mutant - WT (Shrake-Rupley via mdtraj, Tien et al. 2013 max ASA)
  dHB[k]   number of H-bonds residue k takes part in, mutant - WT
           (backbone amide H placed geometrically: H...A <= 2.5 A, N-H...A >= 120 deg;
            polar side-chain & N-term N/O donors to N/O acceptors: D...A <= 3.5 A, res_D != res_A)
  dSS[k]   1 if residue k's DSSP state (H/E/C, mdtraj) differs from WT, else 0
  dLDDT[k] per-residue lDDT (mutant vs WT, common heavy atoms, mutated residue i beyond CB excluded,
           15 A inclusion radius, 0.5/1/2/4 A thresholds) - 1
Also stores dsasa_total (A^2, mutant - WT), dhb_total (mutant - WT), and dist (N x N WT C-beta).
Deduplicates identical-coordinate step4a vs step3 PDBs via MD5 of ATOM cols 12:54.

Writes:
  per_residue_step3/<DMS_id>.npz
  per_residue_step4a/<DMS_id>.npz

Usage:
  python extract_af2_perres.py [--workers 16] [--only DMS_ID ...]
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
AF2_RES = os.path.abspath(os.path.join(HERE, "..", "..", "results"))
OUT_S3 = os.path.join(HERE, "per_residue_step3")
OUT_S4 = os.path.join(HERE, "per_residue_step4a")

MAXASA = dict(
    ALA=129, ARG=274, ASN=195, ASP=193, CYS=167, GLN=225, GLU=223, GLY=104,
    HIS=224, ILE=197, LEU=201, LYS=236, MET=224, PHE=240, PRO=159, SER=155,
    THR=172, TRP=285, TYR=263, VAL=174,
)
HIS = {"HSD", "HSE", "HSP", "HIS"}
SC_DONORS = {
    ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
    ("ASN", "ND2"), ("GLN", "NE2"),
    ("HIS", "ND1"), ("HIS", "NE2"),
    ("LYS", "NZ"), ("SER", "OG"), ("THR", "OG1"),
    ("TRP", "NE1"), ("TYR", "OH"),
}
BB_KEEP = {"N", "CA", "C", "O", "CB", "OT1", "OT2", "OXT"}


def coord_hash(txt):
    return hashlib.md5(
        "\n".join(l[12:54] for l in txt.splitlines() if l.startswith("ATOM")).encode()
    ).hexdigest()


def load_pdb_text(txt):
    fn = f"/tmp/_af2_perres_{os.getpid()}.pdb"
    with open(fn, "w") as f:
        f.write(txt)
    return md.load_pdb(fn, standard_names=False, no_boxchk=True)


def analyse_heavy(tr):
    top = tr.topology
    X = tr.xyz[0] * 10.0  # Angstrom
    atoms = list(top.atoms)
    el = np.array([a.element.symbol if a.element else a.name[0] for a in atoms])
    res = np.array([a.residue.index for a in atoms])
    nm = np.array([a.name for a in atoms])
    rn = [r.name for r in top.residues]
    N = len(rn)

    sasa = md.shrake_rupley(tr, mode="residue")[0] * 100.0
    ss = md.compute_dssp(tr, simplified=True)[0]

    # Acceptors: all O atoms + HIS ring ND1/NE2
    is_acc = (el == "O") | (
        (el == "N") & np.isin(nm, ["ND1", "NE2"]) & np.array([rn[r] in HIS for r in res])
    )
    acc_idx = np.flatnonzero(is_acc)
    X_acc = X[acc_idx]
    res_acc = res[acc_idx]
    nm_acc = nm[acc_idx]

    # Lookup backbone N, C, O positions per residue
    bb = {}
    for idx in range(len(atoms)):
        a_nm = nm[idx]
        if a_nm in ("N", "C", "O"):
            bb[(int(res[idx]), a_nm)] = idx

    # 1) Backbone amide H-bonds (geometrically placed H along C_{r-1}-O_{r-1} vector)
    H_pos, D_res, D_nm, D_pos = [], [], [], []
    for r in range(1, N):
        if rn[r] == "PRO":
            continue
        if (r, "N") in bb and (r - 1, "C") in bb and (r - 1, "O") in bb:
            pN = X[bb[(r, "N")]]
            v = X[bb[(r - 1, "C")]] - X[bb[(r - 1, "O")]]
            nv = np.linalg.norm(v)
            if nv > 1e-6:
                pH = pN + 1.01 * (v / nv)
                H_pos.append(pH)
                D_pos.append(pN)
                D_res.append(r)
                D_nm.append("N")

    hb_edges = set()
    if H_pos and len(acc_idx) > 0:
        H_arr = np.array(H_pos)
        D_arr = np.array(D_pos)
        D_res_arr = np.array(D_res)
        dHA = np.linalg.norm(H_arr[:, None] - X_acc[None], axis=-1)
        for a, b in zip(*np.nonzero(dHA <= 2.5)):
            rD = int(D_res_arr[a])
            rA = int(res_acc[b])
            if rD == rA:
                continue
            v1 = D_arr[a] - H_arr[a]
            v2 = X_acc[b] - H_arr[a]
            n1 = np.linalg.norm(v1)
            n2 = np.linalg.norm(v2)
            if n1 < 1e-6 or n2 < 1e-6:
                continue
            ang = np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)))
            if ang >= 120.0:
                p1, p2 = (rD, "N"), (rA, str(nm_acc[b]))
                hb_edges.add((p1, p2) if p1 <= p2 else (p2, p1))

    # 2) Side-chain & N-terminal polar donors (heavy-atom D...A <= 3.5 A, res_D != res_A)
    sc_idx = []
    for idx in range(len(atoms)):
        r = int(res[idx])
        rname = "HIS" if rn[r] in HIS else rn[r]
        aname = nm[idx]
        if (r == 0 and aname == "N" and rname != "PRO") or (rname, aname) in SC_DONORS:
            sc_idx.append(idx)
    if sc_idx and len(acc_idx) > 0:
        sc_arr = np.array(sc_idx)
        dDA = np.linalg.norm(X[sc_arr][:, None] - X_acc[None], axis=-1)
        for a, b in zip(*np.nonzero((dDA <= 3.5) & (dDA >= 2.0))):
            iD = sc_arr[a]
            rD = int(res[iD])
            rA = int(res_acc[b])
            if rD == rA:
                continue
            p1, p2 = (rD, str(nm[iD])), (rA, str(nm_acc[b]))
            hb_edges.add((p1, p2) if p1 <= p2 else (p2, p1))

    hb_res = np.zeros(N, dtype=np.float32)
    for (r1, _), (r2, _) in hb_edges:
        hb_res[r1] += 1.0
        if r2 != r1:
            hb_res[r2] += 1.0

    rsa = np.array(
        [sasa[k] / MAXASA["HIS" if rn[k] in HIS else rn[k]] for k in range(N)],
        dtype=np.float32,
    )
    return dict(
        X=X, el=el, res=res, nm=nm, rn=rn,
        sasa=sasa, rsa=rsa, ss=ss, hb_res=hb_res, n_hb=len(hb_edges),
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


def process_domain(did):
    f3 = os.path.join(OUT_S3, f"{did}.npz")
    f4 = os.path.join(OUT_S4, f"{did}.npz")
    if os.path.exists(f3) and os.path.exists(f4):
        return (did, 0, 0, 0.0)

    t0 = time.time()
    tz = os.path.join(AF2_RES, f"{did}_pdbs.tar.gz")
    wt_txt = None
    s3_pdbs, s4_pdbs = {}, {}
    with tarfile.open(tz, "r|gz") as tf:
        for m in tf:
            bn = os.path.basename(m.name)
            if bn == "WT.pdb":
                wt_txt = tf.extractfile(m).read().decode()
            elif bn.endswith("_step3.pdb"):
                s3_pdbs[bn[:-10]] = tf.extractfile(m).read().decode()
            elif bn.endswith("_step4a.pdb"):
                s4_pdbs[bn[:-11]] = tf.extractfile(m).read().decode()

    W = analyse_heavy(load_pdb_text(wt_txt))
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
    n_computed = 0

    def eval_one(mut_str, txt):
        nonlocal n_computed
        g = re.match(r"^([A-Z])(\d+)([A-Z])$", mut_str)
        i = int(g.group(2)) - 1
        mut_aa = g.group(3)
        h = coord_hash(txt)
        key = (i, mut_aa, h)
        if key in cache:
            return i, mut_aa, cache[key]
        M = analyse_heavy(load_pdb_text(txt))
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
        return i, mut_aa, vals

    for step_name, pdbs, out_path in [("step3", s3_pdbs, f3), ("step4a", s4_pdbs, f4)]:
        out = dict(res=[], mut=[], dRSA=[], dHB=[], dSS=[], dLDDT=[], dsasa_total=[], dhb_total=[])
        for mut_str in sorted(pdbs.keys()):
            i, mut_aa, (drsa, dhb, dss, dlddt, dsasa_t, dhb_t) = eval_one(mut_str, pdbs[mut_str])
            out["res"].append(i)
            out["mut"].append(mut_aa)
            out["dRSA"].append(drsa)
            out["dHB"].append(dhb)
            out["dSS"].append(dss)
            out["dLDDT"].append(dlddt)
            out["dsasa_total"].append(dsasa_t)
            out["dhb_total"].append(dhb_t)
        np.savez_compressed(
            out_path,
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

    tmp_fn = f"/tmp/_af2_perres_{os.getpid()}.pdb"
    if os.path.exists(tmp_fn):
        os.remove(tmp_fn)
    return (did, len(s3_pdbs), n_computed, time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()

    os.makedirs(OUT_S3, exist_ok=True)
    os.makedirs(OUT_S4, exist_ok=True)

    dids = args.only if args.only else sorted(
        os.path.basename(p)[:-12] for p in glob.glob(os.path.join(AF2_RES, "*_pdbs.tar.gz"))
    )
    print(f"Processing {len(dids)} AF2 domains with {args.workers} workers...", flush=True)
    t_all = time.time()
    if args.workers <= 1 or len(dids) == 1:
        for did in dids:
            res = process_domain(did)
            print(f"  {res[0]}: n_mut={res[1]}, unique_eval={res[2]}, {res[3]:.1f}s", flush=True)
    else:
        with Pool(args.workers) as pool:
            for k, res in enumerate(pool.imap_unordered(process_domain, dids), 1):
                print(
                    f"  [{k:2d}/{len(dids)}] {res[0]}: n_mut={res[1]}, unique_eval={res[2]}, {res[3]:.1f}s",
                    flush=True,
                )
    print(f"Done in {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()

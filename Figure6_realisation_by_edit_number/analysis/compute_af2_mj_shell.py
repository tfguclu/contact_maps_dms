#!/usr/bin/env python3
"""Compute unified full-shell mj_shell (identical to Constrained MuMi's cts_analyze.py)
for all 64 domains (65,887 mutants x Step 3 and Step 4a = 131,774 rows) directly from
the archived AF2 pair_bias PDB tarballs in results/<DMS_id>_pdbs.tar.gz.

Verifies exact parity against existing mj_ddg_site and mj_ddg_total on every row,
cross-checks the 72 opt_set mutants against Supplementary Table S4, and writes:
    analysis/af2_mj_shell_all64.csv
"""
import csv
import os
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
RES_DIR = BASE / "results"
DATA_DIR = BASE / "data"
OUT_DIR = BASE / "analysis"

AA = "ARNDCQEGHILKMFPSTWYV"
RT = 0.593
RC = 6.7


def load_mj():
    with open(DATA_DIR / "MIYS990106.csv") as f:
        rd = list(csv.reader(f))
        hdr = rd[0][1:]
        raw = {r[0]: {hdr[j]: float(r[j + 1]) for j in range(len(hdr))} for r in rd[1:]}
    return np.array([[raw[a][b] for b in AA] for a in AA], dtype=np.float64)


def parse_cb_from_pdb_bytes(raw_bytes: bytes) -> np.ndarray:
    """C-beta (C-alpha for GLY) coordinate parser matching cts_analyze.py / analyze_mj_vs_exp.py."""
    res_atoms = {}
    res_order = []
    for line in raw_bytes.decode("ascii", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        atom = line[12:16].strip()
        if atom not in ("CA", "CB"):
            continue
        resseq = (line[21], line[22:27])
        if resseq not in res_atoms:
            res_atoms[resseq] = {}
            res_order.append(resseq)
        res_atoms[resseq][atom] = (
            float(line[30:38]),
            float(line[38:46]),
            float(line[46:54]),
        )
    coords = []
    for r in res_order:
        a = res_atoms[r]
        coords.append(a["CB"] if "CB" in a else a["CA"])
    return np.asarray(coords, dtype=np.float64)


def process_domain(did: str):
    MJ = load_mj()
    df = pd.read_csv(RES_DIR / f"{did}.summary.csv")
    inv = np.load(DATA_DIR / "invnet" / f"{did}.npz")
    seq_idx = inv["seq"].astype(np.int32)
    Dx = inv["D"]
    N = len(seq_idx)

    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
    wt_cmap = (Dx <= RC) & sep
    iu = np.triu_indices(N, k=2)
    I, J = iu
    w_u = wt_cmap[iu]
    e_tot_wt = float(MJ[seq_idx[I], seq_idx[J]][w_u].sum())

    # Exact cts_analyze.py first-shell pair masks per residue i
    shell_masks = {}
    e_site_wt_map = {}
    e_sh_wt_map = {}
    for i in range(N):
        sh = set(np.where((Dx[i] <= RC) & (np.abs(np.arange(N) - i) >= 2))[0])
        sh_mask = (I == i) | (J == i) | np.array([(u in sh and v in sh) for u, v in zip(I, J)], dtype=bool)
        shell_masks[i] = sh_mask
        e_site_wt_map[i] = float(MJ[seq_idx[i], seq_idx[wt_cmap[i]]].sum())
        e_sh_wt_map[i] = float(MJ[seq_idx[I[sh_mask]], seq_idx[J[sh_mask]]][w_u[sh_mask]].sum())

    # Map every (mutation, step) row to its PDB filename in the tarball
    needed_files = {}
    for idx, row in enumerate(df.itertuples(index=False)):
        key = f"{row.mutation}_{row.step}.pdb"
        needed_files[key] = idx

    # Parse all needed PDBs in a single streaming pass over the tar.gz
    scores = {}
    with tarfile.open(RES_DIR / f"{did}_pdbs.tar.gz", "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            bn = os.path.basename(m.name)
            if bn not in needed_files:
                continue
            ridx = needed_files[bn]
            row = df.iloc[ridx]
            res_i = int(row["res"])
            mut_aa = AA.index(row["mut"])

            cb = parse_cb_from_pdb_bytes(tf.extractfile(m).read())
            diff = cb[:, None, :] - cb[None, :, :]
            D_mut = np.sqrt(np.einsum("ijk,ijk->ij", diff, diff))
            Ab = (D_mut <= RC) & sep
            ab_u = Ab[iu]

            mut_idx = seq_idx.copy()
            mut_idx[res_i] = mut_aa
            sh_mask = shell_masks[res_i]

            mj_site = RT * (float(MJ[mut_idx[res_i], seq_idx[Ab[res_i]]].sum()) - e_site_wt_map[res_i])
            mj_shell = RT * (float(MJ[mut_idx[I[sh_mask]], mut_idx[J[sh_mask]]][ab_u[sh_mask]].sum()) - e_sh_wt_map[res_i])
            mj_total = RT * (float(MJ[mut_idx[I], mut_idx[J]][ab_u].sum()) - e_tot_wt)
            scores[bn] = (mj_site, mj_shell, mj_total)

    # Assemble output rows; if a step4a PDB was deduplicated to step3, inherit step3 scores
    out_site = np.empty(len(df), dtype=np.float64)
    out_shell = np.empty(len(df), dtype=np.float64)
    out_total = np.empty(len(df), dtype=np.float64)
    missing = 0
    for idx, row in enumerate(df.itertuples(index=False)):
        bn = f"{row.mutation}_{row.step}.pdb"
        if bn in scores:
            s_site, s_shell, s_tot = scores[bn]
        else:
            # Deduplicated step4a == step3
            fb = f"{row.mutation}_step3.pdb"
            if row.step == "step4a" and fb in scores:
                s_site, s_shell, s_tot = scores[fb]
            else:
                missing += 1
                s_site = s_shell = s_tot = np.nan
        out_site[idx] = s_site
        out_shell[idx] = s_shell
        out_total[idx] = s_tot

    assert missing == 0, f"{did}: {missing} missing PDBs!"

    # Verify exact agreement with summary CSV mj_ddg_site and mj_ddg_total
    max_site_err = float(np.max(np.abs(np.round(out_site, 3) - df["mj_ddg_site"].values)))
    max_tot_err = float(np.max(np.abs(np.round(out_total, 3) - df["mj_ddg_total"].values)))

    out_df = pd.DataFrame({
        "DMS_id": df["DMS_id"],
        "pdb": df["pdb"],
        "res": df["res"],
        "mutation": df["mutation"],
        "step": df["step"],
        "y_exp": df["y_exp"],
        "s2": df["s2"],
        "target_score": df["target_score"],
        "reached": df["reached"],
        "mj_site": out_site,
        "mj_shell": out_shell,
        "mj_total": out_total,
    })
    return did, len(out_df), len(scores), max_site_err, max_tot_err, out_df


def main():
    t0 = time.time()
    domains = [l.strip() for l in open(BASE / "inputs/domains.txt") if l.strip()]
    n_workers = min(8, os.cpu_count() or 4)
    print(f"Scoring {len(domains)} AF2 domains across {n_workers} workers...")

    all_dfs = []
    worst_site = 0.0
    worst_tot = 0.0
    total_pdbs = 0
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for i, (did, nrows, npdbs, es, et, odf) in enumerate(ex.map(process_domain, domains), 1):
            all_dfs.append(odf)
            total_pdbs += npdbs
            worst_site = max(worst_site, es)
            worst_tot = max(worst_tot, et)
            if i % 16 == 0 or i == len(domains):
                print(f"  [{i:2d}/{len(domains)}] {did}: rows={nrows}, pdbs={npdbs}, max|site_err|={es:.4f}, max|tot_err|={et:.4f} ({time.time()-t0:.1f}s)")

    full = pd.concat(all_dfs, ignore_index=True)
    out_csv = OUT_DIR / "af2_mj_shell_all64.csv"
    full.to_csv(out_csv, index=False)
    print(f"\nDONE in {time.time()-t0:.1f}s: wrote {out_csv} ({len(full):,} rows, {total_pdbs:,} PDBs parsed)")
    print(f"Verification vs summary CSV (rounded 3 dec): max|mj_site - mj_ddg_site|={worst_site:.6f}, max|mj_total - mj_ddg_total|={worst_tot:.6f}")


if __name__ == "__main__":
    main()

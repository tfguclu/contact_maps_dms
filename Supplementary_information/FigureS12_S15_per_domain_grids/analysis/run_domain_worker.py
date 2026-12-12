#!/usr/bin/env python3
"""Compile-once-per-domain AF2 pair_bias worker for all 64 Tsuboyama domains (WT + Step 3 + Step 4a).

Compiles AlphaFold2 (model_1_ptm) ONCE per GPU worker and loops over all mutants assigned to
worker_id (idx % num_workers == worker_id), updating mutant sequence and masks dynamically
with zero JAX recompilation.

Usage:
  # Step A: generate shared WT.pdb once for the domain
  python scripts/run_domain_worker.py --did <DMS_id> --wt-only

  # Step B: run worker k of 4 across the domain's mutants (resumable)
  python scripts/run_domain_worker.py --did <DMS_id> --worker-id 0 --num-workers 4
"""
import argparse
import csv
import json
import os
import shutil
import time
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplconfig")

import jax
import jax.numpy as jnp
import numpy as np
import optax
import pandas as pd
from Bio.PDB import PDBIO, PDBParser
from colabdesign import mk_af_model

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
AA = "ARNDCQEGHILKMFPSTWYV"
RT = 0.593
RC = 6.7
LOWER_BREAKS = np.linspace(3.25, 50.75, 39)
UPPER_BREAKS = np.concatenate([LOWER_BREAKS[1:], [1e8]])


def load_mj():
    with open(DATA / "MIYS990106.csv") as f:
        rd = list(csv.reader(f))
        hdr = rd[0][1:]
        raw = {r[0]: {hdr[j]: float(r[j + 1]) for j in range(len(hdr))} for r in rd[1:]}
    return np.array([[raw[a][b] for b in AA] for a in AA], dtype=np.float64)


def parse_i_edges(s, i, D):
    out = []
    if isinstance(s, str) and s.strip():
        for tok in s.strip().split():
            j = int(tok.split(":")[0])
            a, b = (i, j) if i < j else (j, i)
            out.append((a, b, float(D[a, b]), "site"))
    return out


def build_mut_cmap(row, A_wt, D, seq_idx, MJ, step_name):
    i = int(row["res"])
    is4 = step_name == "step4a" and int(row["step"]) == 4
    br = parse_i_edges(row["broken4"] if is4 else row["broken"], i, D)
    fo = parse_i_edges(row["formed4"] if is4 else row["formed"], i, D)
    if is4 and isinstance(row.get("nb_changed", ""), str) and row["nb_changed"].strip():
        for tok in row["nb_changed"].strip().split():
            jk, op, _ = tok.split(":")
            j, k = map(int, jk.split("-"))
            a, b = (j, k) if j < k else (k, j)
            (fo if op == "f" else br).append((a, b, float(D[a, b]), "shell"))
    C = A_wt.copy()
    for a, b, *_ in br:
        C[a, b] = C[b, a] = 0
    for a, b, *_ in fo:
        C[a, b] = C[b, a] = 1
    wa, mu = AA.index(row["wt"]), AA.index(row["mut"])
    sc = RT * (MJ[mu, seq_idx[C[i] == 1]].sum() - MJ[wa, seq_idx[A_wt[i] == 1]].sum())
    for a, b, _, tag in br + fo:
        if tag == "shell":
            sc += RT * (1.0 if C[a, b] else -1.0) * MJ[seq_idx[a], seq_idx[b]]
    ref = float(row["s4"]) if step_name == "step4a" else float(row["s3"])
    assert abs(sc - ref) < 1e-4, f"Score mismatch {step_name} res={i} mut={row['mut']}: {sc} vs {ref}"
    return C, br, fo, ref


def extract_ca_cb(pdb_path: Path):
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("p", str(pdb_path))
    chain = next(next(struct.get_models()).get_chains())
    ca, cb = [], []
    for res in chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        c_a = res["CA"].get_coord()
        c_b = res["CB"].get_coord() if "CB" in res else c_a
        ca.append(c_a)
        cb.append(c_b)
    return np.asarray(ca, dtype=np.float64), np.asarray(cb, dtype=np.float64)


def kabsch_align(P: np.ndarray, Q: np.ndarray):
    t_P, t_Q = P.mean(axis=0), Q.mean(axis=0)
    P0, Q0 = P - t_P, Q - t_Q
    U, _, Vt = np.linalg.svd(P0.T @ Q0)
    D = np.diag([1.0, 1.0, 1.0 if np.linalg.det(Vt.T @ U.T) >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    P_aln = P0 @ R.T + t_Q
    disp = np.linalg.norm(P_aln - Q, axis=1)
    return R, t_P, t_Q, P_aln, disp, float(np.sqrt((disp ** 2).mean()))


def save_aligned_disp_pdb(src_pdb: Path, ref_ca: np.ndarray, out_pdb: Path):
    ca_src, _ = extract_ca_cb(src_pdb)
    R, t_P, t_Q, _, disp, rmsd = kabsch_align(ca_src, ref_ca)
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("m", str(src_pdb))
    chain = next(next(struct.get_models()).get_chains())
    idx = 0
    for res in chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        d_i = float(disp[idx])
        for atom in res:
            coord = (atom.get_coord().astype(np.float64) - t_P) @ R.T + t_Q
            atom.set_coord(coord.astype(np.float32))
            atom.set_bfactor(round(d_i, 2))
        idx += 1
    io = PDBIO()
    io.set_structure(struct)
    tmp_out = out_pdb.with_suffix(".pdb.tmp")
    io.save(str(tmp_out))
    os.replace(tmp_out, out_pdb)
    return disp, rmsd


def wt_dist_to_init_dgram(wt_dist: np.ndarray, sigma: float = 2.0) -> np.ndarray:
    bin_centers = 0.5 * (LOWER_BREAKS + np.minimum(UPPER_BREAKS, 52.0))
    diff = (wt_dist[:, :, None] - bin_centers[None, None, :]) / sigma
    logits = (-0.5 * (diff ** 2)).astype(np.float32)
    return np.asarray(jax.nn.softmax(logits, axis=-1), dtype=np.float32)


def build_domain_model(wt_seq: str, wt_dist: np.ndarray, model_name: str):
    """Compile AF2 pair_bias model ONCE for the domain's length L."""
    L = len(wt_seq)

    def pre_cb(inputs, params):
        pb = params["pair_bias"]
        pb = 0.5 * (pb + jnp.swapaxes(pb, 0, 1))
        inputs["pair_bias"] = pb

    def loss_cb(inputs, outputs, params, aux):
        pos = outputs["structure_module"]["final_atom_positions"]
        p_cb = jnp.where(inputs["opt_is_gly"][:, None], pos[:, 1, :], pos[:, 3, :])
        dist = jnp.sqrt(jnp.sum((p_cb[:, None, :] - p_cb[None, :, :]) ** 2, axis=-1) + 1e-8)
        km = inputs["opt_keep_mask"]
        am = inputs["opt_absent_mask"]
        fm = inputs["opt_form_mask"]
        bm = inputs["opt_break_mask"]
        l_keep = jnp.sum(km * (jax.nn.relu(dist - 6.7) ** 2)) / jnp.maximum(jnp.sum(km), 1.0)
        l_abs = jnp.sum(am * (jax.nn.relu(7.0 - dist) ** 2)) / jnp.maximum(jnp.sum(am), 1.0)
        l_form = jnp.sum(fm * (jax.nn.relu(dist - 6.2) ** 2)) / jnp.maximum(jnp.sum(fm), 1.0)
        l_break = jnp.sum(bm * (jax.nn.relu(7.4 - dist) ** 2)) / jnp.maximum(jnp.sum(bm), 1.0)
        l_plddt = 1.0 - jnp.mean(aux["plddt"])
        l_reg = jnp.mean(params["pair_bias"] ** 2)
        return {
            "keep": 4.0 * l_keep,
            "absent": 8.0 * l_abs,
            "form": 12.0 * l_form,
            "break": 12.0 * l_break,
            "plddt_pen": 1.0 * l_plddt,
            "reg": 0.05 * l_reg,
        }

    af = mk_af_model(
        protocol="hallucination",
        use_templates=True,
        data_dir=str(ROOT),
        model_names=[model_name],
        pre_callback=pre_cb,
        loss_callback=loss_cb,
    )
    af.prep_inputs(length=L)
    af.set_seq(seq=wt_seq)
    af.set_opt(hard=True, soft=False, temp=1.0, dropout=False, pssm_hard=True)
    af.set_args(shuffle_first=False)
    af.set_weights(con=0.0, plddt=0.0, pae=0.0)
    af.set_seed(0)

    af._inputs["batch"] = {
        "aatype": np.full(L, 21, dtype=np.int32),
        "dgram": wt_dist_to_init_dgram(wt_dist, sigma=2.0),
    }
    af._inputs["rm_template"] = np.full(L, False)
    af._inputs["rm_template_seq"] = np.full(L, True)
    af._inputs["rm_template_sc"] = np.full(L, True)

    zeros = np.zeros((L, L), dtype=np.float32)
    af._inputs["opt_is_gly"] = np.array([c == "G" for c in wt_seq], dtype=np.bool_)
    af._inputs["opt_keep_mask"] = zeros
    af._inputs["opt_absent_mask"] = zeros
    af._inputs["opt_form_mask"] = zeros
    af._inputs["opt_break_mask"] = zeros
    af._params["pair_bias"] = np.zeros((L, L, 128), dtype=np.float32)
    af._inputs["pair_bias"] = np.zeros((L, L, 128), dtype=np.float32)
    return af


def optimize_map(af, seq: str, wt_dist: np.ndarray, wt_cmap: np.ndarray, target_cmap: np.ndarray,
                 model_name: str, n_steps: int, lr: float, recycles: int, eval_recycles: int, out_pdb: Path):
    L = len(seq)
    sep = np.abs(np.subtract.outer(np.arange(L), np.arange(L))) >= 2
    af.set_seq(seq=seq)
    af._inputs["opt_is_gly"] = np.array([c == "G" for c in seq], dtype=np.bool_)
    af._inputs["opt_keep_mask"] = ((wt_cmap == 1) & (target_cmap == 1) & sep).astype(np.float32)
    af._inputs["opt_absent_mask"] = ((wt_cmap == 0) & (target_cmap == 0) & (wt_dist <= 9.5) & sep).astype(np.float32)
    af._inputs["opt_form_mask"] = ((wt_cmap == 0) & (target_cmap == 1) & sep).astype(np.float32)
    af._inputs["opt_break_mask"] = ((wt_cmap == 1) & (target_cmap == 0) & sep).astype(np.float32)

    init_pb = np.zeros((L, L, 128), dtype=np.float32)
    af._params["pair_bias"] = init_pb.copy()

    optimizer = optax.chain(optax.clip_by_global_norm(1.0), optax.adam(lr))
    opt_state = optimizer.init(jnp.asarray(init_pb))

    best_loss = float("inf")
    best_pb = init_pb.copy()
    best_step = 0
    t0 = time.time()

    for step in range(n_steps):
        af.set_seed(0)
        af.run(num_recycles=recycles, models=[model_name], backprop=True)
        lv = float(af.aux["loss"])
        if lv < best_loss:
            best_loss = lv
            best_pb = af._params["pair_bias"].copy()
            best_step = step
        g = jnp.asarray(af.aux["grad"]["pair_bias"])
        cur = jnp.asarray(af._params["pair_bias"])
        updates, opt_state = optimizer.update(g, opt_state, cur)
        af._params["pair_bias"] = np.asarray(optax.apply_updates(cur, updates), dtype=np.float32)

    af._params["pair_bias"] = best_pb
    af.set_seed(0)
    af.run(num_recycles=eval_recycles, models=[model_name], backprop=False)
    eval_loss = float(af.aux["loss"])
    dt = time.time() - t0
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    af.save_pdb(str(out_pdb))
    return dict(
        best_step=best_step,
        opt_loss=round(best_loss, 4),
        eval_loss=round(eval_loss, 4),
        plddt=round(float(af.aux["plddt"].mean()), 3),
        ptm=round(float(af.aux["ptm"]), 3),
        time_s=round(dt, 1),
    )


def evaluate_pdb(pdb_path: Path, wt_cb: np.ndarray, wt_cmap: np.ndarray, target_cmap: np.ndarray,
                 wt_idx: np.ndarray, mut_idx: np.ndarray, res_i: int, MJ: np.ndarray, br, fo):
    L = len(wt_idx)
    sep = np.abs(np.subtract.outer(np.arange(L), np.arange(L))) >= 2
    iu = np.triu_indices(L, k=2)
    _, cb = extract_ca_cb(pdb_path)
    D = np.linalg.norm(cb[:, None, :] - cb[None, :, :], axis=-1)
    D_wt = np.linalg.norm(wt_cb[:, None, :] - wt_cb[None, :, :], axis=-1)

    A_opt = ((D <= RC) & sep).astype(np.uint8)
    A_wt_pred = ((D_wt <= RC) & sep).astype(np.uint8)
    edited_mask = (target_cmap != wt_cmap) & sep

    pos = target_cmap[iu] == 1
    sat_67 = float((D[iu][pos] <= RC).mean()) if pos.any() else np.nan
    unreq_flips = int(((A_opt[iu] != A_wt_pred[iu]) & (~edited_mask[iu])).sum())

    # Target-comparable MJ ddG: subtract the original crystal WT input graph (wt_cmap)
    e_site_mut = MJ[mut_idx[res_i], wt_idx[A_opt[res_i] == 1]].sum()
    e_site_wt_cryst = MJ[wt_idx[res_i], wt_idx[wt_cmap[res_i] == 1]].sum()
    e_site_wt_pred = MJ[wt_idx[res_i], wt_idx[A_wt_pred[res_i] == 1]].sum()
    mj_site = round(float(RT * (e_site_mut - e_site_wt_cryst)), 3)
    mj_site_vs_wtpred = round(float(RT * (e_site_mut - e_site_wt_pred)), 3)

    e_tot_mut = MJ[mut_idx[iu[0]], mut_idx[iu[1]]][A_opt[iu] == 1].sum()
    e_tot_wt_cryst = MJ[wt_idx[iu[0]], wt_idx[iu[1]]][wt_cmap[iu] == 1].sum()
    e_tot_wt_pred = MJ[wt_idx[iu[0]], wt_idx[iu[1]]][A_wt_pred[iu] == 1].sum()
    mj_tot = round(float(RT * (e_tot_mut - e_tot_wt_cryst)), 3)
    mj_tot_vs_wtpred = round(float(RT * (e_tot_mut - e_tot_wt_pred)), 3)

    n_needed, n_newly_sat = 0, 0
    for a, b, *_ in br:
        if D_wt[a, b] <= RC:
            n_needed += 1
            if D[a, b] > RC:
                n_newly_sat += 1
    for a, b, *_ in fo:
        if D_wt[a, b] > RC:
            n_needed += 1
            if D[a, b] <= RC:
                n_newly_sat += 1
    br_open = round(float(np.mean([D[a, b] > RC for a, b, *_ in br])), 3) if br else None
    fo_close = round(float(np.mean([D[a, b] <= RC for a, b, *_ in fo])), 3) if fo else None
    return dict(
        contact_sat_67=round(sat_67, 3),
        broken_opened_67=br_open,
        formed_closed_67=fo_close,
        n_needed=n_needed,
        n_newly_sat=n_newly_sat,
        newly_sat_frac=round(n_newly_sat / n_needed, 3) if n_needed > 0 else np.nan,
        unreq_flips=unreq_flips,
        mj_ddg_site=mj_site,
        mj_ddg_total=mj_tot,
        mj_ddg_site_vs_wtpred=mj_site_vs_wtpred,
        mj_ddg_total_vs_wtpred=mj_tot_vs_wtpred,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--did", required=True, help="DMS_id (e.g., SPTN1_CHICK_Tsuboyama_2023_1TUD)")
    ap.add_argument("--wt-only", action="store_true", help="Only fold shared WT.pdb and exit")
    ap.add_argument("--worker-id", type=int, default=0)
    ap.add_argument("--num-workers", type=int, default=4)
    ap.add_argument("--steps", type=int, default=60)
    ap.add_argument("--lr", type=float, default=0.05)
    ap.add_argument("--recycles", type=int, default=3)
    ap.add_argument("--eval-recycles", type=int, default=3)
    ap.add_argument("--model", default="model_1_ptm")
    ap.add_argument("--max-mutants", type=int, default=0, help="Optional cap for pilot testing (0 = all)")
    ap.add_argument("--work-dir", default=None)
    args = ap.parse_args()

    did = args.did
    pdb_id = did.split("_")[-1]
    work_dir = Path(args.work_dir) if args.work_dir else (ROOT / "work" / did)
    pdb_out_dir = work_dir / "pdbs"
    pdb_out_dir.mkdir(parents=True, exist_ok=True)

    Z = np.load(DATA / "invnet" / f"{did}.npz")
    D, seq_idx = Z["D"], Z["seq"]
    L = len(seq_idx)
    wt_seq = "".join(AA[k] for k in seq_idx)
    sep = np.abs(np.subtract.outer(np.arange(L), np.arange(L))) >= 2
    wt_cmap = ((D <= RC) & sep).astype(np.uint8)
    MJ = load_mj()

    wt_pdb_pred = work_dir / "WT.pdb"
    wt_json = work_dir / "wt_metrics.json"
    if args.wt_only:
        if wt_pdb_pred.exists() and wt_json.exists():
            print(f"[{did}] WT.pdb and wt_metrics.json already exist, skipping.", flush=True)
            return
        print(f"[{did}] Compiling AF2 ({args.model}, L={L}) for WT...", flush=True)
        af = build_domain_model(wt_seq, D, args.model)
        wt_tmp = work_dir / "WT.pdb.tmp"
        res = optimize_map(af, wt_seq, D, wt_cmap, wt_cmap, args.model, args.steps, args.lr, args.recycles, args.eval_recycles, wt_tmp)
        os.replace(wt_tmp, wt_pdb_pred)
        _, wt_cb_chk = extract_ca_cb(wt_pdb_pred)
        D_pred = np.linalg.norm(wt_cb_chk[:, None, :] - wt_cb_chk[None, :, :], axis=-1)
        iu = np.triu_indices(L, k=2)
        wt_sat = float((D_pred[iu][wt_cmap[iu] == 1] <= RC).mean()) if (wt_cmap[iu] == 1).any() else np.nan
        wt_d_mae = float(np.abs(D_pred[iu] - D[iu]).mean())
        wt_meta = dict(DMS_id=did, pdb=pdb_id, L=L, wt_edges=int((wt_cmap[iu] == 1).sum()),
                       wt_contact_sat_67=round(wt_sat, 3), wt_cb_d_mae=round(wt_d_mae, 3), **res)
        wt_json_tmp = work_dir / "wt_metrics.json.tmp"
        wt_json_tmp.write_text(json.dumps(wt_meta, indent=2) + "\n")
        os.replace(wt_json_tmp, wt_json)
        print(f"[{did}] WT done: pLDDT={res['plddt']} pTM={res['ptm']} sat6.7={wt_sat:.3f} d_mae={wt_d_mae:.2f}A loss={res['eval_loss']} ({res['time_s']}s)", flush=True)
        return

    assert wt_pdb_pred.exists(), f"Missing {wt_pdb_pred}; run --wt-only first"
    wt_ca, wt_cb = extract_ca_cb(wt_pdb_pred)

    df3 = pd.read_csv(DATA / "step3" / f"{did}.csv")
    df4a = pd.read_csv(DATA / "step4a" / f"{did}.csv")
    if args.max_mutants > 0:
        df3 = df3.iloc[: args.max_mutants].copy()
        df4a = df4a.iloc[: args.max_mutants].copy()

    wcsv = work_dir / f"worker_{args.worker_id}.csv"
    done_keys = set()
    rows = []
    if wcsv.exists():
        prev = pd.read_csv(wcsv)
        rows = prev.to_dict("records")
        for r in rows:
            done_keys.add((int(r["res"]), str(r["mut"]), str(r["step"])))

    my_indices = [idx for idx in range(len(df3)) if idx % args.num_workers == args.worker_id]
    def _done(idx):
        r = df3.iloc[idx]
        i, w, m = int(r["res"]), str(r["wt"]), str(r["mut"])
        lbl = f"{w}{i + 1}{m}"
        p3, p4 = pdb_out_dir / f"{lbl}_step3.pdb", pdb_out_dir / f"{lbl}_step4a.pdb"
        return ((i, m, "step3") in done_keys and (i, m, "step4a") in done_keys
                and p3.exists() and p3.stat().st_size > 0
                and p4.exists() and p4.stat().st_size > 0)
    pending = [idx for idx in my_indices if not _done(idx)]
    if not pending:
        print(f"[{did} w{args.worker_id}] All {len(my_indices)} assigned mutants already done.", flush=True)
        return

    print(f"[{did} w{args.worker_id}] Compiling AF2 once (L={L}) for {len(pending)}/{len(my_indices)} pending mutants...", flush=True)
    af = build_domain_model(wt_seq, D, args.model)
    tmp_pdb = work_dir / f"_tmp_w{args.worker_id}.pdb"

    for n_done, idx in enumerate(pending, 1):
        r3 = df3.iloc[idx]
        r4a = df4a.iloc[idx]
        res_i = int(r3["res"])
        wt_aa, mut_aa = str(r3["wt"]), str(r3["mut"])
        mut_label = f"{wt_aa}{res_i + 1}{mut_aa}"
        mut_seq = wt_seq[:res_i] + mut_aa + wt_seq[res_i + 1 :]
        mut_idx = seq_idx.copy()
        mut_idx[res_i] = AA.index(mut_aa)

        C3, br3, fo3, sc3 = build_mut_cmap(r3, wt_cmap, D, seq_idx, MJ, "step3")
        C4a, br4a, fo4a, sc4a = build_mut_cmap(r4a, wt_cmap, D, seq_idx, MJ, "step4a")

        cache = {}
        for st, C, br, fo, tgt_sc, rrow in [
            ("step3", C3, br3, fo3, sc3, r3),
            ("step4a", C4a, br4a, fo4a, sc4a, r4a),
        ]:
            out_pdb = pdb_out_dir / f"{mut_label}_{st}.pdb"
            if (res_i, mut_aa, st) in done_keys and out_pdb.exists() and out_pdb.stat().st_size > 0:
                continue
            ckey = C.tobytes()
            if ckey in cache:
                prev_pdb, prev_res = cache[ckey]
                shutil.copy2(prev_pdb, out_pdb)
                res_opt = dict(prev_res, time_s=0.0)
                disp, rmsd = save_aligned_disp_pdb(out_pdb, wt_ca, out_pdb)
            else:
                res_opt = optimize_map(af, mut_seq, D, wt_cmap, C, args.model, args.steps, args.lr, args.recycles, args.eval_recycles, tmp_pdb)
                disp, rmsd = save_aligned_disp_pdb(tmp_pdb, wt_ca, out_pdb)
                cache[ckey] = (out_pdb, res_opt)

            ev = evaluate_pdb(out_pdb, wt_cb, wt_cmap, C, seq_idx, mut_idx, res_i, MJ, br, fo)
            rows.append(dict(
                DMS_id=did, pdb=pdb_id, res=res_i, wt=wt_aa, mut=mut_aa, mutation=mut_label, step=st,
                y_exp=round(float(r3["y"]), 4), s2=round(float(r3["s2"]), 4), target_score=round(tgt_sc, 4),
                reached=bool(rrow["reached4"] if st == "step4a" else rrow["reached"]),
                n_broken=len(br), n_formed=len(fo),
                rmsd_to_wt=round(rmsd, 3), max_ca_disp=round(float(disp.max()), 3),
                site_ca_disp=round(float(disp[res_i]), 3), **res_opt, **ev,
            ))
            done_keys.add((res_i, mut_aa, st))

        wcsv_tmp = wcsv.with_suffix(".csv.tmp")
        pd.DataFrame(rows).to_csv(wcsv_tmp, index=False)
        os.replace(wcsv_tmp, wcsv)
        if n_done == 1 or n_done % 10 == 0 or n_done == len(pending):
            print(f"[{did} w{args.worker_id}] {n_done}/{len(pending)} ({mut_label}) done", flush=True)

    if tmp_pdb.exists():
        tmp_pdb.unlink()
    print(f"[{did} w{args.worker_id}] Finished all assigned mutants.", flush=True)


if __name__ == "__main__":
    main()

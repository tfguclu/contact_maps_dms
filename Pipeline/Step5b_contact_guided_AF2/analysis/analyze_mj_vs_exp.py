#!/usr/bin/env python3
"""Full 64-domain MJ vs experimental stability analysis for Step 3 and Step 4a.

Reads all 64 domain summaries, WT quality JSONs, input step4a metadata, and
(for step4a mutants with nb_changed shell edits) computes exact 3D shell MJ
contributions directly from results/<DMS_id>_pdbs.tar.gz to decompose:
    mj_ddg_total = mj_ddg_site + mj_ddg_shell + mj_ddg_collateral
where mj_ddg_targeted = mj_ddg_site + mj_ddg_shell.

Outputs tables and publication-grade figures under:
    MN5_full_AF2_3_dec/analysis/
"""
import csv
import json
import os
import tarfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

BASE = Path("/Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/MN5_full_AF2_3_dec")
RES_DIR = BASE / "results"
DATA_DIR = BASE / "data"
OUT_DIR = BASE / "analysis"
FIG_DIR = OUT_DIR / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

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
    """Fast C-beta (C-alpha for GLY) coordinate parser from raw PDB bytes."""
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
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        res_atoms[resseq][atom] = (x, y, z)
    coords = []
    for r in res_order:
        a = res_atoms[r]
        coords.append(a["CB"] if "CB" in a else a["CA"])
    return np.asarray(coords, dtype=np.float64)


def parse_nb_changed(nb_str):
    edges = []
    if isinstance(nb_str, str) and nb_str.strip():
        for tok in nb_str.strip().split():
            jk, op, _ = tok.split(":")
            j, k = map(int, jk.split("-"))
            a, b = (j, k) if j < k else (k, j)
            edges.append((a, b, op))  # op: 'b' break, 'f' form
    return edges


def safe_metrics(x, y):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    if len(x) < 3 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return dict(r=np.nan, rho=np.nan, mae=np.nan, rmse=np.nan, bias=np.nan, n=len(x))
    return dict(
        r=float(pearsonr(x, y)[0]),
        rho=float(spearmanr(x, y)[0]),
        mae=float(np.mean(np.abs(x - y))),
        rmse=float(np.sqrt(np.mean((x - y) ** 2))),
        bias=float(np.mean(x - y)),
        n=int(len(x)),
    )


def main():
    MJ = load_mj()
    domains = [l.strip() for l in open(BASE / "inputs/domains.txt") if l.strip()]
    print(f"Loading {len(domains)} domains + computing exact 3D shell MJ from PDB tarballs...")

    dfs = []
    wts = []
    for idx, d in enumerate(domains):
        df = pd.read_csv(RES_DIR / f"{d}.summary.csv")
        wt = json.load(open(RES_DIR / f"{d}.wt.json"))
        wts.append(wt)

        s4_meta = pd.read_csv(
            DATA_DIR / "step4a" / f"{d}.csv",
            usecols=["res", "mut", "step", "s3", "s4", "strain", "strain4", "n_break_nb", "n_form_nb", "nb_changed"],
        ).rename(columns={"step": "s4_orig_step", "s3": "s3_ref", "s4": "s4_ref"})
        df = df.merge(s4_meta, on=["res", "mut"], how="left")

        inv = np.load(DATA_DIR / "invnet" / f"{d}.npz")
        wt_idx = inv["seq"].astype(np.int32)
        D_wt = inv["D"]
        L_dom = len(wt_idx)
        sep = np.abs(np.subtract.outer(np.arange(L_dom), np.arange(L_dom))) >= 2
        wt_cmap = ((D_wt <= RC) & sep).astype(np.uint8)

        # Compute exact target_shell and 3D realized mj_ddg_shell for step4a rows with nb_changed
        df["target_shell"] = 0.0
        df["mj_ddg_shell"] = 0.0
        df["mj_ddg_shell_vs_wtpred"] = 0.0
        df["shell_sat_frac"] = np.nan

        nb_mask = (df["step"] == "step4a") & (df["nb_changed"].fillna("").str.strip() != "")
        nb_rows = df.loc[nb_mask]

        if len(nb_rows) > 0:
            wanted = {f"{r.mutation}_step4a.pdb": r.Index for r in nb_rows.itertuples()}
            parsed_edges = {r.Index: parse_nb_changed(r.nb_changed) for r in nb_rows.itertuples()}

            with tarfile.open(RES_DIR / f"{d}_pdbs.tar.gz", "r:gz") as tf:
                members = tf.getmembers()
                wt_member = next(m for m in members if os.path.basename(m.name) == "WT.pdb")
                wt_cb = parse_cb_from_pdb_bytes(tf.extractfile(wt_member).read())
                D_wt_pred = np.linalg.norm(wt_cb[:, None, :] - wt_cb[None, :, :], axis=-1)
                A_wt_pred = (D_wt_pred <= RC).astype(np.uint8)

                for m in members:
                    bn = os.path.basename(m.name)
                    if bn not in wanted:
                        continue
                    ridx = wanted[bn]
                    cb = parse_cb_from_pdb_bytes(tf.extractfile(m).read())
                    edges = parsed_edges[ridx]

                    t_shell = 0.0
                    m_shell = 0.0
                    m_shell_wtp = 0.0
                    sat_cnt = 0
                    for a, b, op in edges:
                        e_ab = RT * MJ[wt_idx[a], wt_idx[b]]
                        tgt_ab = 1 if op == "f" else 0
                        t_shell += e_ab * (tgt_ab - int(wt_cmap[a, b]))
                        dab = float(np.linalg.norm(cb[a] - cb[b]))
                        obs_ab = 1 if dab <= RC else 0
                        m_shell += e_ab * (obs_ab - int(wt_cmap[a, b]))
                        m_shell_wtp += e_ab * (obs_ab - int(A_wt_pred[a, b]))
                        if obs_ab == tgt_ab:
                            sat_cnt += 1

                    df.at[ridx, "target_shell"] = round(t_shell, 4)
                    df.at[ridx, "mj_ddg_shell"] = round(m_shell, 4)
                    df.at[ridx, "mj_ddg_shell_vs_wtpred"] = round(m_shell_wtp, 4)
                    df.at[ridx, "shell_sat_frac"] = round(sat_cnt / len(edges), 4)

        dfs.append(df)
        if (idx + 1) % 16 == 0:
            print(f"  processed {idx + 1}/{len(domains)} domains...")

    all_df = pd.concat(dfs, ignore_index=True)
    wt_df = pd.DataFrame(wts)
    all_df = all_df.merge(
        wt_df[["DMS_id", "L", "wt_edges", "wt_contact_sat_67", "wt_cb_d_mae", "plddt", "eval_loss"]].rename(
            columns={"plddt": "wt_plddt", "eval_loss": "wt_eval_loss"}
        ),
        on="DMS_id",
        how="left",
    )

    # Derived columns
    all_df["n_edits"] = all_df["n_broken"] + all_df["n_formed"]
    all_df["is_step4_diff"] = all_df["nb_changed"].fillna("").str.strip() != ""
    all_df["is_step4_attempted"] = all_df["s4_orig_step"] == 4
    all_df["target_site"] = all_df["target_score"] - all_df["target_shell"]
    all_df["mj_ddg_targeted"] = all_df["mj_ddg_site"] + all_df["mj_ddg_shell"]
    all_df["mj_ddg_targeted_vs_wtpred"] = all_df["mj_ddg_site_vs_wtpred"] + all_df["mj_ddg_shell_vs_wtpred"]
    all_df["mj_ddg_collateral"] = all_df["mj_ddg_total"] - all_df["mj_ddg_targeted"]
    all_df["mj_ddg_collateral_vs_wtpred"] = all_df["mj_ddg_total_vs_wtpred"] - all_df["mj_ddg_targeted_vs_wtpred"]
    all_df["abs_err_s2"] = np.abs(all_df["y_exp"] - all_df["s2"])

    # Verify step4a shell decomposition sanity
    s4_nb = all_df[(all_df["step"] == "step4a") & (all_df["n_break_nb"] + all_df["n_form_nb"] > 0)]
    print(f"\nStep 4a shell-edited mutants: {len(s4_nb):,} | mean shell_sat_frac = {s4_nb['shell_sat_frac'].mean():.4f} (median {s4_nb['shell_sat_frac'].median():.4f})")
    print(f"Step 4a shell MJ vs target_shell: r={pearsonr(s4_nb['mj_ddg_shell'], s4_nb['target_shell'])[0]:.4f}, MAE={np.mean(np.abs(s4_nb['mj_ddg_shell'] - s4_nb['target_shell'])):.4f} kcal/mol")

    # =========================================================================
    # 1. Per-domain table
    # =========================================================================
    score_cols = [
        "s2",
        "target_score",
        "mj_ddg_site",
        "mj_ddg_site_vs_wtpred",
        "mj_ddg_targeted",
        "mj_ddg_targeted_vs_wtpred",
        "mj_ddg_total",
        "mj_ddg_total_vs_wtpred",
    ]
    per_dom_rows = []
    for d, g_dom in all_df.groupby("DMS_id", sort=True):
        wt_row = wt_df[wt_df["DMS_id"] == d].iloc[0]
        row = {
            "DMS_id": d,
            "pdb": wt_row["pdb"],
            "L": int(wt_row["L"]),
            "wt_edges": int(wt_row["wt_edges"]),
            "wt_contact_sat_67": float(wt_row["wt_contact_sat_67"]),
            "wt_cb_d_mae": float(wt_row["wt_cb_d_mae"]),
            "wt_plddt": float(wt_row["plddt"]),
            "n_mutants": int((g_dom["step"] == "step3").sum()),
            "n_step4_diff": int(((g_dom["step"] == "step4a") & g_dom["is_step4_diff"]).sum()),
        }
        for step in ["step3", "step4a"]:
            g = g_dom[g_dom["step"] == step]
            row[f"{step}_reached_frac"] = float(g["reached"].mean())
            row[f"{step}_newly_sat_mean"] = float(g.loc[g["n_needed"] > 0, "newly_sat_frac"].mean())
            row[f"{step}_contact_sat_mean"] = float(g["contact_sat_67"].mean())
            row[f"{step}_rmsd_mean"] = float(g["rmsd_to_wt"].mean())
            row[f"{step}_unreq_flips_mean"] = float(g["unreq_flips"].mean())
            row[f"{step}_plddt_mean"] = float(g["plddt"].mean())
            row[f"{step}_collateral_abs_mean"] = float(np.abs(g["mj_ddg_collateral"]).mean())
            for col in score_cols:
                m_exp = safe_metrics(g[col], g["y_exp"])
                row[f"{step}_{col}_r_exp"] = round(m_exp["r"], 4)
                row[f"{step}_{col}_rho_exp"] = round(m_exp["rho"], 4)
                row[f"{step}_{col}_mae_exp"] = round(m_exp["mae"], 4)
                row[f"{step}_{col}_rmse_exp"] = round(m_exp["rmse"], 4)
                if col not in ("s2", "target_score"):
                    m_tgt = safe_metrics(g[col], g["target_score"])
                    row[f"{step}_{col}_r_tgt"] = round(m_tgt["r"], 4)
                    row[f"{step}_{col}_rho_tgt"] = round(m_tgt["rho"], 4)
                    row[f"{step}_{col}_mae_tgt"] = round(m_tgt["mae"], 4)
            # Non-identical subset per domain
            g_diff = g[g["is_step4_diff"]]
            if len(g_diff) >= 15:
                for col in ["s2", "target_score", "mj_ddg_site", "mj_ddg_targeted", "mj_ddg_total"]:
                    md = safe_metrics(g_diff[col], g_diff["y_exp"])
                    row[f"{step}_diff_{col}_r_exp"] = round(md["r"], 4)
                    row[f"{step}_diff_{col}_rho_exp"] = round(md["rho"], 4)
                    row[f"{step}_diff_{col}_mae_exp"] = round(md["mae"], 4)
        per_dom_rows.append(row)

    per_dom_df = pd.DataFrame(per_dom_rows)
    per_dom_df.to_csv(OUT_DIR / "per_domain_mj_vs_exp.csv", index=False)

    # =========================================================================
    # 2. Overall summary table (All 64, WT<=2.5A [58], WT<1.5A [47], Diff subset)
    # =========================================================================
    summary_rows = []
    subsets = [
        ("all_64", all_df["DMS_id"].isin(set(wt_df["DMS_id"])), 64),
        ("wt_mae_le_2.5", all_df["wt_cb_d_mae"] <= 2.5, int((wt_df["wt_cb_d_mae"] <= 2.5).sum())),
        ("wt_mae_lt_1.5", all_df["wt_cb_d_mae"] < 1.5, int((wt_df["wt_cb_d_mae"] < 1.5).sum())),
        ("wt_mae_gt_2.5", all_df["wt_cb_d_mae"] > 2.5, int((wt_df["wt_cb_d_mae"] > 2.5).sum())),
        ("step4_diff_only", all_df["is_step4_diff"], int((per_dom_df["n_step4_diff"] >= 15).sum())),
        ("reached_true", all_df["reached"] == True, 64),
        ("reached_false", all_df["reached"] == False, 64),
    ]
    for sub_name, mask, n_dom_expected in subsets:
        for step in ["step3", "step4a"]:
            sub = all_df[(all_df["step"] == step) & mask]
            for ref_name, ref_col in [("y_exp", "y_exp"), ("target_score", "target_score")]:
                for col in score_cols:
                    if ref_name == "target_score" and col in ("s2", "target_score"):
                        continue
                    pm = safe_metrics(sub[col], sub[ref_col])
                    dom_rs, dom_rhos, dom_maes, dom_rmses = [], [], [], []
                    for _, gd in sub.groupby("DMS_id"):
                        if len(gd) < 15:
                            continue
                        dm = safe_metrics(gd[col], gd[ref_col])
                        if np.isfinite(dm["r"]):
                            dom_rs.append(dm["r"])
                            dom_rhos.append(dm["rho"])
                            dom_maes.append(dm["mae"])
                            dom_rmses.append(dm["rmse"])
                    summary_rows.append(dict(
                        subset=sub_name,
                        step=step,
                        reference=ref_name,
                        metric=col,
                        n_mutants=len(sub),
                        n_domains=len(dom_rs),
                        pooled_r=round(pm["r"], 4),
                        pooled_rho=round(pm["rho"], 4),
                        pooled_mae=round(pm["mae"], 4),
                        pooled_rmse=round(pm["rmse"], 4),
                        pooled_bias=round(pm["bias"], 4),
                        dom_mean_r=round(float(np.mean(dom_rs)), 4) if dom_rs else np.nan,
                        dom_med_r=round(float(np.median(dom_rs)), 4) if dom_rs else np.nan,
                        dom_mean_rho=round(float(np.mean(dom_rhos)), 4) if dom_rhos else np.nan,
                        dom_med_rho=round(float(np.median(dom_rhos)), 4) if dom_rhos else np.nan,
                        dom_mean_mae=round(float(np.mean(dom_maes)), 4) if dom_maes else np.nan,
                        dom_mean_rmse=round(float(np.mean(dom_rmses)), 4) if dom_rmses else np.nan,
                    ))

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(OUT_DIR / "overall_summary.csv", index=False)

    # =========================================================================
    # 3. Print rich console summary
    # =========================================================================
    print("\n================ ALL 64 DOMAINS vs y_exp (Per-Domain Mean / Median & Pooled) ================")
    for step in ["step3", "step4a"]:
        print(f"\n--- {step.upper()} (64 domains, n=65,887) ---")
        s = summary_df[(summary_df["subset"] == "all_64") & (summary_df["step"] == step) & (summary_df["reference"] == "y_exp")]
        for r in s.itertuples():
            print(f"  {r.metric:27s} | dom r={r.dom_mean_r:+.4f} (med {r.dom_med_r:+.4f}) | dom rho={r.dom_mean_rho:+.4f} (med {r.dom_med_rho:+.4f}) | MAE={r.dom_mean_mae:.3f} | pooled r={r.pooled_r:+.4f} rho={r.pooled_rho:+.4f} bias={r.pooled_bias:+.3f}")

    print("\n================ ALL 64 DOMAINS 3D MJ vs target_score ================")
    for step in ["step3", "step4a"]:
        print(f"\n--- {step.upper()} vs target_score ---")
        s = summary_df[(summary_df["subset"] == "all_64") & (summary_df["step"] == step) & (summary_df["reference"] == "target_score")]
        for r in s.itertuples():
            print(f"  {r.metric:27s} | dom r={r.dom_mean_r:+.4f} (med {r.dom_med_r:+.4f}) | dom rho={r.dom_mean_rho:+.4f} (med {r.dom_med_rho:+.4f}) | MAE={r.dom_mean_mae:.3f} | bias={r.pooled_bias:+.3f}")

    print("\n================ NON-IDENTICAL SUBSET (actual map differs, n=15,701) vs y_exp ================")
    for step in ["step3", "step4a"]:
        print(f"\n--- {step.upper()} (non-identical only) ---")
        s = summary_df[(summary_df["subset"] == "step4_diff_only") & (summary_df["step"] == step) & (summary_df["reference"] == "y_exp")]
        for r in s.itertuples():
            print(f"  {r.metric:27s} | dom r={r.dom_mean_r:+.4f} (med {r.dom_med_r:+.4f}) | dom rho={r.dom_mean_rho:+.4f} (med {r.dom_med_rho:+.4f}) | MAE={r.dom_mean_mae:.3f} | pooled r={r.pooled_r:+.4f} rho={r.pooled_rho:+.4f}")

    print("\n================ WT-FILTERED SUBSETS vs y_exp (dom_mean_r / dom_mean_rho / MAE) ================")
    for sub_name in ["all_64", "wt_mae_le_2.5", "wt_mae_lt_1.5", "wt_mae_gt_2.5"]:
        print(f"  [{sub_name}]")
        for step in ["step3", "step4a"]:
            s = summary_df[(summary_df["subset"] == sub_name) & (summary_df["step"] == step) & (summary_df["reference"] == "y_exp")].set_index("metric")
            print(
                f"    {step:6s} (n_dom={int(s.loc['s2','n_domains']):2d}): "
                f"s2={s.loc['s2','dom_mean_r']:.3f}/{s.loc['s2','dom_mean_rho']:.3f} | "
                f"tgt={s.loc['target_score','dom_mean_r']:.3f}/{s.loc['target_score','dom_mean_rho']:.3f} | "
                f"site={s.loc['mj_ddg_site','dom_mean_r']:.3f}/{s.loc['mj_ddg_site','dom_mean_rho']:.3f} | "
                f"targeted={s.loc['mj_ddg_targeted','dom_mean_r']:.3f}/{s.loc['mj_ddg_targeted','dom_mean_rho']:.3f} | "
                f"total={s.loc['mj_ddg_total','dom_mean_r']:.3f}/{s.loc['mj_ddg_total','dom_mean_rho']:.3f}"
            )

    print("\n================ NON-IDENTICAL STEP 3 vs STEP 4a STRUCTURAL COMPARISON ================")
    for step in ["step3", "step4a"]:
        sub = all_df[(all_df["step"] == step) & (all_df["is_step4_diff"])]
        strain_col = "strain4" if step == "step4a" else "strain"
        print(
            f"  {step:6s}: n={len(sub):,} | reached={sub['reached'].mean()*100:.1f}% | "
            f"edits={sub['n_edits'].mean():.2f} (med {sub['n_edits'].median():.0f}) | "
            f"strain={sub[strain_col].mean():.2f} (med {sub[strain_col].median():.2f}) | "
            f"rmsd={sub['rmsd_to_wt'].mean():.2f}A (med {sub['rmsd_to_wt'].median():.2f}A) | "
            f"unreq_flips={sub['unreq_flips'].mean():.1f} | plddt={sub['plddt'].mean():.3f} | "
            f"newly_sat={sub.loc[sub['n_needed']>0,'newly_sat_frac'].mean():.3f} | "
            f"|collat|={np.abs(sub['mj_ddg_collateral']).mean():.3f} kcal/mol"
        )

    print("\n================ BY EDIT COUNT (n_edits = n_broken + n_formed) ================")
    bins = [(-1, 0, "0"), (0, 1, "1"), (1, 2, "2"), (2, 4, "3-4"), (4, 8, "5-8"), (8, 200, "9+")]
    edit_rows = []
    for step in ["step3", "step4a"]:
        print(f"  {step}:")
        sub0 = all_df[all_df["step"] == step]
        for lo, hi, lab in bins:
            sub = sub0[(sub0["n_edits"] > lo) & (sub0["n_edits"] <= hi)]
            if len(sub) < 10:
                continue
            m_t = safe_metrics(sub["mj_ddg_targeted"], sub["y_exp"])
            m_tot = safe_metrics(sub["mj_ddg_total"], sub["y_exp"])
            m_t_tgt = safe_metrics(sub["mj_ddg_targeted"], sub["target_score"])
            m_tot_tgt = safe_metrics(sub["mj_ddg_total"], sub["target_score"])
            c_abs = float(np.abs(sub["mj_ddg_collateral"]).mean())
            print(
                f"    edits={lab:3s} (n={len(sub):6,}): "
                f"targ_r_exp={m_t['r']:+.3f} (MAE_tgt={m_t_tgt['mae']:.2f}) | "
                f"tot_r_exp={m_tot['r']:+.3f} (MAE_tgt={m_tot_tgt['mae']:.2f}) | "
                f"|collat|={c_abs:.2f} | rmsd={sub['rmsd_to_wt'].mean():.2f}A | unreq={sub['unreq_flips'].mean():.1f} | plddt={sub['plddt'].mean():.3f}"
            )
            edit_rows.append(dict(
                step=step, edit_bin=lab, n=len(sub),
                targ_r_exp=m_t["r"], targ_mae_exp=m_t["mae"], targ_mae_tgt=m_t_tgt["mae"],
                tot_r_exp=m_tot["r"], tot_mae_exp=m_tot["mae"], tot_mae_tgt=m_tot_tgt["mae"],
                collat_abs=c_abs, rmsd=sub["rmsd_to_wt"].mean(), unreq=sub["unreq_flips"].mean(), plddt=sub["plddt"].mean(),
            ))
    pd.DataFrame(edit_rows).to_csv(OUT_DIR / "stratified_by_edits.csv", index=False)

    print("\n================ STRUCTURAL FEATURES vs y_exp & |y_exp - s2| (Per-Domain Mean Spearman) ================")
    for step in ["step3", "step4a"]:
        sub = all_df[all_df["step"] == step]
        print(f"  {step}:")
        for feat in ["rmsd_to_wt", "site_ca_disp", "max_ca_disp", "unreq_flips", "plddt", "eval_loss", "contact_sat_67", "mj_ddg_collateral"]:
            ry = [spearmanr(g[feat], g["y_exp"])[0] for _, g in sub.groupby("DMS_id")]
            re = [spearmanr(g[feat], g["abs_err_s2"])[0] for _, g in sub.groupby("DMS_id")]
            print(f"    {feat:18s}: mean_rho(y_exp)={np.mean(ry):+.4f} (med {np.median(ry):+.4f}) | mean_rho(|y_exp-s2|)={np.mean(re):+.4f} (med {np.median(re):+.4f})")

    print("\n================ WHAT PREDICTS PER-DOMAIN CORRELATION? (Spearman across 64 domains) ================")
    for col in ["step3_mj_ddg_targeted_r_exp", "step4a_mj_ddg_targeted_r_exp", "step3_mj_ddg_total_r_exp", "step4a_mj_ddg_total_r_exp"]:
        corrs = []
        for xcol in ["L", "wt_contact_sat_67", "wt_cb_d_mae", "wt_plddt", "step4a_rmsd_mean", "step4a_unreq_flips_mean"]:
            rho = spearmanr(per_dom_df[col], per_dom_df[xcol])[0]
            corrs.append(f"{xcol}={rho:+.2f}")
        print(f"  {col:30s}: " + ", ".join(corrs))

    print("\nTop 5 & Bottom 5 domains by step4a mj_ddg_targeted Pearson r:")
    s_dom = per_dom_df.sort_values("step4a_mj_ddg_targeted_r_exp", ascending=False)
    cols_show = ["pdb", "L", "wt_cb_d_mae", "wt_contact_sat_67", "step4a_s2_r_exp", "step4a_target_score_r_exp", "step4a_mj_ddg_targeted_r_exp", "step4a_mj_ddg_total_r_exp", "step4a_unreq_flips_mean"]
    print("  TOP 5:\n" + s_dom[cols_show].head(5).to_string(index=False))
    print("  BOTTOM 5:\n" + s_dom[cols_show].tail(5).to_string(index=False))

    # =========================================================================
    # 4. Generate Figures
    # =========================================================================
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "figure.dpi": 150,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    # --- FIG 1: Hexbin scatter overview (Step 3 top row, Step 4a bottom row) ---
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 8.0), sharex=True, sharey=True)
    panels = [
        ("s2", "Rigid WT Graph (s2)"),
        ("target_score", "Target Graph (s3 / s4)"),
        ("mj_ddg_targeted", "3D AF2 Targeted MJ\n(site + req. shell)"),
        ("mj_ddg_total", "3D AF2 Total MJ\n(entire protein)"),
    ]
    for r_i, step in enumerate(["step3", "step4a"]):
        sub = all_df[all_df["step"] == step]
        for c_i, (col, title) in enumerate(panels):
            ax = axes[r_i, c_i]
            x = sub["y_exp"].values
            y = sub[col].values
            hb = ax.hexbin(x, y, gridsize=60, cmap="viridis", bins="log", mincnt=1, extent=(-2.5, 5.5, -5.0, 6.0))
            ax.plot([-2.5, 5.5], [-2.5, 5.5], "r--", lw=1.0, alpha=0.8)
            ax.axhline(0, color="gray", lw=0.5, alpha=0.4)
            ax.axvline(0, color="gray", lw=0.5, alpha=0.4)
            m = safe_metrics(y, x)
            dom_r = per_dom_df[f"{step}_{col}_r_exp"].mean()
            dom_rho = per_dom_df[f"{step}_{col}_rho_exp"].mean()
            ax.text(
                0.04, 0.96,
                f"dom r = {dom_r:.3f}\ndom ρ = {dom_rho:.3f}\nMAE = {m['mae']:.2f}",
                transform=ax.transAxes, va="top", ha="left", fontsize=8.5,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.85, edgecolor="none"),
            )
            if r_i == 0:
                ax.set_title(title, fontweight="bold")
            if c_i == 0:
                ax.set_ylabel(f"{step.upper()}\nPredicted MJ ΔΔG (kcal/mol)", fontweight="bold")
            if r_i == 1:
                ax.set_xlabel("Experimental ΔΔG (kcal/mol)")
    ax.set_xlim(-2.5, 5.5)
    ax.set_ylim(-5.0, 6.0)
    fig.suptitle("64-Domain Tsuboyama Benchmark (n = 65,887 mutants): MJ ΔΔG vs Experimental ΔΔG", fontsize=13, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIG_DIR / "fig1_mj_vs_exp_overview.png", dpi=200)
    plt.close(fig)

    # --- FIG 2: Per-domain Pearson r & Spearman rho boxplots + WT-filtered check ---
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.6), sharey=True)
    metric_specs = [
        ("s2", "s2\n(rigid)", "#7f7f7f"),
        ("target_score", "Target\nGraph", "#2ca02c"),
        ("mj_ddg_site", "3D Site\nMJ", "#1f77b4"),
        ("mj_ddg_targeted", "3D Targeted\n(Site+Shell)", "#ff7f0e"),
        ("mj_ddg_total", "3D Total\n(Whole Prot.)", "#d62728"),
    ]
    for ax_i, (stat_key, stat_label) in enumerate([("r_exp", "Per-Domain Pearson r vs y_exp"), ("rho_exp", "Per-Domain Spearman ρ vs y_exp")]):
        ax = axes[ax_i]
        positions = []
        data = []
        colors = []
        xtick_pos = []
        xtick_lab = []
        rng = np.random.default_rng(42)
        for m_i, (col, lab, color) in enumerate(metric_specs):
            base_x = m_i * 2.6
            xtick_pos.append(base_x + 0.45)
            xtick_lab.append(lab)
            for s_i, (step, alpha) in enumerate([("step3", 0.55), ("step4a", 0.95)]):
                vals = per_dom_df[f"{step}_{col}_{stat_key}"].dropna().values
                pos = base_x + s_i * 0.9
                bp = ax.boxplot(
                    vals, positions=[pos], widths=0.65, patch_artist=True, showfliers=False,
                    medianprops=dict(color="black", lw=1.6),
                    boxprops=dict(facecolor=color, alpha=alpha, edgecolor="black", lw=0.8),
                    whiskerprops=dict(color="black", lw=0.8),
                    capprops=dict(color="black", lw=0.8),
                )
                jitter = rng.uniform(-0.18, 0.18, size=len(vals))
                ax.scatter(np.full_like(vals, pos) + jitter, vals, s=10, color="black", alpha=0.25, zorder=3)
                ax.text(
                    pos, np.percentile(vals, 75) + 0.015, f"{np.mean(vals):.2f}",
                    ha="center", va="bottom", fontsize=7.5, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.85, edgecolor="none"),
                )
        ax.set_xticks(xtick_pos)
        ax.set_xticklabels(xtick_lab)
        ax.set_ylabel(stat_label, fontweight="bold")
        ax.set_ylim(-0.05, 1.05)
        ax.grid(axis="y", alpha=0.25)
        ax.set_title(stat_label + "\n(left bar = Step 3, right bar = Step 4a; numbers = 64-domain mean)", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_per_domain_correlations.png", dpi=200)
    plt.close(fig)

    # --- FIG 3: Energy decomposition & edit-count scaling ---
    edit_df = pd.DataFrame(edit_rows)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # Panel A: Correlation vs edit count
    ax = axes[0]
    x_idx = np.arange(len(bins))
    bin_labs = [b[2] for b in bins]
    for step, ls, mk in [("step3", "--", "o"), ("step4a", "-", "s")]:
        ed = edit_df[edit_df["step"] == step].set_index("edit_bin").reindex(bin_labs)
        ax.plot(x_idx, ed["targ_r_exp"], ls=ls, marker=mk, color="#ff7f0e", lw=2, label=f"{step} Targeted MJ")
        ax.plot(x_idx, ed["tot_r_exp"], ls=ls, marker=mk, color="#d62728", lw=2, label=f"{step} Total MJ")
    ax.set_xticks(x_idx)
    ax.set_xticklabels(bin_labs)
    ax.set_xlabel("Number of Requested Contact Edits")
    ax.set_ylabel("Pooled Pearson r vs y_exp")
    ax.set_title("A. Experimental Correlation vs Edit Count", fontweight="bold")
    ax.legend(fontsize=8, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Collateral MJ error & unrequested flips vs edit count
    ax = axes[1]
    ed4 = edit_df[edit_df["step"] == "step4a"].set_index("edit_bin").reindex(bin_labs)
    ax.bar(x_idx - 0.18, ed4["targ_mae_tgt"], width=0.36, color="#ff7f0e", label="Targeted |MJ − target|")
    ax.bar(x_idx + 0.18, ed4["collat_abs"], width=0.36, color="#d62728", label="Collateral |MJ_collat|")
    ax.set_xticks(x_idx)
    ax.set_xticklabels(bin_labs)
    ax.set_xlabel("Number of Requested Contact Edits (Step 4a)")
    ax.set_ylabel("Mean Absolute MJ Energy (kcal/mol)")
    ax.set_title("B. Targeted Error vs Collateral Energy Noise", fontweight="bold")
    ax.legend(fontsize=8.5, frameon=True)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Per-domain targeted & total r vs WT Cbeta MAE
    ax = axes[2]
    ax.scatter(per_dom_df["wt_cb_d_mae"], per_dom_df["step4a_mj_ddg_targeted_r_exp"], color="#ff7f0e", s=38, alpha=0.85, label="3D Targeted MJ (Step 4a)")
    ax.scatter(per_dom_df["wt_cb_d_mae"], per_dom_df["step4a_mj_ddg_total_r_exp"], color="#d62728", s=38, alpha=0.85, marker="^", label="3D Total MJ (Step 4a)")
    ax.axvline(2.5, color="gray", ls="--", lw=1.0, label="WT MAE = 2.5 Å")
    for _, r in per_dom_df[per_dom_df["wt_cb_d_mae"] > 2.5].iterrows():
        ax.annotate(r["pdb"], (r["wt_cb_d_mae"], r["step4a_mj_ddg_targeted_r_exp"]), fontsize=7.5, xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel("WT Fold Cβ Distance MAE (Å)")
    ax.set_ylabel("Per-Domain Pearson r vs y_exp")
    ax.set_title("C. Dependence on WT Fold Quality (64 Domains)", fontweight="bold")
    ax.legend(fontsize=8, frameon=True)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_energy_decomposition_and_collateral.png", dpi=200)
    plt.close(fig)

    # --- FIG 4: Head-to-head Step 3 vs Step 4a on the 15,701 non-identical mutants ---
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.8))
    diff_dom = per_dom_df.dropna(subset=["step3_diff_mj_ddg_targeted_r_exp", "step4a_diff_mj_ddg_targeted_r_exp"])

    # Panel A: Targeted MJ r (Step 4a vs Step 3)
    ax = axes[0]
    ax.scatter(diff_dom["step3_diff_mj_ddg_targeted_r_exp"], diff_dom["step4a_diff_mj_ddg_targeted_r_exp"], color="#ff7f0e", s=36, alpha=0.85, edgecolor="k", lw=0.4)
    ax.plot([0, 1], [0, 1], "k--", lw=1.0)
    wins = (diff_dom["step4a_diff_mj_ddg_targeted_r_exp"] > diff_dom["step3_diff_mj_ddg_targeted_r_exp"]).sum()
    ax.set_xlim(0.15, 0.98)
    ax.set_ylim(0.15, 0.98)
    ax.set_xlabel("Step 3: 3D Targeted MJ Pearson r")
    ax.set_ylabel("Step 4a: 3D Targeted MJ Pearson r")
    ax.set_title(f"A. Targeted MJ (Step 4a wins {wins}/{len(diff_dom)} domains)", fontweight="bold")
    ax.grid(alpha=0.25)

    # Panel B: Total MJ r (Step 4a vs Step 3)
    ax = axes[1]
    ax.scatter(diff_dom["step3_diff_mj_ddg_total_r_exp"], diff_dom["step4a_diff_mj_ddg_total_r_exp"], color="#d62728", s=36, alpha=0.85, edgecolor="k", lw=0.4)
    ax.plot([-0.2, 0.9], [-0.2, 0.9], "k--", lw=1.0)
    wins_tot = (diff_dom["step4a_diff_mj_ddg_total_r_exp"] > diff_dom["step3_diff_mj_ddg_total_r_exp"]).sum()
    ax.set_xlim(-0.15, 0.85)
    ax.set_ylim(-0.15, 0.85)
    ax.set_xlabel("Step 3: 3D Total MJ Pearson r")
    ax.set_ylabel("Step 4a: 3D Total MJ Pearson r")
    ax.set_title(f"B. Total MJ (Step 4a wins {wins_tot}/{len(diff_dom)} domains)", fontweight="bold")
    ax.grid(alpha=0.25)

    # Panel C: Summary bar comparison on non-identical 15,701 mutants
    ax = axes[2]
    s3_d = summary_df[(summary_df["subset"] == "step4_diff_only") & (summary_df["step"] == "step3") & (summary_df["reference"] == "y_exp")].set_index("metric")
    s4_d = summary_df[(summary_df["subset"] == "step4_diff_only") & (summary_df["step"] == "step4a") & (summary_df["reference"] == "y_exp")].set_index("metric")
    cats = ["s2", "target_score", "mj_ddg_site", "mj_ddg_targeted", "mj_ddg_total"]
    cat_labs = ["s2", "Target", "3D Site", "3D Targeted", "3D Total"]
    xi = np.arange(len(cats))
    b1 = ax.bar(xi - 0.18, [s3_d.loc[c, "dom_mean_r"] for c in cats], width=0.35, color="#4c72b0", label="Step 3")
    b2 = ax.bar(xi + 0.18, [s4_d.loc[c, "dom_mean_r"] for c in cats], width=0.35, color="#dd8452", label="Step 4a")
    for bars in (b1, b2):
        for b in bars:
            h = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2, h + 0.015, f"{h:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(xi)
    ax.set_xticklabels(cat_labs)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Mean Per-Domain Pearson r vs y_exp")
    ax.set_title("C. Non-Identical Mutants (n = 15,701)", fontweight="bold")
    ax.legend(fontsize=8.5, frameon=True)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_step3_vs_step4a_nonidentical.png", dpi=200)
    plt.close(fig)

    print(f"\nSaved tables to {OUT_DIR} and figures to {FIG_DIR}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Generate 8x8 64-domain scatter grids of Total 3D MJ ddG vs Experimental ddG
(with Pearson r) separately for Step 3 and Step 4a.
"""
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplconfig")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

BASE = Path("/Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/MN5_full_AF2_3_dec")
RES_DIR = BASE / "results"
FIG_DIR = BASE / "analysis" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def make_grid(step: str, domain_order: list, data_by_dom: dict, wt_by_dom: dict, out_path: Path, color: str):
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(8, 8, figsize=(23, 22), sharex=True, sharey=True)
    axes_flat = axes.ravel()

    rs = []
    maes = []
    for idx, d in enumerate(domain_order):
        ax = axes_flat[idx]
        df = data_by_dom[d]
        sub = df[df["step"] == step]
        wt = wt_by_dom[d]

        x = sub["y_exp"].to_numpy(dtype=np.float64)
        y = sub["mj_ddg_total"].to_numpy(dtype=np.float64)
        r = float(pearsonr(x, y)[0])
        mae = float(np.mean(np.abs(y - x)))
        rs.append(r)
        maes.append(mae)

        ax.axhline(0, color="#cccccc", lw=0.6, zorder=1)
        ax.axvline(0, color="#cccccc", lw=0.6, zorder=1)
        ax.plot([-3, 6], [-3, 6], color="#888888", ls="--", lw=0.8, alpha=0.75, zorder=2)

        ax.scatter(x, y, s=5, alpha=0.32, color=color, edgecolors="none", rasterized=True, zorder=3)

        # Linear regression line
        slope, intercept = np.polyfit(x, y, 1)
        xs = np.array([max(-2.2, x.min()), min(5.2, x.max())])
        ax.plot(xs, slope * xs + intercept, color="#111111", lw=1.2, zorder=4)

        flag = "*" if wt["wt_cb_d_mae"] > 2.5 else ""
        ax.set_title(f"{wt['pdb']}{flag}  (L={wt['L']})", fontsize=9.5, fontweight="bold", pad=3)

        # Highlight badge
        ax.text(
            0.04, 0.95,
            f"r = {r:+.2f}\nMAE = {mae:.2f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=8.0, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", alpha=0.86, edgecolor="#dddddd", lw=0.6),
            zorder=5,
        )

        ax.set_xlim(-2.2, 5.2)
        ax.set_ylim(-6.5, 6.5)
        ax.tick_params(labelsize=7.5)

    for c in range(8):
        axes[7, c].set_xlabel("Experimental ΔΔG (kcal/mol)", fontsize=9)
    for r_i in range(8):
        axes[r_i, 0].set_ylabel("3D Total MJ ΔΔG", fontsize=9)

    step_label = "Step 3" if step == "step3" else "Step 4a"
    fig.suptitle(
        f"{step_label} — All 64 Tsuboyama Domains: 3D Total MJ ΔΔG vs Experimental ΔΔG\n"
        f"Mean Pearson r = {np.mean(rs):.3f} (median {np.median(rs):.3f})  |  Mean MAE = {np.mean(maes):.2f} kcal/mol  |  "
        f"Sorted by descending Step 4a Total MJ r  (* = WT Cβ MAE > 2.5 Å)",
        fontsize=15, fontweight="bold", y=0.992,
    )
    fig.tight_layout(rect=[0.005, 0.005, 0.995, 0.968], h_pad=0.7, w_pad=0.45)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved {out_path} (mean r={np.mean(rs):.4f}, median r={np.median(rs):.4f}, min={np.min(rs):.4f}, max={np.max(rs):.4f})")


def main():
    domains = [l.strip() for l in open(BASE / "inputs/domains.txt") if l.strip()]
    data_by_dom = {}
    wt_by_dom = {}
    s4_r = {}

    for d in domains:
        df = pd.read_csv(RES_DIR / f"{d}.summary.csv", usecols=["step", "y_exp", "mj_ddg_total"])
        data_by_dom[d] = df
        wt_by_dom[d] = json.load(open(RES_DIR / f"{d}.wt.json"))
        sub4 = df[df["step"] == "step4a"]
        s4_r[d] = float(pearsonr(sub4["y_exp"], sub4["mj_ddg_total"])[0])

    # Sort identically for both grids (descending Step 4a Total MJ Pearson r) so cells align 1-to-1
    domain_order = sorted(domains, key=lambda d: s4_r[d], reverse=True)

    make_grid("step3", domain_order, data_by_dom, wt_by_dom, FIG_DIR / "fig5_grid64_step3_total_mj.png", color="#2b6cb0")
    make_grid("step4a", domain_order, data_by_dom, wt_by_dom, FIG_DIR / "fig6_grid64_step4a_total_mj.png", color="#c53030")


if __name__ == "__main__":
    main()

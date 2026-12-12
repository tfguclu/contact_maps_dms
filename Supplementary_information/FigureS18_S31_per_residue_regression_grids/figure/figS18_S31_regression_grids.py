# v161: copy of figS_grid64_linreg_v98.py with an ONLY subset option
"""Supplementary Figures S17–S30 (v98): 64-domain fit grids for per-domain multivariate linear regression
on per-residue structural descriptors (ΔRSA, ΔHB, ΔSS, ΔlDDT), site included (S17–S23) and site excluded (S24–S30).

Matches fold/figS_grid64_v68.py layout and fold/ms_style.py palette identically:
  - 8x8 panels ordered alphabetically by PDB code (1A32 -> 7JJK), aligned with Figures S10–S13.
  - Shows within-domain Pearson r only (no R^2, no MAE), least-squares line, and y = x reference.
  - 300 dpi at 7.2 x 8.6 in (= 343 dpi at Word's 6.3 in width).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_ms_v98")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.stats import pearsonr
import ms_style as S

S.apply()

AF2_DIR = os.path.join(ROOT, "data")
CTS_DIR = os.path.join(ROOT, "data")
OUT_DIR = os.path.join(ROOT, "manuscript", "figures")

DATASETS = [
    ("free_mumi",        AF2_DIR, S.GREY,     "Unconstrained MuMi (Step 5a)"),
    ("af2_step3",        AF2_DIR, S.BLUE,     "Contact-guided AlphaFold2, Step 3"),
    ("af2_step4a",       AF2_DIR, S.BLUE,     "Contact-guided AlphaFold2, Step 4a"),
    ("mumi_min1_step3",  CTS_DIR, S.SAGE,     "Constrained MuMi, Step 3 (min1)"),
    ("mumi_min1_step4a", CTS_DIR, S.ROSE,     "Constrained MuMi, Step 4a (min1)"),
    ("mumi_min2_step3",  CTS_DIR, S.LAVENDER, "Constrained MuMi, Step 3 (min2, released)"),
    ("mumi_min2_step4a", CTS_DIR, S.LAVENDER, "Constrained MuMi, Step 4a (min2, released)"),
]

SPECS = []
fig_num = 18
for mode_suf, mode_short, mode_label in [
    ("all",    "incl", "site included"),
    ("nosite", "excl", "site excluded"),
]:
    for dk, src_dir, fam, title_base in DATASETS:
        out_name = f"FigureS{fig_num}.png"
        SPECS.append((fig_num, dk, src_dir, mode_suf, mode_label, fam, title_base, out_name))
        fig_num += 1

# v161: optional ONLY=<comma-separated figure numbers> to render a subset (same output otherwise)
_only = os.environ.get("ONLY")
if _only: SPECS = [sp for sp in SPECS if str(sp[0]) in _only.split(",")]
XL = (-2.2, 5.2)
YL = (-2.2, 5.2)

for fnum, dk, src_dir, mode_suf, mode_label, fam, title_base, out_name in SPECS:
    csv_path = os.path.join(src_dir, f"predictions_{dk}_{mode_suf}.csv.gz")
    df = pd.read_csv(csv_path, usecols=["DMS_id", "y", "pred_insample"])
    order = sorted(df["DMS_id"].unique(), key=lambda d: d.split("_")[-1])
    st = []
    for d in order:
        g = df[df["DMS_id"] == d]
        r = float(pearsonr(g["y"].values, g["pred_insample"].values)[0])
        st.append((d, r, len(g)))
    rs = np.array([x[1] for x in st])

    fig, axes = plt.subplots(8, 8, figsize=(7.2, 8.6), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.075, right=0.995, bottom=0.05, top=0.915, wspace=0.08, hspace=0.32)

    for ax, (d, r, n) in zip(axes.flat, st):
        g = df[df["DMS_id"] == d]
        ax.plot(XL, XL, color=S.GREY[1], lw=0.5, ls=(0, (3, 2)), zorder=1)
        ax.scatter(
            g["y"].values, g["pred_insample"].clip(*YL).values,
            s=1.0, color=fam[1], alpha=0.45, lw=0, zorder=3, rasterized=True,
        )
        b, a = np.polyfit(g["y"].values, g["pred_insample"].values, 1)
        xx = np.array(XL)
        ax.plot(xx, a + b * xx, color=fam[2], lw=0.8, zorder=4)
        ax.set_title(f"{d.split('_')[-1]} · {n}", fontsize=6.3, pad=1.5, color=S.INK)
        ax.text(
            0.10, 0.96, f"r {r:.2f}", transform=ax.transAxes,
            va="top", ha="left", fontsize=6.0, color=fam[2],
        )
        ax.set_xlim(*XL)
        ax.set_ylim(*YL)
        ax.set_xticks([-2, 0, 2, 4])
        ax.set_yticks([-2, 0, 2, 4])
        ax.tick_params(labelsize=6.5)

    fig.supxlabel("Experimental ΔΔG (kcal/mol)", fontsize=7.5, y=0.008)
    fig.supylabel("Linear regression fit (kcal/mol)", fontsize=7.5, x=0.004)
    head = f"{title_base} — per-residue linear regression ({mode_label})"
    line2 = (
        f"per-domain Pearson r median {np.median(rs):.3f} ± {rs.std():.3f} "
        f"(range {rs.min():.2f}–{rs.max():.2f}); panels: PDB · mutants, alphabetical"
    )
    fig.text(0.075, 0.975, head, fontsize=7.5, color=S.INK, ha="left")
    fig.text(0.075, 0.957, line2, fontsize=6.5, color=S.INK2, ha="left")
    fig.legend(
        handles=[
            Line2D([0], [0], color=fam[2], lw=0.8, label="least-squares fit"),
            Line2D([0], [0], color=S.GREY[1], lw=0.5, ls=(0, (3, 2)), label="y = x"),
        ],
        loc="upper right", bbox_to_anchor=(0.995, 0.998),
        ncol=2, fontsize=6.5, handletextpad=0.3,
    )
    S.beautify(fig)
    out_path = os.path.join(OUT_DIR, out_name)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"wrote {out_name} (median r={np.median(rs):.3f} +- {rs.std():.3f})", flush=True)

"""Figure 9 (v104; from fig11_perres_linreg_v98.py): in-sample fits; position-only reference line in A; B and C share one domain order.
Figure 11 (v98): Per-domain multivariate linear regression on per-residue structural descriptors
(ΔRSA, ΔHB, ΔSS, ΔlDDT) — site included and site excluded across all 64 domains (65,887 mutants).

Styled strictly with fold/ms_style.py to match Figures 3 and 5 (fig3_stage_summary_v94, fig6_3d_summary_v81).
Outputs: manuscript/figures/fig11_perres_linreg_v104.png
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
import numpy as np
import pandas as pd
import ms_style as S

S.apply()

COMB = os.path.join(ROOT, "data")
sum_df = pd.read_csv(os.path.join(COMB, "summary_4N_insample_r_only.csv"))
dom_df = pd.read_csv(os.path.join(COMB, "per_domain_linear_regression.csv"))
lin_df = pd.read_csv(os.path.join(COMB, "summary_linear_regression.csv"))
pos_ref = float(lin_df[(lin_df.dataset == "free_mumi") & (lin_df.model == "Control: position one-hot")]["r_insample_med"].iloc[0])

ROWS = [
    ("free_mumi",        "Free MuMi (Step 5a)",    S.GREY,     False),
    ("af2_step3",        "AF2 pair bias · Step 3", S.BLUE,     False),
    ("af2_step4a",       "AF2 pair bias · Step 4a", S.BLUE,    True),
    ("mumi_min1_step3",  "MuMi min1 · Step 3",     S.ROSE,     False),
    ("mumi_min1_step4a", "MuMi min1 · Step 4a",    S.ROSE,     True),
    ("mumi_min2_step3",  "MuMi min2 · Step 3",     S.LAVENDER, False),
    ("mumi_min2_step4a", "MuMi min2 · Step 4a",    S.LAVENDER, True),
]
SEPS_AFTER = {0, 2, 4}  # group dividers matching Figure 5A

fig = plt.figure(figsize=(7.2, 8.1))
gsA_outer = fig.add_gridspec(1, 2, width_ratios=[0.74, 0.26], wspace=0.03,
                             left=0.27, right=0.985, top=0.865, bottom=0.585)
gsBC = fig.add_gridspec(1, 2, wspace=0.12,
                        left=0.105, right=0.985, top=0.43, bottom=0.165)

# ================= Panel A: Horizontal paired dot + SD bar (Figure 3A / 5A grammar) =================
axA = fig.add_subplot(gsA_outer[0])
axL = fig.add_subplot(gsA_outer[1])
axL.set_xlim(0, 1)
axL.set_ylim(-0.65, len(ROWS) - 0.35)
axL.axis("off")

n = len(ROWS)
ypos = np.arange(n)[::-1]
DY = 0.22

# Free MuMi baseline reference line (site included)
free_incl = float(sum_df[(sum_df.dataset == "free_mumi") & (sum_df.variant == "Site included")]["r_median"].iloc[0])
axA.axvline(free_incl, color=S.GREY[1], lw=0.8, ls="--", zorder=1)
axA.axvline(pos_ref, color=S.GREY[2], lw=0.9, ls=":", zorder=1)
for xg in [0.6, 0.7, 0.8, 0.9]:
    axA.axvline(xg, color=S.GRID, lw=0.6, zorder=0)

for idx, (y, (dk, lbl, fam, bold_lbl)) in enumerate(zip(ypos, ROWS)):
    if idx % 2 == 1:
        axA.axhspan(y - 0.48, y + 0.48, color=S.BAND, zorder=0)
    if idx in SEPS_AFTER:
        axA.axhline(y - 0.50, color="#D8D5CE", lw=0.7, zorder=1)

    s = sum_df[sum_df.dataset == dk].set_index("variant")
    r_in, sd_in = float(s.loc["Site included", "r_median"]), float(s.loc["Site included", "r_sd"])
    r_ex, sd_ex = float(s.loc["Site excluded", "r_median"]), float(s.loc["Site excluded", "r_sd"])

    axA.errorbar(
        r_in, y + DY, xerr=sd_in, fmt="o", ms=4.8,
        color=fam[1], mfc=fam[1], mec=fam[2], mew=0.8,
        ecolor=fam[1], elinewidth=1.15, capsize=2.2, zorder=3,
    )
    axA.errorbar(
        r_ex, y - DY, xerr=sd_ex, fmt="o", ms=4.8,
        color=fam[1], mfc="white", mec=fam[2], mew=1.0,
        ecolor=fam[1], elinewidth=1.15, capsize=2.2, zorder=3,
    )

    axL.text(0.06, y + DY, f"{r_in:.3f}", fontsize=7.3,
             fontweight="bold" if bold_lbl else "normal", color=fam[2] if bold_lbl else S.INK, va="center")
    axL.text(0.46, y + DY, "incl.", fontsize=6.8, color=S.INK2, va="center")
    axL.text(0.06, y - DY, f"{r_ex:.3f}", fontsize=7.3,
             fontweight="bold" if bold_lbl else "normal", color=fam[2] if bold_lbl else S.INK, va="center")
    axL.text(0.46, y - DY, "excl.", fontsize=6.8, color=S.INK2, va="center")

axA.set_yticks(ypos)
yt_labs = axA.set_yticklabels([r[1] for r in ROWS], fontsize=7.6)
for t, (_, _, _, bold_lbl) in zip(yt_labs, ROWS):
    if bold_lbl:
        t.set_fontweight("bold")
axA.set_xlim(0.55, 0.92)
axA.set_ylim(-0.65, n - 0.35)
axA.set_xticks([0.6, 0.7, 0.8, 0.9])
axA.tick_params(axis="x", labelsize=7.5)
axA.tick_params(axis="y", length=0)
axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)
axA.spines["left"].set_visible(False)
axA.set_xlabel("Per-domain median in-sample Pearson r with experimental ΔΔG\n(bar: SD across 64 domains)", fontsize=7.6)

# Legend above Panel A (Figure 5A style)
h_in = axA.plot([], [], "o", ms=4.8, mfc=S.INK, mec=S.INK, label="Site included (all N residues)")[0]
h_ex = axA.plot([], [], "o", ms=4.8, mfc="white", mec=S.INK, mew=1.0, label="Site excluded (mutated residue zeroed)")[0]
h_fr = axA.plot([], [], ls="--", lw=0.8, color=S.GREY[1], label=f"Free MuMi, site included ({free_incl:.3f})")[0]
h_po = axA.plot([], [], ls=":", lw=0.9, color=S.GREY[2], label=f"Position only, no structure ({pos_ref:.3f})")[0]
axA.legend(
    handles=[h_in, h_fr, h_ex, h_po], loc="lower left", bbox_to_anchor=(0.0, 1.005),
    ncol=2, fontsize=7.3, frameon=False, handletextpad=0.35, columnspacing=1.2,
)

# ================= Panels B & C: 64-domain curves (Site included / Site excluded) =================
axB = fig.add_subplot(gsBC[0])
axC = fig.add_subplot(gsBC[1], sharey=axB)

MAIN4 = [
    ("free_mumi",        "Free MuMi",           S.GREY),
    ("af2_step4a",       "AF2 · Step 4a",       S.BLUE),
    ("mumi_min1_step4a", "MuMi min1 · Step 4a", S.ROSE),
    ("mumi_min2_step4a", "MuMi min2 · Step 4a", S.LAVENDER),
]

for ax, mkey, is_right in [
    (axB, "Per-residue 4N: all residues", False),
    (axC, "Per-residue 4N: site excluded", True),
]:
    ref = dom_df[(dom_df.dataset == "mumi_min1_step4a") & (dom_df.model == "Per-residue 4N: all residues")].sort_values("r_insample")
    order = list(ref["DMS_id"])
    xx = np.arange(1, len(order) + 1)
    for yg in [0.6, 0.7, 0.8, 0.9]:
        ax.axhline(yg, color=S.GRID, lw=0.6, zorder=0)
    for dk, lbl, fam in MAIN4:
        s = dom_df[(dom_df.dataset == dk) & (dom_df.model == mkey)].set_index("DMS_id").loc[order]
        med = float(s["r_insample"].median())
        ax.plot(
            xx, s["r_insample"].values, "o-", ms=2.4, lw=1.15,
            color=fam[1], mfc=fam[1], mec=fam[2], mew=0.35,
            label=f"{lbl} ({med:.3f})", zorder=3,
        )
    ax.set_xlim(0, 65)
    ax.set_ylim(0.51, 0.93)
    ax.set_xticks([1, 16, 32, 48, 64])
    ax.set_yticks([0.55, 0.65, 0.75, 0.85])
    ax.tick_params(labelsize=7.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlabel("Domain (same order as B)" if is_right else "Domain (sorted by MuMi min1 Step 4a r, site included)", fontsize=7.5)
    if not is_right:
        ax.set_ylabel("Within-domain\nin-sample Pearson r", fontsize=7.5)
    else:
        plt.setp(ax.get_yticklabels(), visible=False)
    if not is_right:   # v136: one shared legend below panels B and C
        fig.legend(*ax.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.545, 0.0), ncol=2,
                   fontsize=6.8, frameon=False, handlelength=1.4, handletextpad=0.4, columnspacing=1.6)

# Panel letters & titles matching Figure 3 / Figure 5 grammar
pA = axA.get_position()
pB = axB.get_position()
pC = axC.get_position()
fig.text(0.015, pA.y1 + 0.085, "A", fontsize=9.5, fontweight="bold", color=S.INK, va="bottom")
fig.text(0.048, pA.y1 + 0.085, "Per-domain multivariate linear regression on per-residue structural descriptors (in-sample)",
         fontsize=8.5, color=S.INK, va="bottom")
fig.text(0.015, pB.y1 + 0.016, "B", fontsize=9.5, fontweight="bold", color=S.INK, va="bottom")
fig.text(0.048, pB.y1 + 0.016, "Site included across the 64 domains", fontsize=8.5, color=S.INK, va="bottom")
fig.text(pC.x0 - 0.03, pC.y1 + 0.016, "C", fontsize=9.5, fontweight="bold", color=S.INK, va="bottom")
fig.text(pC.x0 + 0.005, pC.y1 + 0.016, "Site excluded across the 64 domains", fontsize=8.5, color=S.INK, va="bottom")

S.beautify(fig)
# Ensure Panel A left spine stays hidden and category y-ticks stay at 0
axA.spines["left"].set_visible(False)
axA.tick_params(axis="y", length=0)

S.check(fig, tag="fig11_perres_linreg_v104")
out = os.path.join(ROOT, "manuscript", "figures", "fig11_perres_linreg_v104.png")
fig.savefig(out, dpi=400)
plt.close(fig)
print("wrote", out)

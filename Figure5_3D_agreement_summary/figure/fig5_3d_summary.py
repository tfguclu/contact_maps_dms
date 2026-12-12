# v176: v136 decluttered (user request): one-line legends in A/B, single value where both round alike, panel-C values in a right-hand table
# v111: MuMi tolerance percentages from exact (unrounded) scores
# v105: borderline (x.5) values replaced by unrounded ones (analysis_all64.csv / SI S7 counts) so MS_ROUND rounds correctly
# Figure 6. Full 64-domain 3D structural realisation summary (n = 65,887 mutants).
# Replaces old main-text Table 1 (full numeric table archived in Supplementary Table S11).
import matplotlib as _mpl
_mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import numpy as np
import os

plt.rcParams.update({
    "figure.dpi": 400, "savefig.dpi": 400, "savefig.bbox": "tight",
    "font.size": 8.5, "axes.labelsize": 7.8, "axes.titlesize": 8.5,
    "legend.fontsize": 6.8, "xtick.labelsize": 7.2, "ytick.labelsize": 7.2,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

NAVY, SAND, TEAL = "#2F5068", "#B8431D", "#1D9E75"
GR, RULE, INK, INK2, STRIPE = "#B4B2A9", "#8C8A82", "#191919", "#5F5E5A", "#F4F3EE"
S_TITLE = 8.5

# Exact values from Supplementary Table S11 (former Table 1; n = 65,887 mutants, 64 domains)
ROWS = [
    ("Rigid PDB (Step 2)",         "base", 0.431, 0.431, 0.89, 0.89, 10.2, 13.4, 10.2, 13.4),
    ("MuMi Step 5a (untethered)",  "base", 0.431, 0.342, None, None, None, None, None, None),
    ("MuMi min1 free",             "base", 0.441, 0.359, 0.87, 1.00, 10.1, 13.2,  5.8,  6.6),
    ("MuMi min1 cage",             "base", 0.442, 0.374, 0.87, 1.00, 10.0, 13.2,  5.9,  6.7),
    ("AF2 pair_bias · Step 3",     "af2",  0.728, 0.400, 0.49, 1.26, 35.7, 53.1,  6.4,  7.8),
    ("AF2 pair_bias · Step 4a",    "af2",  0.780, 0.428, 0.43, 1.19, 38.2, 50.2,  6.475,  7.47),
    ("MuMi min1 · Step 3",         "m1",   0.716, 0.605, 0.52, 0.91, 34.92, 52.42,  6.76,  7.54),
    ("MuMi min1 · Step 4a",        "m1",   0.772, 0.642, 0.46, 0.8495, 36.99, 48.64,  6.94,  7.47),
    ("MuMi min2 free",             "base",   0.440, 0.345, 0.86, 1.06, 10.2, 13.4,  5.4,  6.0),
    ("MuMi min2 rel · Step 3",     "m2",   0.491, 0.473, 0.81, 1.06, 12.2, 18.467,  5.6,  6.3),
    ("MuMi min2 rel · Step 4a",    "m2",   0.501, 0.479, 0.80, 1.04, 12.2, 16.1,  5.7,  6.1),
]
GCOL = {"base": "#6B6A65", "af2": NAVY, "m1": SAND, "m2": "#C47D3B"}

fig = plt.figure(figsize=(7.6, 10.6))
# v136: A and B side by side; C and D each full width, so larger text fits
gs_top = fig.add_gridspec(1, 2, width_ratios=[1.10, 1.00], wspace=0.10,
                          left=0.31, right=0.985, top=0.93, bottom=0.665)
gs_mid = fig.add_gridspec(1, 1, left=0.31, right=0.985, top=0.51, bottom=0.29)
gs_bot = fig.add_gridspec(1, 1, left=0.31, right=0.985, top=0.17, bottom=0.035)

ys = np.array([11.8, 10.8, 9.8, 8.8,  7.4, 6.4, 5.4, 4.4,  3.0, 2.0, 1.0])

# ---------------- Panel A: Per-domain median Pearson r ----------------
axA = fig.add_subplot(gs_top[0, 0])
for idx, (lab, grp, rl, rt, *_) in enumerate(ROWS):
    y = ys[idx]
    if idx % 2 == 1:
        axA.axhspan(y - 0.44, y + 0.44, color=STRIPE, zorder=0)
    col = GCOL[grp]
    axA.plot([rt, rl], [y, y], color=col, lw=1.6, alpha=0.65, zorder=2)
    axA.scatter([rl], [y], s=32, color=col, edgecolor=col, lw=1.0, zorder=4)
    axA.scatter([rt], [y], s=32, color="white", edgecolor=col, lw=1.4, zorder=4)
    if abs(rl - rt) < 0.001 or round(rl, 1) == round(rt, 1):      # v176: one label when both round alike
        axA.text(max(rl, rt) + 0.022, y, f"{rl:.3f}", fontsize=6.6, color=INK, va="center", ha="left",
                 fontweight="bold" if grp in ("af2", "m1") else "normal")
    else:
        axA.text(rt - 0.020, y, f"{rt:.3f}", fontsize=6.5, color=INK2, va="center", ha="right",
                 fontweight="bold" if (grp == "m1" and "4a" in lab) else "normal")
        axA.text(rl + 0.020, y, f"{rl:.3f}", fontsize=6.6, color=INK, va="center", ha="left",
                 fontweight="bold" if grp in ("af2", "m1") else "normal")

for ysep in (8.1, 3.7):
    axA.axhline(ysep, color="#DEDCD5", lw=0.7, zorder=1)
axA.axvline(0.431, color=GR, lw=0.9, ls=(0, (3, 2.5)), zorder=1)
axA.set_yticks(ys)
axA.set_yticklabels([r[0] for r in ROWS], fontsize=7.2, color=INK)
for tick, (_, grp, *_) in zip(axA.get_yticklabels(), ROWS):
    if grp in ("af2", "m1"):
        tick.set_fontweight("bold")
axA.set_xlim(0.22, 0.90)
axA.set_ylim(0.35, 12.50)
axA.set_xlabel("Per-domain median Pearson $r$\nvs. measured ΔΔG", fontsize=7.5, color=INK)
axA.xaxis.grid(True, color="#ECEAE4", lw=0.6, zorder=0)
axA.set_axisbelow(True)
axA.legend(
    handles=[
        Line2D([0], [0], marker="o", ls="none", ms=4.8, mfc=INK, mec=INK, label="Local"),
        Line2D([0], [0], marker="o", ls="none", ms=4.8, mfc="white", mec=INK, mew=1.3, label="Whole-protein"),
    ],
    loc="lower left", bbox_to_anchor=(0.0, 1.008), ncol=2, frameon=False,
    fontsize=6.3, handletextpad=0.25, columnspacing=0.9, borderpad=0.0,
)

# ---------------- Panel B: Per-domain median MAE (kcal/mol) ----------------
axB = fig.add_subplot(gs_top[0, 1], sharey=axA)
plt.setp(axB.get_yticklabels(), visible=False)
for idx, (lab, grp, rl, rt, ml, mt, *_) in enumerate(ROWS):
    y = ys[idx]
    if idx % 2 == 1:
        axB.axhspan(y - 0.44, y + 0.44, color=STRIPE, zorder=0)
    col = GCOL[grp]
    if ml is None:
        axB.text(0.84, y, "not evaluated (minimised-WT ref)", fontsize=5.6, color=INK2, zorder=6,
                 bbox=dict(boxstyle="square,pad=0.15", fc="#F4F3EE", ec="none"),
                 ha="center", va="center", style="italic")
        continue
    axB.plot([ml, mt], [y, y], color=col, lw=1.6, alpha=0.65, zorder=2)
    axB.scatter([ml], [y], s=30, marker="s", color=col, edgecolor=col, lw=0.9, zorder=4)
    axB.scatter([mt], [y], s=30, marker="s", color="white", edgecolor=col, lw=1.4, zorder=4)
    if abs(ml - mt) < 0.005:
        axB.text(mt + 0.032, y, f"{mt:.2f}", fontsize=6.6, color=INK, va="center", ha="left")
    else:
        axB.text(ml - 0.030, y, f"{ml:.2f}", fontsize=6.5, color=INK, va="center", ha="right",
                 fontweight="bold" if grp in ("af2", "m1") else "normal")
        axB.text(mt + 0.030, y, f"{mt:.2f}", fontsize=6.5, color=INK2, va="center", ha="left",
                 fontweight="bold" if (grp == "m1" and "4a" in lab) else "normal")

for ysep in (8.1, 3.7):
    axB.axhline(ysep, color="#DEDCD5", lw=0.7, zorder=1)
axB.axvline(0.89, color=GR, lw=0.9, ls=(0, (3, 2.5)), zorder=1)
axB.set_xlim(0.24, 1.44)
axB.set_ylim(0.35, 12.50)
axB.set_xlabel("Per-domain median\nMAE (kcal/mol)", fontsize=7.5, color=INK)
axB.xaxis.grid(True, color="#ECEAE4", lw=0.6, zorder=0)
axB.set_axisbelow(True)
axB.legend(
    handles=[
        Line2D([0], [0], marker="s", ls="none", ms=4.6, mfc=INK, mec=INK, label="Local"),
        Line2D([0], [0], marker="s", ls="none", ms=4.6, mfc="white", mec=INK, mew=1.3, label="Whole-protein"),
    ],
    loc="lower left", bbox_to_anchor=(0.0, 1.008), ncol=2, frameon=False,
    fontsize=6.3, handletextpad=0.25, columnspacing=1.0, borderpad=0.0,
)

# ---------------- Panel C: Within ±0.1 kcal/mol tolerance (%) ----------------
axC = fig.add_subplot(gs_mid[0, 0])
C_IDX = [0, 2, 4, 5, 6, 7, 9, 10]
c_rows = [ROWS[i] for i in C_IDX]
c_ys = np.arange(len(c_rows))[::-1] * 1.7
bh = 0.52
TX1, TX2 = 74.0, 95.0        # v176: table columns for the all / reached percentages

for yi, (lab, grp, rl, rt, ml, mt, hla, hlr, hta, htr) in zip(c_ys, c_rows):
    axC.barh(yi + bh/2 + 0.03, hla, height=bh, color=TEAL, alpha=0.82, edgecolor="none", zorder=3)
    axC.scatter([hlr], [yi + bh/2 + 0.03], s=24, marker="D", color="#115E46", edgecolor="white", lw=0.5, zorder=5)
    col_t = NAVY if grp == "af2" else (SAND if grp == "m1" else ("#C47D3B" if grp == "m2" else "#7E7C76"))
    axC.barh(yi - bh/2 - 0.03, hta, height=bh, color=col_t, alpha=0.85, edgecolor="none", zorder=3)
    axC.scatter([htr], [yi - bh/2 - 0.03], s=24, marker="D", color="white", edgecolor=col_t, lw=1.1, zorder=5)

    axC.text(TX1, yi, f"{hla:.1f}% / {hlr:.1f}%", fontsize=6.4, color="#145C46", va="center", ha="center")
    axC.text(TX2, yi, f"{hta:.1f}% / {htr:.1f}%", fontsize=6.4, color=col_t, va="center", ha="center",
             fontweight="bold" if grp in ("af2", "m1") else "normal")

axC.axvline(10.2, color=GR, lw=0.85, ls=(0, (3, 2.5)), zorder=1)
axC.axvline(13.4, color=INK2, lw=0.85, ls=(0, (1.5, 2.0)), zorder=1)
axC.set_yticks(c_ys)
c_short = [
    "Rigid Step 2", "MuMi min1 free", "AF2 · Step 3", "AF2 · Step 4a",
    "MuMi min1 · S3", "MuMi min1 · S4a", "MuMi min2 · S3", "MuMi min2 · S4a",
]
axC.set_yticklabels(c_short, fontsize=7.0, color=INK)
axC.set_xlim(0, 106)
axC.set_xticks([0, 20, 40, 60])
axC.spines["bottom"].set_bounds(0, 60)
axC.set_ylim(-0.95, c_ys[0] + 2.65)
hyC = c_ys[0] + 0.95
axC.text(TX1, hyC, "Local", fontsize=6.2, fontweight="bold", color=INK2, ha="center", va="bottom")
axC.text(TX2, hyC, "Whole-protein", fontsize=6.2, fontweight="bold", color=INK2, ha="center", va="bottom")
axC.text((TX1 + TX2) / 2, hyC + 0.95, "all / reached", fontsize=6.0, color=INK2, ha="center", va="bottom")
axC.plot([63, 106], [hyC - 0.12, hyC - 0.12], color=RULE, lw=0.65)
axC.axvline(63, color="#DEDCD5", lw=0.7, zorder=1)
axC.set_xlabel("Within ±0.1 kcal/mol of measured ΔΔG (%)", fontsize=7.2, color=INK)
axC.xaxis.set_label_coords(30 / 106, -0.13)
axC.xaxis.grid(True, color="#ECEAE4", lw=0.6, zorder=0)
axC.set_axisbelow(True)
axC.legend(
    handles=[
        Rectangle((0, 0), 1, 1, fc=TEAL, alpha=0.82, label="Local (all)"),
        Line2D([0], [0], marker="D", ls="none", ms=4.0, mfc="#115E46", mec="white", label="Local (reached)"),
        Rectangle((0, 0), 1, 1, fc=SAND, alpha=0.85, label="Total (all)"),
        Line2D([0], [0], marker="D", ls="none", ms=4.0, mfc="white", mec=SAND, mew=1.1, label="Total (reached)"),
    ],
    loc="lower left", bbox_to_anchor=(0.0, 1.008), ncol=2, frameon=False,
    fontsize=6.2, handletextpad=0.35, columnspacing=1.2, borderpad=0.0,
)

# ---------------- Panel D: Edit satisfaction, min2 retention & structural cost ----------------
axD = fig.add_subplot(gs_bot[0, 0])
D_ROWS = [
    ("AF2 · Step 3",      NAVY,      96.4, None, "31",  "2.253", "—"),
    ("AF2 · Step 4a",     NAVY,      96.3, None, "31",  "2.245", "—"),
    ("MuMi min1 · S3",    SAND,      74.7, None, "9",   "0.408", "26.31"),
    ("MuMi min1 · S4a",   SAND,      77.2, None, "9",   "0.408", "26.89"),
    ("MuMi min2 · S3",    "#C47D3B", 12.4, 17.455, "8",   "0.564", "3.449"),
    ("MuMi min2 · S4a",   "#C47D3B", 13.9, 18.88, "8",   "0.564", "3.363"),
]
d_ys = np.arange(len(D_ROWS))[::-1] * 1.18
for yi, (lab, col, sat, pers, flips, rmsd, strain) in zip(d_ys, D_ROWS):
    axD.barh(yi, sat, height=0.56, color=col, alpha=0.86, edgecolor="none", zorder=3)
    if pers is not None:
        axD.scatter([pers], [yi], s=28, marker="D", color="#191919", edgecolor="white", lw=0.6, zorder=5)
        axD.text(pers + 3.8, yi, f"{sat:.1f}% ({pers:.1f}%)", fontsize=6.3, color=INK, va="center", ha="left")
    else:
        axD.text(sat - 2.8, yi, f"{sat:.1f}%", fontsize=6.5, color="white", fontweight="bold", va="center", ha="right")
    axD.text(122, yi, flips,  fontsize=6.6, color=INK,  va="center", ha="center")
    axD.text(151, yi, rmsd,   fontsize=6.6, color=INK,  va="center", ha="center")
    axD.text(184, yi, strain, fontsize=6.6, color=INK2 if strain == "—" else INK, va="center", ha="center")

hy = d_ys[0] + 0.72
axD.text(122, hy, "Flips", fontsize=6.4, fontweight="bold", color=INK2, ha="center", va="bottom")
axD.text(151, hy, "RMSD\n(Å)", fontsize=6.2, fontweight="bold", color=INK2, ha="center", va="bottom", linespacing=0.95)
axD.text(184, hy, "Strain\n(kcal/mol)", fontsize=6.1, fontweight="bold", color=INK2, ha="center", va="bottom", linespacing=0.95)
axD.plot([108, 202], [hy - 0.08, hy - 0.08], color=RULE, lw=0.65)
axD.axvline(108, color="#DEDCD5", lw=0.7, zorder=1)

axD.set_yticks(d_ys)
axD.set_yticklabels([r[0] for r in D_ROWS], fontsize=6.9, color=INK)
axD.set_xlim(0, 204)
axD.set_xticks([0, 25, 50, 75, 100])
axD.set_ylim(-0.75, d_ys[0] + 1.25)
axD.set_xlabel("Newly satisfied edits (% ; ◆ = min2 pooled retention)", fontsize=7.0, color=INK)
axD.xaxis.grid(True, color="#ECEAE4", lw=0.6, zorder=0)
axD.set_axisbelow(True)

# Clean panel headers sitting cleanly above the top legends
posA = axA.get_position()
posB = axB.get_position()
posC = axC.get_position()
posD = axD.get_position()
for (x_h, y_h, letter, title) in [
    (0.025,   posA.y1 + 0.036, "A", "Experimental agreement (Pearson $r$)"),
    (posB.x0, posB.y1 + 0.036, "B", "Absolute error (MAE, kcal/mol)"),
    (0.025,   posC.y1 + 0.052, "C", "Within ±0.1 kcal/mol tolerance (local vs. total)"),
    (0.025,   posD.y1 + 0.034, "D", "Edit realisation, retention & structural cost"),
]:
    fig.text(x_h, y_h, letter, fontsize=S_TITLE + 1, fontweight="bold", color=INK, ha="left", va="bottom")
    fig.text(x_h + 0.034, y_h, title, fontsize=S_TITLE, color=INK, ha="left", va="bottom")

out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "manuscript", "figures", "fig6_3d_summary_v66.png")
fig.savefig(out_path)
print("wrote", out_path)

# v173: copy of fig3_stage_summary_v136.py without the panel-A legend
# Figure 3 (v80): agreement with the measured ΔΔG by stage (old Figure 1B, fig1_pipeline_v52.py) and the split of
# the whole-protein score into the fitted pocket and the rest (old Figure 3E, fig3_pipeline_v56.py).
# Values are those of the earlier scripts (Supplementary Table S11 and Section S10.4).
import matplotlib as _mpl
_mpl.use("Agg")
import matplotlib.pyplot as _plt
_plt.rcParams.update({
    "figure.dpi": 400, "savefig.dpi": 400, "savefig.bbox": "tight",
    "font.size": 9, "axes.labelsize": 8, "axes.titlesize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

S_TITLE, S = 8.5, 7.5
TEAL, GR, INK, INK2 = "#1D9E75", "#B4B2A9", "#191919", "#5F5E5A"
NAVY, SAND = "#2F5068", "#B8431D"

ROWS = [
    ("Step 1", True, (0.496, 0.121, None), None),
    ("Step 2", True, (0.431, 0.144, None), None),
    ("Step 3", False, (0.863, 0.066, None), None),
    ("Step 4a", False, (0.913, 0.049, None), None),
    ("Step 4b", False, (0.997, 0.005, None), None),
    ("Step 5a", True, (0.431, 0.149, "site"), (0.342, 0.122, "whole protein")),
    ("Step 5b", False, (0.780, 0.093, "local"), (0.428, 0.188, "whole protein")),
    ("Step 5c", False, (0.772, 0.075, "local"), (0.642, 0.108, "whole protein")),
    ("Step 5c (rel)", False, (0.501, 0.127, "local"), (0.479, 0.130, "whole protein")),
]

fig = plt.figure(figsize=(7.2, 7.4))
gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.36], hspace=0.34, left=0.27, right=0.985, top=0.95, bottom=0.03)
PANELS = []

gsA = gs[0].subgridspec(1, 2, width_ratios=[0.76, 0.24], wspace=0.02)
axA = fig.add_subplot(gsA[0]); axL = fig.add_subplot(gsA[1])
axL.set_xlim(0, 1); axL.set_ylim(0, 1); axL.axis("off")
PANELS.append(("A", "Agreement with the measured ΔΔG, by stage", 0))
n = len(ROWS); ypos = np.arange(n)[::-1]; DY = 0.22
lab_y = lambda y: (y + 0.6) / (n - 0.4 + 0.6)
for y, (lab, blind, loc, whole) in zip(ypos, ROWS):
    col = NAVY if blind else SAND
    if y % 2 == 1:
        axA.axhspan(y - 0.46, y + 0.46, color="#F4F2EC", zorder=0)
    r, sd, nm = loc
    off = DY if whole else 0.0
    axA.errorbar(r, y + off, xerr=sd, fmt="o", ms=4.6, color=col, ecolor=col, elinewidth=1.1, capsize=2.0, zorder=3)
    axL.text(0.04, lab_y(y + off), "%.3f" % r, fontsize=S, color=INK, ha="left", va="center")
    if nm:
        axL.text(0.36, lab_y(y + off), nm, fontsize=S, color=INK2, ha="left", va="center")
    if whole:
        r2, sd2, nm2 = whole
        axA.errorbar(r2, y - DY, xerr=sd2, fmt="o", ms=4.6, mfc="white", mec=col, color=col, ecolor=col,
                     elinewidth=1.1, capsize=2.0, zorder=3)
        axL.text(0.04, lab_y(y - DY), "%.3f" % r2, fontsize=S, color=INK, ha="left", va="center")
        axL.text(0.36, lab_y(y - DY), nm2, fontsize=S, color=INK2, ha="left", va="center")
axA.set_yticks(ypos); axA.set_yticklabels([r[0] for r in ROWS], fontsize=S)
axA.set_xlim(0, 1.03); axA.set_ylim(-0.6, n - 0.4)
axA.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
axA.set_xlabel("per-domain median Pearson $r$ against experimental ΔΔG\n(bar: SD across the 64 domains)", fontsize=S)
axA.spines["left"].set_visible(False); axA.tick_params(axis="y", length=0, labelsize=S); axA.tick_params(axis="x", labelsize=S)
# v173: panel-A legend removed (user request): row labels and right-hand labels identify each point; grey/black explained in the caption

# ---------------- B : score split ----------------
_pb = gs[1].get_position(fig)
axB = fig.add_axes([0.0, _pb.y0, 1.0, _pb.height]); axB.set_xlim(0, 1); axB.set_ylim(0, 1); axB.axis("off")
PANELS.append(("B", "Contacts outside the fitted neighbourhood usually contributed more in magnitude", 1))
W = 0.56; X0 = 0.5 - W / 2 + 0.02
for dy, col, lab in ((0.925, TEAL, "local score: the substituted site and all wild-type first-shell pairs"),
                     (0.775, GR, "remainder: every other contact in the domain")):
    axB.add_patch(Rectangle((X0, dy - 0.055), 0.028, 0.110, fc=col, ec="none"))
    axB.text(X0 + 0.040, dy, lab, fontsize=S, color=INK2, va="center")
for k, (name, frac, msh, mrem) in enumerate([("AF2", 0.321, 0.397, 0.901), ("Constrained MuMi", 0.351, 0.356, 0.705)]):
    y = 0.49 - k * 0.24
    axB.text(X0 - 0.012, y, name, fontsize=S, color=INK, ha="right", va="center")
    axB.add_patch(Rectangle((X0, y - 0.08), W * frac, 0.16, fc=TEAL, ec="none"))
    axB.add_patch(Rectangle((X0 + W * frac, y - 0.08), W * (1 - frac), 0.16, fc=GR, ec="none"))
    axB.text(X0 + W * frac / 2, y, "%.2f" % msh, fontsize=S, color=INK, ha="center", va="center")
    axB.text(X0 + W * frac + W * (1 - frac) / 2, y, "%.2f" % mrem, fontsize=S, color=INK, ha="center", va="center")
    axB.text(X0 + W + 0.012, y, "%d / %d %%" % (round(100 * frac), round(100 * (1 - frac))), fontsize=S, color=INK2,
             ha="left", va="center")
axB.text(0.5, 0.06, "numbers: median |score| per mutant (kcal/mol); right: median within-mutant share; n = 65,887",
         fontsize=S, color=INK2, va="center", ha="center")

bottoms, tps, lefts, rights = gs.get_grid_positions(fig)
for letter, t, row in PANELS:
    y = tps[row] + 0.012
    fig.text(0.015, y, letter, fontsize=S_TITLE + 1, fontweight="bold", color=INK, ha="left", va="bottom")
    fig.text(0.041, y, t, fontsize=S_TITLE, color=INK, ha="left", va="bottom")

out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "manuscript", "figures", "fig3_stage_summary_v94.png")
fig.savefig(out); print("wrote", out)

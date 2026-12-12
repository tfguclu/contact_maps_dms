# Figure 1 (v80): modelling pipeline + how the two structural methods impose one target map.
# Combines the pipeline panel of fig1_pipeline_v52.py (old 1A) with panels A-C of fig3_pipeline_v56.py
# (old 3A-C). Methods only: no results. Colours follow fold/ms_style.py at save time.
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
from matplotlib.patches import Rectangle, FancyArrowPatch

S_TITLE, S = 8.5, 7.5
COR, TEAL, GR, INK, INK2 = "#D85A30", "#1D9E75", "#B4B2A9", "#191919", "#5F5E5A"
NAVY, SAND = "#5A5A5A", "#1E1E1E"
AF2C, AF2T, MUC, MUT = "#7590AE", "#3F5A78", "#BE8796", "#80485A"
TXT = {AF2C: AF2T, MUC: MUT}

fig = plt.figure(figsize=(7.2, 8.4))
gs = fig.add_gridspec(3, 6, height_ratios=[0.62, 1.15, 0.62], hspace=0.42, wspace=0.85,
                      left=0.055, right=0.985, top=0.955, bottom=0.03)
PANELS = []

# ---------------- A : the pipeline ----------------
axA = fig.add_subplot(gs[0, :]); axA.set_xlim(0, 1); axA.set_ylim(-0.08, 1.04); axA.axis("off")
PANELS.append(("A", "The modelling stages", 0, 0))

def chip(x, y, w, h, title, sub, col):
    axA.add_patch(Rectangle((x, y), w, h, fc="white", ec=col, lw=0.9, zorder=2))
    axA.text(x + w / 2, y + h * 0.63, title, fontsize=S, color=col, fontweight="bold", ha="center", va="center", zorder=3)
    axA.text(x + w / 2, y + h * 0.24, sub, fontsize=S * 0.88, color=INK2, ha="center", va="center", zorder=3)

def arrow(x0, y0, x1, y1, col):
    axA.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7, color=col, lw=0.9,
                                  shrinkA=0, shrinkB=0, zorder=1))

H, YT, YB = 0.29, 0.50, 0.04
W, GAPX = 0.186, 0.0175
xs = [i * (W + GAPX) for i in range(5)]
tops = [("Step 1", "static physics", NAVY), ("Step 2", "rigid network", NAVY),
        ("Step 3", "rewire site links", SAND), ("Step 4a", "+ 6.7 Å shell", SAND), ("Step 4b", "+ 12 Å shell", SAND)]
for (lab, sub, col), x in zip(tops, xs):
    chip(x, YT, W, H, lab, sub, col)
for i in range(3):
    arrow(xs[i] + W, YT + H / 2, xs[i + 1], YT + H / 2, tops[i + 1][2])
YARC = YT + H + 0.085
axA.plot([xs[2] + W / 2, xs[2] + W / 2, xs[4] + W / 2], [YT + H, YARC, YARC], color=SAND, lw=0.9, zorder=1)
arrow(xs[4] + W / 2, YARC, xs[4] + W / 2, YT + H, SAND)
axA.text(xs[0], 0.99, "blind to the measurement", fontsize=S, color=NAVY, ha="left", va="center")
axA.text(xs[2], 0.99, "target map built from the measured ΔΔG", fontsize=S, color=SAND, ha="left", va="center")
chip(xs[0], YB, W, H, "Step 5a", "unconstrained MuMi", NAVY)
chip(xs[2], YB, W, H, "Step 5b", "AF2 pair bias", AF2T)
chip(xs[3], YB, W, H, "Step 5c", "constrained MuMi", MUT)
YMID = (YT + YB + H) / 2.0
for xf in (xs[2] + W * 0.5, xs[3] + W * 0.5):
    axA.plot([xf, xf], [YT, YMID], color=SAND, lw=0.9, zorder=1)
axA.plot([xs[2] + W * 0.5, xs[3] + W * 0.5], [YMID, YMID], color=SAND, lw=0.9, zorder=1)
arrow(xs[2] + W * 0.78, YMID, xs[2] + W * 0.78, YB + H, SAND)
arrow(xs[3] + W * 0.5, YMID, xs[3] + W * 0.5, YB + H, SAND)
axA.text(xs[4], YB + H * 0.74, "3D models of the", fontsize=S, color=INK2, ha="left", va="center")
axA.text(xs[4], YB + H * 0.36, "Step 3 and Step 4a", fontsize=S, color=INK2, ha="left", va="center")
axA.text(xs[4], YB - H * 0.02, "target maps", fontsize=S, color=INK2, ha="left", va="center")
axA.text(xs[0], YB - 0.08, "no target map (baseline)", fontsize=S, color=INK2, ha="left", va="center")

# ---------------- B : four binary groups ----------------
axB = fig.add_subplot(gs[1, 0:3])
PANELS.append(("B", "One target map, four pair groups", 1, 0))
GROUPS = [("Form", "0 → 1", 6.2, "le", 6.5, "le"), ("Break", "1 → 0", 7.4, "ge", 7.2, "ge"),
          ("Keep", "1 → 1", 6.7, "le", 6.7, "le"), ("Absent", "0 → 0", 7.0, "ge", 6.7, "ge")]
XL, XR, ROWY, BARH = 5.85, 7.75, 1.28, 0.17
axB.set_xlim(XL, XR); axB.set_ylim(-0.80, 3 * ROWY + 1.22)
axB.axvline(6.7, color=GR, ls=(0, (3, 2.5)), lw=0.8, zorder=1)
for gi, (g, wt, a_d, a_s, m_d, m_s) in enumerate(GROUPS):
    y = (len(GROUPS) - 1 - gi) * ROWY
    axB.text(XL + 0.03, y + 0.46, "%s   %s" % (g, wt), fontsize=S, color=INK, ha="left", va="center")
    for dd, side, cc, dy in ((a_d, a_s, AF2C, 0.14), (m_d, m_s, MUC, -0.20)):
        x0, x1 = (XL, dd) if side == "le" else (dd, XR)
        axB.add_patch(Rectangle((x0, y + dy - BARH / 2), x1 - x0, BARH, fc=cc, ec="none", alpha=0.85, zorder=2))
        axB.plot([dd, dd], [y + dy - BARH / 2 - 0.05, y + dy + BARH / 2 + 0.05], color=cc, lw=1.9, zorder=3,
                 solid_capstyle="butt")
        axB.text(dd + (0.05 if side == "le" else -0.05), y + dy, "%.1f" % dd, fontsize=S, color=TXT[cc], zorder=4,
                 ha="left" if side == "le" else "right", va="center")
LEGY = 3 * ROWY + 0.90
for xx, cc, lab in ((XL + 0.03, AF2C, "AF2 hinge"), (XL + 0.72, MUC, "MuMi wall")):
    axB.add_patch(Rectangle((xx, LEGY - BARH / 2), 0.13, BARH, fc=cc, ec="none", alpha=0.85, zorder=2))
    axB.plot([xx + 0.13, xx + 0.13], [LEGY - 0.13, LEGY + 0.13], color=cc, lw=1.9, zorder=3)
    axB.text(xx + 0.18, LEGY, lab, fontsize=S, color=TXT[cc], ha="left", va="center")
axB.set_yticks([]); axB.set_xticks([6.0, 6.2, 6.5, 6.7, 7.0, 7.2, 7.4])
axB.set_xticklabels(["6.0", "6.2", "6.5", "6.7", "7.0", "7.2", "7.4"], fontsize=S)
axB.set_xlabel("wall position, d(Cβ–Cβ) (Å)\nthe bar marks the allowed side", fontsize=S)
axB.tick_params(labelsize=S, left=False)
for s in ("left", "top", "right"):
    axB.spines[s].set_visible(False)

# ---------------- C : penalties ----------------
gsC = gs[1, 3:6].subgridspec(2, 1, hspace=0.25)
d = np.linspace(5.8, 7.9, 400)
axC1 = fig.add_subplot(gsC[0])
PANELS.append(("C", "Distance penalties for one pair", 1, 3))
axC1.plot(d, 12 * np.maximum(d - 6.2, 0) ** 2, color=AF2T, lw=1.6)
axC1.plot(d, 12 * np.maximum(7.4 - d, 0) ** 2, color=AF2T, lw=1.6, ls=(0, (4, 2)))
axC1.axvline(6.7, color=GR, ls=(0, (3, 2)), lw=0.8)
axC1.set_xlim(5.8, 7.9); axC1.set_ylim(0, 38)
axC1.set_ylabel("AF2, before averaging", fontsize=S)
axC1.tick_params(labelsize=S, labelbottom=False)
axC1.text(0.075, 0.92, "break (dashed)", transform=axC1.transAxes, fontsize=S, color=INK2, va="top")
axC1.text(0.97, 0.22, "form (solid)", transform=axC1.transAxes, fontsize=S, color=INK2, va="top", ha="right")
axC2 = fig.add_subplot(gsC[1])
axC2.plot(d, 0.5 * 200 * np.maximum(d - 6.5, 0) ** 2, color=MUT, lw=1.6)
axC2.plot(d, 0.5 * 200 * np.maximum(7.2 - d, 0) ** 2, color=MUT, lw=1.6, ls=(0, (4, 2)))
axC2.axvspan(6.5, 7.2, color="#EBEBEB", zorder=0)
axC2.axvline(6.7, color=GR, ls=(0, (3, 2)), lw=0.8)
axC2.text(6.85, 92, "between the walls:\nboth edits penalised", fontsize=S, color=INK2, ha="center", va="center",
          linespacing=1.35)
axC2.set_xlim(5.8, 7.9); axC2.set_ylim(0, 210)
axC2.set_ylabel("MuMi wall", fontsize=S)
axC2.set_xlabel("d(Cβ–Cβ) (Å)", fontsize=S)
axC2.tick_params(labelsize=S)
axC2.text(6.75, 198, "6.7 Å", fontsize=S, color=INK2, va="top")

# ---------------- D : two routes ----------------
axD = fig.add_subplot(gs[2, :]); axD.set_xlim(0, 1); axD.set_ylim(0, 1); axD.axis("off")
PANELS.append(("D", "Two routes to a mutant structure", 2, 0))

def track(x0, x1, base, col, tag, stages, tail):
    XS = np.linspace(x0 + 0.075, x1 - 0.06, len(stages))
    axD.text(x0, base + 0.70, tag, fontsize=S, color=col, fontweight="bold", ha="left", va="center")
    axD.annotate("", xy=(x1, base + 0.36), xytext=(x0, base + 0.36),
                 arrowprops=dict(arrowstyle="-|>", color=col, lw=1.1, mutation_scale=9), zorder=1)
    for x, (name, detail) in zip(XS, stages):
        axD.plot([x], [base + 0.36], "o", ms=5.5, color=col, mec="white", mew=1.1, zorder=3)
        axD.text(x, base + 0.50, name, fontsize=S, color=INK, ha="center", va="center")
        if detail:
            axD.text(x, base + 0.22, detail, fontsize=S, color=INK2, ha="center", va="center")
    axD.text(x0, base + 0.08, tail, fontsize=S, color=INK2, ha="left", va="top", linespacing=1.3)

track(0.0, 0.47, 0.10, AF2T, "AlphaFold2 pair-bias steering (Step 5b)",
      [("template", "input structure"), ("pair bias", "L×L×128"), ("optimise", "60 steps"), ("model", "")],
      "81,588 optimisations\n131,774 mutant records, 64 WT folds")
track(0.53, 1.0, 0.10, MUT, "Constrained MuMi, CHARMM36 (Step 5c)",
      [("solvated box", ""), ("min0", "2,000 steps"), ("min1", "10,000"), ("min2", "5,000")],
      "206,506 minimisations\n263,676 condition records")

bottoms, tps, lefts, rights = gs.get_grid_positions(fig)
for letter, t, row, col in PANELS:
    y = tps[row] + 0.010
    fig.text(lefts[col], y, letter, fontsize=S_TITLE + 1, fontweight="bold", color=INK, ha="left", va="bottom")
    fig.text(lefts[col] + 0.026, y, t, fontsize=S_TITLE, color=INK, ha="left", va="bottom")

out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "manuscript", "figures", "fig1_methods_v102.png")
fig.savefig(out); print("wrote", out)

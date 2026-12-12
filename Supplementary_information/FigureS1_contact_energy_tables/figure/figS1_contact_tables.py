# Supplementary Figure S1 (v68): copy of fig5_contact_tables_v53.py in the shared pastel palette; run via fold/ms_style.py.
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); import ms_style as _S
import matplotlib as _mpl
_mpl.use("Agg")
import matplotlib.pyplot as _plt
_plt.rcParams.update({
    "figure.dpi": 400, "savefig.dpi": 400, "savefig.bbox": "tight",
    "font.size": 8.5, "axes.labelsize": 7.5, "axes.titlesize": 8.5, "legend.fontsize": 7.0,
    "xtick.labelsize": 7.0, "ytick.labelsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

COR, TEAL, GR = "#D85A30", "#1D9E75", "#B4B2A9"
INK, INK2, NAVY, PLUM = "#191919", "#5F5E5A", "#2F5068", "#7B4B94"
S_TITLE, S, S_SM = 8.5, 7.5, 7.0

# ---- data, transcribed from Supplementary Table S2 / v46 Tables 2-4 ----
# Panel A/B/C denominators: all 65,887 mutants, 64 domains.
# Panel D: medians over the mutants escalated past Step 3 only (n = 22,556 for MJ),
# which is why the Step 3 spring cost is NOT plotted beside them.
TAB   = ["MJ", "BT", "RRCE20", "ZK", "Fitted"]
COL   = {"MJ": "#1E1E1E", "BT": "#6E6E6E", "RRCE20": "#8C8C8C", "ZK": "#6E6E6E", "Fitted": "#ABABAB"}
MK    = {"MJ": "o", "BT": "s", "RRCE20": "^", "ZK": "D", "Fitted": "v"}
LS    = {"MJ": "-", "BT": "-", "RRCE20": "--", "ZK": ":", "Fitted": "-."}
STEP1 = 0.496
net   = dict(MJ=.431, BT=.395, RRCE20=.406, ZK=.439, Fitted=.465)
nvb   = dict(MJ=.518, BT=.505, RRCE20=.492, ZK=.511, Fitted=.508)
nfull = dict(MJ=.497, BT=.510, RRCE20=.497, ZK=.495, Fitted=.519)
r3    = dict(MJ=.863, BT=.865, RRCE20=.858, ZK=.837, Fitted=.879)
r4a   = dict(MJ=.913, BT=.915, RRCE20=.913, ZK=.954, Fitted=.924)
r4b   = dict(MJ=.997, BT=.998, RRCE20=.998, ZK=.998, Fitted=.998)
rch3  = dict(MJ=66, BT=73, RRCE20=67, ZK=79, Fitted=65)
rch4a = dict(MJ=76, BT=81, RRCE20=77, ZK=89, Fitted=74)
rch4b = dict(MJ=99, BT=100, RRCE20=99, ZK=100, Fitted=99)
cst4a = dict(MJ=20.2, BT=15.5, RRCE20=31.2, ZK=10.6, Fitted=33.5)
cst4b = dict(MJ=0.4,  BT=0.3,  RRCE20=0.6,  ZK=0.2,  Fitted=1.1)
STAGE = {0: "Step 2", 1: "Step 3", 2: "Step 4a", 3: "Step 4b"}

fig = plt.figure(figsize=(7.05, 5.75))
gs  = fig.add_gridspec(2, 3, height_ratios=[1.12, 1.0], hspace=0.56, wspace=0.44,
                       left=0.098, right=0.985, top=0.905, bottom=0.155)

# ================= A : wild-type contacts alone =================
axA = fig.add_subplot(gs[0, :])
ys  = np.arange(len(TAB))[::-1]
VAR = [("contact network alone", net, "o", "#BDBDBD"),
       ("+ volume and backbone", nvb, "s", "#7A7A7A"),
       ("+ full static term", nfull, "^", "#1E1E1E")]
for t, y in zip(TAB, ys):
    axA.plot([min(d[t] for _, d, _, _ in VAR), max(d[t] for _, d, _, _ in VAR)], [y, y],
             color=GR, lw=0.7, alpha=0.40, zorder=1, solid_capstyle="round")
for lab, d, mk, c in VAR:
    axA.plot([d[t] for t in TAB], ys, mk, color=c, ms=5.6, ls="none", zorder=3,
             clip_on=False, mec="white", mew=0.7)
axA.axvline(STEP1, color=INK2, lw=0.9, ls=(0, (4, 2)), zorder=2)
axA.text(STEP1 - 0.003, ys[0] + 0.40, "residue chemistry and burial alone, 0.496",
         fontsize=S_SM, color=INK2, ha="right", va="bottom")
axA.set_yticks(ys); axA.set_yticklabels(TAB, fontsize=S)
axA.set_ylim(ys[-1] - 0.6, ys[0] + 0.78)
axA.set_xlim(0.378, 0.542)
axA.set_xlabel("per-domain median Pearson $r$ against experimental \u0394\u0394G\n(SD across the 64 domains is 0.09\u20130.14 for every point)", fontsize=S, linespacing=1.5)
axA.set_title("A    Wild-type contacts, scored without rearrangement", fontsize=S_TITLE,
              color=INK, loc="left", pad=17)
axA.legend(handles=[Line2D([], [], marker=m, color=c, ls="none", ms=5.0, label=l) for l, _, m, c in VAR],
           loc="lower right", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=S_SM,
           handletextpad=0.3, borderpad=0.1, columnspacing=1.2, ncol=3)

# ================= B, C, D : the fitted stages =================
def slope(ax, xs, series, ylab, title, letter, logy=False):
    for t in TAB:
        em = (t == "MJ")
        ax.plot(xs, [s[t] for s in series], ls=LS[t], marker=MK[t], color=COL[t], lw=2.0 if em else 1.1,
                ms=4.6 if em else 3.4, alpha=1.0 if em else 0.85, mec="white",
                mew=0.6 if em else 0.5, zorder=4 if em else 3, clip_on=False)
    ax.set_xticks(xs); ax.set_xticklabels([STAGE[i] for i in xs], fontsize=S_SM)
    ax.set_xlim(xs[0] - 0.25, xs[-1] + 0.25)
    ax.set_ylabel(ylab, fontsize=S, labelpad=3)
    if logy: ax.set_yscale("log")
    ax.set_title(letter + "    " + title, fontsize=S_TITLE, color=INK, loc="left",
                 pad=8)

axB = fig.add_subplot(gs[1, 0])
slope(axB, [0, 1, 2, 3], [net, r3, r4a, r4b], "median Pearson $r$", "Agreement with \u0394\u0394G", "B")
axB.set_ylim(0.33, 1.05); axB.set_yticks([0.4, 0.6, 0.8, 1.0])

axC = fig.add_subplot(gs[1, 1])
slope(axC, [1, 2, 3], [rch3, rch4a, rch4b], "% of the 65,887 mutants", "Within \u00b10.1 kcal/mol", "C")
axC.set_ylim(58, 107); axC.set_yticks([60, 70, 80, 90, 100])

axD = fig.add_subplot(gs[1, 2])
slope(axD, [2, 3], [cst4a, cst4b], "median total spring cost\n(mutants escalated past Step 3)",
      "Cost of the wider search", "D", logy=True)
axD.set_ylim(0.14, 60)
axD.set_yticks([0.2, 1, 5, 25]); axD.set_yticklabels(["0.2", "1", "5", "25"], fontsize=S)
axD.minorticks_off()

fig.legend(handles=[Line2D([], [], color=COL[t], lw=1.9 if t == "MJ" else 1.1, marker=MK[t], ls=LS[t],
                           ms=4.2 if t == "MJ" else 3.2, label=t) for t in TAB],
           loc="lower center", bbox_to_anchor=(0.5, 0.002), frameon=False, fontsize=S_SM,
           ncol=5, handletextpad=0.5, columnspacing=2.6, handlelength=1.6)

out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "manuscript", "figures", "fig5_contact_tables_v102.png")
fig.savefig(out_path, bbox_inches="tight")
print("wrote", out_path)

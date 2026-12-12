# Standalone style: reproduces the figure without the claude-science helpers.
# (Earlier versions of this header only stubbed them out, so the saved PNG picked up
#  whatever dpi and font sizes happened to be set, and did not reproduce on its own.)
import matplotlib as _mpl
_mpl.use("Agg")
import matplotlib.pyplot as _plt
_plt.rcParams.update({
    "figure.dpi": 400, "savefig.dpi": 400, "savefig.bbox": "tight",
    "font.size": 9, "axes.labelsize": 8, "axes.titlesize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
apply_figure_style = lambda **k: None
render_check = lambda *a, **k: {}
set_frame = panel_letter = goodness_arrow = lambda *a, **k: None
panel_crops = lambda *a, **k: {}

import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

apply_figure_style(sizes=(9, 8, 7.5))
S_TITLE, S = 8.5, 7.5
INK, INK2, RULE = "#191919", "#5F5E5A", "#8C8A82"
NAVY, SAND, TEAL, GREY = "#1E1E1E", "#5A5A5A", "#5A5A5A", "#B5B5B5"
SHELL1, SHELL2 = "#EBEBEB", "#F7F7F7"

# Methods: fig2_rdf_cb_v30.png
# 1. Reads the cached pooled pair distribution that fold/rdf_cb.py wrote from the 64
#    input PDB structures: Cbeta (Calpha for Gly) pairs, 0.1 A bins, counted per residue.
# 2. Panel A draws the raw density of the model graph faintly and a Savitzky-Golay
#    smooth (window 11, order 3) on top, the smoothing that script uses to find extrema.
# 3. Panel B is the cumulative neighbour count per residue, read off at 6.7 and 12 A
#    against the bin upper edge, the same convention as the source script.
# 4. Nothing is refitted: the marked extrema and counts are the ones that script reports.

XMAX = 16.0
d = pd.read_csv(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__))), "data", "rdf_cb.csv"))
d = d[(d["r"] >= 3.4) & (d["r"] <= XMAX)].reset_index(drop=True)
r, DR = d["r"].values, 0.1
EDGE = r + DR / 2.0                      # source script interpolates on the bin upper edge
SEPS = [(2, NAVY, 1.9, "$|i-j| \\geq 2$"), (3, SAND, 1.2, "$\\geq 3$"), (5, GREY, 1.2, "$\\geq 5$")]
SM = {k: savgol_filter(d["rho_sep%d" % k].values, 11, 3) for k, _, _, _ in SEPS}

fig = plt.figure(figsize=(7.2, 3.45))
gs = fig.add_gridspec(1, 2, wspace=0.30, left=0.077, right=0.885, top=0.83, bottom=0.165)
axA, axB = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
for ax in (axA, axB):
    ax.axvspan(3.4, 6.7, color=SHELL1, zorder=0)
    ax.axvspan(6.7, 12.0, color=SHELL2, zorder=0)
    for x in (6.7, 12.0):
        ax.axvline(x, color=RULE, ls=(0, (3, 2.5)), lw=0.8, zorder=1)
    ax.set_xlim(3.4, XMAX); ax.set_xticks([4, 6, 8, 10, 12, 14, 16])
    ax.set_xlabel("Cβ–Cβ distance $r$ (Å)", fontsize=S)
    ax.tick_params(labelsize=S)

# ---------------------------------- A ----------------------------------
axA.plot(r, d["rho_sep2"].values, color=NAVY, lw=0.6, alpha=0.28, zorder=2)
for k, col, lw, _ in SEPS:
    axA.plot(r, SM[k], color=col, lw=lw, zorder=3)
axA.set_ylim(0, 0.0057)
axA.set_yticks([0, 0.001, 0.002, 0.003, 0.004, 0.005])
axA.set_yticklabels(["0", "1", "2", "3", "4", "5"], fontsize=S)
axA.set_ylabel("pair density per residue  $\\rho(r)$", fontsize=S)
axA.text(0.0, 1.03, "×10$^{-3}$ Å$^{-3}$", transform=axA.transAxes, fontsize=S,
         color=INK2, ha="left", va="bottom")
at = lambda x: float(np.interp(x, r, SM[2]))
axA.plot([5.8, 9.8], [at(5.8), at(9.8)], "o", ms=3.4, color=NAVY, zorder=4)
axA.plot([6.8], [at(6.8)], "o", ms=3.4, mfc="white", mec=NAVY, mew=1.0, zorder=4)
axA.text(5.55, at(5.8) + 0.00028, "5.8", fontsize=S, color=NAVY, ha="center", va="bottom")
axA.text(7.05, 0.00560, "6.7 \u00c5 cutoff,\nat the 6.8 \u00c5\nfirst minimum", fontsize=S, color=TEAL,
         ha="left", va="top", linespacing=1.35)
axA.text(12.25, 0.00560, "12 \u00c5, past the\n9.8 \u00c5 second peak", fontsize=S, color=SAND,
         ha="left", va="top", linespacing=1.35)
axA.text(5.05, 0.00034, "first shell", fontsize=S, color=TEAL, ha="center", va="bottom")
axA.text(9.35, 0.00034, "second shell", fontsize=S, color=SAND, ha="center", va="bottom")

# ---------------------------------- B ----------------------------------
for k, col, lw, _ in SEPS:
    axB.plot(r, d["ncum_sep%d" % k].values, color=col, lw=lw, zorder=3)
axB.set_ylim(0, 33); axB.set_yticks([0, 10, 20, 30])
axB.set_ylabel("neighbours within $r$, per residue", fontsize=S)
for x, col, tx, ty in ((6.7, TEAL, 3.75, 7.6), (12.0, SAND, 12.55, 9.2)):
    yv = float(np.interp(x, EDGE, d["ncum_sep2"].values))
    axB.plot([x], [yv], "o", ms=4.6, color=col, zorder=4)
    axB.annotate(("%.1f within\n%.1f Å" if x < 10 else "%.1f within %.1f Å") % (yv, x), xy=(x, yv), xytext=(tx, ty),
                 fontsize=S, color=col, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", color=col, lw=0.7, shrinkA=2, shrinkB=3))
for k, col, lw, lab in SEPS:
    axB.text(XMAX + 0.3, float(d["ncum_sep%d" % k].values[-1]), lab, fontsize=S, color=col,
             ha="left", va="center", clip_on=False)

for ax, letter, title in ((axA, "A", "Pair density"), (axB, "B", "Cumulative coordination")):
    p = ax.get_position()
    fig.text(p.x0 - 0.055, 0.935, letter, fontsize=S_TITLE + 1, fontweight="bold", color=INK,
             ha="left", va="bottom")
    fig.text(p.x0 - 0.029, 0.935, title, fontsize=S_TITLE, color=INK, ha="left", va="bottom")
fig.savefig("fig2_rdf_cb_v102.png")

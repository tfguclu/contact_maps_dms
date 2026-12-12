# v105: unrounded values for borderline cases (72.45, 18.51, 20.55); differences in whole points
# Figure 10. Head-to-head Step 3 vs. Step 4a on the 15,701 genuinely distinct mutants.
# Replaces old main-text Table 2 (full numeric table archived in Supplementary Table S12).
import matplotlib as _mpl
_mpl.use("Agg")
import matplotlib.pyplot as plt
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

TEAL, SAND, NAVY = "#1D9E75", "#B8431D", "#2F5068"
GR, RULE, INK, INK2, STRIPE = "#B4B2A9", "#8C8A82", "#191919", "#5F5E5A", "#F4F3EE"
S_TITLE = 8.5

fig = plt.figure(figsize=(7.6, 9.5))
# v136: A full width; B and C side by side; D's three bar charts stacked at full width
gs_A = fig.add_gridspec(1, 1, left=0.21, right=0.87, top=0.93, bottom=0.73)
gs_mid = fig.add_gridspec(1, 2, width_ratios=[1.25, 1], wspace=0.30, left=0.10, right=0.985, top=0.62, bottom=0.415)
gs_D = fig.add_gridspec(3, 1, hspace=0.95, left=0.10, right=0.985, top=0.255, bottom=0.035)

# ---------------- Panel A: Graph target & 3D experimental Pearson r ----------------
axA = fig.add_subplot(gs_A[0, 0])
A_ROWS = [
    ("Graph target",    0.727, 0.859, ""),
    ("MuMi mj_site",    0.532, 0.503, "18/64 ↑"),
    ("AF2 mj_site",     0.575, 0.505, "10/64 ↑"),
    ("MuMi mj_shell",   0.524, 0.661, "62/64 ↑"),
    ("AF2 mj_shell",    0.557, 0.678, "63/64 ↑"),
    ("MuMi mj_total",   0.455, 0.552, "60/64 ↑"),
    ("AF2 mj_total",    0.368, 0.438, "51/64 ↑"),
]
a_ys = np.array([7.5,  6.1, 5.1,  3.8, 2.8,  1.5, 0.5])

for idx, (lab, r3, r4, note) in enumerate(A_ROWS):
    y = a_ys[idx]
    if idx % 2 == 1:
        axA.axhspan(y - 0.45, y + 0.45, color=STRIPE, zorder=0)
    up = r4 > r3
    lcol = SAND if up else "#8C6D62"
    close = abs(r4 - r3) < 0.045
    y3, y4 = (y - 0.17, y + 0.17) if close else (y, y)
    if not close:
        axA.annotate("", xy=(r4, y), xytext=(r3, y),
                     arrowprops=dict(arrowstyle="-|>,head_length=0.35,head_width=0.20",
                                     color=lcol, lw=1.4, shrinkA=3.5, shrinkB=4.5), zorder=3)
    else:
        axA.plot([r3, r4], [y3, y4], color=lcol, lw=0.9, zorder=3)
    axA.scatter([r3], [y3], s=30, color=TEAL, edgecolor="white", lw=0.6, zorder=4)
    axA.scatter([r4], [y4], s=32, color=SAND, edgecolor="white", lw=0.6, zorder=4)
    if up:
        axA.text(r3 - 0.016, y3, f"{r3:.3f}", fontsize=6.3, color=INK2, va="center", ha="right")
        axA.text(r4 + 0.016, y4, f"{r4:.3f}", fontsize=6.5, color=SAND, fontweight="bold", va="center", ha="left")
    else:
        axA.text(min(r3, r4) - 0.016, y4, f"{r4:.3f}", fontsize=6.4, color=SAND, va="center", ha="right")
        axA.text(max(r3, r4) + 0.016, y3, f"{r3:.3f}", fontsize=6.3, color=INK2, va="center", ha="left")
    if note:
        axA.text(1.018, y, note, fontsize=6.1, color=INK2, va="center", ha="left",
                 transform=axA.get_yaxis_transform())

# Put Graph reach callout neatly in the open top-left space of Panel A!
axA.text(0.285, 7.5, "Graph met tol.:\n0.0% → 43.1%", fontsize=6.2, color=INK, fontweight="bold",
         va="center", ha="left", bbox=dict(boxstyle="round,pad=0.28", fc="#FAF9F5", ec="#D8D6CE", lw=0.7))

for ysep in (6.8, 4.45, 2.15):
    axA.axhline(ysep, color="#DEDCD5", lw=0.7, zorder=1)
axA.set_yticks(a_ys)
axA.set_yticklabels([r[0] for r in A_ROWS], fontsize=7.1, color=INK)
axA.get_yticklabels()[0].set_fontweight("bold")
axA.set_xlim(0.26, 0.98)
axA.set_ylim(-0.15, 8.20)
axA.set_xlabel("Per-domain median Pearson r vs. ΔΔG_exp", fontsize=7.4, color=INK)
axA.xaxis.grid(True, color="#ECEAE4", lw=0.6, zorder=0)
axA.set_axisbelow(True)
axA.legend(
    handles=[
        Line2D([0], [0], marker="o", ls="none", ms=4.8, mfc=TEAL, mec="white", label="Step 3 (site-only)"),
        Line2D([0], [0], marker="o", ls="none", ms=4.8, mfc=SAND, mec="white", label="Step 4a (+ 6.7 Å shell)"),
    ],
    loc="lower left", bbox_to_anchor=(0.0, 1.008), ncol=2, frameon=False,
    fontsize=6.4, handletextpad=0.25, columnspacing=0.9, borderpad=0.0,
)

# ---------------- Panel B: 3D-to-graph transfer error |3D - target| MAE ----------------
axB = fig.add_subplot(gs_mid[0, 0])
B_GROUPS = [
    ("MuMi local\n0.8→0.9",  0.421, 0.435),
    ("AF2 local\n0.9→0.9",   0.343, 0.340),
    ("MuMi total\n0.6→0.6",  1.032, 0.928),
    ("AF2 total\n0.5→0.6",   1.491, 1.468),
]
bx = np.array([0.0, 1.65, 3.55, 5.20])
bw = 0.62
for xi, (lab, v3, v4) in zip(bx, B_GROUPS):
    axB.bar(xi - bw/2, v3, width=bw, color=TEAL, alpha=0.88, zorder=3)
    axB.bar(xi + bw/2, v4, width=bw, color=SAND, alpha=0.88, zorder=3)
    axB.text(xi - bw/2, v3 + 0.035, f"{v3:.3f}", fontsize=5.8, color=INK2, ha="center", va="bottom")
    axB.text(xi + bw/2, v4 + 0.035, f"{v4:.3f}", fontsize=5.8, color=SAND, fontweight="bold", ha="center", va="bottom")

axB.axvline(2.60, color="#DEDCD5", lw=0.8, ls="--", zorder=1)
axB.text(0.80, 2.42, "Local\n|mj_shell − target|\n(nearly flat)", fontsize=6.0, color=INK2,
         ha="center", va="top", bbox=dict(boxstyle="round,pad=0.28", fc="#FAF9F5", ec="#D8D6CE", lw=0.7))
axB.text(4.45, 2.42, "Whole-protein\n|mj_total − target|\n(improves)", fontsize=6.0, color=SAND,
         ha="center", va="top", bbox=dict(boxstyle="round,pad=0.28", fc="#FDF7F4", ec="#E4C6BA", lw=0.7))
axB.set_xticks(bx)
axB.set_xticklabels([g[0] for g in B_GROUPS], fontsize=6.0, color=INK, linespacing=1.18)
axB.set_xlabel("Scope (second line: transfer Pearson r, Step 3 → Step 4a)", fontsize=6.4, color=INK2, labelpad=3.0)
axB.set_ylim(0, 2.50)
axB.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
axB.set_xlim(-1.05, 6.25)
axB.set_ylabel("Transfer MAE\n|3D − target| (kcal/mol)", fontsize=7.4, color=INK)
axB.yaxis.grid(True, color="#ECEAE4", lw=0.6, zorder=0)
axB.set_axisbelow(True)

# ---------------- Panel C: Edit satisfaction & release persistence (%) ----------------
axC = fig.add_subplot(gs_mid[0, 1])
C_GROUPS = [
    ("AF2\nnewly sat",        94.1, 94.2, "≈0 pp"),
    ("MuMi min1\nnewly sat",  66.25, 72.45, "+6 pp"),
    ("MuMi min2\npersistence", 18.51, 20.55, "+2 pp"),
]
cx = np.array([0.0, 1.35, 2.70])
cw = 0.42
for xi, (lab, v3, v4, dtxt) in zip(cx, C_GROUPS):
    axC.bar(xi - cw/2, v3, width=cw, color=TEAL, alpha=0.88, zorder=3)
    axC.bar(xi + cw/2, v4, width=cw, color=SAND, alpha=0.88, zorder=3)
    axC.text(xi - cw/2, v3 - 2.5, f"{v3:.1f}%", fontsize=5.8, color=INK2, ha="center", va="top")
    axC.text(xi + cw/2, v4 + 2.0, f"{v4:.1f}%", fontsize=5.8, color=SAND, fontweight="bold", ha="center", va="bottom")
    axC.text(xi, max(v3, v4) + 10.5, dtxt, fontsize=6.5, color=INK, fontweight="bold", ha="center", va="bottom")

axC.set_xticks(cx)
axC.set_xticklabels([g[0] for g in C_GROUPS], fontsize=7.1, color=INK)
axC.set_ylim(0, 118)
axC.set_yticks([0, 25, 50, 75, 100])
axC.set_xlim(-0.75, 3.45)
axC.set_ylabel("Percentage (%)", fontsize=7.4, color=INK)
axC.yaxis.grid(True, color="#ECEAE4", lw=0.6, zorder=0)
axC.set_axisbelow(True)

# ---------------- Panel D: Three native-scale sub-axes for flips, RMSD, strain ----------------
sub_gs = gs_D
sub_specs = [
    ("Collateral flips vs. ctrl", [("MuMi", 25.0, 22.0, "≤ in 56/64 dom"), ("AF2", 56.0, 52.0, "mean 59.9→56.7")], 102, "{:.0f}"),
    ("Cα RMSD to ctrl (Å)",       [("MuMi", 0.683, 0.664, ""), ("AF2", 3.07, 3.03, "")], 4.5, "{:.3g}"),
    ("MuMi strain dE_vs_cage (kcal/mol)", [("MuMi", 160.9, 153.4, "< in 42/64 dom")], 315, "{:.1f}"),
]
axDs = []
for si, (stitle, items, xmax, fmt) in enumerate(sub_specs):
    ax = fig.add_subplot(sub_gs[si, 0])
    axDs.append(ax)
    n = len(items)
    iy = np.arange(n)[::-1] * 1.0
    h = 0.34 if n == 2 else 0.28
    for y, (eng, v3, v4, note) in zip(iy, items):
        ax.barh(y + h/2, v3, height=h, color=TEAL, alpha=0.88, zorder=3)
        ax.barh(y - h/2, v4, height=h, color=SAND, alpha=0.88, zorder=3)
        lbl = f"{fmt.format(v3)} → {fmt.format(v4)}" + (f" ({note})" if note else "")
        ax.text(max(v3, v4) + xmax * 0.022, y, lbl, fontsize=6.1, color=INK, va="center", ha="left", zorder=6,
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
    ax.set_yticks(iy)
    ax.set_yticklabels([it[0] for it in items], fontsize=6.8, color=INK)
    ax.set_xlim(0, xmax)
    ax.set_ylim(-0.55, (n - 1) + 0.55)
    ax.set_title(stitle, fontsize=7.0, color=INK2, loc="left", pad=2.0)
    ax.tick_params(axis="x", labelsize=6.5, pad=1.5)
    ax.xaxis.grid(True, color="#ECEAE4", lw=0.5, zorder=0)
    ax.set_axisbelow(True)

# Shared grid-aligned panel headers
posA = axA.get_position()
posB = axB.get_position()
posC = axC.get_position()
posD = axDs[0].get_position()

for (x_h, y_h, letter, title) in [
    (0.025,   posA.y1 + 0.032, "A", "Graph target vs. 3D agreement with ΔΔG_exp"),
    (0.025,   posB.y1 + 0.022, "B", "3D-to-graph transfer error (MAE)"),
    (posC.x0 - 0.075, posC.y1 + 0.022, "C", "Edit satisfaction & release persistence"),
    (0.025,   posD.y1 + 0.040, "D", "Structural disruption & operational strain"),
]:
    fig.text(x_h, y_h, letter, fontsize=S_TITLE + 1, fontweight="bold", color=INK, ha="left", va="bottom")
    fig.text(x_h + 0.032, y_h, title, fontsize=S_TITLE, color=INK, ha="left", va="bottom")

out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "manuscript", "figures", "fig10_distinct15701_v66.png")
fig.savefig(out_path)
print("wrote", out_path)

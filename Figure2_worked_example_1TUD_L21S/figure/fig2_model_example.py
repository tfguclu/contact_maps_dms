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

import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

apply_figure_style(sizes=(9, 8, 7))
S_TITLE, S_SMALL = 8.5, 7.0

COR, TEAL, GR, INK, INK2 = "#D85A30", "#1D9E75", "#B4B2A9", "#191919", "#5F5E5A"
NODE_F, NODE_E, HOT_F, HOT_E = "#F1EFE8", "#5F5E5A", "#F5C4B3", "#712B13"
TINTS = ["#B8431D", "#D85A30", "#F2AE92", "#E8845C"]

CONTACTS = ["L13", "I43", "T45", "L46"]
E_WT  = [-0.84, -0.81, -0.15, -0.84]
E_MUT = [-0.02, +0.03, +0.04, -0.02]
RT = 0.593
DE = [m - w for m, w in zip(E_MUT, E_WT)]
DE_KCAL = [RT * d for d in DE]
TOTAL = sum(DE_KCAL)
EXP, LO, HI = 1.3878, 1.2878, 1.4878

fig = plt.figure(figsize=(7.2, 6.0))
gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 0.98],
                      hspace=0.40, wspace=0.80, left=0.055, right=0.985, top=0.93, bottom=0.07)

def node(ax, x, y, t, hot=False, r=0.30, fs=S_SMALL):
    ax.add_patch(Circle((x, y), r, fc=HOT_F if hot else NODE_F, ec=HOT_E if hot else NODE_E,
                        lw=0.8, zorder=4))
    if t:
        ax.text(x, y, t, ha="center", va="center", fontsize=fs, zorder=5, color=INK,
                fontweight="bold" if hot else "normal")

def link(ax, p, q, c, w=1.0, dash=False, r=0.30):
    p, q = np.array(p, float), np.array(q, float)
    u = (q - p) / np.linalg.norm(q - p)
    a, b = p + u * r, q - u * r
    ax.plot([a[0], b[0]], [a[1], b[1]], color=c, lw=w, ls=(0, (3.5, 2.5)) if dash else "-",
            zorder=3, solid_capstyle="round")

PANELS = []
def head(ax, t, letter, dx=-0.06, row=0, col=0):
    PANELS.append((letter, t, row, col))

# ---------- A ----------
axA = fig.add_subplot(gs[0, 0:2]); axA.set_xlim(-1.75, 1.75); axA.set_ylim(-2.15, 1.85)
axA.axis("off"); axA.set_aspect("equal")
head(axA, "The contact network", "A", row=0, col=0)
N = {"L21": (0, 0), "L13": (-1.22, -0.92), "I43": (1.22, -0.92), "T45": (1.24, 0.78),
     "L46": (-1.24, 0.78), "K19": (0.0, 1.50)}
for b, e in zip(CONTACTS, E_WT):
    link(axA, N["L21"], N[b], COR, 2.0)
    p, q = np.array(N["L21"], float), np.array(N[b], float)
    u = (q - p) / np.linalg.norm(q - p)
    nrm = np.array([-u[1], u[0]])
    if np.sign(nrm[0]) == np.sign(q[0]): nrm = -nrm
    m = p + (q - p) * 0.48 + nrm * 0.31
    axA.text(m[0], m[1], f"{e:.2f}".replace("-", "\u2212"), fontsize=S_SMALL, color=INK, ha="center", va="center",
             zorder=6)
for p, q in [("L13", "L46"), ("I43", "T45")]:
    link(axA, N[p], N[q], GR, 1.1)
link(axA, N["L13"], N["I43"], GR, 1.1, dash=True)
for n, p in N.items(): node(axA, *p, n, n == "L21")
axA.text(0.0, -1.32, "7.8 Å: no link", fontsize=S_SMALL, color=INK2, ha="center", va="center")
axA.text(0.0, -1.82, "link within 6.7 Å\nMJ energy in RT units",
         fontsize=S_SMALL, color=INK2, ha="center", va="center")

# ---------- B ----------
axB = fig.add_subplot(gs[0, 2:4]); axB.set_xlim(0, 1); axB.set_ylim(0, 1); axB.axis("off")
head(axB, "The mutation", "B", row=0, col=2)
x0, cw, ytop, rh = 0.0, 0.305, 0.96, 0.093
rows = [("j", "e(L21,j)", "e(S21,j)", "Δe")] + \
       [(c, f"{w:+.2f}".replace("-", "\u2212"), f"{m:+.2f}".replace("-", "\u2212"), f"{d:+.2f}") for c, w, m, d in zip(CONTACTS, E_WT, E_MUT, DE)]
right = x0 + 0.08 + 3 * cw
for ri, row in enumerate(rows):
    y = ytop - ri * rh
    for ci, cell in enumerate(row):
        axB.text(x0 + (0.0 if ci == 0 else 0.08 + ci * cw), y, cell,
                 fontsize=S_SMALL, color=INK2 if ri == 0 else INK,
                 ha="left" if ci == 0 else "right", va="center",
                 fontweight="bold" if ri == 0 else "normal")
    if ri == 0:
        axB.plot([x0, right], [y - 0.042] * 2, color=NODE_E, lw=0.7)
axB.plot([x0, right], [ytop - 4.5 * rh] * 2, color=NODE_E, lw=0.7)
axB.text(right, ytop - 5.05 * rh, "Σ Δe = +2.67 RT", fontsize=S_SMALL, color=INK,
         va="center", ha="right")
axB.text(0.0, 0.39, "ΔΔG = 0.593 × 2.67\n     = 1.58 kcal/mol",
         fontsize=S_SMALL, color=INK, va="center")
bx0, bx1, by, bh, span = 0.0, 0.80, 0.115, 0.080, 1.70
def bxpos(v): return bx0 + (bx1 - bx0) * v / span
run = 0.0
for c, dk, tint in zip(CONTACTS, DE_KCAL, TINTS):
    axB.add_patch(Rectangle((bxpos(run), by), bxpos(run + dk) - bxpos(run), bh,
                            fc=tint, ec="white", lw=1.0, zorder=2))
    mid = (bxpos(run) + bxpos(run + dk)) / 2
    if dk > 0.2:
        axB.text(mid, by + bh / 2, c, fontsize=S_SMALL, color="white", ha="center", va="center",
                 zorder=3, fontweight="bold")
    else:
        axB.text(mid, by + bh + 0.016, c, fontsize=S_SMALL, color=INK2, ha="center",
                 va="bottom", zorder=3)
    run += dk
axB.text(bxpos(TOTAL) + 0.018, by + bh / 2, "1.58", fontsize=S_SMALL, color=INK, va="center")
axB.plot([bxpos(EXP)] * 2, [by - 0.045, by], color=TEAL, lw=1.2, ls=(0, (3, 2)), zorder=4)
axB.text(bxpos(EXP), by - 0.055, "measured 1.39", fontsize=S_SMALL, color=TEAL,
         ha="center", va="top")

# ---------- C ----------
axC = fig.add_subplot(gs[0, 4:6]); head(axC, "Cost of a link change", "C", row=0, col=4)
d = np.linspace(4.3, 9.6, 400)
axC.plot(d, 0.5 * (d - 6.7) ** 2, color=INK2, lw=1.6)
axC.axvline(6.7, color=GR, ls=(0, (3, 2)), lw=0.9)
axC.text(6.85, 4.45, "6.7 Å", fontsize=S_SMALL, color=INK2, va="top")
for x, lab, c, dx, dy, ha in [(5.0, "break\n1.45", COR, 0.24, 0.66, "left"),
                              (7.84, "form L13\u2013I43\n0.65", TEAL, 0.31, -0.08, "left"),
                              (9.0, "form\n2.65", TEAL, -0.20, 0.60, "right")]:
    y = 0.5 * (x - 6.7) ** 2
    axC.plot(x, y, "o", color=c, ms=5.5, zorder=3)
    axC.text(x + dx, y + dy, lab, fontsize=S_SMALL, color=INK, ha=ha, va="center", linespacing=1.5)
axC.set_xlim(4.2, 9.7); axC.set_ylim(0, 4.7)
axC.set_xlabel("pair distance d (Å)", fontsize=S_SMALL)
axC.set_ylabel("cost  ½ (d − 6.7)²", fontsize=S_SMALL)
axC.tick_params(labelsize=S_SMALL)

# ---------- D ----------
axD = fig.add_subplot(gs[1, 0:3]); axD.set_xlim(-2.45, 2.45); axD.set_ylim(-3.05, 2.15)
axD.axis("off"); axD.set_aspect("equal")
head(axD, "What each step may change", "D", row=1, col=0)
axD.add_patch(Circle((0, 0), 1.95, fc="#F4F3EF", ec="#C9C7C0", lw=0.7, ls=(0, (3, 2)), zorder=0))
axD.add_patch(Circle((0, 0), 1.26, fc="#EAF6F1", ec="#9FD3C2", lw=0.7, ls=(0, (3, 2)), zorder=1))
P = {"S21": (0, 0), "L13": (-0.78, -0.72), "I43": (0.80, -0.70), "T45": (0.82, 0.62),
     "L46": (-0.80, 0.64), "K19": (0.43, 1.59),
     "x1": (-1.70, 0.05), "x2": (1.66, -0.10), "x3": (0.60, -1.62), "x4": (-0.70, 1.60)}
for b in CONTACTS: link(axD, P["S21"], P[b], COR, 1.8)
for p, q in [("L13", "L46"), ("I43", "T45"), ("x1", "L13"), ("x2", "T45"),
             ("x3", "I43"), ("x4", "L46")]:
    link(axD, P[p], P[q], GR, 1.0)
link(axD, P["L13"], P["I43"], TEAL, 2.4)
link(axD, P["S21"], P["K19"], TEAL, 2.4)
for n, p in P.items(): node(axD, *p, "" if n.startswith("x") else n, n == "S21", r=0.39)
for yy, col, lab, dash in [(-2.20, COR, "Step 3: links of residue 21", False),
                           (-2.58, TEAL, "Step 4a: the two selected edits", False),
                           (-2.96, "#C9C7C0", "Step 4b: + any pair within 12 Å", True)]:
    axD.plot([-2.30, -1.95], [yy, yy], color=col, lw=2.0,
             ls=(0, (3, 2)) if dash else "-", solid_capstyle="round", clip_on=False)
    axD.text(-1.85, yy, lab, fontsize=S_SMALL, color=INK2, va="center", ha="left", clip_on=False)

# ---------- E ----------
axE = fig.add_subplot(gs[1, 3:6]); axE.set_xlim(1.25, 1.66); axE.set_ylim(-1.80, 1.15)
axE.axis("off")
head(axE, "Where each step lands", "E", row=1, col=3)
axE.add_patch(Rectangle((LO, -0.12), HI - LO, 0.24, fc="#E1F5EE", ec=TEAL, lw=0.8, zorder=1))
axE.plot([1.27, 1.63], [0, 0], color=GR, lw=0.9, zorder=2)
for v in (1.30, 1.40, 1.50, 1.60):
    axE.plot([v, v], [-0.05, 0.05], color=GR, lw=0.8, zorder=2)
    axE.text(v, -0.16, f"{v:.1f}", ha="center", va="top", fontsize=S_SMALL, color=INK2)
axE.plot([EXP] * 2, [-0.12, 0.34], color=TEAL, lw=1.2, ls=(0, (3, 2)), zorder=3)
axE.text(EXP, 0.37, "measured 1.3878 ± 0.1", fontsize=S_SMALL, color=TEAL, ha="center", va="bottom")
axE.plot(1.58, 0, "o", color=COR, ms=6.5, zorder=5)
axE.text(1.58, 0.12, "Step 2\n1.58", fontsize=S_SMALL, color=INK, ha="center", va="bottom",
         linespacing=1.5)
axE.plot(1.4884, 0, "o", color=COR, ms=6.5, zorder=5)
axE.annotate("Step 3  1.4884\n0.0006 outside tolerance\ncost 27.10", xy=(1.4884, -0.31), xytext=(1.572, -0.66),
             fontsize=S_SMALL, color=INK, ha="center", va="top", linespacing=1.5,
             arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
axE.plot(1.3165, 0, "o", color=TEAL, ms=6.5, zorder=5)
axE.annotate("Step 4a  1.3165\n2 edits, cost 0.655", xy=(1.3165, -0.31), xytext=(1.312, -0.66),
             fontsize=S_SMALL, color=INK, ha="center", va="top", linespacing=1.5,
             arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
axE.annotate("", xy=(1.625, 0.60), xytext=(1.275, 0.60),
             arrowprops=dict(arrowstyle="<->", color="#A9A7A0", lw=0.9))
axE.text(1.45, 0.63, "Step 4b: almost any value", fontsize=S_SMALL, color=INK2,
         ha="center", va="bottom")
axE.text(1.45, -1.74, "ΔΔG (kcal/mol)", fontsize=S_SMALL, color=INK2, ha="center")

bottoms, tops, lefts, rights = gs.get_grid_positions(fig)
for letter, t, row, col in PANELS:
    y = tops[row] + 0.016
    fig.text(lefts[col], y, letter, fontsize=S_TITLE + 1, fontweight="bold",
             color=INK, ha="left", va="bottom")
    fig.text(lefts[col] + 0.026, y, t, fontsize=S_TITLE, color=INK, ha="left", va="bottom")

fig.savefig("figure.png")

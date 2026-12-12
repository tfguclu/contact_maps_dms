"""Supplementary Figure S9 (v68): Constrained MuMi first-shell mj_shell (copy of fig8_mumi_xy_v66.py) vs experimental ΔΔG, min1 and min2, four arms.

Rebuilt in the shared manuscript style; the v8 PNG had no surviving script.
Methods:
1. Read the per-mutant Constrained MuMi export (analysis_all64.csv), mutants only (n = 65,887 per panel).
2. For each stage (min1, min2) and arm (free, cage, Step 3, Step 4a): hexagonal-bin counts of mj_shell
   against measured ΔΔG on a log colour scale.
3. Per panel: median of the 64 per-domain Pearson r, pooled Pearson r, and median per-domain MAE;
   an ordinary least-squares line through all points and the y = x diagonal.
"""
import os, sys, numpy as np, pandas as pd
from scipy.stats import pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ms_style as S
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
S.apply()
ROOT = os.path.dirname(HERE)
m = pd.read_csv(os.path.join(ROOT, "data", "analysis_all64.csv.gz"),
                usecols=["did", "kind", "variant", "stage", "mj_shell", "y_exp"])
m = m[m.kind == "mut"]
ARMS = [("free", "free", "no restraint walls"), ("cage", "cage", "wild-type walls, K = 2"),
        ("step3", "Step 3", "site edits, K = 200"), ("step4a", "Step 4a", "site + first shell, K = 200")]
ROWS = [("min1", "min1 (backbone tether K$_{bb}$ = 1)"), ("min2", "min2 (released, K$_{bb}$ = 0.1)")]
XL, YL = (-2.6, 5.5), (-3.5, 6.8)
fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.15), sharex=True, sharey=True)
fig.subplots_adjust(left=0.085, right=0.905, bottom=0.11, top=0.90, wspace=0.08, hspace=0.12)
norm = LogNorm(vmin=1, vmax=400)
for i, (st, rlab) in enumerate(ROWS):
    for j, (v, ctitle, csub) in enumerate(ARMS):
        ax = axes[i, j]; g = m[(m.stage == st) & (m.variant == v)]
        hb = ax.hexbin(g.y_exp, g.mj_shell, gridsize=42, extent=(*XL, *YL), cmap=S.PASTEL_CMAP,
                       norm=norm, mincnt=1, linewidths=0, rasterized=True)
        xx = np.array(XL)
        ax.plot(xx, xx, color=S.INK2, lw=0.7, ls=(0, (3, 2)), zorder=3)
        b, a = np.polyfit(g.y_exp, g.mj_shell, 1)
        ax.plot(xx, a + b * xx, color=S.ROSE[2], lw=1.2, zorder=4)
        drs = g.groupby("did").apply(lambda x: pearsonr(x.mj_shell, x.y_exp)[0], include_groups=False); dr, dm = drs.median(), drs.mean()
        pr = pearsonr(g.mj_shell, g.y_exp)[0]
        mae = (g.mj_shell - g.y_exp).abs().groupby(g.did).mean().median()
        ax.text(0.09, 0.97, "domain r %.3f (mean %.3f)\npooled r %.3f\nMAE %.2f" % (dr, dm, pr, mae), transform=ax.transAxes,
                fontsize=6.3, va="top", ha="left", color=S.INK, linespacing=1.15,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
        ax.set_xlim(*XL); ax.set_ylim(*YL)
        ax.set_xticks([-2, 0, 2, 4]); ax.set_yticks([-2, 0, 2, 4, 6])
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=7)
        if i == 0: ax.set_title("%s\n%s" % (ctitle, csub), fontsize=7.5, pad=3, color=S.INK, linespacing=1.15)
        if j == 0: ax.set_ylabel("%s\nmj_shell (kcal/mol)" % rlab, fontsize=7.5, linespacing=1.15)
        print("%s %-6s domain r %.3f mean %.3f pooled %.3f MAE %.2f" % (st, v, dr, dm, pr, mae))
fig.supxlabel("Experimental ΔΔG (kcal/mol)", fontsize=7.5, x=0.495, y=0.02)
cax = fig.add_axes([0.922, 0.18, 0.014, 0.64])
cb = fig.colorbar(hb, cax=cax); cb.set_label("Mutants per bin (log scale)", fontsize=7.5)
cb.ax.tick_params(labelsize=7, direction="in", length=4)
cb.outline.set_linewidth(0.6)
S.beautify(fig)
out = os.path.join(ROOT, "manuscript", "figures", "figS8_mumi_mj_shell_xy_v68.png")
fig.savefig(out, dpi=400); print("wrote", out)

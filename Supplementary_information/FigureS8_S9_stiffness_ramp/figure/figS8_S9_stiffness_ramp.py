"""Supplementary Figures S6 and S7 (v68): six-domain opt_set (72 mutants) stiffness ramp.

Rebuilt in the shared manuscript style; the v6 PNGs had no surviving script.
Usage: STAGE=min1|min2 OUT=<png name> python3 fold/ms_style.py fold/figS_optset_ramp_v68.py
Methods:
1. Read the ramped Constrained MuMi opt_set run
   (contact_to_structure/contact_to_structure_mumi/results/analysis.csv), mutant rows only.
2. For the chosen stage, one panel per K_edit (10, 50, 200; rows) and arm (free, cage, Step 3, Step 4a,
   shuffled Step 3, shuffled Step 4a; columns): whole-protein mj_total against experimental ΔΔG (n = 72).
3. Per panel: Pearson r and MAE |mj_total − ΔΔG_exp| (kcal/mol), ordinary least-squares line, y = x.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ms_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
S.apply()

STAGE = os.environ.get("STAGE", "min1")
ROOT = os.path.dirname(HERE)
d = pd.read_csv(os.path.join(ROOT, "data", "analysis_72mutant_ramp.csv"))
d = d[(d.kind == "mut") & (d.stage == STAGE)]
ARMS = [("free", "Free"), ("cage", "Cage"), ("step3", "Step 3"), ("step4a", "Step 4a"),
        ("step3_shuf", "Step 3 (shuffled)"), ("step4a_shuf", "Step 4a (shuffled)")]
FAMS = {"free": S.GREY, "cage": S.GREY, "step3": S.ROSE, "step4a": S.ROSE,
        "step3_shuf": S.LAVENDER, "step4a_shuf": S.LAVENDER}
KS = [10, 50, 200]
X0, X1 = -2.6, 5.4
Y0 = np.floor(d.mj_total.min()) - 0.5; Y1 = np.ceil(d.mj_total.max()) + 0.5

fig, axes = plt.subplots(3, 6, figsize=(7.2, 4.3), sharex=True, sharey=True)
fig.subplots_adjust(left=0.085, right=0.995, bottom=0.10, top=0.86, wspace=0.10, hspace=0.14)
for i, k in enumerate(KS):
    for j, (v, lab) in enumerate(ARMS):
        ax = axes[i, j]; fam = FAMS[v]
        g = d[(d.k_edit == k) & (d.variant == v)].dropna(subset=["mj_total", "y_exp"])
        x, y = g.y_exp.values, g.mj_total.values
        r = pearsonr(x, y)[0]; mae = np.abs(y - x).mean()
        ax.plot([X0, X1], [X0, X1], color=S.GREY[1], lw=0.6, ls=(0, (3, 2)), zorder=1)
        ax.scatter(x, y, s=6, color=fam[1], alpha=0.75, lw=0, zorder=3)
        b, a = np.polyfit(x, y, 1); xx = np.array([x.min(), x.max()])
        ax.plot(xx, a + b * xx, color=fam[2], lw=1.0, zorder=4)
        ax.text(0.10, 0.96, "r = %.2f\nMAE %.2f" % (r, mae), transform=ax.transAxes, va="top", ha="left",
                fontsize=6.2, color=fam[2], linespacing=1.15)
        ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
        ax.set_xticks([-2, 0, 2, 4])
        if i == 0: ax.set_title(lab, fontsize=7, pad=3, color=S.INK)
        if j == 0: ax.set_ylabel("K = %d" % k, fontsize=7, color=S.INK)
        ax.tick_params(labelsize=6.5)
        print(STAGE, k, v, "r %.2f MAE %.2f n %d" % (r, mae, len(g)))
fig.supxlabel("Experimental ΔΔG (kcal/mol)", fontsize=7.5, y=0.01)
fig.supylabel("Whole-protein mj_total (kcal/mol)", fontsize=7.5, x=0.005)
head = {"min1": "Stage min1 (edit walls on, K_bb = 1.0)", "min2": "Stage min2 (walls released, K_bb = 0.1)"}[STAGE]
fig.text(0.085, 0.965, head + ": 72 mutants, 6 domains; rows K_edit (kcal/mol/Å²)", fontsize=7.5, color=S.INK, ha="left")
fig.legend(handles=[Line2D([0], [0], marker="o", ls="none", ms=3.5, mfc=S.GREY[1], mec="none", label="no edit restraints"),
                    Line2D([0], [0], marker="o", ls="none", ms=3.5, mfc=S.ROSE[1], mec="none", label="real target maps"),
                    Line2D([0], [0], marker="o", ls="none", ms=3.5, mfc=S.LAVENDER[1], mec="none", label="shuffled target maps"),
                    Line2D([0], [0], color=S.GREY[1], lw=0.6, ls=(0, (3, 2)), label="y = x")],
           loc="upper left", bbox_to_anchor=(0.08, 0.955), ncol=4, fontsize=6.5, handletextpad=0.3, columnspacing=1.2)
S.beautify(fig)
out = os.path.join(ROOT, "manuscript", "figures", os.environ["OUT"])
fig.savefig(out, dpi=400); print("wrote", out)

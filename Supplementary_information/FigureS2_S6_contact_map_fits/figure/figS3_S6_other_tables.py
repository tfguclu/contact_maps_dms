"""Supplementary Figures S2–S5 (v68): Figure 5 layout for the other contact-energy tables.
Usage: python3 fold/ms_style.py fold/figS_step3_scatter_v68.py  with env TABLE=<dir in test_data/step3> OUT=<png name>

Rebuilt in the shared manuscript style; the v9 PNG had no surviving script.
Methods:
1. Read the per-domain Step 3 outputs (fold/test_data/step3/$TABLE/*.csv): measured ΔΔG (y),
   rigid-network score (s2) and site-only fitted score (s3) for every mutant.
2. Per domain: Pearson r of s2 and of s3 against y, and the share of mutants whose fitted map met tolerance.
3. Order domains by Step 3 r (descending) and draw one panel each, with y = x and the ±0.1 kcal/mol tolerance.
"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy.stats import pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ms_style as S
import matplotlib.pyplot as plt
S.apply()

D = pd.read_csv(os.path.join(os.path.dirname(HERE), "data", "step3_%s.csv.gz" % os.environ["TABLE"]))
stats = []
for did, g in D.groupby("DMS_id"):
    stats.append(dict(did=did, pdb=did.split("_")[-1], r2=pearsonr(g.s2, g.y)[0], r3=pearsonr(g.s3, g.y)[0],
                      reach=100 * g.reached.mean(), n=len(g)))
T = pd.DataFrame(stats).sort_values("r3", ascending=False).reset_index(drop=True)
print("domains", len(T), "| median r2 %.3f r3 %.3f" % (T.r2.median(), T.r3.median()))
print(T.head(4)[["pdb", "r2", "r3", "reach"]].round(3).to_string(index=False))

LO, HI = -2.3, 5.0
fig, axes = plt.subplots(8, 8, figsize=(7.2, 8.3), sharex=True, sharey=True)
fig.subplots_adjust(left=0.075, right=0.995, bottom=0.055, top=0.925, wspace=0.08, hspace=0.30)
xx = np.array([LO, HI])
for k, ax in enumerate(axes.flat):
    r = T.iloc[k]; g = D[D.DMS_id == r.did]
    ax.fill_between(xx, xx - 0.1, xx + 0.1, color=S.SAGE[0], lw=0, zorder=1)
    ax.plot(xx, xx, color=S.SAGE[2], lw=0.5, ls=(0, (3, 2)), zorder=2)
    ax.scatter(g.y, g.s2, s=1.2, color=S.GREY[1], alpha=0.35, lw=0, zorder=3, rasterized=True)
    ax.scatter(g.y, g.s3, s=1.2, color=S.BLUE[2], alpha=0.55, lw=0, zorder=4, rasterized=True)
    ax.set_xlim(LO, HI); ax.set_ylim(LO, HI)
    ax.set_xticks([-2, 0, 2, 4]); ax.set_yticks([-2, 0, 2, 4])
    ax.set_title("%s · %d%%" % (r.pdb, round(r.reach)), fontsize=7, pad=1.5, color=S.INK)
    ax.text(0.14, 0.97, "%.2f→%.2f" % (r.r2, r.r3), transform=ax.transAxes, fontsize=6.2,
            va="top", ha="left", color=S.BLUE[2])
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=7)
fig.supxlabel("Experimental ΔΔG (kcal/mol)", fontsize=8, y=0.012)
fig.supylabel("Graph ΔΔG (kcal/mol)", fontsize=8, x=0.008)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
fig.legend(handles=[
    Line2D([0], [0], marker="o", ls="none", ms=4, mfc=S.GREY[1], mec="none",
           label=os.environ.get("S2LAB", "Step 2, rigid network") + " (median r = %.3f)" % T.r2.median()),
    Line2D([0], [0], marker="o", ls="none", ms=4, mfc=S.BLUE[2], mec="none",
           label=os.environ.get("S3LAB", "Step 3, site-only fit") + " (median r = %.3f)" % T.r3.median()),
    Patch(fc=S.SAGE[0], ec="none", label="±0.1 kcal/mol tolerance around y = x")],
    loc="upper center", ncol=3, fontsize=7, bbox_to_anchor=(0.53, 0.985), handletextpad=0.3, columnspacing=1.2)
fig.text(0.075, 0.945, "Panel: PDB · Step 3 share within tolerance;  inset: r (Step 2) → r (Step 3)",
         fontsize=7, color=S.INK2, ha="left")
S.beautify(fig)
out = os.path.join(os.path.dirname(HERE), "manuscript", "figures", os.environ["OUT"])
fig.savefig(out, dpi=400); print("wrote", out)

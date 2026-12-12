"""Supplementary Figure S31 (v99): unconstrained vs Constrained MuMi per domain.

Former panel C of main-text Figure 9 (fig11_function_fold_v82.py), drawn alone; data and
calculation unchanged (per-domain Pearson r with measured ddG; Step 4a mj_total at min1/min2
vs unconstrained Step 5a whole-protein score; Step 5a mj_site vs rigid Step 2).
"""
import glob, os, sys, pandas as pd
from scipy.stats import pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); ROOT = os.path.dirname(HERE)
import ms_style as S
import matplotlib.pyplot as plt
S.apply()

N = pd.read_csv(os.path.join(ROOT, "data", "net_mj_pearson_per_domain.csv")).set_index("DMS_id")
m = pd.read_csv(os.path.join(ROOT, "data", "analysis_all64.csv.gz"), usecols=["did", "kind", "variant", "stage", "mj_total", "y_exp"])
m = m[(m.kind == "mut") & (m.variant == "step4a")]
for st in ("min1", "min2"):
    N[st] = m[m.stage == st].groupby("did").apply(lambda g: pearsonr(g.mj_total, g.y_exp)[0], include_groups=False)
c = pd.read_csv(os.path.join(ROOT, "data", "step3_MIYS990106.csv.gz"))
N["s2"] = c.groupby("DMS_id").apply(lambda g: pearsonr(g.s2, g.y)[0], include_groups=False)
d1, d2 = N.min1 - N.total, N.min2 - N.total
r_tri = pearsonr(N.site, N.s2)[0]
print("min1 better %d/64 paired %+.3f | min2 better %d/64 paired %+.3f | r(5a site, Step2) %.5f | median 5a total %.3f"
      % ((d1 > 0).sum(), d1.median(), (d2 > 0).sum(), d2.median(), r_tri, N.total.median()))

fig, ax = plt.subplots(figsize=(4.2, 4.0))
fig.subplots_adjust(left=0.15, right=0.97, bottom=0.12, top=0.97)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.tick_params(labelsize=7)
ax.plot([0.05, 0.88], [0.05, 0.88], color=S.INK2, lw=0.7, ls=(0, (3, 2)), zorder=1)
ax.scatter(N.site, N.s2, s=16, marker="^", color=S.BLUE[1], edgecolor="white", lw=0.4, zorder=3,
           label="Step 5a site vs. Step 2 (r = %.3f)" % r_tri)
ax.scatter(N.total, N.min2, s=16, marker="s", color=S.LAVENDER[1], edgecolor="white", lw=0.4, zorder=3,
           label="min2 Step 4a: %d/64 better (%+.3f)" % ((d2 > 0).sum(), d2.median()))
ax.scatter(N.total, N.min1, s=18, marker="o", color=S.ROSE[1], edgecolor="white", lw=0.4, zorder=4,
           label="min1 Step 4a: %d/64 better (%+.3f)" % ((d1 > 0).sum(), d1.median()))
ax.set_xlim(0.05, 0.88); ax.set_ylim(0.05, 0.88)
ax.set_xlabel("Unconstrained MuMi (Step 5a) per-domain r", fontsize=7.5)
ax.set_ylabel("Constrained MuMi or rigid Step 2 per-domain r", fontsize=7.5)
leg = ax.legend(loc="lower right", fontsize=6.6, handletextpad=0.3, borderaxespad=0.3, frameon=True, framealpha=0.92)
leg.get_frame().set_edgecolor("none"); leg.get_frame().set_facecolor("white")
S.beautify(fig)
out = os.path.join(ROOT, "manuscript", "figures", "figS31_unconstrained_vs_constrained_v99.png")
fig.savefig(out, dpi=400); print("wrote", out)

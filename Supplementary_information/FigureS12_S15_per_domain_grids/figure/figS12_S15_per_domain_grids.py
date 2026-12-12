"""Supplementary Figures S10–S13 (v68): 64-domain grids of whole-protein mj_total vs experimental ΔΔG.

Rebuilt in the shared manuscript style (S10–S12 had no surviving script; S13 replaces
contact_to_structure/MN5_full_AF2_3_dec/analysis/plot_grid64_total_mj.py).
Usage: SRC=mumi STAGE=min1|min2 STEP=step3|step4a OUT=<png>  or  SRC=af2 STEP=step4a OUT=<png>
       python3 fold/ms_style.py fold/figS_grid64_v68.py
Methods:
1. MuMi: full_mumi_k200/results/analysis_all64.csv, mutant rows of the chosen stage and arm (K_edit = 200);
   AF2: MN5_full_AF2_3_dec/results/<domain>.summary.csv rows of the chosen step (mj_ddg_total), with
   <domain>.wt.json for the wild-type Cβ-distance MAE flag (* where > 2.5 Å).
2. Per domain: Pearson r and MAE |mj_total − ΔΔG_exp| (kcal/mol), ordinary least-squares line, y = x.
3. Domains ordered alphabetically by PDB code, so S10–S13 align panel for panel.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy.stats import pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ms_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
S.apply()
ROOT = os.path.dirname(HERE)
SRC, STEP = os.environ["SRC"], os.environ["STEP"]
STAGE = os.environ.get("STAGE", "")
flags = {}
if SRC == "mumi":
    m = pd.read_csv(os.path.join(ROOT, "data", "analysis_all64.csv.gz"), usecols=["did", "pdb", "kind", "variant", "stage", "mj_total", "y_exp"])
    m = m[(m.kind == "mut") & (m.stage == STAGE) & (m.variant == STEP)].rename(columns={"mj_total": "s"})
    fam = {("min1", "step3"): S.SAGE, ("min1", "step4a"): S.ROSE, ("min2", "step4a"): S.LAVENDER}[(STAGE, STEP)]
    head = {("min1", "step3"): "Constrained MuMi, Step 3 (min1, K_edit = 200)",
            ("min1", "step4a"): "Constrained MuMi, Step 4a (min1, K_edit = 200)",
            ("min2", "step4a"): "Constrained MuMi, Step 4a (min2, short release, K_bb = 0.1)"}[(STAGE, STEP)]
else:
    base = os.path.join(ROOT, "data", "af2")
    doms = [l.strip() for l in open(os.path.join(base, "inputs", "domains.txt")) if l.strip()]
    parts = []
    for d in doms:
        df = pd.read_csv(os.path.join(base, "results", d + ".summary.csv"), usecols=["step", "y_exp", "mj_ddg_total"])
        df = df[df.step == STEP].rename(columns={"mj_ddg_total": "s"}); df["did"] = d
        wt = json.load(open(os.path.join(base, "results", d + ".wt.json")))
        df["pdb"] = wt["pdb"]; flags[d] = wt["wt_cb_d_mae"] > 2.5
        parts.append(df)
    m = pd.concat(parts, ignore_index=True)
    fam, head = S.BLUE, "Constrained AlphaFold2 pair_bias, Step 4a"
m = m.dropna(subset=["s", "y_exp"])
order = sorted(m.did.unique(), key=lambda d: d.split("_")[-1])
st = []
for d in order:
    g = m[m.did == d]
    st.append((d, pearsonr(g.y_exp, g.s)[0], np.abs(g.s - g.y_exp).mean(), len(g)))
rs = np.array([x[1] for x in st]); maes = np.array([x[2] for x in st])
print("domains", len(st), "median r %.3f mean %.3f | mean MAE %.2f" % (np.median(rs), rs.mean(), maes.mean()))

XL = (-2.6, 5.4)
lo, hi = np.percentile(m.s, [0.2, 99.8]); YL = (min(-3.0, np.floor(lo)), max(6.0, np.ceil(hi)))
fig, axes = plt.subplots(8, 8, figsize=(7.2, 8.6), sharex=True, sharey=True)
fig.subplots_adjust(left=0.075, right=0.995, bottom=0.05, top=0.915, wspace=0.08, hspace=0.32)
for ax, (d, r, mae, n) in zip(axes.flat, st):
    g = m[m.did == d]
    ax.plot(XL, XL, color=S.GREY[1], lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.scatter(g.y_exp, g.s.clip(*YL), s=1.0, color=fam[1], alpha=0.45, lw=0, zorder=3, rasterized=True)
    b, a = np.polyfit(g.y_exp, g.s, 1); xx = np.array(XL)
    ax.plot(xx, a + b * xx, color=fam[2], lw=0.8, zorder=4)
    ax.set_title("%s%s · %d" % (d.split("_")[-1], "*" if flags.get(d) else "", n), fontsize=6.3, pad=1.5, color=S.INK)
    ax.text(0.12, 0.97, "r %.2f\nMAE %.2f" % (r, mae), transform=ax.transAxes, va="top", ha="left",
            fontsize=6.0, color=fam[2], linespacing=1.1)
    ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([-2, 0, 2, 4])
    ax.yaxis.set_major_locator(MaxNLocator(4, integer=True))
    ax.tick_params(labelsize=6.5)
fig.supxlabel("Experimental ΔΔG (kcal/mol)", fontsize=7.5, y=0.008)
fig.supylabel("Whole-protein mj_total (kcal/mol)", fontsize=7.5, x=0.004)
line2 = "per-domain r median %.3f, mean %.3f; mean MAE %.2f kcal/mol; panels: PDB · mutants, alphabetical" % (np.median(rs), rs.mean(), maes.mean())
if SRC == "af2": line2 += "; * WT Cβ MAE > 2.5 Å"
fig.text(0.075, 0.975, head, fontsize=7.5, color=S.INK, ha="left")
fig.text(0.075, 0.957, line2, fontsize=6.5, color=S.INK2, ha="left")
fig.legend(handles=[Line2D([0], [0], color=fam[2], lw=0.8, label="least-squares fit"),
                    Line2D([0], [0], color=S.GREY[1], lw=0.5, ls=(0, (3, 2)), label="y = x")],
           loc="upper right", bbox_to_anchor=(0.995, 0.998), ncol=2, fontsize=6.5, handletextpad=0.3)
S.beautify(fig)
out = os.path.join(ROOT, "manuscript", "figures", os.environ["OUT"])
fig.savefig(out, dpi=400); print("wrote", out)

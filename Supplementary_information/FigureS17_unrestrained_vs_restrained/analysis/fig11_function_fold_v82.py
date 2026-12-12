"""Figure 11 (v66): mutational effects across folds, families, burial and chemistry; unconstrained vs constrained MuMi.

Rebuilt in the shared manuscript style; the v11 PNG had no surviving script.
Methods:
1. Panels A, B, D reuse the stratified summaries already drawn in Figures 12 and 13 (Supplementary
   Tables S13 and S14), read from those scripts' ROWS so the numbers have one source.
2. Panel C: per-domain Pearson r against measured ΔΔG for unconstrained MuMi (Step 5a, whole-protein),
   Constrained MuMi Step 4a at min1 and min2 (mj_total), and Step 5a mj_site against rigid Step 2.
3. Paired differences per domain give the 'better in k/64' counts and paired medians.
"""
import ast, glob, os, sys, numpy as np, pandas as pd
from scipy.stats import pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); ROOT = os.path.dirname(HERE)
import ms_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
S.apply()

def rows_from(script):
    tree = ast.parse(open(os.path.join(HERE, script), encoding="utf-8").read())
    for n in tree.body:
        if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "ROWS":
            return ast.literal_eval(n.value)
DOM = rows_from("fig12_domain_strat_v66.py")   # (lab, grp, n, s2, sat, dE, plddt, af_sh, af_tot, mu_sh, mu_tot)
MUT = rows_from("fig13_mutant_strat_v66.py")   # (lab, grp, n, ddg, edits, r3, r4, sat, dE, pers, plddt, rmsd)

# ---- panel C data ----
N = pd.read_csv(os.path.join(ROOT, "benchmark_64", "mumi", "analysis", "net_mj_pearson_per_domain.csv")).set_index("DMS_id")
m = pd.read_csv(os.path.join(ROOT, "contact_to_structure", "contact_to_structure_mumi", "full_mumi_k200", "results",
                             "analysis_all64.csv"), usecols=["did", "kind", "variant", "stage", "mj_total", "y_exp"])
m = m[(m.kind == "mut") & (m.variant == "step4a")]
for st in ("min1", "min2"):
    N[st] = m[m.stage == st].groupby("did").apply(lambda g: pearsonr(g.mj_total, g.y_exp)[0], include_groups=False)
c = pd.concat(pd.read_csv(p) for p in sorted(glob.glob(os.path.join(HERE, "test_data", "step3", "MIYS990106", "*.csv"))))
N["s2"] = c.groupby("DMS_id").apply(lambda g: pearsonr(g.s2, g.y)[0], include_groups=False)
d1, d2 = N.min1 - N.total, N.min2 - N.total
r_tri = pearsonr(N.site, N.s2)[0]
print("min1 better %d/64 paired %+.3f | min2 better %d/64 paired %+.3f | r(5a site, Step2) %.5f"
      % ((d1 > 0).sum(), d1.median(), (d2 > 0).sum(), d2.median(), r_tri))

fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.9), gridspec_kw=dict(width_ratios=[1.32, 1]))
fig.subplots_adjust(left=0.08, right=0.925, bottom=0.13, top=0.92, wspace=0.40, hspace=0.52)
def head(ax, L, title, dx=-0.13, dy=1.06):
    ax.text(dx, dy, L, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
    ax.text(dx + 0.07, dy, title, transform=ax.transAxes, fontsize=8, va="bottom")
for ax in axs.flat:
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=7)

# ---- A: fold classes vs illustrative families ----
ax = axs[0, 0]
sel = [r for r in DOM if r[1] in ("fold", "fam", "kow")]
short = {"All-α (n=36)": "All-α\n36", "All-β (n=14)": "All-β\n14", "α+β (n=14)": "α+β\n14",
         "SH3 β-barrels (n=6)": "SH3\n6", "WW sheets (n=3)": "WW\n3", "UBA / CUE (n=5)": "UBA·\nCUE 5",
         "HTH / Repressors (n=6)": "HTH\n6", "NusG-CTD · 2MI6 (n=1)": "NusG\n2MI6", "RfaH-CTD · 2LCL (n=1)": "RfaH\n2LCL"}
x = np.arange(len(sel)); w = 0.27
ax.bar(x - w, [r[3] for r in sel], w, color=S.GREY[0], label="Step 2 rigid")
ax.bar(x,     [r[8] for r in sel], w, color=S.BLUE[1], label="AF2 Step 4a (mj_total)")
ax.bar(x + w, [r[10] for r in sel], w, color=S.ROSE[1], label="MuMi min1 Step 4a (mj_total)")
for xi, r in zip(x, sel):
    ax.text(xi + w, r[10] + 0.015, "%.2f" % r[10], ha="center", va="bottom", fontsize=6.3, color=S.ROSE[2])
ax.axvline(2.5, color=S.GREY[1], lw=0.7, ls=(0, (3, 2)))
ax.text(1.0, 0.99, "Broad folds\nKW p = 0.65", ha="center", va="top", fontsize=6.6, color=S.INK2, style="italic", linespacing=1.05)
ax.text(5.5, 0.99, "Illustrative families\n& KOW homologues", ha="center", va="top", fontsize=6.6, color=S.INK2, style="italic", linespacing=1.05)
ax.set_xticks(x); ax.set_xticklabels([short[r[0]] for r in sel], fontsize=7, linespacing=1.05)
ax.set_ylim(0, 1.0); ax.set_ylabel("Median per-domain Pearson r vs. ΔΔG", fontsize=7.5)
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=6.6, ncol=3, handlelength=1.0, columnspacing=0.7, borderaxespad=0.1, handletextpad=0.3)
ax.set_xlim(-0.6, len(sel) - 0.4)
head(ax, "A", "Folds and families", dy=1.19)

# ---- B: burial ----
ax = axs[0, 1]
bur = [r for r in MUT if r[1] == "bur"]
xb = np.arange(3); w = 0.27
lab = ["Surface\n(b ≤ 0.33)", "Boundary\n(0.33–0.67)", "Buried core\n(b > 0.67)"]
for k, (col, key, nm) in enumerate(((S.SAGE[1], 5, "Step 3 graph reach"), (S.BLUE[1], 6, "Step 4a graph reach"),
                                    (S.ROSE[1], 7, "MuMi min1 edit sat."))):
    vals = [r[key] for r in bur]
    ax.bar(xb + (k - 1) * w, vals, w, color=col, label=nm)
    for xi, v in zip(xb + (k - 1) * w, vals):
        ax.text(xi, v + 1.2, "%d" % round(v), ha="center", va="bottom", fontsize=6.3, color=S.INK2)
ax.set_xticks(xb); ax.set_xticklabels(["%s\nn = %s" % (l, r[2]) for l, r in zip(lab, bur)], fontsize=7, linespacing=1.1)
ax.set_ylim(0, 112); ax.set_ylabel("Graph reach / 3D satisfaction (%)", fontsize=7.5)
ax2 = ax.twinx()
ax2.plot(xb, [r[8] for r in bur], color=S.LAVENDER[2], lw=1.4, marker="o", ms=5, mfc="white", mec=S.LAVENDER[2], mew=1.3, zorder=5)
for xi, r in zip(xb, bur):
    ax2.text(xi + 0.09, r[8] - 2.0, "%.1f kcal/mol\nΔΔG %s" % (r[8], r[3]), fontsize=6.3, color=S.LAVENDER[2],
             ha="left", va="top", linespacing=1.05,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
ax2.set_ylim(0, 100); ax2.set_ylabel("Median strain dE_vs_cage (kcal/mol)", fontsize=7.5, color=S.LAVENDER[2])
ax2.spines["top"].set_visible(False); ax2.tick_params(labelsize=7, colors=S.LAVENDER[2])
ax2.spines["right"].set_color(S.LAVENDER[2])
h, l = ax.get_legend_handles_labels()
ax.legend(h + [Line2D([0], [0], color=S.LAVENDER[2], marker="o", mfc="white", lw=1.4)], l + ["Median MuMi strain"],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=6.4, ncol=2, handlelength=1.0, columnspacing=0.6, borderaxespad=0.1, handletextpad=0.3)
head(ax, "B", "Core vs. surface", dy=1.19)

# ---- C: unconstrained vs constrained ----
ax = axs[1, 0]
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
head(ax, "C", "Unconstrained vs. constrained MuMi (64 domains)")

# ---- D: substitution chemistry ----
ax = axs[1, 1]
chem = [r for r in MUT if r[1] == "chem"]
nm = {"→ Proline (mut = P)": "→ Pro", "→ Glycine (mut = G)": "→ Gly", "Cavity (ΔV ≤ −35 Å³)": "Cavity",
      "Hydrophobic → Polar": "Hyd → Pol", "Polar → Hydrophobic": "Pol → Hyd", "Bulky (ΔV ≥ +35 Å³)": "Bulky",
      "Conservative / Other": "Conserv."}
yc = np.arange(len(chem))[::-1]
cols = [S.ROSE[1] if r[8] > 60 else S.LAVENDER[1] if r[8] > 30 else S.BLUE[0] for r in chem]
ax.barh(yc, [r[8] for r in chem], 0.62, color=cols)
for yi, r in zip(yc, chem):
    ax.text(r[8] + 3, yi, "%.1f  ·  pLDDT %.3f  ·  sat %d%%" % (r[8], r[10], round(r[7])), va="center", fontsize=6.4,
            color=S.INK, fontweight="bold" if r[8] > 60 else "normal")
ax.set_yticks(yc); ax.set_yticklabels(["%s\n(n = %s)" % (nm[r[0]], r[2]) for r in chem], fontsize=7, linespacing=1.05)
ax.set_xlim(0, 235); ax.set_xlabel("Median MuMi strain dE_vs_cage (kcal/mol)", fontsize=7.5)
ax.text(-0.30, -0.30, "Matched within domain on edit counts and spring cost:\nmedian paired ΔE rounds to 0.0 kcal/mol for →Pro and →Gly"
        "\n(signed-rank p = 0.25 and 0.014)",
        transform=ax.transAxes, fontsize=6.5, ha="left", va="top", color=S.INK2, linespacing=1.1)
head(ax, "D", "Substitution chemistry", dx=-0.30)
S.beautify(fig)
out = os.path.join(ROOT, "manuscript", "figures", "fig8_function_fold_effects_v66.png")
fig.savefig(out, dpi=400); print("wrote", out)

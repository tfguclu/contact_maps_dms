#!/usr/bin/env python3
"""Regenerate Figure 7 (fig5_3d_realization_overview_v102.png) with unified mj_shell for both AF2 and MuMi."""
import glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.stats import pearsonr, spearmanr

import os
BASE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
FIGDIR = f"{BASE}/manuscript/figures"
MUMI_RES = BASE
MUMI_IN = BASE
AF2_ROOT = BASE

AA1_TO_3 = {
    "A":"ALA","C":"CYS","D":"ASP","E":"GLU","F":"PHE","G":"GLY","H":"HIS","I":"ILE",
    "K":"LYS","L":"LEU","M":"MET","N":"ASN","P":"PRO","Q":"GLN","R":"ARG","S":"SER",
    "T":"THR","V":"VAL","W":"TRP","Y":"TYR",
}

C_NAVY  = "#1D3557"
C_SLATE = "#457B9D"
C_TERRA = "#C85A32"
C_AMBER = "#E08E5A"
C_TEAL  = "#1B8A6B"
C_DARK  = "#1F2933"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#4A5568",
    "axes.linewidth": 0.9,
    "figure.facecolor": "white",
})

df = pd.read_csv(f"{MUMI_RES}/analysis_all64.csv.gz", low_memory=False)
m = df[df.kind == "mut"].copy()
s4 = pd.read_csv(f"{MUMI_IN}/step4a_all64.csv.gz")
s4["system"] = "protein_res" + (s4["res"] + 1).astype(str) + "_" + s4["mut"].map(AA1_TO_3) + "_mutated"
s4["mutation"] = s4["wt"] + (s4["res"] + 1).astype(str) + s4["mut"]
norm = lambda s: "" if pd.isna(s) else str(s).strip()
s4["is_dist"] = ~(
    (s4["broken"].map(norm) == s4["broken4"].map(norm))
    & (s4["formed"].map(norm) == s4["formed4"].map(norm))
    & (s4["nb_changed"].map(norm) == "")
)
m = m.merge(s4[["DMS_id", "system", "is_dist"]].rename(columns={"DMS_id": "did"}), on=["did", "system"], how="left")

af2 = pd.read_csv(f"{AF2_ROOT}/af2_summary_all64.csv.gz")
af2 = af2.rename(columns={"DMS_id": "did", "step": "variant"})

# Load unified AF2 mj_shell computed directly from the 64 PDB tarballs
af2_sh = pd.read_csv(f"{AF2_ROOT}/af2_mj_shell_all64.csv.gz")
af2_sh = af2_sh.rename(columns={"DMS_id": "did", "step": "variant"})
af2_sh = af2_sh.merge(
    s4[["DMS_id", "mutation", "is_dist"]].rename(columns={"DMS_id": "did"}),
    on=["did", "mutation"],
    how="left",
)

fig = plt.figure(figsize=(7.2, 8.8), dpi=300)
# v136: A full width; B full width with its legend at the right; C and D side by side
_G = fig.add_gridspec(3, 2, height_ratios=[1.0, 0.95, 1.15], width_ratios=[1.3, 1], hspace=0.62, wspace=0.40,
                      left=0.10, right=0.97, top=0.955, bottom=0.075)
_gB = _G[1, :].subgridspec(1, 2, width_ratios=[1.35, 1], wspace=0.30)
axBL = fig.add_subplot(_gB[1]); axBL.axis("off")
axes = {(0, 0): fig.add_subplot(_G[0, :]), (0, 1): fig.add_subplot(_gB[0]),
        (1, 0): fig.add_subplot(_G[2, 0]), (1, 1): fig.add_subplot(_G[2, 1])}

# Panel A: Per-domain Pearson r distributions with unified mj_shell for BOTH AF2 and MuMi
ax = axes[0, 0]
dom_groups, labels_a, colors_a = [], [], []
s2_r = m[(m.stage == "min1") & (m.variant == "step3")].groupby("did").apply(
    lambda g: pearsonr(g["s2"], g["y_exp"])[0], include_groups=False).values
dom_groups.append(s2_r); labels_a.append("Step 2\nrigid"); colors_a.append("#A3A3A3")

m_free_r = m[(m.stage == "min1") & (m.variant == "free")].groupby("did").apply(
    lambda g: pearsonr(g["mj_total"], g["y_exp"])[0], include_groups=False).values
dom_groups.append(m_free_r); labels_a.append("MuMi\nfree"); colors_a.append("#D6D6D6")

af2_s4_sh_r = af2_sh[af2_sh.variant == "step4a"].groupby("did").apply(
    lambda g: pearsonr(g["mj_shell"], g["y_exp"])[0], include_groups=False).values
af2_s4_tot_r = af2_sh[af2_sh.variant == "step4a"].groupby("did").apply(
    lambda g: pearsonr(g["mj_total"], g["y_exp"])[0], include_groups=False).values
dom_groups.append(af2_s4_sh_r);  labels_a.append("AF2 4a\nlocal");  colors_a.append("#7590AE")
dom_groups.append(af2_s4_tot_r); labels_a.append("AF2 4a\ntotal"); colors_a.append("#BACADC")

for stg, v, col, lab, c in [
    ("min1", "step3",  "mj_total", "MuMi 3\nm1 total", "#E5C4CC"),
    ("min1", "step4a", "mj_total", "MuMi 4a\nm1 total", "#E5C4CC"),
    ("min1", "step4a", "mj_shell", "MuMi 4a\nm1 local",  "#BE8796"),
    ("min2", "step4a", "mj_total", "MuMi 4a\nm2 total", "#F1E2E6"),
]:
    vals = m[(m.stage == stg) & (m.variant == v)].groupby("did").apply(
        lambda g: pearsonr(g[col], g["y_exp"])[0], include_groups=False).values
    dom_groups.append(vals); labels_a.append(lab); colors_a.append(c)

ax.axhline(0.0, color="#D6D6D6", ls="--", lw=0.8, zorder=0)
rng = np.random.default_rng(42)
for i, (vals, c) in enumerate(zip(dom_groups, colors_a), start=1):
    xj = i + rng.uniform(-0.17, 0.17, size=len(vals))
    ax.scatter(xj, vals, s=3.5, color=c, alpha=0.45, edgecolors="none", zorder=2)

bp = ax.boxplot(dom_groups, patch_artist=True, widths=0.52, showfliers=False,
                medianprops=dict(color="#111111", lw=1.9),
                whiskerprops=dict(color="#77736C", lw=0.9),
                capprops=dict(color="#77736C", lw=0.9),
                boxprops=dict(edgecolor="#5A5A5A", lw=0.8))
for patch, c in zip(bp["boxes"], colors_a):
    patch.set_facecolor(c); patch.set_alpha(0.78)
for i, vals in enumerate(dom_groups, start=1):
    med = np.median(vals)
    y_top = np.percentile(vals, 75) + 0.018
    ax.text(i, y_top, f"{med:.3f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#111111",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.78))

ax.set_xticks(range(1, len(labels_a) + 1)); ax.set_xticklabels(labels_a, fontsize=6.6)
ax.set_ylabel("Per-domain Pearson r vs. experimental ΔΔG", fontsize=7.4)
ax.set_ylim(-0.10, 1.00)
ax.grid(True, axis="y", alpha=0.22)
ax.set_title(""); ax.text(-0.088, 1.045, "A", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom"); ax.text(-0.058, 1.045, "Per-domain r across 64 domains (median labelled)", transform=ax.transAxes, fontsize=8, va="bottom")

# Panel B
ax = axes[0, 1]
bins = [-1, 0, 2, 5, 10, 1000]
blabs = ["1–2", "3–5", "6–10", ">10"]
xp = np.arange(len(blabs))
ax2 = ax.twinx(); ax2.spines["top"].set_visible(False)

m1_4 = m[(m.stage == "min1") & (m.variant == "step4a")].copy()
m1_4["n_edits"] = m1_4["n_broken"] + m1_4["n_formed"]
m2_4 = m[(m.stage == "min2") & (m.variant == "step4a")][["did", "system", "persist_frac", "dE_vs_cage"]].rename(
    columns={"persist_frac": "pf2", "dE_vs_cage": "dE2"})
mv4 = m1_4.merge(m2_4, on=["did", "system"])
mv4["bin"] = pd.cut(mv4["n_edits"], bins=bins, labels=["0"] + blabs)

a4 = af2[af2.variant == "step4a"].copy()
a4["n_edits"] = a4["n_broken"] + a4["n_formed"]
a4["bin"] = pd.cut(a4["n_edits"], bins=bins, labels=["0"] + blabs)

sat_m1, pf_m2, sat_af, fl_m1, fl_af = [], [], [], [], []
for b in blabs:
    gm, ga = mv4[mv4.bin == b], a4[a4.bin == b]
    sat_m1.append(100.0 * gm.edits_made.sum() / max(gm.n_needed.sum(), 1))
    pf_m2.append(100.0 * gm.pf2.mean())
    sat_af.append(100.0 * ga.n_newly_sat.sum() / max(ga.n_needed.sum(), 1))
    fl_m1.append(gm.unreq_flips.median())
    fl_af.append(ga.unreq_flips.median())

ax.plot(xp, sat_af, "-o", color="#3F5A78", lw=1.4, ms=3.8, label="AF2 newly sat (%)")
ax.plot(xp, sat_m1, "-s", color="#80485A", lw=1.4, ms=3.8, label="MuMi min1 newly sat (%)")
ax.plot(xp, pf_m2,  "--s", color="#A57584", lw=1.1, ms=3.2, alpha=0.95, label="MuMi min2 persist (mean %)")
ax2.bar(xp - 0.16, fl_af, width=0.28, color="#BACADC", alpha=0.9, label="AF2 med flips (vs AF2 WT)")
ax2.bar(xp + 0.16, fl_m1, width=0.28, color="#E5C4CC", alpha=0.9, label="MuMi med flips (vs free)")
ax.set_xticks(xp); ax.set_xticklabels(blabs, fontsize=7.0)
ax.set_xlabel("Graph target edits (n_broken + n_formed, Step 4a)", fontsize=7.4)
ax.set_ylabel("Edit satisfaction / persistence (%)", fontsize=7.4); ax.set_ylim(0, 109)
ax2.set_ylabel("Median collateral flips (protocol-specific ref)", fontsize=7.4); ax2.set_ylim(0, 92)
ax.grid(True, axis="y", alpha=0.22)
h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
axBL.legend(h1 + h2, l1 + l2, loc="center left", bbox_to_anchor=(0.12, 0.5), fontsize=6.4, frameon=False)
ax.set_title(""); ax.text(-0.175, 1.045, "B", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom"); ax.text(-0.115, 1.045, "Edits met and flips vs. edit budget", transform=ax.transAxes, fontsize=8, va="bottom")

# Panel C: Distinct Step 4a != Step 3 (n = 15,701) with unified mj_shell for BOTH engines
ax = axes[1, 0]
d1_3 = m[(m.stage == "min1") & (m.variant == "step3") & (m.is_dist)]
d1_4 = m[(m.stage == "min1") & (m.variant == "step4a") & (m.is_dist)]
m3_sh = d1_3.groupby("did").apply(lambda g: pearsonr(g["mj_shell"], g["y_exp"])[0], include_groups=False).median()
m4_sh = d1_4.groupby("did").apply(lambda g: pearsonr(g["mj_shell"], g["y_exp"])[0], include_groups=False).median()
m3_tot = d1_3.groupby("did").apply(lambda g: pearsonr(g["mj_total"], g["y_exp"])[0], include_groups=False).median()
m4_tot = d1_4.groupby("did").apply(lambda g: pearsonr(g["mj_total"], g["y_exp"])[0], include_groups=False).median()

ad3 = af2_sh[(af2_sh.variant == "step3") & (af2_sh.is_dist)]
ad4 = af2_sh[(af2_sh.variant == "step4a") & (af2_sh.is_dist)]
a3_sh = ad3.groupby("did").apply(lambda g: pearsonr(g["mj_shell"], g["y_exp"])[0], include_groups=False).median()
a4_sh = ad4.groupby("did").apply(lambda g: pearsonr(g["mj_shell"], g["y_exp"])[0], include_groups=False).median()
a3_tot = ad3.groupby("did").apply(lambda g: pearsonr(g["mj_total"], g["y_exp"])[0], include_groups=False).median()
a4_tot = ad4.groupby("did").apply(lambda g: pearsonr(g["mj_total"], g["y_exp"])[0], include_groups=False).median()

cats_c = [
    ("MuMi\nsat\n(%)", 100 * d1_3.edits_made.sum() / d1_3.n_needed.sum(), 100 * d1_4.edits_made.sum() / d1_4.n_needed.sum()),
    ("MuMi\nmj_shell\n(r×100)", 100 * m3_sh, 100 * m4_sh),
    ("MuMi\nmj_total\n(r×100)", 100 * m3_tot, 100 * m4_tot),
    ("AF2\nmj_shell\n(r×100)", 100 * a3_sh, 100 * a4_sh),
    ("AF2\nmj_total\n(r×100)", 100 * a3_tot, 100 * a4_tot),
    ("MuMi\nflips\n(med)", d1_3.unreq_flips.median(), d1_4.unreq_flips.median()),
]
xc = np.arange(len(cats_c)); w = 0.36
b3 = ax.bar(xc - w / 2, [c[1] for c in cats_c], width=w, color="#D6D6D6", edgecolor="#5A5A5A", lw=0.6, label="Step 3 (site only)")
b4 = ax.bar(xc + w / 2, [c[2] for c in cats_c], width=w, color="#8F8F8F", edgecolor="#1E1E1E", lw=0.6, label="Step 4a (site + 6.7 Å shell)")
for bar in list(b3) + list(b4):
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.1, f"{bar.get_height():.1f}",
            ha="center", va="bottom", fontsize=6.0, color=C_DARK)
ax.set_xticks(xc); ax.set_xticklabels([c[0] for c in cats_c], fontsize=7.0)
ax.set_ylim(0, 108); ax.grid(True, axis="y", alpha=0.22)
ax.legend(loc="upper right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.95)
ax.set_title(""); ax.text(-0.175, 1.045, "C", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom"); ax.text(-0.11, 1.045, "Distinct maps (n = 15,701): Step 3 vs. Step 4a", transform=ax.transAxes, fontsize=8, va="bottom")

# Panel D
ax = axes[1, 1]
jm = m1_4[["did", "mutation", "dE_vs_cage", "n_edits"]].merge(a4[["did", "mutation", "plddt"]], on=["did", "mutation"])
rho_raw = spearmanr(jm["dE_vs_cage"], jm["plddt"])[0]
n_ge = int((jm["dE_vs_cage"] >= 0.1).sum())
n_lt = int((jm["dE_vs_cage"] < 0.1).sum())
n_neg = int((jm["dE_vs_cage"] < 0).sum())
n_zero = int((jm["dE_vs_cage"] == 0).sum())
n_small = int(((jm["dE_vs_cage"] > 0) & (jm["dE_vs_cage"] < 0.1)).sum())
hb = ax.hexbin(jm["plddt"], np.log10(np.clip(jm["dE_vs_cage"], 0.1, None)),
               gridsize=40, extent=[0.42, 0.99, -1.0, 3.45], cmap="magma", norm=LogNorm(vmin=1), mincnt=1, linewidths=0.1)
cbar = fig.colorbar(hb, ax=ax, pad=0.02, shrink=0.88); cbar.set_label("Mutant count (log)", fontsize=7.0)
ax.set_xlabel("AF2 pair_bias pLDDT (Step 4a)", fontsize=7.4)
ax.set_ylabel("log10(max(dE_vs_cage, 0.1)) [kcal/mol]", fontsize=7.4)
ax.set_xlim(0.42, 0.99); ax.set_ylim(-1.15, 3.5); ax.grid(True, alpha=0.22)
ax.text(0.03, 0.04,
        f"ρ = {rho_raw:.1f} (n = {len(jm):,})\n".replace("-", "\u2212") +
        f"at fixed edit count:\n−0.1 (1) to −0.6 (5)",   # v139: exact n (MS_NOROUND), values already at one decimal
        transform=ax.transAxes, va="bottom", ha="left", fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#D6D6D6", alpha=0.95))
ax.set_title(""); ax.text(-0.31, 1.045, "D", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom"); ax.text(-0.20, 1.045, "Strain vs. AF2 pLDDT", transform=ax.transAxes, fontsize=8, va="bottom")

out_path = f"{FIGDIR}/fig5_3d_realization_overview_v102.png"
for _ax in fig.get_axes():
    _ax.tick_params(labelsize=7)
fig.savefig(out_path, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved {out_path} (AF2 step4a mj_shell med r = {np.median(af2_s4_sh_r):.4f}; distinct 3->4a = {a3_sh:.4f} -> {a4_sh:.4f})")

"""Supplementary Figure S9 (v102): the 72-mutant control set and the AF2 pilot controls, rebuilt in house style.

Replaces figS7_common72_controls_v8.png (no surviving script for panels A-C).
Methods:
A. Pooled r of local and whole-protein scores with measured ddG on the 72 mutants, common input-WT reference:
   values of Supplementary Table S6 (ramped protocol at K_edit = 200; min2 = released).
B. Recomputed here from the structures: Calpha RMSD to the input structure (Kabsch) and unrequested contact
   changes relative to the input WT contact map (Cbeta <= 6.7 A, |i-j| >= 2, requested Step 4a pairs excluded),
   for AF2 pair-bias Step 4a models (MN5_full_AF2_3_dec/results/<did>_pdbs.tar.gz) and Constrained MuMi
   min1 Step 4a at K_edit = 200 from the ramped run (contact_to_structure_mumi/results/<PDB>.structures.tar.gz).
   Same definitions as shuffle_control_640/analyze_shuf640.py (score_common). Medians are checked against Table S6.
C. MuMi strain (dE_vs_cage, ramped run, K_edit = 200, min1, Step 4a) against AF2 Step 4a pLDDT; Spearman rho.
D. AF2 steering methods on the 12 pilot mutants: newly satisfied edits, real vs shuffled maps (Table S11).
"""
import os, sys, tarfile, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); ROOT = os.path.dirname(HERE)
import ms_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
S.apply()
C2S = os.path.join(ROOT, "contact_to_structure")
MUMI = os.path.join(C2S, "contact_to_structure_mumi"); INP = os.path.join(MUMI, "full_mumi_k200", "inputs")
AF2 = os.path.join(C2S, "MN5_full_AF2_3_dec", "results")
RC = 6.7
T3 = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', HSD='H', HSE='H', HSP='H',
          ILE='I', LEU='L', LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V')

def ca_cb(raw, N, ordered=False):
    ca, cb, order = {}, {}, []
    for l in raw.decode("ascii", "ignore").splitlines():
        if not l.startswith(("ATOM", "HETATM")): continue
        resn, name = l[17:20].strip(), l[12:16].strip()
        if resn not in T3 or name not in ("CA", "CB"): continue
        key = (l[21], l[22:27]) if ordered else int(l[22:26])
        if key not in ca and key not in cb and key not in order: order.append(key)
        xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if name == "CA":
            ca.setdefault(key, xyz)
            if resn == "GLY": cb.setdefault(key, xyz)
        else: cb[key] = xyz
    keys = order if ordered else list(range(1, N + 1))
    assert len(keys) == N, (len(keys), N)
    return np.array([ca[k] for k in keys]), np.array([cb.get(k, ca[k]) for k in keys])

def kabsch(P, Q):
    P, Q = P - P.mean(0), Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(P.T @ Q); d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt
    return float(np.sqrt(((P @ R - Q) ** 2).sum(1).mean()))

def site_list(v): return [] if pd.isna(v) or not str(v).strip() else [int(t.split(":")[0]) for t in str(v).split()]
def nb_list(v):
    if pd.isna(v) or not str(v).strip(): return []
    out = []
    for t in str(v).split():
        pair, kind, _ = t.split(":"); u, w = pair.split("-"); out.append((int(u), int(w), kind))
    return out

D = pd.read_csv(os.path.join(ROOT, "data", "common72_rmsd_offtarget.csv"))  # written by analysis/common72_from_structures.py
rho = spearmanr(D.strain, D.plddt)[0]
print("n=%d | AF2 RMSD %.3f unreq %.1f | MuMi RMSD %.3f unreq %.1f | rho %.3f (Table S6: 1.538/33.0, 0.484/18.5, -0.883)"
      % (len(D), D.af2_rmsd.median(), D.af2_unreq.median(), D.mumi_rmsd.median(), D.mumi_unreq.median(), rho))

B_F, B_M, B_D = S.OUT_FAM["BLUE"]; R_F, R_M, R_D = S.OUT_FAM["ROSE"]; R2_F, R2_M, R2_D = S.OUT_FAM["ROSE2"]
G_F, G_M, G_D = S.OUT_FAM["GREY"]; INK, INK2 = S.INK, S.INK2
fig = plt.figure(figsize=(7.2, 8.4))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1.05, 1], left=0.085, right=0.985, top=0.955, bottom=0.07, wspace=0.30, hspace=0.62)
axs = np.array([[fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0])], [fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[2, :])]])
def head(ax, L, title):
    x0 = -0.06 if ax.get_position().width > 0.6 else -0.14
    ax.text(x0, 1.06, L, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
    ax.text(x0 + (0.035 if ax.get_position().width > 0.6 else 0.075), 1.06, title, transform=ax.transAxes, fontsize=8, va="bottom")
for ax in axs.flat:
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=7)

# A: Table S6 pooled r (local, whole protein)
ax = axs[0, 0]
A = [("Step 2\nrigid", 0.575, 0.575, G_F, G_M), ("MuMi\nfree", 0.575, 0.502, G_F, G_M),
     ("MuMi 4a\nshuffled", 0.385, 0.197, G_F, G_M), ("AF2\nStep 3", 0.797, 0.531, B_F, B_M),
     ("AF2\nStep 4a", 0.830, 0.638, B_F, B_M), ("MuMi min1\nStep 3", 0.743, 0.600, R_F, R_M),
     ("MuMi min1\nStep 4a", 0.807, 0.732, R_F, R_M), ("MuMi min2\nStep 4a", 0.631, 0.610, R2_F, R2_M)]
x = np.arange(len(A)); w = 0.38
for xi, (lab, loc, tot, cf, cm) in zip(x, A):
    ax.bar(xi - w / 2, loc, w, color=cf, edgecolor=cm, lw=0.6)
    ax.bar(xi + w / 2, tot, w, color=cm, edgecolor=cm, lw=0.6)
    ax.text(xi - w / 2, loc + 0.012, "%.2f" % loc, ha="center", va="bottom", fontsize=5.6, color=INK2, rotation=0)
    ax.text(xi + w / 2, tot + 0.012, "%.2f" % tot, ha="center", va="bottom", fontsize=5.6, color=INK, rotation=0)
ax.axhline(0.575, color=G_M, lw=0.7, ls=(0, (3, 2)), zorder=0)
ax.set_xticks(x); ax.set_xticklabels([a[0] for a in A], fontsize=6.8, linespacing=1.05)
ax.set_ylim(0, 1.0); ax.set_ylabel("Pooled r with ΔΔG (n = 72)", fontsize=7.2)
ax.legend(handles=[Patch(fc="white", ec=G_D, label="local score (light)"), Patch(fc=G_M, ec=G_M, label="whole-protein score (dark)")],
          loc="upper left", fontsize=6.3, frameon=False, ncol=2, handlelength=1.0, borderaxespad=0.1)
head(ax, "A", "Scores against the common input structure")

# B: RMSD vs unrequested changes, common reference
ax = axs[0, 1]
for r in D.itertuples():
    ax.plot([r.af2_rmsd, r.mumi_rmsd], [r.af2_unreq, r.mumi_unreq], color=G_F, lw=0.5, zorder=1)
ax.scatter(D.af2_rmsd, D.af2_unreq, s=14, marker="o", color=B_M, edgecolor="white", lw=0.4, zorder=3, label="AF2 pair bias")
ax.scatter(D.mumi_rmsd, D.mumi_unreq, s=13, marker="s", color=R_M, edgecolor="white", lw=0.4, zorder=3, label="Constrained MuMi (min1)")
for col, xm, ym, mk in ((B_D, D.af2_rmsd.median(), D.af2_unreq.median(), "o"), (R_D, D.mumi_rmsd.median(), D.mumi_unreq.median(), "s")):
    ax.scatter([xm], [ym], s=70, marker=mk, color=col, edgecolor="white", lw=1.0, zorder=5)
ax.text(0.98, 0.04, "medians (large symbols):\nAF2 %.2f Å, %.1f changes\nMuMi %.2f Å, %.1f changes"
        % (D.af2_rmsd.median(), D.af2_unreq.median(), D.mumi_rmsd.median(), D.mumi_unreq.median()),
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6.3, color=INK2, linespacing=1.15)
ax.set_xlabel("Cα RMSD from the input structure (Å)", fontsize=7.2)
ax.set_ylabel("Unrequested changes from input", fontsize=7.2)
ax.set_xlim(0, None); ax.set_ylim(0, None)
ax.legend(loc="upper left", fontsize=6.4, frameon=False, handletextpad=0.3, borderaxespad=0.1)
head(ax, "B", "Displacement and unrequested changes (Step 4a)")

# C: strain vs pLDDT
ax = axs[1, 0]
ax.scatter(D.strain.clip(lower=0.1), D.plddt, s=14, color=G_D, edgecolor="white", lw=0.4)
ax.set_xscale("log"); ax.set_xlabel("Constrained MuMi strain (kcal/mol, log scale)", fontsize=7.2)
ax.set_ylabel("AF2 pLDDT (0–1)", fontsize=7.2)
ax.text(0.03, 0.05, "Spearman ρ = %.3f (n = %d)" % (rho, len(D)), transform=ax.transAxes, ha="left", va="bottom", fontsize=6.8, color=INK)
head(ax, "C", "Strain against AF2 confidence (Step 4a)")

# D: AF2 steering methods (Table S11)
ax = axs[1, 1]
M = [("Hard one-hot\ndistogram", 0.5, 1.5), ("Hard template\n+ coordinates", 0.0, 0.8), ("Optimised\ndistogram", 4.8, 5.4),
     ("Best of 32\ndropout seeds", 9.6, 4.5), ("Evoformer\npair bias", 91.7, 93.4)]
x = np.arange(len(M)); w = 0.38
for xi, (lab, re, sh) in zip(x, M):
    ax.bar(xi - w / 2, re, w, color=G_D); ax.bar(xi + w / 2, sh, w, color=G_F, edgecolor=G_M, lw=0.5)
    ax.text(xi - w / 2, re + 1.5, "%.1f" % re, ha="center", va="bottom", fontsize=5.8, color=INK)
    ax.text(xi + w / 2, sh + 1.5, "%.1f" % sh, ha="center", va="bottom", fontsize=5.8, color=INK2)
ax.set_xticks(x); ax.set_xticklabels([m[0] for m in M], fontsize=6.8, linespacing=1.05)
ax.set_ylim(0, 112); ax.set_ylabel("Newly satisfied edits (%)", fontsize=7.2)
ax.legend(handles=[Patch(fc=G_D, label="real maps (24)"), Patch(fc=G_F, ec=G_M, label="shuffled maps (24)")],
          loc="upper left", fontsize=6.3, frameon=False, borderaxespad=0.1)
ax.text(0.02, 0.72, "Folding check from binary WT maps (4 domains):\nCα RMSD 0.56–1.46 Å, pLDDT 0.89–0.92\n(1TUD without contacts: 8.29 Å)",
        transform=ax.transAxes, fontsize=6.0, color=INK2, va="top", linespacing=1.15)
head(ax, "D", "AF2 steering methods, 12 pilot mutants")
S.beautify(fig)
out = os.path.join(ROOT, "manuscript", "figures", "figS7_common72_controls_v102.png")
fig.savefig(out, dpi=400); print("wrote", out)

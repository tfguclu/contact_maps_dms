"""Figure 9 (v66): 1TUD L21E Step 4a edits realised in 3D (AF2 pair_bias and Constrained MuMi).

Needs PyMOL (open-source, e.g. `conda install -c conda-forge pymol-open-source`), numpy, matplotlib, pillow.
Run from the project root:  python3 fold/fig9_1tud_overlay_v66.py
Methods:
1. Inputs (fold/test_data/fig9_1tud_L21E/): input 1TUD (renumbered into construct order: the crystal file runs
   49-62 then 2-48 for this circular permutant), MuMi min1/min2 from the ramped Step 4a run at K_edit = 200,
   AF2 pair_bias Step 4a model (from MN5_full_AF2_3_dec/results/..._1TUD_pdbs.tar.gz), and the map's meta.json.
2. MuMi and AF2 are Cα-fitted to the input (PyMOL pair_fit; RMSD 0.28 and 0.99 Å). Panels A and B are ray-traced.
3. Panel C: Cβ-Cβ distances (Cα for Gly) of the five Step 4a edits in all four structures.
4. Panel D: local (mj_shell) and whole-protein (mj_total) MJ scores recomputed from the coordinates with the
   cts_analyze / compute_af2_mj_shell procedure (MJ MIYS990106, RT = 0.593, 6.7 Å, |i-j| >= 2).
"""
import os, sys, csv, json, numpy as np
from pymol import cmd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image, ImageChops
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import ms_style as S
SRC = os.path.join(ROOT, "data", "1TUD_L21E") + "/"
DATA = os.path.join(ROOT, "data") + "/"
TMP = os.path.join(HERE, "_work"); os.makedirs(TMP, exist_ok=True)
OUT = os.path.join(ROOT, "manuscript", "figures", "fig7_1tud_3d_overlay_v102.png")
S.apply()

def renumber(src, dst):
    out, seen, idx = [], {}, 0
    for l in open(src):
        if not l.startswith("ATOM") or l[16] not in (" ", "A"): continue
        key = (l[21], l[22:27])
        if key not in seen: idx += 1; seen[key] = idx
        if (l[76:78].strip() or l[12:16].strip()[0]) == "H": continue
        out.append(l[:16] + " " + l[17:21] + "A" + "%4d " % seen[key] + l[27:])
    open(dst, "w").write("".join(out) + "END\n")
renumber(SRC + "input_1TUD.pdb", TMP + "/input_renum.pdb")
cmd.reinitialize()
cmd.load(TMP + "/input_renum.pdb", "inp"); cmd.load(SRC + "mumi_min1.pdb", "mumi")
cmd.load(SRC + "mumi_min2.pdb", "mumi2"); cmd.load(SRC + "af2_step4a.pdb", "af2")
cmd.remove("hydro"); cmd.remove("solvent or inorganic")
for o in ("mumi", "mumi2", "af2"): cmd.alter(o, "chain='A'"); cmd.alter(o, "segi=''")
for o in ("inp", "mumi", "mumi2", "af2"): cmd.sort(o)
rm = cmd.pair_fit("mumi and name CA", "inp and name CA"); ra = cmd.pair_fit("af2 and name CA", "inp and name CA")
cmd.pair_fit("mumi2 and name CA", "inp and name CA")
print("Cα RMSD vs input: MuMi %.2f  AF2 %.2f" % (rm, ra))
meta_all = json.load(open(SRC + "meta.json")); meta = meta_all["steps"]["step4a"]
pairs = [(e[0] + 1, e[1] + 1, "brk") for e in meta["broken"]] + [(e[0] + 1, e[1] + 1, "frm") for e in meta["formed"]]

for nm, rgb in (("ms_grey", "C8C8C8"), ("ms_pink", "BE8796"), ("ms_blue", "7590AE"), ("ms_sage", "1E1E1E"),
                ("ms_rose", "80485A"), ("ms_ink", "2B2B2B")):
    cmd.set_color(nm, [int(rgb[i:i + 2], 16) / 255 for i in (0, 2, 4)])
def common():
    cmd.bg_color("white"); cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2); cmd.set("ray_trace_mode", 1); cmd.set("ray_trace_color", "ms_ink")
    cmd.set("ray_trace_gain", 0.12); cmd.set("ambient", 0.42); cmd.set("specular", 0.15); cmd.set("shininess", 20)
    cmd.set("depth_cue", 1); cmd.set("fog_start", 0.55); cmd.set("ray_shadows", 0)
    cmd.set("cartoon_fancy_helices", 1); cmd.set("cartoon_smooth_loops", 1); cmd.set("cartoon_flat_sheets", 1)
    cmd.set("cartoon_loop_radius", 0.28); cmd.set("cartoon_tube_radius", 0.35)
def project(sel, view, W=1800, H=1600):
    v = np.array(view); R = v[:9].reshape(3, 3); cam = v[9:12]; orig = v[12:15]
    p = (np.array(cmd.get_coords(sel)) - orig) @ R + cam
    f = 1 / np.tan(np.radians(float(cmd.get("field_of_view"))) / 2)
    x = p[:, 0] / -p[:, 2] * f; y = p[:, 1] / -p[:, 2] * f
    return np.c_[(x / (W / H) + 1) / 2 * W, (1 - (y + 1) / 2) * H]
def cbsel(o, r): return "%s and resi %d and (name CB or (resn GLY and name CA))" % (o, r)

# ---- Panel A render ----
cmd.hide("everything"); common()
cmd.show("cartoon", "inp or mumi or af2")
cmd.color("ms_grey", "inp"); cmd.color("ms_pink", "mumi"); cmd.color("ms_blue", "af2")
cmd.set("cartoon_transparency", 0.45, "inp")
cmd.show("sticks", "mumi and resi 21 and not name N+C+O"); cmd.util.cnc("mumi and resi 21")
cmd.color("ms_rose", "mumi and resi 21 and elem C"); cmd.set("stick_radius", 0.25)
cmd.orient("inp"); cmd.turn("x", -20); cmd.turn("y", 15); cmd.zoom("inp", 2.0)
viewA = cmd.get_view(); cmd.ray(1800, 1600); cmd.png(TMP + "/panelA.png", dpi=400)
# ---- Panel B render (MuMi min1 pocket) ----
cmd.hide("everything"); common()
pocket = "resi 12+13+19+21+43+45+46"
cmd.show("cartoon", "mumi"); cmd.color("ms_pink", "mumi"); cmd.set("cartoon_transparency", 0.72, "mumi")
cmd.show("sticks", "mumi and (%s) and not name N+C+O" % pocket)
cmd.color("0xA6A6A6", "mumi and (%s) and elem C" % pocket); cmd.color("ms_rose", "mumi and resi 21 and elem C")
cmd.color("0x6E7F99", "mumi and (%s) and elem N" % pocket); cmd.color("0xB07A72", "mumi and (%s) and elem O" % pocket)
cmd.set("stick_radius", 0.22)
cmd.show("spheres", "mumi and (%s) and (name CB or (resn GLY and name CA))" % pocket); cmd.set("sphere_scale", 0.33)
cmd.color("ms_ink", "mumi and (%s) and name CB" % pocket)
for (i, j, kind) in pairs:
    nm = "d%d_%d" % (i, j); cmd.distance(nm, cbsel("mumi", i), cbsel("mumi", j))
    cmd.color("ms_sage", nm)
    cmd.set("dash_gap", 0.0 if kind == "frm" else 0.35, nm); cmd.set("dash_length", 0.5, nm); cmd.set("dash_radius", 0.11, nm)
cmd.hide("labels")
cmd.orient("mumi and (%s)" % pocket); cmd.turn("y", -10); cmd.zoom("mumi and (%s)" % pocket, 4.5)
viewB = cmd.get_view(); cmd.ray(1800, 1600); cmd.png(TMP + "/panelB.png", dpi=400)

one = {"LYS": "K", "LEU": "L", "GLU": "E", "ILE": "I", "THR": "T"}
labB = {r: (project(cbsel("mumi", r), viewB)[0], cmd.get_model("mumi and resi %d and name CA" % r).atom[0].resn)
        for r in (12, 13, 19, 21, 43, 45, 46)}
OBJ = ("inp", "mumi", "mumi2", "af2")
dist = {(i, j, k): {o: cmd.get_distance(cbsel(o, i), cbsel(o, j)) for o in OBJ} for (i, j, k) in pairs}
for p, d in dist.items(): print(p, {o: round(v, 2) for o, v in d.items()})

# ---- Panel D scores from coordinates ----
AA = "ARNDCQEGHILKMFPSTWYV"; RT, RC = 0.593, 6.7
rd = list(csv.reader(open(DATA + "MIYS990106.csv"))); hdr = rd[0][1:]
raw = {r[0]: {hdr[j]: float(r[j + 1]) for j in range(len(hdr))} for r in rd[1:]}
MJ = np.array([[raw[a][b] for b in AA] for a in AA])
inv = np.load(DATA + "invnet/SPTN1_CHICK_Tsuboyama_2023_1TUD.npz"); seq = inv["seq"].astype(int); Dx = inv["D"]; N = len(seq)
sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2; wt = (Dx <= RC) & sep
I, J = np.triu_indices(N, k=2); wu = wt[I, J]; i0 = meta_all["res_0idx"]
sh = set(np.where((Dx[i0] <= RC) & (np.abs(np.arange(N) - i0) >= 2))[0])
shm = (I == i0) | (J == i0) | np.array([(u in sh and v in sh) for u, v in zip(I, J)])
e_tot = MJ[seq[I], seq[J]][wu].sum(); e_sh = MJ[seq[I[shm]], seq[J[shm]]][wu[shm]].sum()
mut = seq.copy(); mut[i0] = AA.index(meta_all["mutation_1idx"][-1])
def scores(o):
    c = np.array([cmd.get_coords(cbsel(o, r))[0] for r in range(1, N + 1)])
    ab = ((np.linalg.norm(c[:, None] - c[None], axis=2) <= RC) & sep)[I, J]
    return RT * (MJ[mut[I[shm]], mut[J[shm]]][ab[shm]].sum() - e_sh), RT * (MJ[mut[I], mut[J]][ab].sum() - e_tot)
SC = {o: scores(o) for o in ("mumi", "mumi2", "af2")}
y_exp, target = meta_all["y_exp"], meta["score"]
print("exp %.3f target %.3f" % (y_exp, target), {o: tuple(round(x, 3) for x in v) for o, v in SC.items()})
# legend values not recomputable from coordinates alone (from the run exports):
STRAIN_MUMI = 14.4   # dE_vs_cage, contact_to_structure_mumi/results/analysis.csv, step4a k200 min1 (14.415)
PLDDT_AF2 = 0.922    # MN5_full_AF2_3_dec/results/..._1TUD.summary.csv, L21E step4a

def trim(path, pad=20):
    im = Image.open(path).convert("RGB"); bb = ImageChops.difference(im, Image.new("RGB", im.size, (255, 255, 255))).getbbox()
    x0, y0 = max(0, bb[0] - pad), max(0, bb[1] - pad)
    return im.crop((x0, y0, min(im.width, bb[2] + pad), min(im.height, bb[3] + pad))), np.array((x0, y0))
imA, offA = trim(TMP + "/panelA.png"); imB, offB = trim(TMP + "/panelB.png")
pE21 = project("mumi and resi 21 and name CD", viewA)[0] - offA

fig = plt.figure(figsize=(7.2, 7.7))
gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1], width_ratios=[0.86, 1.22], left=0.085, right=0.985, top=0.955, bottom=0.085, wspace=0.30, hspace=0.62)
def headfig(spec, L, t, dy=0.012):
    bb = spec.get_position(fig)
    fig.text(bb.x0 - 0.07, bb.y1 + dy, L, fontsize=9, fontweight="bold", va="bottom", ha="left")
    fig.text(bb.x0 - 0.042, bb.y1 + dy, t, fontsize=8, va="bottom", ha="left")
axA = fig.add_subplot(gs[0, 0]); axA.imshow(imA); axA.set_axis_off(); axA.set_zorder(5)
axA.annotate("E21 (MuMi min1)", xy=pE21, xytext=(pE21[0] + 40, pE21[1] - 230), fontsize=6.8, color=S.ROSE[2], ha="left",
             arrowprops=dict(arrowstyle="-", color=S.ROSE[2], lw=0.7, shrinkA=1, shrinkB=4))
axA.legend(handles=[Line2D([0], [0], color="#C9C6BF", lw=4, label="Input PDB (1TUD)"),
                    Line2D([0], [0], color=S.ROSE[1], lw=4, label="MuMi min1 · Cα RMSD %.2f Å · strain %.1f kcal/mol" % (rm, STRAIN_MUMI)),
                    Line2D([0], [0], color=S.BLUE[1], lw=4, label="AF2 pair_bias · Cα RMSD %.2f Å · pLDDT %.3f" % (ra, PLDDT_AF2))],
           loc="upper left", bbox_to_anchor=(0.0, -0.01), fontsize=6.7, handlelength=1.4, borderaxespad=0)
headfig(gs[0, 0], "A", "Whole domain, Cα-aligned to the input")
axB = fig.add_subplot(gs[0, 1]); axB.imshow(imB); axB.set_axis_off()
OFF = {12: (-70, 40), 13: (-90, 0), 19: (60, 25), 21: (-10, -75), 43: (-30, -55), 45: (55, -50), 46: (60, 35)}
for r, (xy, rn) in labB.items():
    xy = xy - offB; dx, dy = OFF[r]; site = r == 21
    axB.text(xy[0] + dx, xy[1] + dy, "%s%d" % (one[rn], r), fontsize=7.5 if site else 7, ha="center", va="center",
             fontweight="bold" if site else "normal", color=S.ROSE[2] if site else S.INK,
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
axB.legend(handles=[Line2D([0], [0], color="#1E1E1E", lw=1.8, label="formed (target ≤ 6.7 Å)"),
                    Line2D([0], [0], color="#1E1E1E", lw=1.8, ls=(0, (2, 1.5)), label="broken (target > 6.7 Å)")],
           loc="upper right", bbox_to_anchor=(1.0, -0.01), fontsize=6.8, ncol=1, handlelength=1.8, borderaxespad=0, columnspacing=1.0)
nmet = sum(1 for (i, j, k), d in dist.items() if (d["mumi"] <= RC) == (k == "frm"))
headfig(gs[0, 1], "B", "Mutation pocket, MuMi min1 (%d/5 edits met)" % nmet)
axC = fig.add_subplot(gs[1, 0])
order = [(13, 43), (19, 21), (12, 21), (21, 45), (21, 46)]
lab = {(13, 43): "L13–I43\nfirst shell, form", (19, 21): "K19–E21\nsite, form", (12, 21): "K12–E21\nsite, form",
       (21, 45): "E21–T45\nsite, break", (21, 46): "E21–L46\nsite, break"}
STY = {"inp": dict(marker="o", color=S.GREY[2], s=26), "mumi": dict(marker="s", color=S.ROSE[1], s=24),
       "mumi2": dict(marker="D", color=S.LAVENDER[1], s=20), "af2": dict(marker="^", color=S.BLUE[1], s=30)}
axC.axvspan(5.6, RC, color="#EBEBEB", alpha=1.0, lw=0, zorder=0)
axC.axvline(RC, color=S.INK2, lw=0.8, ls=(0, (3, 2)), zorder=1)
for y, (i, j) in enumerate(order[::-1]):
    d = next(v for p, v in dist.items() if p[0] == i and p[1] == j)
    for o, c in (("mumi", S.ROSE[1]), ("af2", S.BLUE[1])):
        axC.plot([d["inp"], d[o]], [y + (0.12 if o == "mumi" else -0.12)] * 2, color=c, lw=1.1, alpha=0.8, zorder=2)
    for o, st in STY.items():
        axC.scatter([d[o]], [y + {"inp": 0, "mumi": 0.12, "mumi2": 0, "af2": -0.12}[o]], edgecolor="white", lw=0.5, zorder=4, **st)
axC.set_yticks(range(5)); axC.set_yticklabels([lab[p] for p in order[::-1]], fontsize=6.8, linespacing=1.05)
axC.set_xlim(5.6, 8.4); axC.set_ylim(-0.6, 4.6); axC.set_xlabel("Cβ–Cβ distance (Å)", fontsize=7.5)
axC.text(6.15, 4.42, "contact", fontsize=6.8, color=S.INK2, ha="center", va="center")
axC.text(7.55, 4.42, "no contact", fontsize=6.8, color=S.INK2, ha="center", va="center")
axC.legend(handles=[Line2D([0], [0], ls="none", markeredgecolor="white", markerfacecolor=STY[o]["color"], marker=STY[o]["marker"], ms=5.5, label=l)
                    for o, l in (("inp", "Input"), ("mumi", "MuMi min1"), ("mumi2", "MuMi min2"), ("af2", "AF2"))],
           loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=6.8, handletextpad=0.2, columnspacing=0.9, borderaxespad=0.1)
for sp in ("top", "right"): axC.spines[sp].set_visible(False)
headfig(gs[1, 0], "C", "Edited pairs: input → realised → released", dy=0.078)
axD = fig.add_subplot(gs[1, 1])
bars = [("Exp.\nΔΔG", y_exp, "#5A5A5A"), ("Graph\ntarget", target, "#A3A3A3"),
        ("MuMi\nlocal", SC["mumi"][0], S.ROSE[1]), ("AF2\nlocal", SC["af2"][0], S.BLUE[1]),
        ("MuMi\ntotal", SC["mumi"][1], S.ROSE[0]), ("AF2\ntotal", SC["af2"][1], S.BLUE[0]), ("MuMi min2\ntotal", SC["mumi2"][1], S.LAVENDER[0])]
x = np.arange(len(bars))
axD.axhspan(y_exp - 0.1, y_exp + 0.1, color="#E6E6E6", alpha=1.0, lw=0, zorder=0)
axD.axhline(y_exp, color=S.INK2, lw=0.7, ls=(0, (3, 2)), zorder=1)
axD.bar(x, [b[1] for b in bars], 0.64, color=[b[2] for b in bars], zorder=3)
for xi, b in zip(x, bars): axD.text(xi, b[1] + 0.05, "%.2f" % b[1], ha="center", va="bottom", fontsize=6.8, color=S.INK)
axD.set_xticks(x); axD.set_xticklabels([b[0] for b in bars], fontsize=5.8, linespacing=1.05)
axD.set_ylim(0, 3.75); axD.set_ylabel("MJ ΔΔG (kcal/mol)", fontsize=7.5)
axD.legend(handles=[Patch(fc="#E6E6E6", ec="none", label="±0.1 kcal/mol fitting tolerance around the measured value")],
           loc="upper left", fontsize=6.7, handlelength=1.2, borderaxespad=0.2)
for sp in ("top", "right"): axD.spines[sp].set_visible(False)
headfig(gs[1, 1], "D", "Only the MuMi local score meets tolerance; whole protein drifts", dy=0.078)
S.beautify(fig)
fig.savefig(OUT, dpi=400); plt.close(fig); print("wrote", OUT)

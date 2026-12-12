"""Figure S10 input: Ca RMSD from the input structure and off-target contact changes for the 72-mutant control set,
read from the restrained-MuMi (ramp run) and AF2 structure archives. Writes ../data/common72_rmsd_offtarget.csv.
Set C2S to a folder holding contact_to_structure_mumi/ (results/analysis.csv, results/<PDB>.structures.tar.gz,
full_mumi_k200/inputs/{invnet,pdb,step4a}) and MN5_full_AF2_3_dec/results/ (<DMS_id>.summary.csv, <DMS_id>_pdbs.tar.gz),
as deposited on Zenodo."""

import os, sys, tarfile, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
C2S = os.environ.get("C2S", "contact_to_structure")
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

an = pd.read_csv(os.path.join(MUMI, "results", "analysis.csv"))
mm = an[(an.kind == "mut") & (an.k_edit == 200) & (an.stage == "min1") & (an.variant == "step4a")].copy()
rows = []
for (pdb, did), g in mm.groupby(["pdb", "did"]):
    Z = np.load(os.path.join(INP, "invnet", did + ".npz")); Dx = Z["D"]; N = len(Z["seq"])
    sep = np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2
    wt = (Dx <= RC) & sep; iu = np.triu_indices(N, k=2); w_u = wt[iu]
    xca, _ = ca_cb(open(os.path.join(INP, "pdb", did + ".pdb"), "rb").read(), N)
    tab = pd.read_csv(os.path.join(INP, "step4a", did + ".csv"))
    tmap = {(int(r.res), str(r.mut)): r for r in tab.itertuples(index=False)}
    af = pd.read_csv(os.path.join(AF2, did + ".summary.csv"))
    plddt = af[af.step == "step4a"].set_index("mutation")["plddt"]
    want_m = {"./%s__%s/runs/step4a/k200/min1_protein.pdb" % (pdb, m): m for m in g.mutant}
    mumi = {}
    with tarfile.open(os.path.join(MUMI, "results", pdb + ".structures.tar.gz")) as tf:
        for mem in tf:
            nm = "./" + mem.name.lstrip("./")
            if nm in want_m: mumi[want_m[nm]] = ca_cb(tf.extractfile(mem).read(), N)
    want_a = {r.mutation + "_step4a.pdb": r.mutation for r in g.itertuples()}
    af2 = {}
    with tarfile.open(os.path.join(AF2, did + "_pdbs.tar.gz")) as tf:
        for mem in tf:
            b = os.path.basename(mem.name)
            if b in want_a: af2[want_a[b]] = ca_cb(tf.extractfile(mem).read(), N, ordered=True)
    for r in g.itertuples():
        i, mut = int(r.res0), r.mutation[-1]
        rr = tmap[(i, mut)]; t = wt.copy()
        for j in site_list(rr.broken4): t[i, j] = t[j, i] = False
        for j in site_list(rr.formed4): t[i, j] = t[j, i] = True
        for u, w, k in nb_list(rr.nb_changed): t[u, w] = t[w, u] = (k != "b")
        edited = w_u != t[iu]
        rec = dict(pdb=pdb, mutation=r.mutation, stage=r.mutant.split("_")[1], strain=r.dE_vs_cage,
                   plddt=float(plddt[r.mutation]))
        for meth, (ca, cb) in (("mumi", mumi[r.mutant]), ("af2", af2[r.mutation])):
            A = (np.linalg.norm(cb[:, None] - cb[None], axis=-1) <= RC) & sep
            rec[meth + "_rmsd"] = kabsch(ca, xca); rec[meth + "_unreq"] = int(((A[iu] != w_u) & ~edited).sum())
        rows.append(rec)
D = pd.DataFrame(rows)
D.to_csv(os.path.join(os.path.dirname(HERE), "data", "common72_rmsd_offtarget.csv"), index=False)

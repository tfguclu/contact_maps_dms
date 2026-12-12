"""Structural readout of the MuMi minimised structures (protein only, CHARMM36, from results_mn5/results/<DMS_id>.tar.gz).
Per mutant, against the domain's MuMi wild type (same protocol):
  RSA      relative SASA of the mutated residue (Shrake-Rupley, mdtraj; max ASA from Tien et al. 2013, theoretical),
           WT and mutant; total protein SASA difference.
  H-bonds  geometric: H...A <= 2.5 A and D-H...A >= 120 deg; donors = N/O-bonded H (bond by distance < 1.25 A);
           acceptors = all O, and His ring N without H. Counts: total, involving residue i, backbone-backbone;
           H-bonds lost and gained (identity = donor res/atom, acceptor res/atom; residue i's side chain excluded).
  lDDT     mutant vs WT, heavy atoms common to both (residue i side chain beyond CB excluded), 15 A inclusion radius,
           thresholds 0.5/1/2/4 A (Mariani et al. 2013); global, local (residues with CB within 10 A of residue i) and far (CB > 12 A: a baseline for
           differences that come from the separate solvation and minimisation of each system, not from the mutation).
  SS       DSSP (mdtraj, simplified H/E/C): residues whose state differs from WT; state of residue i in WT and mutant.
Usage: python3 mumi_struct.py DMS_ID [DMS_ID ...]   -> analysis/per_mutant/<DMS_id>.csv"""
import sys, os, io, tarfile, re, numpy as np, pandas as pd, mdtraj as md
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'mn5_mumi', 'results_mn5', 'results')
OUT = os.path.join(HERE, 'per_mutant'); os.makedirs(OUT, exist_ok=True)
MAXASA = dict(ALA=129, ARG=274, ASN=195, ASP=193, CYS=167, GLN=225, GLU=223, GLY=104, HIS=224, ILE=197, LEU=201, LYS=236,
              MET=224, PHE=240, PRO=159, SER=155, THR=172, TRP=285, TYR=263, VAL=174)
HIS = {'HSD', 'HSE', 'HSP', 'HIS'}
BB = {'N', 'CA', 'C', 'O', 'OT1', 'OT2', 'OXT', 'HN', 'H', 'HA', 'HA1', 'HA2', 'HT1', 'HT2', 'HT3'}
def load(txt):
    fn = f'/tmp/_m{os.getpid()}.pdb'
    with open(fn, 'w') as f: f.write(txt)
    return md.load_pdb(fn, standard_names=False, no_boxchk=True)
def analyse(tr):
    top = tr.topology; X = tr.xyz[0] * 10.0
    atoms = list(top.atoms); el = np.array([a.element.symbol if a.element else a.name[0] for a in atoms])
    res = np.array([a.residue.index for a in atoms]); nm = np.array([a.name for a in atoms])
    rn = [r.name for r in top.residues]
    sasa = md.shrake_rupley(tr, mode='residue')[0] * 100.0
    ss = md.compute_dssp(tr, simplified=True)[0]
    # H-bonds
    H = np.flatnonzero(el == 'H'); heavyNO = np.flatnonzero(np.isin(el, ['N', 'O']))
    d = np.linalg.norm(X[H][:, None] - X[heavyNO][None], axis=-1); j = d.argmin(1); ok = d[np.arange(len(H)), j] < 1.25
    Hd, D = H[ok], heavyNO[j[ok]]
    hisN = {(res[k], nm[k]) for k in np.flatnonzero((el == 'N') & np.isin(nm, ['ND1', 'NE2']))}
    protN = {(res[dd], nm[dd]) for dd in D}
    acc = np.array([k for k in np.flatnonzero(el == 'O')] + [k for k in np.flatnonzero(el == 'N') if (res[k], nm[k]) in hisN - protN and rn[res[k]] in HIS])
    dHA = np.linalg.norm(X[Hd][:, None] - X[acc][None], axis=-1)
    hb = set()
    for a, b in zip(*np.nonzero(dHA <= 2.5)):
        h, dn, ac = Hd[a], D[a], acc[b]
        v1, v2 = X[dn] - X[h], X[ac] - X[h]
        ang = np.degrees(np.arccos(np.clip(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1)))
        if ang >= 120 and dn != ac: hb.add((int(res[dn]), nm[dn], int(res[ac]), nm[ac]))
    return dict(X=X, el=el, res=res, nm=nm, rn=rn, sasa=sasa, ss=ss, hb=hb)
def lddt(Xr, Xm, resid, sel_res=None, far_res=None):
    dr = np.linalg.norm(Xr[:, None] - Xr[None], axis=-1); dm = np.linalg.norm(Xm[:, None] - Xm[None], axis=-1)
    m = (dr < 15.0) & (resid[:, None] != resid[None]); dd = np.abs(dr - dm)
    sc = sum((dd < t) for t in (0.5, 1, 2, 4)) / 4.0
    per_atom = np.where(m, sc, 0).sum(1) / np.maximum(m.sum(1), 1)
    glob = (np.where(m, sc, 0).sum()) / m.sum()
    loc = per_atom[np.isin(resid, sel_res)].mean() if sel_res is not None else np.nan
    far = per_atom[np.isin(resid, far_res)].mean() if far_res else np.nan
    return glob, loc, far
def run(did):
    rows = []
    with tarfile.open(os.path.join(RES, f'{did}.tar.gz'), 'r|gz') as tf:
        S = {}
        for m in tf:
            if m.name.endswith('_min_protein.pdb'): S[os.path.basename(m.name)[:-16]] = tf.extractfile(m).read().decode()
    W = analyse(load(S.pop('protein_wt'))); N = len(W['rn'])
    heavyW = W['el'] != 'H'
    cbW = {r: W['X'][(W['res'] == r) & np.isin(W['nm'], ['CB'] if W['rn'][r] != 'GLY' else ['CA'])][0] for r in range(N)}
    for name, txt in S.items():
        g = re.match(r'protein_res(\d+)_([A-Z]+)_mutated', name); i = int(g.group(1)) - 1; mut3 = g.group(2)
        M = analyse(load(txt))
        def keymap(T):
            k = {}
            for idx in np.flatnonzero(T['el'] != 'H'):
                r = T['res'][idx]
                if r == i and T['nm'][idx] not in ('N', 'CA', 'C', 'O', 'CB', 'OT1', 'OT2'): continue
                k[(r, T['nm'][idx])] = idx
            return k
        kw, km = keymap(W), keymap(M); common = sorted(set(kw) & set(km))
        Xr = W['X'][[kw[c] for c in common]]; Xm = M['X'][[km[c] for c in common]]; rid = np.array([c[0] for c in common])
        near = [r for r in range(N) if np.linalg.norm(cbW[r] - cbW[i]) <= 10.0]
        far = [r for r in range(N) if np.linalg.norm(cbW[r] - cbW[i]) > 12.0]
        gl, lo, fa = lddt(Xr, Xm, rid, near, far)
        rmsd_ca = np.sqrt(((Xr[[c[1] == 'CA' for c in common]] - Xm[[c[1] == 'CA' for c in common]]) ** 2).sum(1).mean())
        nos = lambda hb: {h for h in hb if not ((h[0] == i and h[1] not in BB) or (h[2] == i and h[3] not in BB))}
        hw, hm = nos(W['hb']), nos(M['hb'])
        wtn = W['rn'][i]; wtn = 'HIS' if wtn in HIS else wtn
        rows.append(dict(DMS_id=did, res=i, wt3=wtn, mut3=mut3,
            rsa_wt=W['sasa'][i] / MAXASA[wtn], rsa_mut=M['sasa'][i] / MAXASA[mut3], dsasa_total=M['sasa'].sum() - W['sasa'].sum(),
            hb_total_wt=len(W['hb']), hb_total_mut=len(M['hb']),
            hb_site_wt=sum(1 for h in W['hb'] if i in (h[0], h[2])), hb_site_mut=sum(1 for h in M['hb'] if i in (h[0], h[2])),
            hb_bb_wt=sum(1 for h in W['hb'] if h[1] in BB and h[3] in BB), hb_bb_mut=sum(1 for h in M['hb'] if h[1] in BB and h[3] in BB),
            hb_lost=len(hw - hm), hb_gained=len(hm - hw),
            lddt=gl, lddt_local=lo, lddt_far=fa, rmsd_ca=rmsd_ca,
            ss_wt=W['ss'][i], ss_mut=M['ss'][i], ss_changed=int((W['ss'] != M['ss']).sum())))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, f'{did}.csv'), index=False)
    return len(rows)
if __name__ == '__main__':
    for did in sys.argv[1:]:
        if os.path.exists(os.path.join(OUT, f'{did}.csv')): continue
        print(did, run(did), flush=True)

"""Step 2 of the physics score: WT and MUT contact networks with Miyazawa-Jernigan contact energies (MIYS990106).
Contacts: C-beta (C-alpha for Gly) within 6.7 A, sequence separation >= 2 (same map and matrix as the
pre-registered model). dE_net = sum over contacts j of residue i of [e(mut, a_j) - e(wt, a_j)], in RT units;
score2 = 0.593 dE_net + b E_vol + E_bb (hydrophobic transfer replaced by the network term).
Writes test_data/per_protein_physics_step2.csv and per-mutant test_data/physics_step2_mutants.csv.
Usage: python3 fold/netmj.py"""
import sys, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path(__file__).parents[1] / 'pdz3'))
import abl, frozen as Fz, multibasin as MB
from scipy.stats import spearmanr, pearsonr
AA = Fz.AA; RT = 0.593; CUT = 6.7
E = MB.potential('MIYS990106')
d = pd.read_csv(abl.TD / 'tsuboyama_singles_raw.csv'); d = d[~d.mutant.str.contains(':')]
per, mrows = [], []
for did in sorted(abl.R):
    s, muts = abl.load(did, d)
    D = s.dists[1]; N = s.N; seq = s.wt_seq
    C = (D <= CUT) & (np.abs(np.subtract.outer(np.arange(N), np.arange(N))) >= 2)
    br = s.burial; b = np.clip((br - br.min()) / (np.percentile(br, 95) - br.min()), 0, 1)
    phid = s.phi_angles()
    for ri, mu, y in muts:
        wt = s.seq_str[ri]; nb = np.flatnonzero(C[ri])
        dnet = float((E[AA.index(mu), seq[nb]] - E[AA.index(wt), seq[nb]]).sum())
        dV = Fz.VOL[mu] - Fz.VOL[wt]
        evol = 0.024 * abs(dV); ehyd = 1.36 * (Fz.PI[wt] - Fz.PI[mu]); ebb = 0.0
        if mu == 'P' and not (np.isfinite(phid[ri]) and abs(phid[ri] + 63) <= 30): ebb += 3.0
        if mu == 'G': ebb += 1.0
        if wt == 'G' and np.isfinite(phid[ri]) and phid[ri] > 0: ebb += 2.0
        mrows.append(dict(DMS_id=did, res=ri, wt=wt, mut=mu, y=y, b=b[ri], n_contacts=len(nb), dE_net=dnet,
                          E_vol=evol, E_hyd=ehyd, E_bb=ebb))
M = pd.DataFrame(mrows)
M['step1'] = M.b * (M.E_vol + M.E_hyd) + M.E_bb
M['step2'] = RT * M.dE_net + M.b * M.E_vol + M.E_bb
M['s2_nonet'] = M.b * M.E_vol + M.E_bb
M['s2_novol'] = RT * M.dE_net + M.E_bb
M['s2_nobb'] = RT * M.dE_net + M.b * M.E_vol
M['net_only'] = M.dE_net
M.to_csv(abl.TD / 'physics_step2_mutants.csv', index=False)
for did, g in M.groupby('DMS_id'):
    r = dict(DMS_id=did, pdb=did[-4:], n=len(g))
    for c in ['step1', 'step2', 's2_nonet', 's2_novol', 's2_nobb', 'net_only']:
        r['rho_' + c] = spearmanr(g[c], g.y)[0]; r['r_' + c] = pearsonr(g[c], g.y)[0]
    per.append(r)
P = pd.DataFrame(per); P.to_csv(abl.TD / 'per_protein_physics_step2.csv', index=False)
print(P.filter(like='rho_').median().round(3).to_string()); print(P.filter(like='r_').median().round(3).to_string())

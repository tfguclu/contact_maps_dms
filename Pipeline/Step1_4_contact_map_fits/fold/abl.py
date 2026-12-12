"""Ablation of the physics-based pipeline (Pipeline 1): remove one term at a time, then all together, and rerun
the frozen evaluation unchanged on all 64 Tsuboyama domains. Checkpointed per (setting, domain).
  frozen   : as published (MJ contact energies, eps_adj 1.5, backbone penalties)
  uniform  : every native contact gets the same energy EPS_U (= mean frozen contact energy over the 64 domains)
  noadj    : no chain-local backbone coupling (eps_adj = 0)
  nobb     : no backbone penalties in the mutation energy (Pro / Gly terms)
  novol    : no volume (cavity / overpacking) term in the mutation energy
  nohyd    : no hydrophobicity (transfer) term in the mutation energy
  min1     : main-text minimal network: uniform contact energy EPS_U, eps_adj = 0 (min05 / min2 / min0: 0.5x, 2x, 0x EPS_U)
  minimal  : every term the single ablations show to be unnecessary, removed together (list in abl/MINIMAL)
Usage: python3 fold/abl.py SETTING DMS_id [DMS_id ...] -> test_data/abl/<setting>_<id>.json"""
import sys, json, glob, inspect
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import pearsonr
from Bio import Align
from Bio.Align import substitution_matrices
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'fold'))
import frozen as Fz
TD = ROOT / 'fold/test_data'; AD = TD / 'abl'; AD.mkdir(exist_ok=True)
al = Align.PairwiseAligner(); al.mode = 'global'; al.open_gap_score = -10; al.extend_gap_score = -0.5
al.substitution_matrix = substitution_matrices.load('BLOSUM62')
al.end_gap_score = 0   # free terminal gaps: DMS construct shorter than PDB chain (fix 2026-12-01; 3DKM, 1V1C, 1W4G)
R = {json.loads(l)['DMS_id']: json.loads(l) for f in glob.glob(str(TD / 'results_*.jsonl')) for l in open(f)}

def load(did, d):
    sub = d[d.DMS_id == did]; tseq = sub.target_seq.iloc[0]
    _, res = Fz.read_pdb(TD / 'pdb' / f'{did[-4:]}.pdb', R[did]['chain']); s = Fz.System(res)
    a = al.align(tseq, s.seq_str)[0]
    t2p = {i: j for (s1, e1), (s2, e2) in zip(*a.aligned) for i, j in zip(range(s1, e1), range(s2, e2))}
    muts = [(t2p[int(m[1:-1]) - 1], m[-1], -float(y)) for m, y in zip(sub.mutant, sub.DMS_score)
            if int(m[1:-1]) - 1 in t2p and m[-1] in Fz.AA and s.seq_str[t2p[int(m[1:-1]) - 1]] == m[0] and m[-1] != m[0]]
    return s, muts

# evaluate() with the backbone penalties scaled by BB (1 = frozen, 0 = removed); everything else verbatim
src = inspect.getsource(Fz.evaluate).replace('def evaluate(', 'def evaluate_bb(')
for k in ('Ebb += 3.0', 'Ebb += 1.0', 'Ebb += 2.0'): src = src.replace(k, k + ' * BB')
src = src.replace('0.024 * abs(dV)', '0.024 * VW * abs(dV)').replace('1.36 * (PI[wt] - PI[mu])', '1.36 * HW * (PI[wt] - PI[mu])')
assert src.count('* BB') == 3 and src.count('VW *') == 1 and src.count('HW *') == 1
Fz.BB = Fz.VW = Fz.HW = 1.0; exec(src, Fz.__dict__)

if __name__ == '__main__':
    name, ids = sys.argv[1], sys.argv[2:]
    d = pd.read_csv(TD / 'tsuboyama_singles_raw.csv'); d = d[~d.mutant.str.contains(':')]
    eps_u = float(open(AD / 'EPS_U').read())
    # network settings (FROZEN overrides) and mutation-energy weights (BB, VW, HW); 'minimal' is read from
    # test_data/abl/MINIMAL (comma-separated setting names), fixed after the single ablations
    NET = dict(uniform=dict(eps0=eps_u, lam=0.0), noadj=dict(eps_adj=0.0))
    MUT = dict(nobb='BB', novol='VW', nohyd='HW')
    # min<f>: the minimal network (uniform contact energy f x EPS_U, no eps_adj), mutation energy unchanged;
    # min1 is the main-text model, min05 / min2 the epsilon sensitivity, min0 no contact energy at all
    MIN = dict(min1=1.0, min05=0.5, min2=2.0, min0=0.0)
    parts = open(AD / 'MINIMAL').read().strip().split(',') if name == 'minimal' else [] if name in MIN else [name]
    over = dict(eps0=eps_u * MIN[name], lam=0.0, eps_adj=0.0) if name in MIN else {}; zero = set()
    for p in parts:
        if p in NET: over.update(NET[p])
        elif p in MUT: zero.add(MUT[p])
        elif p != 'frozen': raise SystemExit('unknown setting ' + p)
    base = dict(Fz.FROZEN)
    for did in ids:
        out = AD / f'{name}_{did}.json'
        if out.exists(): continue
        Fz.FROZEN.clear(); Fz.FROZEN.update(base); Fz.FROZEN.update(over)
        for w in ('BB', 'VW', 'HW'): setattr(Fz, w, 0.0 if w in zero else 1.0)
        s, muts = load(did, d)
        r, A = Fz.evaluate_bb(s, muts)
        ph = r['pfold_halves_accmin_accmean_essfrac']
        r['converged'] = bool(abs(ph[0] - ph[1]) <= 0.2 and ph[2] >= 0.02)   # same criterion as run_test.py
        r['r_ens'] = float(pearsonr(A[:, 1], A[:, 0])[0]); r['r_static'] = float(pearsonr(A[:, 2], A[:, 0])[0])
        json.dump(dict(setting=name, DMS_id=did, **{k: v for k, v in r.items() if isinstance(v, (int, float, list))}), open(out, 'w'))
        np.save(AD / f'{name}_{did}.npy', A)
        print(name, did[-4:], 'rho_ens %.3f static %.3f r_ens %.3f' % (r['rho_ens'], r['rho_static'], r['r_ens']), flush=True)

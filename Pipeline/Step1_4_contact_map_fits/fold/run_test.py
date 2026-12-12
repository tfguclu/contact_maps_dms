"""Confirmatory test (fold/TEST_PLAN.md). Usage: python3 fold/run_test.py WORKER NWORKERS
Appends one JSON line per assay to fold/test_data/results_<worker>.jsonl."""
import sys, json, time, traceback
from pathlib import Path
import numpy as np, pandas as pd
from Bio import Align
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'fold'))
import frozen as Fz
k, K = int(sys.argv[1]), int(sys.argv[2])
TD = ROOT / 'fold' / 'test_data'
d = pd.read_csv(TD / 'tsuboyama_singles_raw.csv')
d = d[~d.mutant.str.contains(':')]
done = set()
for fp in TD.glob('results_*.jsonl'):
    done |= {json.loads(l)['DMS_id'] for l in open(fp)}
ids = [x for x in sorted(d.DMS_id.unique()) if x not in done][k::K]
al = Align.PairwiseAligner(); al.mode = 'global'; al.open_gap_score = -10; al.extend_gap_score = -0.5
al.substitution_matrix = Align.substitution_matrices.load('BLOSUM62')
al.end_gap_score = 0   # free terminal gaps: DMS construct shorter than PDB chain (fix 2026-12-01; 3DKM, 1V1C, 1W4G)

def chains(path):
    out = {}
    for l in open(path):
        if l.startswith('ENDMDL'): break
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] in Fz.THREE: out.setdefault(l[21], None)
    return list(out)

out = open(TD / f'results_{k}.jsonl', 'a')
for did in ids:
    t0 = time.time(); rec = dict(DMS_id=did)
    try:
        sub = d[d.DMS_id == did]; tseq = sub.target_seq.iloc[0]; pdb = TD / 'pdb' / f'{did[-4:]}.pdb'
        best = None
        for ch in chains(pdb):
            _, res = Fz.read_pdb(pdb, ch)
            if len(res) < 10: continue
            pseq = ''.join(r[1] for r in res); a = al.align(tseq, pseq)[0]
            pairs = [(i, j) for (s1, e1), (s2, e2) in zip(*a.aligned) for i, j in zip(range(s1, e1), range(s2, e2))]
            idn = np.mean([tseq[i] == pseq[j] for i, j in pairs]) if pairs else 0
            if best is None or (len(pairs) * idn) > best[0]: best = (len(pairs) * idn, ch, res, dict(pairs), idn)
        _, ch, res, t2p, idn = best
        rec.update(chain=ch, identity=float(idn), n_aligned=len(t2p))
        if idn < 0.90: rec['status'] = 'excluded: identity < 0.90'; raise StopIteration
        sysm = Fz.System(res); muts = []
        for mut, sc in zip(sub.mutant, sub.DMS_score):
            wt, pos, mu = mut[0], int(mut[1:-1]) - 1, mut[-1]
            if pos in t2p and mu in Fz.AA and sysm.seq_str[t2p[pos]] == wt and mu != wt:
                muts.append((t2p[pos], mu, -float(sc)))
        rec.update(n_mut=len(muts), n_pos=len({m[0] for m in muts}))
        if rec['n_pos'] < 30: rec['status'] = 'excluded: < 30 positions'; raise StopIteration
        r, A = Fz.evaluate(sysm, muts)
        ph = r['pfold_halves_accmin_accmean_essfrac']
        rec.update(r); rec['converged'] = bool(abs(ph[0] - ph[1]) <= 0.2 and ph[2] >= 0.02)
        rec['status'] = 'ok'; np.save(TD / f'pred_{did}.npy', A)
    except StopIteration: pass
    except Exception as e: rec['status'] = 'error: ' + repr(e)[:200]
    rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(rec) + '\n'); out.flush()

"""Mutant-matched zero-shot comparison: ProteinGym v1.3 per-mutant scores restricted to single substitutions,
for the 64 Tsuboyama domains. Reproduces data/proteingym_matched_singles.csv (first computed 2026-11-28 in the
browser by HTTP range reads of the same archive).
Input: zero_shot_substitutions_scores.zip (Zenodo record 15293562; one CSV per assay, model scores as columns).
Usage: python3 benchmark_64/proteingym_matched.py PATH/TO/zero_shot_substitutions_scores.zip"""
import sys, zipfile, io
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = Path(__file__).resolve().parent
MODELS = ['ESM3', 'VenusREM', 'ProSST-2048', 'ESM-IF1', 'S3F', 'SaProt_650M_AF2', 'ProteinMPNN', 'ESM2_650M',
          'GEMME', 'EVE_ensemble', 'EVmutation', 'Site_Independent']
z = zipfile.ZipFile(sys.argv[1]); rows = []; check = []
for name in sorted(n for n in z.namelist() if 'Tsuboyama' in n):
    d = pd.read_csv(io.BytesIO(z.read(name))); single = ~d.mutant.str.contains(':')
    r = dict(DMS_id=name[:-4], n_single=int(single.sum()))
    for m in MODELS:
        ok = single & d[m].notna(); r[m] = round(spearmanr(d.loc[ok, m], d.loc[ok, 'DMS_score'])[0], 4)
        okall = d[m].notna(); check.append((m, spearmanr(d.loc[okall, m], d.loc[okall, 'DMS_score'])[0]))
    rows.append(r)
out = pd.DataFrame(rows); print(len(out), 'assays,', out.n_single.sum(), 'single mutants')
print('matched (singles) medians:', out[MODELS].median().round(3).to_dict())
c = pd.DataFrame(check, columns=['m', 'rho']).groupby('m').rho.median().round(3)
print('all-mutant medians (should reproduce the leaderboard):', c.to_dict())
out.to_csv(HERE / 'data/proteingym_matched_singles_recomputed.csv', index=False)

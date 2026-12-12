import pandas as pd, numpy as np, glob, os, re
from scipy.stats import pearsonr, spearmanr
B=os.path.expanduser('~/mnt/PDZ3_evo')
MODELS=['Site_Independent','EVmutation','GEMME','EVE_ensemble','ESM2_650M','ESM1v_ensemble','ProteinMPNN','ESM-IF1','SaProt_650M_AF2','ProSST-2048','ESM3','VenusREM']
rows=[]; nmatch=0; ntot=0
for f in sorted(glob.glob(B+'/fold/test_data/step3/MIYS990106/*.csv')):
    did=os.path.basename(f)[:-4]
    ours=pd.read_csv(f,usecols=['res','wt','mut','y','s2'])
    pg=pd.read_csv(os.path.expanduser('~/work/pg/'+did+'.csv'))
    pg=pg[~pg.mutant.str.contains(':')].copy()
    pg['wt']=pg.mutant.str[0]; pg['mut']=pg.mutant.str[-1]; pg['pos']=pg.mutant.str[1:-1].astype(int)
    pg['y']=-pg.DMS_score
    # offset: structure index res (0-based) = pos-1+k ; find k by matching y values
    best=None
    for k in range(-5,120):
        m=ours.merge(pg.assign(res=pg.pos-1+k),on=['res','wt','mut'],suffixes=('','_pg'))
        if len(m) and (best is None or len(m)>best[1]): best=(k,len(m),m)
    k,n,m=best
    assert np.allclose(m.y,m.y_pg,atol=1e-4), did
    nmatch+=n; ntot+=len(ours)
    r=dict(did=did,n=n,offset=k)
    for c in ['s2']+MODELS:
        x=m[c] if c=='s2' else -m[c]          # higher zero-shot score = fitter -> lower ddG
        ok=x.notna()
        r['r_'+c]=pearsonr(x[ok],m.y[ok])[0]; r['rho_'+c]=spearmanr(x[ok],m.y[ok])[0]
    rows.append(r)
T=pd.DataFrame(rows); T.to_csv(os.path.expanduser('~/work/ext_cmp_per_domain.csv'),index=False)
print('matched',nmatch,'of',ntot)
S=pd.DataFrame({c:dict(r=T['r_'+c].median(),rho=T['rho_'+c].median(),r_mean=T['r_'+c].mean(),wins_vs_s2=int((T['r_'+c]>T['r_s2']).sum())) for c in ['s2']+MODELS}).T
print(S.round(3).sort_values('r').to_string())

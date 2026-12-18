import runpy,contextlib,io
from pathlib import Path
import numpy as np,pandas as pd,json
with contextlib.redirect_stdout(io.StringIO()):
    data=runpy.run_path(str(Path(__file__).with_name('335_sieve.py')))
m=data['matched'].dropna(subset=['isopod','amphipod']).copy()
m=m[m.groupby('stratum').site.transform('size')>=2]
m['diff']=m.isopod-m.amphipod
q,k=data['q'],data['k']
for g in ['isopod','amphipod']:
    n=q.groupby(k)[g+'_abundance_all'].sum()
    l=q.groupby(k)[g+'_abundance_large'].sum()
    m[g+'N']=m[k].map(n)
    m[g+'B']=m[k].map(l)
    m[g+'T']=m[k].map(n-l)
    m[g+'F']=m[k].map(l/n)
m['fraction']=m.isopodF-m.amphipodF
m['minN']=m[['isopodN','amphipodN']].min(axis=1)
assert len(m)==192
cols=['S','G','diff','isopod','amphipod','fraction','isopodF','amphipodF']
def fit(v):
    v=v[v.groupby('stratum').site.transform('size')>=2]
    z=v[cols]-v.groupby('stratum')[cols].transform('mean')
    if 'diff' in cols: assert np.allclose(z['diff'],z.isopod-z.amphipod)
    def moment(g):
        x=g.values
        return x[:,:2].T@x
    t=np.array([moment(g) for _,g in z.groupby(v.site)])
    n=len(t)
    def solve(x):return np.linalg.pinv(x[...,:2])@x[...,2:]
    est=solve(t.sum(0))
    ix=np.random.default_rng(336+n).integers(n,size=(9999,n))
    ci=np.percentile(solve(t[ix].sum(1)),[2.5,97.5],axis=0)
    return dict(n=len(v),sites=n,zero_small=int((v.isopodT==0).sum()),iso=int(v.isopodN.sum()),iso_small=int(v.isopodT.sum()),amp=int(v.amphipodN.sum()),amp_small=int(v.amphipodT.sum()),median=v[['isopodN','amphipodN']].median().tolist(),beta=est.tolist(),ci=ci.tolist(),draw=solve(t[ix].sum(1)))
ak=m.Region=='AK'
out={'cols':cols}
for label,v in [('all',m),('AK',m[ak]),('other',m[~ak]),('AK19',m[ak&(m.year==2019)]),('AK21',m[ak&(m.year==2021)]),('min3',m[m.minN>=3]),('min5',m[m.minN>=5])]+[('drop'+s,m[m.site!=s]) for s in sorted(m[ak].site.unique())]:
    o=out[label]=fit(v)
    draw=o.pop('draw')
    if label=='AK':akdraw=draw
    if label=='other':out['interaction']=np.percentile(akdraw-draw,[2.5,97.5],axis=0).tolist()
    print(label,o['n'],np.round(o['beta'][1],3),o['zero_small'])
# Conditional randomization. Preserve each taxon's count per transect and large/small totals within stratum.
def test(v):
    v=v.reset_index(drop=True)
    rng=np.random.default_rng(336)
    z=v[cols]-v.groupby('stratum')[cols].transform('mean')
    proj=np.linalg.pinv(z.values[:,:2])
    obs=proj@z[['diff','fraction']].values
    sims=np.zeros((19999,2,2))
    for _,g in v.groupby('stratum'):
        for sign,group in [(1,'isopod'),(-1,'amphipod')]:
            N=g[group+'N'].to_numpy(dtype=int)
            big=rng.multivariate_hypergeometric(N,int(g[group+'B'].sum()),size=len(sims),method='marginals')
            for j,y in enumerate([np.log2((big+.5)/(N-big+.5)),big/N]):
                sims[:,:,j]+=sign*y@proj[:,g.index].T
    p=2*np.minimum((1+(sims>=obs-1e-10).sum(0))/20000,(1+(sims<=obs+1e-10).sum(0))/20000)
    print('null',np.round(sims.mean(0),3),p)
    return dict(mean=sims.mean(0).tolist(),interval=np.percentile(sims,[2.5,97.5],axis=0).tolist(),p=np.minimum(1,p).tolist())
out['null']={k:test(v) for k,v in [('all',m),('AK',m[ak]),('other',m[~ak])]}
out['counts']=json.loads(m[[k,'S','G','isopodB','isopodT','amphipodB','amphipodT']].to_json(orient='records'))
for suffix in ['B','T']:
    m[suffix]=np.log2((m['amphipod'+suffix]+.5)/m.quadrats)
cols=['S','G','B','T','amphipod','fraction']
out['component_cols']=cols.copy()
out['sensitivity']={}
for label,v in [('AK',m[ak]),('other',m[~ak]),('AK19',m[ak&(m.year==2019)]),('AK21',m[ak&(m.year==2021)]),('AK_P',m[ak].assign(S=m.P)),('AK_I',m[ak].assign(G=m.I)),('AK_wet',m[ak].assign(B=m.B-m.wetlog,T=m['T']-m.wetlog))]+[('omit'+s,m[ak&(m.site!=s)]) for s in sorted(m[ak].site.unique())]:
    r=fit(v)
    r.pop('draw')
    assert np.allclose(np.subtract(*np.array(r['beta']).T[:2]),np.array(r['beta'])[:,2])
    out['sensitivity'][label]=r
    print(label,np.round(r['beta'][0],3),np.round(np.array(r['ci'])[:,0,:2].ravel(),3))
Path('alaska336.json').write_text(json.dumps(out,allow_nan=False)+'\n')

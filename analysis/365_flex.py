"""Archive-linked geometry screen. No force, local flow or field EI imputation."""
from pathlib import Path
exec(Path('analysis/364_fit.py').read_text().split('out={}\nfor name')[0])
P=Path('data/365')
Dg=pd.read_csv(P/'claws.csv',index_col=0).join(L)
scale=(Dg.bar_mm/Dg.bar_px/Dg.zoom).to_numpy()
def geom(j):
    a,b,c,d=j.transpose(1,0,2)
    u=b-a;v=c-a
    dist=lambda x:np.linalg.norm(x,axis=1)
    return np.column_stack([dist(c-d)*scale,2*abs(u[:,0]*v[:,1]-u[:,1]*v[:,0])/(dist(u)*dist(v)*dist(c-b)*scale)])
J=Dg.iloc[:,:8].to_numpy(float).reshape(-1,4,2)
rng=np.random.default_rng(365)
Q=np.quantile([geom(J+rng.uniform(-2,2,J.shape)) for i in range(2000)],[.025,.975],axis=0)
G=pd.DataFrame(np.hstack([geom(J),*Q]),index=Dg.index,columns=['gap_mm','curvature_per_mm','gap_lo','curve_lo','gap_hi','curve_hi'])
G.join(Dg.quality).to_csv('geometry365.csv',float_format='%.6f')
a=pd.read_csv(P/'paired.csv')
assert len(a)==86 and not a.duplicated(['day','plant','blade']).any()
y=np.log(a.EI.to_numpy())
out={'calibration':{'plants':a.plant.nunique()},'direct_events':0}
for cols in [['width'],['thickness'],['width','thickness']]:
    X=np.column_stack([np.ones(len(a)),np.log(a[cols])])
    yh=y.copy()
    for p in a.plant.unique():
        t=a.plant.to_numpy()==p
        yh[t]=X[t]@np.linalg.lstsq(X[~t],y[~t],rcond=None)[0]
    out['calibration']['+'.join(cols)]=dict(cvR2=1-((yh-y)**2).sum()/((y-y.mean())**2).sum(),coef=np.linalg.lstsq(X,y,rcond=None)[0].tolist())
# Spatial-only sensitivity with 2026 marine cells
out['spatial_only']={}
for name,Y,f,z in [('NEP',V,ne,False),('ZEN',mat,ze,True)]:
    for v in ['wave','flow']:
        out['spatial_only'][name+v]={k:model(Y,f,z,v,k,G.curvature_per_mm) for k in ['main','basin','no_noncap']}
w=pd.read_csv(P/'buoys.csv')
w=w[w.n>0].copy()
out['events']=w.groupby(w.site.str[:2]).size().to_dict()
dt=pd.read_csv(P/'key.csv',index_col=0).date
env=ne.copy()
env['date']=dt
env['length']=B.LongestBladeLengthMean
env['wave']=w.set_index(['site','date']).wave.reindex(pd.MultiIndex.from_frame(env[['site','date']])).to_numpy()
env=env[env.wave.notna()&env.length.gt(0)&env.width.gt(0)&env.d.gt(0)&env.m.ge(0)&env.epiphytes.ge(0)].copy()
env['cell']=env.site
env['p']=shr.gt(0).astype(float)
env['d']=np.log2(env.d)
env['e']=np.log1p(env.epiphytes/env.epiphytes[env.epiphytes>0].median())
env['m']=np.log1p(env.m)
env=env.dropna(subset=['p'])
def prep(Y,env,z,v):
    f=env.copy()
    f['x']=np.log2(f.width)+(3*np.log2(f.length) if v=='geometry' else 0)
    s=f.drop_duplicates(['site','date'])
    by=s.groupby('region').wave
    f['h']=(f.wave-f.region.map(by.mean()))/f.region.map(by.std())
    return f.dropna(subset=['h'])
# Keep only blocks surveyed on one day for within comparisons
env=env[env.groupby('block').date.transform('nunique').eq(1)]
out['dated']={}
for trait in ['curvature_per_mm','gap_mm']:
    for v in ['geometry','width']:
        out['dated'][trait+v]={k:model(V,env,False,v,k,G[trait]) for k in ['main','minimal','pair']}
        if v=="geometry":
            for mode in ["minimal","main"]:
                fit0=out["dated"][trait+v][mode]
                checks=[model(V,env[env.site!=s],False,v,mode,G[trait]) for s in sorted(set(env.site[env.region.isin(fit0["pools"])]))]
                for y0 in ["seen","share"]:
                    for k in ["within","between"]:
                        if k not in fit0[y0]:continue
                        r=[t[y0][k]["beta"] for t in checks if k in t[y0]]
                        if r:fit0[y0][k]["site_omission"]=[len(r),min(r),max(r)]
Path('flex365.json').write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=int))

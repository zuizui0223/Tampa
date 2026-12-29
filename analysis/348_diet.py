import pandas as pd,numpy as np,hashlib,urllib.request,json
from pathlib import Path
def get(repo,name,h):
    p=Path(name)
    if not p.exists():p.write_bytes(urllib.request.urlopen('https://raw.githubusercontent.com/'+repo+'/'+name,timeout=90).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return pd.read_csv(p,encoding='latin1')
repo='lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input'
d=get(repo,'EGWD_transect_data_v20230307_big_epi_with_BB_transect.csv','e3ede66706123fb51e27900dd1b8b255b6839b30c3cd54568e6f8ca6b9793e30')
b=get(repo,'combined_transect_survey_metrics.csv','ee8bd7c9612bd13a9d6ea230a7fb458a62691fdf209254764d5925d0084f2c91')
b['transect_unique_code']=b.Region+'.'+b.SiteCode+'.'+b.TidalHeight+b.Transect.astype(str)+'.'+b.Year.astype(str)
a=d.merge(b,on='transect_unique_code',validate='1:1')
assert (a.Region==a.region).all() and (a.year==a.Year).all()
a['site']=a.Region+'.'+a.SiteCode
a['S']=np.log2(a.BladeAreaMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
a['I']=-.5*np.log2(a.DensityShootsMean.where(a.DensityShootsMean>0))
gap=1000/np.sqrt(a.DensityShootsMean.where(a.DensityShootsMean>0))-a.LongestBladeWidthMean
a['G']=np.log2(gap.where(gap>0))
a['P']=np.log2(a.LongestBladeLengthMean*a.LongestBladeWidthMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
q=get('kskoehler10/Epifauna-group/feaa0d661a244987dc9a890685e6508856e17a7b','20230824_allepifauna_wide_macrophyte.csv','a7ba4e7f12bde168da74a81e61e3ac2fa5c970dfb33178aacffd395b29861264')
k='transect_unique_code'
full=q.copy()
full=full.drop_duplicates('quadrat_unique_code').copy()
full['AA']=full.filter(regex='^Aoroides ').sum(axis=1)
full['CC']=full.filter(regex='^Caprella ').sum(axis=1)
full['Q']=1
u=a.merge(full.groupby(k)[['AA','CC','Q']].sum(),on=k,validate='1:1')
u['block']=u.site_unique_code+u.TidalHeight
u=u[(u.LongestBladeWidthMean<=20)&u.G.notna()&u.S.notna()].copy()
u['delta']=np.log2((u.AA+.5)/(u.CC+.5))
u['logA']=np.log2((u.AA+.5)/u.Q)
u['present']=(u.AA>0).astype(float)
u['X']=np.log2(u.DensityShootsMean)
u['L']=np.log2(u.BladeAreaMean)
u['logC']=np.log2((u.CC+.5)/u.Q)
mass=full.groupby(k)[['Macroalgae.WetMass.g','Seagrass.WetMass.g']].mean()
u['M']=np.log2(1+u[k].map(mass.iloc[:,0]))
u['asinh']=np.arcsinh(u.AA/u.Q)/np.log(2)
from scipy.stats import t
bad=set(full.loc[full['Macroalgae.WetMass.g'].isna(),k])|set(q.loc[q.quadrat_unique_code.duplicated(False),k])
f=full[full[k].isin(u[k])].copy()
assert len(f)==982 and len(u)==498 and u.AA.sum()==3531
# Best & Stachowicz (2013), doi:10.1371/journal.pone.0057550, CC BY.
# S1 F and A read approximately, tube from Figs 3,5B. Last field is
# separate evidence about materials, not inferred from Ulva intake.
from itertools import product,combinations
traits={
'Ampithoe lacertosa':[13.0,1,17,'kelp_substrate'],
'Ampithoe valida':[2.6,1,9,'plant_material'],
'Caprella californica':[0,0,4,'no_tube'],
'Ischyrocerus anguipes':[0,1,1,'unknown'],
'Ericthonius brasiliensis':[0,1,2,'unknown'],
'Grandidierella japonica':[0,1,1,'mud_proxy'],
'Aoroides columbiae':[0.5,1,1.5,'unknown'],
'Allorchestes angusta':[1.5,0,1,'no_tube'],
'Pontogeneia rostrata':[0,0,1,'no_tube'],
'Caprella mutica':[0.15,0,3.5,'no_tube'],
'Protohyale frequens':[0.7,0,4,'no_tube']}
T=pd.DataFrame.from_dict(traits,orient='index',columns=['rate','tube','mass','material'])
T['food']=(T.rate>0).astype(int)
T['continuous']=np.log2(1+T.rate)
T['size']=np.log2(T.mass)
T['plant']=(T.material.isin(['plant_material','kelp_substrate'])).astype(int)
sp=list(T.index)
assert not f[sp].isna().any().any()
audit=f.groupby('region')[sp].sum().astype(int)
keep=list(audit.columns[audit.sum()>=20])
assert len(keep)==9
z=f[~f[k].isin(bad)].dropna(subset=['Seagrass.WetMass.g','Macroalgae.WetMass.g']).copy()
z=z[z.groupby(k)[k].transform('size')==2].copy()
z['site']=z[k].map(u.set_index(k).site)
z['block']=z[k]
z['M']=np.log2(1+z['Macroalgae.WetMass.g'])
z['L']=np.log2(1+z['Seagrass.WetMass.g'])
assert len(z)==962
u['effort']=np.log2(u.Q)
for s in sp:u[s]=u[k].map(f.groupby(k)[s].sum())
def slopes(mode='pair',omit=None):
    a=u if mode=='transect' else z
    cols=['M','L','X','effort'] if mode=='transect' else ['M','L']
    rows=[]
    for reg,group in a.groupby('region'):
        d=group[group.site!=omit].copy()
        y=d[sp].values
        d[sp]=np.log2((y+.5)/d.Q.values[:,None])
        if mode=='asinh':d[sp]=np.arcsinh(y)/np.log(2)
        if mode=='presence':d[sp]=(y>0).astype(float)
        h=d[cols+sp]-d.groupby('block')[cols+sp].transform('mean')
        b=np.linalg.lstsq(h[cols].values,h[sp].values,rcond=None)[0][0]
        for j,s in enumerate(sp):
            if group[s].sum()>0:
                rows.append([reg,s,int(group[s].sum()),int((group[s]>0).sum()),b[j]])
    return pd.DataFrame(rows,columns=['region','species','n','occ','b'])
def fit(d,terms,table=T,equal=True):
    # Partial out region intercepts, total weight 1 per species.
    a=table.loc[d.species,terms].to_numpy(float)
    reg=pd.get_dummies(d.region,dtype=float).values
    w=(1/np.sqrt(d.groupby('species').b.transform('size').values)) if equal else np.ones(len(d))
    x=np.column_stack([reg,a])*w[:,None]
    y=d.b.values*w
    if np.linalg.matrix_rank(x)<x.shape[1]:return None
    b=np.linalg.lstsq(x,y,rcond=None)[0]
    rss=((y-x@b)**2).sum()
    delta=[]
    for j in range(len(terms)):
        xx=np.delete(x,reg.shape[1]+j,axis=1)
        r=((y-xx@np.linalg.lstsq(xx,y,rcond=None)[0])**2).sum()
        delta.append(float(1-rss/r))
    return dict(terms=terms,beta=b[-len(terms):].tolist(),partial_R2=delta,species=d.species.nunique(),cells=len(d),regions=d.region.nunique())
# Best & Stachowicz 2013, S1 panels D-K. Rounded graphical readings.
from itertools import permutations
from scipy.stats import spearmanr
assert keep==sp[:9]
cols=['eel','det','epi','Cwinter','Csummer','Nwinter','Nsummer']
readings=[
[1.2,3.9,9.6,-11.0,-12.8,12.7,8.8],
[2.1,1.7,1.7,-12.0,-14.7,12.8,11.7],
[0,0,1.2,-8.7,-12.7,11.0,7.5],
[0,0,.5,-11.2,-14.4,11.0,9.7],
[0,0,0,-12.7,-12.3,9.8,8.8],
[0,1,2.4,-11.0,-8.8,12.7,11.4],
[0,0,.8,-11.4,-13.9,11.2,9.7],
[.5,1,2,-12.6,-13.3,13.4,12.2],
[0,0,1,-7.8,-11.1,12.2,9.8]]
T=T.loc[keep].copy()
T[cols]=readings
foods=['rate','eel','det','epi']
def enrich(t,rank=False):
    t=t.copy()
    a=t[foods].rank() if rank else np.log1p(t[foods])
    a=(a-a.mean())/a.std()
    t[['U','E','D','P']]=a
    t['other']=a.iloc[:,1:].mean(axis=1)
    t['general']=a.mean(axis=1)
    t['specific']=t.U-t.other
    t['breadth']=(t[foods]>0).sum(axis=1)
    t['Cmean']=(t.Csummer+t.Cwinter)/2
    t['Nmean']=(t.Nsummer+t.Nwinter)/2
    return t
T=enrich(T)
def panel(mode):
    x=slopes(mode)
    return x[x.species.isin(keep)].copy()
d=panel('pair')
assert len(d)==28
terms=['specific','general','tube']
def compare(x,table=T):
    return {'contrast':fit(x,terms,table),'joint':fit(x,['U','other','tube'],table),
            'single':{a:fit(x,[a,'tube'],table) for a in ['U','E','D','P','general','breadth']}}
res={mode:compare(panel(mode)) for mode in ['pair','transect','asinh','presence']}
res['BB']=compare(d[d.region=='BB'])
res['outside']=compare(d[d.region!='BB'])
res['frequent']=compare(d[d.occ>=5])
res['ranks']=compare(d,enrich(T,True))
res['size']=fit(d,terms+['size'],T)
res['independent']=fit(d,['U','E','D','P','tube'],T)
for key,label in [('species',d.species),('region',d.region),('genus',d.species.str.split().str[0])]:
    res['drop_'+key]={s:fit(d[label!=s],terms,T) for s in sorted(label.unique())}
# Shuffle whole dietary profiles within builders and nonbuilders.
# Marginal partial R2 after tube + region. Exact max across four foods.
w=1/np.sqrt(d.groupby('species').b.transform('size').values)
Z=np.column_stack([pd.get_dummies(d.region,dtype=float).values,T.loc[d.species,'tube'].values])*w[:,None]
R=np.eye(len(d))-Z@np.linalg.pinv(Z)
y=R@(d.b.values*w)
ix=T.index.get_indexer(d.species)
a=T[['U','E','D','P','general','specific']].values
def scores(values):
    x=R@(values[ix]*w[:,None])
    return (x.T@y)**2/((x*x).sum(axis=0)*(y@y))
obs=scores(a)
part=[np.flatnonzero(T.tube.values==v) for v in (0,1)]
null=[]
for p0,p1 in product(*[permutations(i) for i in part]):
    perm=np.arange(len(T))
    perm[part[0]]=p0
    perm[part[1]]=p1
    null.append(scores(a[perm]))
null=np.array(null)
assert len(null)==4320
tests=dict(n=len(null),order=['U','E','D','P','general','specific'],partial=obs.tolist(),p=(null>=obs-1e-10).mean(axis=0).tolist(),max4_p=(null[:,:4].max(axis=1)[:,None]>=obs[:4]-1e-10).mean(axis=0).tolist())
# Meadow deletion, preserving the set of recorded species per region.
jack=[]
for site in sorted(z.site.unique()):
    h=slopes(omit=site)
    jack.append(fit(h[h.species.isin(keep)],terms,T)['beta'])
width=t.ppf(.975,len(jack)-1)*np.std(jack,axis=0)*np.sqrt(len(jack)-1)
b=np.array(res['pair']['contrast']['beta'])
res['pair']['interval']=[(b-width).tolist(),(b+width).tolist()]
# Bodega-only trait concordance, no mixing proportions inferred.
T['BB_slope']=d[d.region=='BB'].set_index('species').b
iso={c:{v:float(spearmanr(T[c],T[v]).statistic) for v in ['U','specific','general','BB_slope']} for c in cols[3:]+['Cmean','Nmean']}
#CV
# Hold out all regions of a species and score within recorded range.
def cv(data):
    errors={}
    for terms0 in [['tube'],['tube','general'],['tube','U'],['tube','general','specific'],['tube','P']]:
        a=terms0
        x=np.column_stack([pd.get_dummies(data.region,dtype=float).values,T.loc[data.species,a].values])
        w=1/np.sqrt(data.groupby('species').b.transform('size').values)
        by={}
        for s in data.species.unique():
            test=(data.species==s).values
            train=~test
            assert set(data.region[test])<=set(data.region[train])
            b=np.linalg.lstsq(x[train]*w[train,None],data.b.values[train]*w[train],rcond=None)[0]
            by[s]=np.mean((data.b.values[test]-x[test]@b)**2)
        errors['_'.join(a)]=dict(rmse=np.sqrt(np.mean(list(by.values()))),squared=by)
    return errors
checks={m:cv(panel(m)) for m in ['pair','transect']}
out=dict(cv=checks,data=T.to_dict('index'),models=res,tests=tests,iso=iso)
Path('diet348.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')

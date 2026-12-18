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
q=q[q.region=='AK'].copy()
assert q.quadrat_unique_code.is_unique
taxa=['Ampithoe lacertosa','Ampithoe sp.','Anisogammarus pugettensis','Aoroides sp.','Calliopius sp.','Caprella californica','Caprella laeviuscula','Heterophoxus sp.','Monocorophium acherusicum','Monocorophium sp.','Paracalliopiella sp.','Photis brevipes','Pontogeneia rostrata','Pontogeneia sp.']
assert (q[taxa].sum(1)==q.amphipod_abundance_all).all()
q['N']=q.amphipod_abundance_all
q['B']=q.amphipod_abundance_large
q['T']=q.N-q.B
q['Q']=1
cols=taxa+['N','B','T','Q','macrophyte_wet_mass_g','ampithoid_abundance_all','ampithoid_abundance_large']
v=a.merge(q.groupby(k)[cols].sum(),on=k,validate='1:1')
assert len(v)==72
v['block']=v.site_unique_code+v.TidalHeight
v['small']=np.log2((v['T']+.5)/v.Q)
v['big']=np.log2((v.B+.5)/v.Q)
v['ratio']=v.small-v.big
v['fraction']=v['T']/v.N
v['E']=np.log2(v.EpiphytePerAreaMean)
v['D']=np.log2(v.EpiphyteDryMassMean)
v['H']=np.log2(v.LongestBladeLengthMean)
v['C']=v.PercentSeagrassMean
v['V']=np.log2(v.DensityShootsSd/v.DensityShootsMean)
v['W']=np.log2(v.macrophyte_wet_mass_g/v.Q)
v['A']=v['Aoroides sp.']/v.N
v['K']=v['Caprella laeviuscula']/v.N
v['M']=(v['Monocorophium sp.']+v['Monocorophium acherusicum'])/v.N
v['R']=v['Paracalliopiella sp.']/v.N
v['noamp']=np.log2((v['T']-v.ampithoid_abundance_all+v.ampithoid_abundance_large+.5)/(v.B-v.ampithoid_abundance_large+.5))
print(v.groupby('year')[['N','T','B','Q']].sum(),v.N.min(),v[v.N==0][k].tolist())
out={}
def fit(df,y,terms):
    cols=list(terms)+[y]
    u=df.dropna(subset=cols)
    u=u[u.groupby('block').site.transform('size')>=2]
    z=u[cols]-u.groupby('block')[cols].transform('mean')
    def stat(g):
        x=g.values
        return x[:,:-1].T@x
    def solve(t):return (np.linalg.pinv(t[...,:-1])@t[...,[-1]])[...,0]
    t=np.stack([stat(g) for _,g in z.groupby(u.site)])
    n=len(t)
    draw=np.random.default_rng(337).integers(n,size=(9999,n))
    beta=solve(t.sum(0))
    ci=np.percentile(solve(t[draw].sum(1)),[2.5,97.5],axis=0).T
    loo=solve(t.sum(0)-t)
    pred=[]
    for j,site in enumerate(sorted(u.site.unique())):
        g=z[u.site==site].values
        pred.extend(g[:,-1]-g[:,:-1]@loo[j])
    return dict(n=len(u),beta=beta.tolist(),ci=ci.tolist(),omit=loo[:,0].tolist(),rmse=float(np.mean(np.square(pred))**.5))
for y in ['small','big','ratio','fraction','noamp','E','A','K','M','R']:
    sub=v if y not in ['ratio','noamp'] else v[v.N>0]
    tests=['SG','SGW','SGE','SGD','SGHCV','SGAKMR','SGWEHCV','PG','SI'] if y in ['small','big','ratio','fraction'] else ['SG']
    out[y]={s:fit(sub,y,s) for s in tests}
    out[y].update({str(yr):fit(sub[sub.year==yr],y,'SG') for yr in (2019,2021)})
    for s,r in out[y].items():
        if y in ['small','fraction'] or s=='SG':print(y,s,np.round(r['beta'],2),np.round(r['ci'][0],2),round(r['rmse'],3))
# Feasible abundance allocations given only count margins
def turnover(u):
    u=u[u.N>0].copy()
    u=u[u.groupby('block').site.transform('size')>=2]
    def center(x):return x-x.groupby(u.block).transform('mean')
    mat=center(u[['S','G']]).values
    row=np.linalg.pinv(mat)[0]
    mix=u[taxa].div(u.N,axis=0)
    slopes=row@mix.values
    target=row@u.fraction.values
    print('observed',target,'max',slopes.clip(0).sum())
    ans=dict(observed=target,maximum=slopes.clip(0).sum(),slopes=dict(zip(taxa,slopes)))
    return ans
out['composition']={str(y):turnover(x) for y,x in [('all',v),*list(v.groupby('year'))]}
print(q.groupby('year')[taxa].sum().T)
for t in taxa:
    if q[t].sum()<100:continue
    lower=np.maximum(0,q[t]-q.B)
    upper=np.minimum(q[t],q['T'])
    pure=q[(q[t]>0)&(q[t]==q.N)]
    print(t,lower.sum(),upper.sum(),len(pure),pure['T'].sum(),pure.N.sum())
    out[t]=dict(total=int(q[t].sum()),small_range=[int(lower.sum()),int(upper.sum())],pure_quadrats=len(pure),pure_small=int(pure['T'].sum()),pure_total=int(pure.N.sum()))
v['L']=np.log2(v.BladeAreaMean)
v['density']=np.log2(v.DensityShootsMean)
v['massrate']=v.small-v.W
for y in ['small','fraction','massrate']:
    out[y]=out.get(y,{})
    for s in ['SG','LX','S','G','SGH','SGC','SGV','SGA']:
        v['X']=v.density
        o=out[y][s]=fit(v,y,s)
        print(y,s,np.round(o['beta'],2),np.round(o['ci'],2).flatten(),round(o['rmse'],3))
# Exact extrema for the composition component: fixed pooled small share per taxon.
# In each quadrat the total number of small animals is known, taxon identity is not.
def bounds(groups,omit=None,terms='SG'):
    u=v[(v.N>0)&(v.site!=omit)].copy()
    u=u[u.groupby('block').site.transform('size')>=2]
    x=u[list(terms)]
    weight=np.linalg.pinv((x-x.groupby(u.block).transform('mean')).values)[0]
    target=weight@u.fraction.values
    u['wt']=weight
    l=r=0.
    for _,g in u.groupby(groups):
        w=q[q[k].isin(g[k])]
        mat=w[taxa].to_numpy()
        b=(g.wt.to_numpy()@g[taxa].div(g.N,axis=0).values)/np.maximum(mat.sum(0),1)
        def allocate(order):
            c=mat[:,order]
            before=np.cumsum(c,axis=1)-c
            assigned=np.clip(w['T'].to_numpy()[:,None]-before,0,c)
            assert np.all(assigned.sum(1)==w['T'])
            return assigned.sum(0)@b[order]
        l+=allocate(np.argsort(b))
        r+=allocate(np.argsort(-b))
    return dict(target=target,mix=[l,r],residual=[target-r,target-l])
v['pool']='AK'
out['bounds']={g:bounds(g) for g in ['pool','year','site_unique_code','block']}
print(out['bounds'])
print('group n',out['fraction']['SG']['n'])
out['bounds_checks']={s:bounds('pool',omit=s) for s in sorted(v.site.unique())}
out['bounds_terms']={s:bounds('pool',terms=s) for s in ['LX','SGW','PG']}
print(out['bounds_checks'],out['bounds_terms'])
out['sample']={str(yr):dict(n=len(x),quadrats=int(x.Q.sum()),total=int(x.N.sum()),small=int(x['T'].sum()),large=int(x.B.sum())) for yr,x in v.groupby('year')}
out['records']=json.loads(v[[k,'N','T','B','Q','S','G','H','E','C','V','W','fraction','small','big']].to_json(orient='records'))
for y in ['small','fraction']:
    out[y]['SGEAKMR']=fit(v,y,'SGEAKMR')
    print(y,out[y]['SGE'],out[y]['SGEAKMR']['beta'][0])
v['present']=(v['T']>0).astype(float)
v['positive']=np.log2(v['T'].where(v['T']>0)/v.Q)
v['positive_mass']=v.positive-v.W
v['asinh']=np.arcsinh(v['T']/v.Q)/np.log(2)
out['occurrence']={s:fit(v,s,'SG') for s in ['present','positive','positive_mass','asinh']}
out['detected']=int(v.present.sum())
print(out['detected'],out['occurrence'])
Path('pathways337.json').write_text(json.dumps(out,allow_nan=False)+'\n')

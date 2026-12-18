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
v['L']=np.log2(v.BladeAreaMean)
v['X']=np.log2(v.DensityShootsMean)
v['W']=np.log2(v.macrophyte_wet_mass_g/v.Q)
v['fraction']=v['T']/v.N
amp=q.ampithoid_abundance_all
assert (amp==q['Ampithoe sp.']+q['Ampithoe lacertosa']).all()
ampT=amp-q.ampithoid_abundance_large
groups=dict(tube=['Ampithoe','Monocorophium'],grip=['Caprella'],swim=['Calliopius','Pontogeneia'],ambiguous=['Aoroides'],tubePlus=['Ampithoe','Monocorophium','Aoroides'],otherMobile=['Calliopius','Pontogeneia','Paracalliopiella'],namedTube=['Ampithoe lacertosa','Monocorophium acherusicum'],rest=['Paracalliopiella','Heterophoxus','Photis','Anisogammarus'])
for g in ['Monocorophium','Ampithoe','Paracalliopiella','Caprella laeviuscula']:groups[g]=[g]
sel=v[v.N>0].copy()
sel=sel[sel.groupby('block').site.transform('size')>=2]
def weights(u):
    x=u[['S','G']]
    return np.linalg.pinv((x-x.groupby(u.block).transform('mean')).values)[0]
w=weights(sel)
target=w@sel.fraction
assert np.isclose(target,.2044915757172511)
def bounds(names):
    # Use the observed Ampithoe margin when a group includes all or none of it.
    hits=[t for t in taxa if t in names or t.split()[0] in names]
    j=q[hits].sum(axis=1)
    fixed=ampT if 'Ampithoe' in names else 0
    free=j-(amp if 'Ampithoe' in names else 0)
    if 'Ampithoe lacertosa' in names:
        low=np.maximum(0,j-q.B)
        high=np.minimum(j,q['T'])
    else:
        low=fixed+np.maximum(0,q['T']-ampT-(q.N-amp-free))
        high=fixed+np.minimum(free,q['T']-ampT)
    assert (low<=high).all()
    r=np.stack([s.groupby(q[k]).sum().loc[sel[k]].values/sel.N.values*w for s in (low,high)])
    return hits,[int(low.sum()),int(high.sum())],[float(r.min(0).sum()),float(r.max(0).sum())]
for label,names in groups.items():
    hits,small,contribution=bounds(names)
    v[label]=v[hits].sum(axis=1)
    v['share']=v[label]/v.N
    v['count']=np.log2((v[label]+.5)/v.Q)
    o=out[label]=dict(taxa=hits,total=int(v[label].sum()),occupied=int((v[label]>0).sum()),small=small,contribution=contribution,share=fit(v,'share','SG'),count=fit(v,'count','SG'))
    print(label,o['total'],o['occupied'],small,np.round(contribution,3),[(round(o[t]['beta'][0],3),np.round(o[t]['ci'][0],3).tolist()) for t in ['share','count']])
out['contrasts']={}
for label in ['tube','tubePlus','ambiguous','Monocorophium','Ampithoe','swim','otherMobile','namedTube']:
    v['delta']=np.log2((v[label]+.5)/(v.grip+.5))
    v['diff']=(v[label]-v.grip)/v.N
    r=out['contrasts'][label]={s:fit(v,'delta',s) for s in ['SG','SGW','LX','PG']}
    r['share']=fit(v,'diff','SG')
    for y in [2019,2021]:r[str(y)]=fit(v[v.year==y],'delta','SG')
    print(label,np.round(r['SG']['beta'],3),np.round(r['SG']['ci'][0],3),np.round([r[t]['beta'][0] for t in ['2019','2021','share']],3))
out['target']=target
out['transfer']={}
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
u['positive']=np.log2(u.AA.where(u.AA>0)/u.Q)
u['frac']=u.AA/(u.AA+u.CC)
u['X']=np.log2(u.DensityShootsMean)
u['L']=np.log2(u.BladeAreaMean)
for reg,x in [*list(u.groupby('Region')),('outside',u[u.Region!='AK']),('outside_noBB',u[~u.Region.isin(['AK','BB'])])]:
    d=out['transfer'][reg]={key:fit(x,key,'SG') for key in ['delta','logA','present','frac'] if (x[key].dropna().size>2)}
    if reg=='AK':
        d['positive']=fit(x,'positive','SG')
        for pc in [.1,1]:
            d[str(pc)]=fit(x.assign(delta=np.log2((x.AA+pc)/(x.CC+pc))),'delta','SG')
        d['both']=fit(x[(x.AA>0)&(x.CC>0)],'delta','SG')
    print(reg,d['delta']['n'],np.round(d['delta']['beta'],3),np.round(d['delta']['ci'][0],3))
assert np.isclose(out['transfer']['AK']['delta']['beta'][0],out['contrasts']['ambiguous']['SG']['beta'][0])
def betas(x,cols,seed):
    x=x[x.groupby('block').site.transform('size')>=2]
    z=x[cols]-x.groupby('block')[cols].transform('mean')
    t=np.stack([g.values[:,:-1].T@g.values for _,g in z.groupby(x.site)])
    rng=np.random.default_rng(seed)
    draws=t[rng.integers(len(t),size=(9999,len(t)))].sum(1)
    return (np.linalg.pinv(draws[:,:,:-1])@draws[:,:,[-1]])[:,0,0]
out['AK_minus_others']={}
for terms in ['SG','LX','PG']:
    keys=list(terms)+['delta']
    draws=betas(u[u.Region=='AK'],keys,338)-betas(u[u.Region!='AK'],keys,339)
    diff=fit(u[u.Region=='AK'],'delta',terms)['beta'][0]-fit(u[u.Region!='AK'],'delta',terms)['beta'][0]
    out['AK_minus_others'][terms]=[diff,*np.percentile(draws,[2.5,97.5])]
print(out['AK_minus_others'])
Path('habit338.json').write_text(json.dumps(out,allow_nan=False)+'\n')

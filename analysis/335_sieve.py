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
a['stratum']=a.site_unique_code+'.'+a.TidalHeight
a['total']=a.epifauna_per_g_transect_all
a['big']=a.epifauna_per_g_transect_large
a['small']=a.total-a.big
assert (a.small>=0).all()
a['share']=a.big/a.total
a['positive']=a.small>0
a['coverage']=a.groupby('site_unique_code').positive.transform('mean')
a['S']=np.log2(a.BladeAreaMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
a['I']=-.5*np.log2(a.DensityShootsMean.where(a.DensityShootsMean>0))
gap=1000/np.sqrt(a.DensityShootsMean.where(a.DensityShootsMean>0))-a.LongestBladeWidthMean
a['G']=np.log2(gap.where(gap>0))
a['P']=np.log2(a.LongestBladeLengthMean*a.LongestBladeWidthMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
a['logratio']=np.log2(a.big.where(a.big>0)/a.small.where(a.small>0))
for k in ['big','small']:a['log'+k]=np.log2(a[k].where(a.logratio.notna()))
print(len(a),a.site.nunique(),a.site_unique_code.nunique(),a.coverage.value_counts(),a.loc[a.LongestBladeWidthMean>20,'transect_unique_code'])
def fit(df,y='share',terms='SI',fe='stratum'):
    cols=list(terms)+[y]
    v=df.dropna(subset=cols).copy()
    v=v[v.groupby(fe).site.transform('size')>1]
    z=v[cols]-v.groupby(fe)[cols].transform('mean')
    def stat(g):
        x=g.to_numpy()
        return x[:,:-1].T@x
    def solve(t):return np.linalg.pinv(t[...,:-1])@t[...,[-1]]
    t=np.array([stat(g) for _,g in z.groupby(v.site)])
    n=len(t)
    draws=np.random.default_rng(335).integers(n,size=(9999,n))
    beta=solve(t.sum(0))[:,0]
    ci=np.percentile(solve(t[draws].sum(1))[:,:,0],[2.5,97.5],axis=0).T
    loo={k:solve(stat(z[v.Region!=k]))[:,0].tolist() for k in sorted(v.Region.unique())}
    print(y,terms,fe,len(v),n,np.round(beta,4),np.round(ci.ravel(),4))
    return dict(n=len(v),sites=n,groups=v[fe].nunique(),beta=beta.tolist(),ci=ci.tolist(),omit=loo)
base=a[a.coverage>0]
out={}
for key,v in [('any',base),('majority',a[a.coverage>=.5]),('complete',a[a.coverage==1]),('AK_SD_OR',a[a.Region.isin(['AK','SD','OR'])])]:
    print(key)
    out[key]=[fit(v),fit(v[v.LongestBladeWidthMean<=20],terms='SG'),fit(v,fe='site_unique_code'),fit(v,'logratio')]
out['components']=[fit(base,'logbig'),fit(base,'logsmall'),fit(base[base.LongestBladeWidthMean<=20],terms='PG')]
out['audit']=dict(matched=len(a),sites=a.site.nunique(),siteyears=a.site_unique_code.nunique(),excluded_zero=int((a.coverage==0).sum()),excluded_zero_years=a[a.coverage==0].site_unique_code.nunique(),retained_zero_total=int((base.total==0).sum()),retained_no_surface=int(base.S.isna().sum()))
print(out['audit'])
out['rows']=json.loads(a[['transect_unique_code','total','small','big','coverage','share','S','I','G']].to_json(orient='records'))
# Complementary ZEN plot check, average mass per individual
f=get('mawhal/ZEN_geography/9a6b6ee7ce3b3fd8c9243ae65271b2057556f5e4/data/input','Duffy_et_al_2022_main_data.csv','86febb92451922d016952c82a0261ddbc24ed52702fd2159ce18357f8e7b6f97')
f['site']=f['Site.Code']
f['Region']=f.Ocean
f['stratum']=f.Site
den=f['Shoots.Zmarina.per.m2']
width=f['Mean.Sheath.Width.cm.']
f['S']=np.log2(den*width*f['Mean.Longest.Leaft.Length.cm.'])
f['G']=np.log2(1000/np.sqrt(den)-10*width)
f['M']=np.log2(f['Mean.Above.Zmarina.g'])
f['I']=-.5*np.log2(den)
for group in ['epifauna','mesograzer']:
    mass=f[group+'.total.plot.biomass.mg']
    n=f[group+'.total.plot.abund']
    f['mass']=np.log2(mass.where(mass>0)/n.where(n>0))
    out[group]=[fit(f,'mass','MSG'),fit(f[n>=10],'mass','MSG'),fit(f,'mass','MSI')]

q=get('kskoehler10/Epifauna-group/feaa0d661a244987dc9a890685e6508856e17a7b','20230824_allepifauna_wide_macrophyte.csv','a7ba4e7f12bde168da74a81e61e3ac2fa5c970dfb33178aacffd395b29861264')
k='transect_unique_code'
uid='quadrat_unique_code'
for c,y in [('epifauna_abundance_total','total'),('epifauna_abundance_large','big')]:
    w=(q[c]/q.macrophyte_wet_mass_g).groupby(q[k]).mean()
    assert np.allclose(w.loc[a[k]],a[y],rtol=0,atol=1e-7)
assert q.groupby(uid)[['epifauna_abundance_total','epifauna_abundance_large']].nunique().max().max()==1
q=q.drop_duplicates(uid)
assert (q.epifauna_abundance_total>=q.epifauna_abundance_large).all()
zq=q.groupby(k).agg(N=('epifauna_abundance_total','sum'),L=('epifauna_abundance_large','sum'),quadrats=(uid,'size'),wet=('macrophyte_wet_mass_g','sum'))
h=base.merge(zq,on=k,validate='1:1')
h['T']=h.N-h.L
h['frac']=h.L/h.N
h['ratio']=np.log2((h.L+.5)/(h['T']+.5))
h['largeN']=np.log2((h.L+.5)/h.quadrats)
h['smallN']=np.log2((h['T']+.5)/h.quadrats)
h['wetlog']=np.log2(h.wet/h.quadrats)
h['Z']=np.log2((h.L+1)/(h['T']+1))
h=h.dropna(subset=['frac','S','I','G'])
h=h[h.groupby('stratum').site.transform('size')>1]
out['sample']={col:int(h[col].sum()) for col in ['N','L','T','quadrats']}
out['sample'].update(siteyears=h.site_unique_code.nunique(),regions=h.Region.nunique())
print(out['sample'])
out['raw']={key:fit(h,key,'SG') for key in ['frac','ratio','largeN','smallN','Z']}
assert np.allclose(np.subtract(out['raw']['largeN']['beta'],out['raw']['smallN']['beta']),out['raw']['ratio']['beta'])
out['controls']=[fit(h.assign(W=h.wetlog),'ratio','SGW'),fit(h,'ratio','SI'),fit(h[h.coverage==1],'ratio','SG'),fit(h[h.quadrats==2],'ratio','SG'),fit(h[h.Region.isin(['AK','OR','SD'])],'ratio','SG'),fit(h,'ratio','PG')]
out.pop('rows')
out['raw_totals']=json.loads(h[[k,'quadrats','L','T','S','G']].to_json(orient='records'))
out['taxa']={}
matched=h.copy()
for taxon in ['crustacea','mollusca','amphipod','isopod','gastropod']:
    x=q.groupby(k)[[taxon+'_abundance_all',taxon+'_abundance_large']].sum()
    x.columns=['all_n','big_n']
    sub=h.merge(x,on=k)
    assert (sub.all_n>=sub.big_n).all()
    sub=sub[sub.all_n>0].copy()
    sub['ratio']=np.log2((sub.big_n+.5)/(sub.all_n-sub.big_n+.5))
    matched=matched.merge(sub[[k,"ratio"]].rename(columns={"ratio":taxon}),on=k,how="left")
    print(taxon)
    out['taxa'][taxon]=fit(sub,'ratio','SG')
out['contrast']={}
for taxon in ['amphipod','gastropod']:
    matched['delta']=matched.isopod-matched[taxon]
    out['contrast'][taxon]=fit(matched,'delta','SG')
    out['contrast'][taxon+'_checks']=[fit(matched[matched.coverage==1],'delta','SG'),fit(matched,'delta','PG'),fit(matched,'delta','SI')]
Path('sieve335.json').write_text(json.dumps(out,allow_nan=False)+'\n')

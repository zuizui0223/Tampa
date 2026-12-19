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
u['positive']=np.log2(u.AA.where(u.AA>0)/u.Q)
u['frac']=u.AA/(u.AA+u.CC)
u['X']=np.log2(u.DensityShootsMean)
u['L']=np.log2(u.BladeAreaMean)
u['logC']=np.log2((u.CC+.5)/u.Q)
u['E']=np.log2(u.EpiphytePerAreaMean.where(u.EpiphytePerAreaMean>0))
u['D']=np.log2(u.EpiphyteDryMassMean.where(u.EpiphyteDryMassMean>0))
u['H']=np.log2(u.LongestBladeLengthMean)
u['C']=u.PercentSeagrassMean
u['V']=np.log2(u.DensityShootsSd.where(u.DensityShootsSd>0)/u.DensityShootsMean)
mass=full.groupby(k)[['Macroalgae.WetMass.g','Seagrass.WetMass.g']].mean()
u['M']=np.log2(1+u[k].map(mass.iloc[:,0]))
u['W']=np.log2(u[k].map(mass.iloc[:,1]).replace(0,np.nan))
t=get(repo,'monthly_mean_temps_mur_g1sst_9y_sites.csv','6df4a3fd1b15d24dc6bd2f747660d0d101414f2b81d46aefe2441fac5f51db25')
t=t[t.Month.str.endswith('-06-01')].copy()
t['site_unique_code']=t.Region+'.'+t.Site+'.'+t.Month.str[:4]
u=u.merge(t[['site_unique_code','MonthlyMeanTemp']],on='site_unique_code',how='left',validate='m:1')
u['T']=u.MonthlyMeanTemp
# Compare within meadow, year, tidal band
def keep(x):
    return x[x.groupby('block').site.transform('size')>=2].copy()
def fit(x,y,terms,boots=9999):
    labels=list(terms)+[y]
    z=keep(x.dropna(subset=labels))
    centered=z[labels]-z.groupby('block')[labels].transform('mean')
    def stat(g):
        x=g.values
        return x[:,:-1].T@x
    def solve(t):return (np.linalg.pinv(t[...,:-1])@t[...,[-1]])[...,0]
    sites=sorted(z.site.unique())
    t=np.stack([stat(g) for _,g in centered.groupby(z.site)])
    n=len(t)
    beta=solve(t.sum(0))
    loo=solve(t.sum(0)-t)
    err=[]
    for j,site in enumerate(sites):
        g=centered[z.site==site].values
        err.extend(g[:,-1]-g[:,:-1]@loo[j])
    r=dict(n=len(z),sites=n,terms=terms,b=beta.tolist(),omit=loo[:,0].tolist(),rmse=np.mean(np.square(err))**.5)
    if boots:
        draws=np.random.default_rng(339).integers(n,size=(boots,n))
        ci=np.percentile(solve(t[draws].sum(1)),[2.5,97.5],axis=0).T
        r['ci']=ci.tolist()
    return r
out={}
for reg in ['AK','BB']:
    v=keep(u[u.Region==reg])
    assert v[list('SGEMHCVW')].notna().all().all()
    r=out[reg]=dict(n=len(v),A=int(v.AA.sum()),C=int(v.CC.sum()),positive=int(v.present.sum()))
    for y in ['logA','logC','delta','present','positive']:
        r[y]={s:fit(v,y,s) for s in (['SG','LX','SGE','SGD','SGM','SGW','SGHCV','SGEMHCV','SGEMHCVW','PG','SGH','SGC','SGV'] if y=='logA' else ['SG','LX','SGEMHCV'])}
        for s,o in r[y].items():
            if y=='logA' or s=='SG':print(reg,y,s,o['n'],np.round(o['b'],3),np.round(o['ci'][0],3),round(100*(1-o['rmse']/r[y]['SG']['rmse']),2))
    r['year']={str(yr):fit(sub,'logA','SG') for yr,sub in v.groupby('year')}
    r['controls']={j:fit(v,j,'SG') for j in 'MEHCVW'}
    print('years',[(yr,round(x['b'][0],2)) for yr,x in r['year'].items()])
    print('check',r['logA']['SG'])
    assert np.allclose(np.subtract(r['logA']['SG']['b'],r['logC']['SG']['b']),r['delta']['SG']['b'])
# Matched quadrat contrasts within a single transect
for reg in ['AK','BB']:
    r=out[reg]
    z=full[full[k].isin(u[u.Region==reg][k])].copy()
    z['block']=z[k]
    z['site']=z.region+'.'+z[k].str.split('.').str[1]
    z['M']=np.log2(1+z['Macroalgae.WetMass.g'])
    z['W']=np.log2(1+z['Seagrass.WetMass.g'])
    z['y']=np.log2(z.AA+.5)
    z['P']=(z.AA>0).astype(float)
    dup=q[q.duplicated('quadrat_unique_code',False)][k].unique()
    v=u[u.Region==reg].copy()
    r['pairs']={y:fit(z,y,'MW') for y in ['y','P']}
    r['pairs_clean']=fit(z[~z[k].isin(dup)],'y','MW')
    r['tests']={s:fit(v,'logA',s) for s in ['LXM','LXH','LXEMHCV','LXEMHCVW','SGMW','SGEM','S','G','X','L']}
    r['nodup']=fit(v[~v[k].isin(dup)],'logA','SGM')
    r['remove_year']={str(y):fit(v[v.year!=y],'logA','SGM') for y in v.year.unique()}
    for j in ['AA','CC']:
        r[j+'_species']=z.filter(regex='^'+('Aoroides ' if j=='AA' else 'Caprella ')).sum().astype(int).to_dict()
    print(reg,r['AA_species'],r['CC_species'])
    print('pairs',r['pairs']['y'])
    for s in ['LXM','LXH','SGMW','SGM','SGH','SGE','S','X','L']:
        o=r['tests'].get(s,r['logA'].get(s))
        print(s,np.round(o['b'],3),np.round(o['ci'][-1],3),round(o['rmse'],3))
    print('adjust',[(y,np.round(x['b'],2)) for y,x in r['remove_year'].items()])
# June 2021 near-bed temperature for the same tide band, no imputation
def logger():
    p=Path('temp_logger_data.csv')
    if not p.exists():
        urllib.request.urlretrieve('https://datadocs.bco-dmo.org/dataset/877355/file/m77km05uPpoor2/temp_logger_data.csv',p)
    with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='ae58fdac8ffe56ed1d7cc555e4cfc85dd3bb758c7999546aa40394e03ecf1ade'
    rows=[]
    for d in pd.read_csv(p,usecols=['DateTime_Obs','Region','Site_Code','Tidal_Height','Temp'],na_values=['nd'],chunksize=250000,encoding='latin1'):
        d=d[d.Region.isin(['AK','BB'])&d.DateTime_Obs.str.startswith('2021-06')].copy()
        if not len(d):continue
        d['day']=d.DateTime_Obs.str[:10]
        d['block']=d.Region+'.'+d.Site_Code+'.2021'+d.Tidal_Height
        rows.append(d.groupby(['block','day']).Temp.agg(['sum','count']))
    days=pd.concat(rows).groupby(level=[0,1]).sum()
    days=days[days['count']>=72]
    t=(days['sum']/days['count']).groupby(level=0).agg(['mean','size'])
    return t[t['size']>=20]['mean']
temp=logger()
out['logger']=temp.to_dict()
u['J']=u.block.map(temp)
def thermal(v,key):
    x=keep(v.dropna(subset=[key])).copy()
    t=x.drop_duplicates('block')[key].mean()
    x['U']=x.L*(x[key]-t)
    x['Y']=x.X*(x[key]-t)
    return dict(mean=t,blocks=x.block.nunique(),base=fit(x,'logA','LX'),interaction=fit(x,'logA','LXUY'))
for reg in ['AK','BB']:
    x=keep(u[u.Region==reg])
    r=out[reg]
    r['logger']=thermal(x,'J')
    r['satellite']=thermal(x,'T')
    for s in ['LXE','LXHCV','LXW','LXMW','LXD','LXMWEHCV','LXV','LXC']:
        r['tests'][s]=fit(x,'logA',s)
    for j in ['logger','satellite']:
        tmp=r[j]['interaction']
        print(reg,j,tmp['n'],tmp['sites'],r[j]['mean'],np.round(tmp['b'],3),np.round(tmp['ci'][2],3))
    for s in ['LXM','LXH','LXE','LXHCV','LXMW','LXMWEHCV']:
        z=r['tests'][s]
        print(reg,s,np.round(z['b'],2),np.round(z['ci'][0],2),round(100*(1-z['rmse']/r['logA']['LX']['rmse']),2))
def draw(reg,terms,seed):
    x=keep(u[u.Region==reg])
    cols=list(terms)+['logA']
    z=x[cols]-x.groupby('block')[cols].transform('mean')
    t=np.stack([g.values[:,:-1].T@g.values for _,g in z.groupby(x.site)])
    mats=t[np.random.default_rng(seed).integers(len(t),size=(9999,len(t)))].sum(1)
    return (np.linalg.pinv(mats[:,:,:-1])@mats[:,:,[-1]])[:,:,0]
out['BB_minus_AK']={}
for s in ['LX','LXM','LXE','LXH','LXMW','SGM']:
    sample=draw('BB',s,339)-draw('AK',s,340)
    val=np.subtract(*[fit(u[u.Region==reg],'logA',s,0)['b'] for reg in ['BB','AK']])
    ci=np.percentile(sample,[2.5,97.5],axis=0).T
    out['BB_minus_AK'][s]=dict(b=val.tolist(),ci=ci.tolist())
    print(s,np.round(val,3),np.round(ci[-1],3))
Path('drivers339.json').write_text(json.dumps(out,allow_nan=False)+'\n')

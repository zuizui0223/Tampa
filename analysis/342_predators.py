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
groups={'scale':list(f.filter(regex='^(Polynoid|Harmothoe |Lepidonotus )')),
        'isopod':['Paranthura japonica','Paranthura elegans'],
        'shrimp':['Crangon franciscorum','Crangon nigricauda']}
groups['candidate']=groups['scale']+groups['isopod']+groups['shrimp']
groups['documented']=groups['shrimp']+['Paranthura japonica']
groups['without_isopod']=groups['scale']+groups['shrimp']
groups['without_scale']=groups['isopod']+groups['shrimp']
groups['extended']=groups['candidate']+['Zygonemertes','Zygonemertes sp.','Nemertean','fish','Pipefish','Fish larva','Cancer branneri','Cancer sp.','Carcinus maenas','Romaleon antennarium']
groups['background']=[c for c in f.columns[8:f.columns.get_loc('richness_sample_all')] if c not in groups['extended'] and not c.startswith('Aoroides ') and c!='EMPTY']
for name,cols in groups.items():
    assert not f[cols].isna().any().any()
    f[name]=f[cols].sum(axis=1)
    u[name]=u[k].map(f.groupby(k)[name].sum())
u['positive']=(u.candidate>0).astype(int)
u['co']=(u.positive*u.present).astype(int)
u['fish']=u[k].map(f.groupby(k)[['fish','Pipefish','Fish larva']].sum().sum(axis=1))
audit=u.groupby('Region')[['Q','AA','present','candidate','scale','shrimp','isopod','documented','fish','positive','co']].sum().astype(int)
print(audit.to_string())
u.L-=u.L.mean()
u.M-=u.M.mean()
u.X-=u.X.mean()
jack={}
def test(name='candidate',mode='same',out='logA'):
    d=u.copy()
    if mode=='clean':d=d[~d[k].isin(bad)].copy()
    d['p']=np.log2(1+d[name]/d.Q)
    if mode=='binary':d['p']=(d[name]>0).astype(float)
    if mode=='opposite':
        def other(col):
            return d.groupby('site_unique_code')[col].transform('sum')-d.groupby('block')[col].transform('sum')
        d['p']=np.log2(1+other(name)/other('Q').replace(0,np.nan))
    if mode in ('cross','paired'):
        d=d[d.Q==2].merge(f[[k,'quadrat_unique_code',name,'AA']].rename(columns={name:'pred','AA':'animal'}),on=k)
        d['p']=np.log2(1+(d[name]-d.pred if mode=='cross' else d.pred))
        d['logA']=np.log2(d.animal+.5)
    d=d.dropna(subset=['M','p',out])
    d=d[d.groupby('block')[k].transform('nunique')>=2].copy()
    d['LM']=d.L*d.M
    d['LP']=d.L*d.p
    d['MP']=d.M*d.p
    d['XP']=d.X*d.p
    d['triple']=d.LM*d.p
    cols=['L','M','X','LM']
    if mode!='opposite':cols+=['p']
    extra=['LP','MP','XP']
    if mode=='adjust':
        d['bg']=np.log2(1+d.background/d.Q)
        d['epi']=np.log1p(d.EpiphytePerAreaMean)
        d=d.dropna(subset=['epi']).copy()
        d=d[d.groupby('block')[k].transform('nunique')>=2].copy()
        for a in ['bg','epi']:
            extra.append(a)
            for b in ['L','M','LM']:
                d[a+b]=d[a]*d[b]
                extra.append(a+b)
    if mode=='curve':
        for a in ['L','M','p']:
            d[a+'2']=d[a]**2
            extra.append(a+'2')
    fields=cols+extra+['triple',out]
    h=d[fields]-d.groupby('block')[fields].transform('mean')
    A=np.column_stack([h[cols].values*(d.Region==r).values[:,None] for r in sorted(d.Region.unique())]+[h[extra+['triple']].values])
    y=h[out].values
    def fit(i):
        x=A[i]
        resid=x[:,-1]-x[:,:-1]@np.linalg.lstsq(x[:,:-1],x[:,-1],rcond=None)[0]
        if resid@resid<1e-9:return None
        return float(resid@y[i]/(resid@resid))
    beta=fit(slice(None))
    jk=np.array([fit((d.site!=s).values) for s in sorted(d.site.unique())])
    jack[name,mode,out]=jk
    n=len(jk)
    se=jk.std()*np.sqrt(n-1)
    w=t.ppf(.975,n-1)*se
    omit={r:fit((d.Region!=r).values) for r in sorted(d.Region.unique())}
    print(name,mode,out,d[k].nunique(),np.round([beta,beta-w,beta+w,*omit.values()],4))
    return dict(beta=beta,CI=[beta-w,beta+w],p=float(2*t.sf(abs(beta/se),n-1)),transects=d[k].nunique(),blocks=d.block.nunique(),sites=n,omit=omit,jack_range=[jk.min(),jk.max()])
results={g:test(g) for g in ['candidate','documented','without_isopod','without_scale','scale','extended','background']}
for m in ['clean','adjust','curve','binary','cross','paired','opposite']:
    results[m]=test(mode=m)
for y in ['asinh','present']:
    results[y]=test(out=y)
for g in ['candidate','extended','background','without_isopod']:
    for m in ['cross','paired']:
        if g!='candidate':results[g+'_'+m]=test(g,m)
    suffix='' if g=='candidate' else g+'_'
    delta=results[suffix+'paired']['beta']-results[suffix+'cross']['beta']
    diff=jack[g,'paired','logA']-jack[g,'cross','logA']
    n=len(diff)
    se=diff.std()*np.sqrt(n-1)
    w=t.ppf(.975,n-1)*se
    results[g+'_difference']=dict(beta=delta,CI=[delta-w,delta+w],p=float(2*t.sf(abs(delta/se),n-1)))
from scipy.stats import false_discovery_control
keys=list(results)
for key,pv in zip(keys,false_discovery_control([results[key]['p'] for key in keys],method='bh')):
    results[key]['BH_all']=float(pv)
assert len(jack['candidate','paired','logA'])==32
Path('predators342.json').write_text(json.dumps(dict(groups=groups,audit=audit.to_dict('index'),models=results),allow_nan=False,indent=2)+'\n')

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
from scipy.stats import f as F
tube=['Ampithoe','Monocorophium','Photis']
core=[tube,['Pontogeneia'],['Caprella']]
extra=['Aoroides','Ericthonius','Calliopius']
genera=sum(core,[])+extra
taxa={}
for s in genera:
    taxa[s]=list(f.filter(regex='^'+s+' '))
    assert taxa[s] and not f[taxa[s]].isna().any().any()
    f[s]=f[taxa[s]].sum(axis=1)
    u[s]=u[k].map(f.groupby(k)[s].sum())
assert (f[genera[:5]].sum(axis=1)<=f.amphipod_abundance_all).all()
flag=set(f.loc[f[genera].sum(axis=1)>f.amphipod_abundance_all,k])
assert len(flag)==1
named=[['Ampithoe lacertosa','Ampithoe valida','Monocorophium acherusicum','Monocorophium insidiosum'],['Pontogeneia rostrata'],['Caprella californica','Caprella mutica']]
for s in sum(named,[]):u[s]=u[k].map(f.groupby(k)[s].sum())
u['W']=np.log2(u[k].map(mass.iloc[:,1]).replace(0,np.nan))
u['E']=np.log1p(u.EpiphytePerAreaMean*1000)
u['PRED']=np.log2(1+u.candidate/u.Q)
u['effort']=np.log2(u.Q)
u['LM']=(u.L-u.L.mean())*(u.M-u.M.mean())
from scipy.stats import false_discovery_control
species=named[0]+['Grandidierella japonica','Ischyrocerus anguipes','Photis brevipes','Photis sp.']
for s in species:u[s]=u[k].map(f.groupby(k)[s].sum())
assert 'Photis conchicola' not in f.columns
audit=u.groupby('Region')[tube+species].sum().astype(int)
sets={'primary':[['Ampithoe'],['Monocorophium']],
      'named':[species[:2],species[2:4]],
      'plant_vs_detritus_BB':[['Ampithoe valida'],['Monocorophium insidiosum']],
      'support_vs_mud_BB':[['Monocorophium insidiosum'],['Grandidierella japonica']],
      'algae_vs_mud_BB':[['Ampithoe valida'],['Grandidierella japonica']],
      'algae_hydroids_vs_mud_BB':[['Ischyrocerus anguipes'],['Grandidierella japonica']],
      'photis_reference':[['Ampithoe'],['Photis']],
      'lacertosa_vs_acherusicum':[['Ampithoe lacertosa'],['Monocorophium acherusicum']]}
def paired_data():
    d=f[~f[k].isin(bad)].dropna(subset=['Seagrass.WetMass.g','Macroalgae.WetMass.g']).copy()
    d=d[d.groupby(k)[k].transform('size')==2].copy()
    d['site']=d[k].map(u.set_index(k).site)
    d['Region']=d.region
    d['block']=d[k]
    d['M']=np.log2(1+d['Macroalgae.WetMass.g'])
    d['L']=np.log2(1+d['Seagrass.WetMass.g'])
    return d
def summary(b,j):
    n=len(j)
    se=j.std(axis=0)*np.sqrt(n-1)
    w=t.ppf(.975,n-1)*se
    return dict(beta=b.tolist(),low=(b-w).tolist(),high=(b+w).tolist(),p=(2*t.sf(abs(b/se),n-1)).tolist())
def compare(name='primary',mode='base',region=None):
    d=paired_data() if mode.startswith('paired') else u.copy()
    if name.endswith('_BB'):region='BB'
    if region:d=d[d.Region==region].copy()
    if name=='lacertosa_vs_acherusicum':d=d[d.Region.isin(['AK','BC','SD','OR'])].copy()
    cols=['M','L'] if mode.startswith('paired') else ['M','L','X','effort']
    if mode=='adjust':cols+=['E','PRED','W']
    if mode=='clean':d=d[~d[k].isin(bad|flag)&(d.Q==2)]
    if mode=='positive':d=d[d.M>0]
    if mode=='no_BB_SD':d=d[~d.Region.isin(['BB','SD'])]
    d=d.dropna(subset=cols).copy()
    for a,gs in zip(['first','second'],sets[name]):
        d[a]=d[gs].sum(axis=1)
    if mode in ['overlap','paired_overlap','paired_meadow']:
        level='site_unique_code' if mode=='paired_meadow' else 'block'
        d=d[(d.groupby(level)[['first','second']].transform('sum')>0).all(axis=1)]
    d=d[d.groupby('block').site.transform('size')>=2].copy()
    totals=d[['first','second']].sum().astype(int).tolist()
    for a in ['first','second']:
        raw=d[a]
        d[a]=np.log2((raw+.5)/d.Q)
        if mode=='presence':d[a]=(raw>0).astype(float)
        if mode=='asinh':d[a]=np.arcsinh(raw/d.Q)/np.log(2)
    fields=cols+['first','second']
    h=d[fields]-d.groupby('block')[fields].transform('mean')
    A=h[cols].values
    Y=h[['first','second']].values
    def fit(ix):
        s,l=np.linalg.lstsq(A[ix],Y[ix],rcond=None)[0][0]
        return np.array([s,l,s-l])
    b=fit(slice(None))
    jk=np.stack([fit((d.site!=s).values) for s in sorted(d.site.unique())])
    out=summary(b,jk)
    out.update(n=len(d),blocks=d.block.nunique(),sites=len(jk),totals=totals)
    if not region:out['omit']={r:fit((d.Region!=r).values)[2] for r in sorted(d.Region.unique())}
    return out
def counts(gs,local=False):
    # Conditional Poisson on raw counts, with quadrat offset and block intercepts.
    from scipy.optimize import minimize
    d=u.copy()
    if local:
        d=f[~f[k].isin(bad)].dropna(subset=['Seagrass.WetMass.g','Macroalgae.WetMass.g']).copy()
        d=d[d.groupby(k)[k].transform('size')==2].copy()
        d['site']=d[k].map(u.set_index(k).site)
        d['block']=d[k]
        d['M']=np.log2(1+d['Macroalgae.WetMass.g'])
        d['L']=np.log2(1+d['Seagrass.WetMass.g'])
        d['X']=0.
    d['y']=d[gs].sum(axis=1)
    d=d[d.groupby('block').y.transform('sum')>0]
    a=d[['L','M','X']].values
    y=d.y.values
    b=pd.factorize(d.block)[0]
    total=np.bincount(b,weights=y)
    def fit(s):
        keep=(d.site!=s).values
        def obj(theta):
            v=a@theta+np.log(d.Q.values)
            mx=np.full(len(total),-np.inf)
            np.maximum.at(mx,b,v)
            v-=mx[b]
            g=np.exp(v)
            den=np.bincount(b,weights=g)[b]
            return (y*keep)@(np.log(den)-v),a.T@((total[b]*g/den-y)*keep)
        o=minimize(obj,np.zeros(3),jac=True,method='BFGS',options={'gtol':1e-7})
        assert max(abs(o.jac))<1e-3
        return o.x[:2]/np.log(2)
    return np.stack([fit(s) for s in [None]+sorted(u.site.unique())])
results={name:compare(name) for name in sets}
for mode in ['paired','adjust','positive','presence','asinh','clean','overlap','no_BB_SD']:
    results[mode]=compare(mode=mode)
for name in ['named','plant_vs_detritus_BB','support_vs_mud_BB','algae_vs_mud_BB']:
    results[name+'_paired']=compare(name,'paired')
for name in ['primary','named']:
    for mode in ['paired_overlap','paired_meadow']:
        results[name+'_'+mode]=compare(name,mode)
paired_regions={r:compare(mode='paired',region=r) for r in sorted(u.Region.unique())}
regional={r:compare(region=r) for r in sorted(u.Region.unique())}
for local in [False,True]:
    a,b=[counts(gs,local)[:,1] for gs in sets['primary']]
    v=np.column_stack([a,b,a-b])
    results['poisson_paired' if local else 'poisson']=summary(v[0],v[1:])
for (key,m),p in zip(results.items(),false_discovery_control([x['p'][2] for x in results.values()])):
    m['BH']=float(p)
    print(key,np.round([*m['beta'],m['low'][2],m['high'][2],m['p'][2],p],4))
Path('tubes346.json').write_text(json.dumps(dict(order=['first','second','first_minus_second'],taxa=taxa,sets=sets,audit=audit.to_dict('index'),models=results,regional=regional,paired_regions=paired_regions),allow_nan=False,indent=2)+'\n')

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
audit=u.groupby('Region')[genera+['Q']].sum().astype(int)
labels=['tube','swim','cling','tube_swim','tube_cling','swim_cling']
C=np.array([[1,0,0],[0,1,0],[0,0,1],[1,-1,0],[1,0,-1],[0,1,-1]])
def run(mode='main',guilds=core,region=None):
    d=u.copy()
    if region:d=d[d.Region==region].copy()
    cols=['L','M','X','effort']
    if mode=='adjust':cols+=['E','PRED','W']
    if mode=='expanded':d=d[~d[k].isin(flag)]
    if mode=='clean':d=d[~d[k].isin(bad|flag)&(d.Q==2)]
    if mode=='noSD':d=d[d.Region!='SD']
    if mode=='positive':d=d[d.M>0]
    if mode=='interaction':cols+=['LM']
    d=d.dropna(subset=cols).copy()
    d=d[d.groupby('block')[k].transform('size')>=2].copy()
    for label,gs in zip(labels,guilds):
        a=d[gs].sum(axis=1)
        d[label]=np.log2((a+.5)/d.Q)
        if mode=='asinh':d[label]=np.arcsinh(a/d.Q)/np.log(2)
        if mode=='presence':d[label]=(a>0).astype(float)
        if mode=='equal':d[label]=np.log2((d[gs]+.5).div(d.Q,axis=0)).mean(axis=1)
    fields=cols+labels[:3]
    h=d[fields]-d.groupby('block')[fields].transform('mean')
    A=h[cols].values
    Y=h[labels[:3]].values
    def fit(i):
        return np.linalg.lstsq(A[i],Y[i],rcond=None)[0]@C.T
    b=fit(slice(None))
    j=np.stack([fit((d.site!=s).values) for s in sorted(d.site.unique())])
    n=len(j)
    se=j.std(axis=0)*np.sqrt(n-1)
    w=t.ppf(.975,n-1)*se
    p=2*t.sf(np.abs(b)/np.where(se>0,se,1),n-1)
    omit={r:fit((d.Region!=r).values) for r in sorted(d.Region.unique())} if not region and mode=='main' else {}
    out=dict(n=len(d),sites=n,blocks=d.block.nunique())
    for x in ['L','M']+(['LM'] if mode=='interaction' else []):
        i=cols.index(x)
        # Two independent guild contrasts, covariance from paired meadow deletions.
        v=b[i,3:5]
        cov=np.cov(j[:,i,3:5],rowvar=False,bias=True)*(n-1)
        test=float(F.sf(v@np.linalg.pinv(cov)@v/2,2,n-1))
        out[x]=dict(beta=b[i].tolist(),low=(b[i]-w[i]).tolist(),high=(b[i]+w[i]).tolist(),p=p[i].tolist(),omnibus=test,omit={r:o[i].tolist() for r,o in omit.items()})
    print(mode,region,*[(np.round(out[x]['beta'][:3],3).tolist(),round(out[x]['omnibus'],4)) for x in ['L','M']])
    return out
results={m:run(m) for m in ['main','adjust','clean','noSD','positive','presence','asinh','interaction','equal']}
for s in tube:results['drop_'+s]=run('drop_'+s,[[g for g in tube if g!=s],*core[1:]])
results['expanded']=run('expanded',[tube+extra[:2],['Pontogeneia','Calliopius'],['Caprella']])
results['with_Aoroides']=run('with_Aoroides',[tube+['Aoroides'],*core[1:]])
results['named']=run('named',named)
regional={s:run(region=s) for s in sorted(u.Region.unique())}
def holm(ps):
    a=np.array(ps)
    i=np.argsort(a)
    return np.minimum(1,np.maximum.accumulate(a[i]*np.arange(len(i),0,-1)))[np.argsort(i)].tolist()
x=results['main']
x['holm_global']=holm([x[c]['omnibus'] for c in ['L','M']])
x['holm_pairs']=holm(x['L']['p'][3:]+x['M']['p'][3:])
# Local contrast: pair the two quadrats along each transect.
def paired():
    z=f[~f[k].isin(bad)].dropna(subset=['Seagrass.WetMass.g','Macroalgae.WetMass.g']).copy()
    z=z[z.groupby(k)[k].transform('size')==2].copy()
    z['site']=z[k].map(u.set_index(k).site)
    z['m']=np.log2(1+z['Macroalgae.WetMass.g'])
    z['w']=np.log2(1+z['Seagrass.WetMass.g'])
    for lab,gs in zip(labels,core):z[lab]=np.log2(z[gs].sum(axis=1)+.5)
    fields=['m','w']+labels[:3]
    h=z[fields]-z.groupby(k)[fields].transform('mean')
    def fit(i):
        return np.linalg.lstsq(h.values[i,:2],h.values[i,2:],rcond=None)[0][0]@C.T
    b=fit(slice(None))
    j=np.array([fit((z.site!=s).values) for s in sorted(z.site.unique())])
    se=j.std(axis=0)*np.sqrt(len(j)-1)
    w=t.ppf(.975,len(j)-1)*se
    return dict(pairs=z[k].nunique(),sites=len(j),beta=b.tolist(),low=(b-w).tolist(),high=(b+w).tolist(),p=(2*t.sf(abs(b/se),len(j)-1)).tolist())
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
vals=np.stack([counts(gs) for gs in core],axis=-1)@C.T
se=vals[1:].std(axis=0)*np.sqrt(len(vals)-2)
w=t.ppf(.975,len(vals)-2)*se
count=dict(beta=vals[0].tolist(),low=(vals[0]-w).tolist(),high=(vals[0]+w).tolist(),p=(2*t.sf(abs(vals[0]/se),len(vals)-2)).tolist())
localvals=np.stack([counts(gs,True)[:,1] for gs in core],axis=-1)@C.T
se=localvals[1:].std(axis=0)*np.sqrt(len(localvals)-2)
w=t.ppf(.975,len(localvals)-2)*se
localcount=dict(beta=localvals[0].tolist(),low=(localvals[0]-w).tolist(),high=(localvals[0]+w).tolist(),p=(2*t.sf(abs(localvals[0]/se),len(localvals)-2)).tolist())
solo={s:run(s,[[s],*core[1:]]) for s in tube+['Aoroides']}
Path('guilds345.json').write_text(json.dumps(dict(solo=solo,paired_counts=localcount,paired=paired(),counts_L_M=count,order=labels,core=core,named=named,taxa=taxa,flag=sorted(flag),audit=audit.to_dict('index'),total=int(f.amphipod_abundance_all.sum()),models=results,regional=regional),allow_nan=False,indent=2)+'\n')

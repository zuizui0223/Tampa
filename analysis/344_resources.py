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
from scipy.optimize import minimize
from scipy.stats import false_discovery_control
u['raw']=u.EpiphytePerAreaMean
assert (u.loc[u.raw.isna(),'Region']=='OR').all() and (u.loc[u.raw.isna(),'year']==2020).all()
u=u.dropna(subset=['raw','M']).copy()
assert len(u)==483 and u.AA.sum()==3531
u['EH']=u.raw>u.groupby('Region').raw.transform('median')
u['MH']=u.M>u.groupby('Region').M.transform('median')
u['cell']=u.Region+'_'+u.EH.astype(int).astype(str)+u.MH.astype(int).astype(str)
audit=u.groupby('cell')[[k,'Q','AA','present']].agg({k:'size','Q':'sum','AA':'sum','present':'sum'}).rename(columns={k:'n'}).astype(int)
def z(x):
    g=x.groupby(u.Region)
    return (x-g.transform('mean'))/g.transform('std')
scale=u.loc[u.raw>0,'raw'].median()
u['E']=z(np.log1p(u.raw/scale))
u['M0']=u.M.copy()
u.M=z(u.M)
u.L=z(u.L)
u.X=z(u.X)
u['pred']=z(np.log1p(u.candidate/u.Q))
u['effort']=np.log2(u.Q)
def restrict(d):
    return d[d.groupby('block')[k].transform('size')>=2].copy()
def fit(mode='primary',y='logA',region=None):
    d=u.copy()
    if region:d=d[d.Region==region].copy()
    if mode=='omit_BB_WA':d=d[~d.Region.isin(['BB','WA'])]
    if mode=='clean':d=d[~d[k].isin(bad)&d.EpiphyteBladeAreaMean.notna()&(d.Q==2)]
    if mode=='positive':d=d[d.raw>0]
    if mode=='nonzeroM':d=d[d.M0>0]
    if mode=='dry':d['E']=z(np.log1p(u.EpiphyteDryMassMean/u.EpiphyteDryMassMean[u.EpiphyteDryMassMean>0].median()))
    if mode=='rank':
        for col in ['M','E']:d[col]=z(u.groupby('Region')[col].rank())
    if mode=='binary':d['M']=d.MH.astype(float);d['E']=d.EH.astype(float)
    if mode=='raw':d['E']=z(u.raw)
    d=restrict(d.dropna(subset=['E','M',y]))
    d['EM']=d.E*d.M
    for c in ['E','M']:
        d[c+'L']=d[c]*d.L
        d[c+'2']=d[c]**2
        d[c+'p']=d[c]*d.pred
    cols=['L','X','E','M']
    extra=['effort']
    if mode=='curve':extra+=['E2','M2']
    if mode=='structure':extra+=['EL','ML','pred','Ep','Mp']
    if mode=='local':
        d.EM=(d.E-d.groupby('block').E.transform('mean'))*(d.M-d.groupby('block').M.transform('mean'))
    fields=cols+extra+['EM',y]
    h=d[fields]-d.groupby('block')[fields].transform('mean')
    regions=sorted(d.Region.unique())
    A=np.column_stack([h[cols].values*(d.Region==r).values[:,None] for r in regions]+[h[extra+['EM']].values])
    observed=h[y].values
    # Average model contrasts over six regions, each using its observed group means.
    C=[np.eye(A.shape[1])[-1]]
    if mode in ['primary','binary','omit_BB_WA','structure']:
        for target,modifier,flag in [('M','E','EH'),('E','M','MH')]:
            for high in (False,True):
                v=np.zeros(A.shape[1])
                for j,r in enumerate(regions):
                    s=d[d.Region==r]
                    gap=s.loc[s[target+'H'],target].mean()-s.loc[~s[target+'H'],target].mean()
                    v[j*len(cols)+cols.index(target)]=gap
                    v[-1]+=gap*s.loc[s[flag]==high,modifier].mean()
                C.append(v/len(regions))
        C.append(C[2]+C[3])
        C.extend([(C[1]+C[2])/2,(C[3]+C[4])/2,C[2]-C[1]])
    def estimate(ix):
        a=A[ix]
        res=a[:,-1]-a[:,:-1]@np.linalg.lstsq(a[:,:-1],a[:,-1],rcond=None)[0]
        assert res@res>1e-10
        return np.array(C)@np.linalg.lstsq(a,observed[ix],rcond=None)[0]
    b=estimate(slice(None))
    j=np.stack([estimate((d.site!=s).values) for s in sorted(d.site.unique())])
    se=j.std(axis=0)*np.sqrt(len(j)-1)
    w=se*t.ppf(.975,len(j)-1)
    omit={r:estimate((d.Region!=r).values)[0] for r in regions} if not region else {}
    print(mode,y,region,len(d),np.round([b[0],b[0]-w[0],b[0]+w[0],*omit.values()],4))
    return dict(n=len(d),sites=len(j),blocks=d.block.nunique(),beta=b.tolist(),low=(b-w).tolist(),high=(b+w).tolist(),p=(2*t.sf(abs(b/se),len(j)-1)).tolist(),omit=omit)
def poisson():
    # Conditional Poisson likelihood eliminates block intercepts and offsets sampling effort.
    d=u[u.groupby('block').AA.transform('sum')>0].copy()
    a=np.column_stack([d[['L','X','E','M']].values*(d.Region==r).values[:,None] for r in sorted(d.Region.unique())]+[(d.M*d.E).values])
    y=d.AA.values
    block=pd.factorize(d.block)[0]
    totals=np.bincount(block,weights=y)
    def est(site):
        keep=(d.site!=site).values
        def objective(b):
            z=a@b+np.log(d.Q.values)
            mx=np.full(len(totals),-np.inf)
            np.maximum.at(mx,block,z)
            z-=mx[block]
            p=np.exp(z)
            denom=np.bincount(block,weights=p)[block]
            return (y*keep)@(np.log(denom)-z),a.T@((totals[block]*p/denom-y)*keep)
        o=minimize(objective,np.zeros(a.shape[1]),jac=True,method='BFGS',options={'gtol':1e-7})
        assert np.max(abs(o.jac))<1e-4
        return o.x[-1]
    b=est(None)
    jk=np.array([est(s) for s in sorted(d.site.unique())])
    se=jk.std()*np.sqrt(len(jk)-1)
    w=t.ppf(.975,len(jk)-1)*se
    return dict(n=len(d),blocks=len(totals),sites=len(jk),beta=b,low=b-w,high=b+w,p=float(2*t.sf(abs(b/se),len(jk)-1)))
r={m:fit(m) for m in ['primary','binary','rank','raw','dry','curve','structure','clean','positive','nonzeroM','local','omit_BB_WA']}
for y in ['present','asinh']:r[y]=fit(y=y)
regional={s:fit(region=s) for s in sorted(u.Region.unique())}
r['primary']['BH_five_cell_contrasts']=false_discovery_control(r['primary']['p'][1:6]).tolist()
count=poisson()
print(count)
Path('resources344.json').write_text(json.dumps(dict(order=['interaction','M_lowE','M_highE','E_lowM','E_highM','both_high_vs_both_low','mean_M','mean_E','difference_in_differences'],scale=scale,cell_E_M=audit.to_dict('index'),models=r,regional=regional,poisson=count),allow_nan=False,indent=2)+'\n')

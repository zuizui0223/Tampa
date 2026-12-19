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
u['W']=np.log2(u[k].map(mass.iloc[:,1]).replace(0,np.nan))

# Strict coverage for macroalgae and duplicate checks
bad=set(full.loc[full['Macroalgae.WetMass.g'].isna(),k])|set(q.loc[q.quadrat_unique_code.duplicated(False),k])
u['B']=(u.M>0).astype(float)
u['Z']=u.X*u.M
u['L2']=u.L**2
u['M2']=u.M**2
u['asinh']=np.arcsinh(u.AA/u.Q)/np.log(2)
u['Qlog']=np.log2(u.Q)
u['Lc']=u.L-u.groupby('block').L.transform('mean')
u['Mc']=u.M-u.groupby('block').M.transform('mean')
u['contextL']=u.M*(u.L-u.Lc)
u['contextM']=u.L*(u.M-u.Mc)
regions=sorted(u.Region.unique())
def prepare(df,y,base,a,b):
    x=df.dropna(subset=base+[y,a,b]).copy()
    x=x[x.groupby('block').site.transform('size')>=2].copy()
    x['interaction']=x[a]*x[b]
    cols=base+['interaction',y]
    x[cols]=x[cols]-x.groupby('block')[cols].transform('mean')
    return x,cols
def partial(t):
    # residual sums for product and outcome after main effects
    cross=t[...,:-2,-2:]
    coef=np.linalg.pinv(t[...,:-2,:-2],hermitian=True)@cross
    resid=t[...,-2:,-2:]-cross.swapaxes(-1,-2)@coef
    return resid[...,0,:],coef
def run(df,y='logA',base=['L','X','M'],a='L',b='M',n=3999,cv=False):
    x,cols=prepare(df,y,base,a,b)
    rng=np.random.default_rng(340)
    raw={};boot={};site={}
    for r,g in x.groupby('Region'):
        t=np.stack([h[cols].values.T@h[cols].values for _,h in g.groupby('site')])
        site[r]=t
        raw[r]=partial(t.sum(0))[0]
        ix=rng.integers(len(t),size=(n,len(t)))
        boot[r]=partial(t[ix].sum(1))[0]
    def summarize(keys):
        numer=sum(raw[r] for r in keys)
        vals=sum(boot[r] for r in keys)
        vals=vals[vals[:,0]>1e-8]
        return dict(beta=numer[1]/numer[0],ci=np.percentile(vals[:,1]/vals[:,0],[2.5,97.5]).tolist(),information=numer[0])
    result=dict(n=len(x),meadows=x.site.nunique(),blocks=x.block.nunique(),pooled=summarize(raw),regional={r:summarize([r]) for r in raw},omit={r:summarize(set(raw)-{r})['beta'] for r in raw},other4=summarize(set(raw)-{'AK','BB'}))
    if cv:
        errors=[];leave=[]
        for r,g in x.groupby('Region'):
            for j,(_,h) in enumerate(g.groupby('site')):
                t=site[r]
                num,coef=partial(t.sum(0)-t[j])
                tot=num+sum(raw[s] for s in raw if s!=r)
                beta=tot[1]/tot[0]
                leave.append(beta)
                obs=h[cols].values
                res=obs[:,-2:]-obs[:,:-2]@coef
                errors.extend(np.column_stack([res[:,1],res[:,1]-beta*res[:,0]]))
        rmse=np.mean(np.square(errors),axis=0)**.5
        result.update(rmse=rmse.tolist(),gain=100*(1-rmse[1]/rmse[0]),delete_range=[min(leave),max(leave)])
    print(y,base,len(x),np.round([result['pooled']['beta'],*result['pooled']['ci'],result.get('gain',0)],4))
    return result
out={'main':run(u,cv=True,n=9999)}
for y in ['present','asinh','delta','logC']:
    out[y]=run(u,y,cv=True)
for label,base in [('mass',['W']),('density_mod',['Z']),('curvature',['L2','M2']),('local',['contextL','contextM']),('effort',['Qlog'])]:
    out[label]=run(u,base=['L','X','M']+base)
out['strict']=run(u[~u[k].isin(bad)&(u.Q==2)])
out['binary']=run(u,base=['L','X','B'],b='B')
out['canopy']=run(u,base=['S','G','M'],a='S')
out['audit']={r:dict(n=len(g),total=int(g.AA.sum()),detected=int(g.present.sum()),algae=int(g.B.sum()),quartiles=np.percentile(2**g.M-1,[25,50,75]).tolist()) for r,g in u.groupby('Region')}
# Null-imposed meadow sign test of partial score. Exact enumeration for single regions.
import itertools
def score(g):
    scores=[]
    for _,v in g.groupby('Region'):
        z=v[['L','X','M']].values
        a=v[['interaction','logA']].values
        e=a-z@np.linalg.lstsq(z,a,rcond=None)[0]
        scores.extend(pd.Series(e.prod(axis=1),index=v.site).groupby(level=0).sum().tolist())
    n=len(scores)
    signs=np.array(list(itertools.product([-1,1],repeat=n))) if n<=10 else np.random.default_rng(340).choice([-1,1],(49999,n))
    hits=int((np.abs(signs@np.array(scores))>=abs(sum(scores))-1e-9).sum())
    return (hits+int(n>10))/(len(signs)+int(n>10))
x,_=prepare(u,'logA',['L','X','M'],'L','M')
out['score']={r:score(g) for r,g in x.groupby('Region')}
out['score']['all']=score(x)
print(out['score'])
def contrast():
    rng=np.random.default_rng(340)
    d=[]
    for first in [True,False]:
        sums=0
        for r,g in x.groupby('Region'):
            if (r in ('AK','BB'))!=first:continue
            cols=['L','X','M','interaction','logA']
            t=np.stack([s[cols].values.T@s[cols].values for _,s in g.groupby('site')])
            sums=sums+partial(t[rng.integers(len(t),size=(9999,len(t)))].sum(1))[0]
        d.append(sums[:,1]/sums[:,0])
    ab=out['main']['regional']
    beta=sum(ab[r]['beta']*ab[r]['information'] for r in ('AK','BB'))/sum(ab[r]['information'] for r in ('AK','BB'))
    return dict(selected=beta,ci=np.percentile(d[0],[2.5,97.5]).tolist(),difference=beta-out['main']['other4']['beta'],difference_ci=np.percentile(d[0]-d[1],[2.5,97.5]).tolist())
out['contrast']=contrast()
print(out['contrast'])
# Conditional Poisson with quadrat effort offset. Region-specific main effects.
from scipy.optimize import minimize
def poisson(v):
    v=v[v.groupby('block').AA.transform('sum')>0].copy()
    blocks=pd.factorize(v.block)[0]
    y=v.AA.values
    N=np.bincount(blocks,y)
    design=pd.get_dummies(v.Region,dtype=float).values
    X=np.column_stack([design*v[[s]].values for s in ['L','X','M']]+[(v.L*v.M).values])
    X-=pd.DataFrame(X).groupby(blocks).transform('mean').values
    def obj(beta,details=False):
        eta=X@beta+np.log(v.Q.values)
        mx=np.full(len(N),-np.inf)
        np.maximum.at(mx,blocks,eta)
        eta-=mx[blocks]
        exp=np.exp(eta)
        logp=eta-np.log(np.bincount(blocks,exp))[blocks]
        mu=N[blocks]*np.exp(logp)
        if details:return mu
        return -y@logp,X.T@(mu-y)
    fit=minimize(obj,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'gtol':1e-7,'maxiter':1000})
    assert np.max(abs(fit.jac))<1e-4
    mu=obj(fit.x,True)
    centered=X-pd.DataFrame(X*mu[:,None]).groupby(blocks).transform('sum').values/N[blocks,None]
    inv=np.linalg.pinv(centered.T@(mu[:,None]*centered))
    scores=pd.DataFrame(X*(y-mu)[:,None]).groupby(v.site.values).sum().values
    se=np.linalg.norm(scores@inv[:,-1])*np.sqrt(len(scores)/(len(scores)-1))
    return dict(n=len(v),blocks=len(N),sites=len(scores),beta=fit.x[-1],ci=(fit.x[-1]+np.array([-1,1])*1.96*se).tolist())
out['poisson']=poisson(u)
print(out['poisson'])
# Independent full design check of the common slope
regions_matrix=pd.get_dummies(x.Region,dtype=float).values
mat=np.column_stack([regions_matrix*x[[s]].values for s in ['L','X','M']]+[x.interaction.values])
coef=np.linalg.lstsq(mat,x.logA.values,rcond=None)[0]
assert np.isclose(coef[-1],out['main']['pooled']['beta'])
assert len(x)==498 and x.site.nunique()==32 and int(u.AA.sum())==3531
Path('interaction340.json').write_text(json.dumps(out,allow_nan=False)+'\n')

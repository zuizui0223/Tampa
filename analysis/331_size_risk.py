"""ZEN2 size by thinning contrasts, BCO-DMO 724015. Exploratory reanalysis."""
import json,hashlib,urllib.request,math
from pathlib import Path
import pandas as pd
import numpy as np
url='https://datadocs.bco-dmo.org/dataset/724015/file/l880lRkF2gvLEO/crustacean_survival.csv'
p=Path('zen.csv')
if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
assert hashlib.md5(p.read_bytes()).hexdigest()=='8f101fb9b4f1da944827e3edc7df5e06'
a=pd.read_csv(p,na_values='nd')
assert a.Status.isin([0,1]).all() and a.Size_mm.dropna().min()>0
keys=['Site','Patch_location','Shoot_reduction']
levels=['Amb','Fifty','Eighty']
audit=a.groupby('Site').agg(total=('Status','size'),measured=('Size_mm','count'),sizes=('Size_mm','nunique'),outcomes=('Status','nunique'),taxon=('Taxon','first'))
eligible=a.dropna(subset=['Size_mm']).groupby(keys).Size_mm.nunique().unstack([1,2]).fillna(0).min(axis=1)
sites=list(eligible[eligible>=2].index)
assert len(sites)==14
d=a[a.Site.isin(sites)].dropna(subset=['Size_mm']).copy()
def summary(x):
    x=np.asarray(x)
    n=len(x)
    b=np.random.default_rng(331).choice(x,(49999,n)).mean(1)
    loo=(x.sum()-x)/(n-1)
    pos=int((x>1e-9).sum())
    neg=int((x< -1e-9).sum())
    k=pos+neg
    return dict(mean=x.mean(),ci=np.quantile(b,[.025,.975]).tolist(),loo=[loo.min(),loo.max()],pos=pos,neg=neg,ties=n-k,
                sign_p=min(1.,2*sum(math.comb(k,i) for i in range(min(pos,neg)+1))/2**k))
def run(t,transform='linear',control=False):
    t=t.copy()
    u=t.Size_mm
    if transform=='rank':u=u.groupby(t.Site).rank()
    if transform=='log':u=np.log(u)
    t['s']=(u-u.groupby(t.Site).transform('mean'))/u.groupby(t.Site).transform('std')
    t['y']=100*t.Status
    t['initial']=np.log(t.Starting_shoot_dens)
    cells={}
    for (site,loc,level),z in t.groupby(keys):
        X=z[['s','initial'] if control else ['s']].values
        X=X-X.mean(0)
        if control and np.ptp(X[:,1])==0:X=X[:,:1]
        assert np.linalg.matrix_rank(X)==X.shape[1],(site,loc,level)
        cells[site,loc,level]=np.linalg.lstsq(X,z.y-z.y.mean(),rcond=None)[0][0]
    b=pd.Series(cells).unstack().reindex(columns=levels)
    assert b.notna().all().all() and len(b)==2*t.Site.nunique()
    v=b.groupby(level=0).mean()
    r=dict(n=len(v),records=len(t),sites=v.to_dict('index'),pooled=summary(v.mean(axis=1)))
    for j in levels:r[j]=summary(v[j])
    for j in levels[1:]:
        effect=(b[j]-b.Amb).unstack()
        r[j+'_diff']=summary(v[j]-v.Amb)
        r[j+'_edge']=summary(effect.Edge)
        r[j+'_interior']=summary(effect.Interior)
        r[j+'_interaction']=summary(effect.Edge-effect.Interior)
    # Predict new site slopes, not individual mortality. No held-out intercept is used.
    y=v.values
    alt=(y.sum(0)-y)/(len(v)-1)
    base=alt.mean(axis=1,keepdims=True)
    err=np.stack([np.mean((y-pred)**2,axis=1) for pred in (np.zeros_like(y),base,alt)],axis=1)
    rmse=np.sqrt(err.mean(0))
    r['cv']=dict(zero_common_treatment=rmse.tolist(),gain=100*(1-rmse[2]/rmse[1]),better=int((err[:,2]<err[:,1]).sum()))
    return r
out=dict(source=url,audit=audit.to_dict('index'),main=run(d),rank=run(d,'rank'),log=run(d,'log'),initial=run(d,control=True),
    complete=run(d[d.Site!='OR']),outcome_varies=run(d[d.Site.isin(audit.index[audit.outcomes>1])]),
    amphipods=run(d[d.Taxon=='Amphipod']),range_2_20=run(d[d.Size_mm.between(2,20)]))
for k,v in out.items():
    if k in ('audit','source'):continue
    print(k,v['n'],v['records'],[round(v[j]['mean'],2) for j in ['Amb','Fifty','Eighty','Fifty_diff','Eighty_diff','pooled']],round(v['cv']['gain'],1))
# Post-hoc checks using residual variation within a nominal tether key.
def flip(x):
    s=np.asarray(x)
    signs=1-2*((np.arange(2**len(s))[:,None]>>np.arange(len(s)))&1)
    return float(np.mean(abs(signs@s)>=abs(s.sum())-1e-10))
def fixed(t,by_key):
    t=t.copy()
    t['x']=(t.Size_mm-t.groupby('Site').Size_mm.transform('mean'))/t.groupby('Site').Size_mm.transform('std')
    groups=keys+(['Tether_no'] if by_key else [])
    t['y']=100*t.Status
    for k in ['x','y']:t[k]=t[k]-t.groupby(groups)[k].transform('mean')
    t['r']=t.Shoot_reduction.map({'Amb':0.,'Fifty':.5,'Eighty':.8})
    result={}
    for site,z in t.groupby('Site'):
        A=np.c_[z.x,z.x*z.r]
        assert np.linalg.matrix_rank(A)==2
        b=np.linalg.lstsq(A,z.y,rcond=None)[0]
        result[site]=[float(z.x@z.y/(z.x@z.x)),float(.8*b[1])]
    vals=np.array(list(result.values()))
    return dict(common=summary(vals[:,0]),linear_change_80=summary(vals[:,1]),site_values=result)
out['pooled_cell']=fixed(d,False)
out['pooled_tether']=fixed(d,True)
s=pd.DataFrame.from_dict(out['main']['sites'],orient='index')
out['signflip']={'pooled':flip(s.mean(axis=1)),'80':flip(s.Eighty-s.Amb),'50':flip(s.Fifty-s.Amb)}
print(out['signflip'])
for k in ['pooled_cell','pooled_tether']:print(k,out[k]['common'],out[k]['linear_change_80'])
Path('risk331.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

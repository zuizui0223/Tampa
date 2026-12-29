from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import spearmanr
db=pd.read_csv('results/amphipods352.csv',index_col=0)
root=Path('data/353')
ax,mg=[pd.read_csv(root/(s+'.csv'),index_col=0) for s in ['axiom','marinegeo']]
assert len(ax)==172 and len(mg)==107 and ax.iloc[:,4:].values.sum()==6764
allnames=db.index.union(ax.columns[4:]).union(mg.columns[4:])
db=db.reindex(allnames)
db['AxIOM']=db.index.isin(ax.columns[4:])
db['MarineGEO']=db.index.isin(mg.columns[4:])
db['Michel2015_resource']=pd.Series({'Apherusa chiereghinii':'leaf/litter epiphytes','Aora spinicornis':'leaf/litter epiphytes','Gammarus aequicauda':'leaf/litter epiphytes and seagrass detritus','Dexamine spiniventris':'rhizome epiphytes'})
features=['habit','macroalgae','motility']
ref=db.loc[db.zen_source.notna(),features].copy()
ref.habit=ref.habit.eq('Tube/burrow dweller').astype(int)
ref.motility=ref.motility.eq('Swimmer').astype(int)
for f0 in features:
    for s in db.index:
        donors=ref[ref.index.str.split().str[0]==s.split()[0]][f0].dropna()
        if s in donors.index:
            val,source=donors.loc[s],'species'
        elif donors.nunique()==1:
            val,source=donors.iloc[0],'genus:'+str(len(donors))
        else:continue
        db.loc[s,'sensitivity_'+f0]=val
        db.loc[s,'source_'+f0]=source
db.to_csv('amphipods353.csv',index_label='taxon')
print('db',len(db),db[features].notna().all(axis=1).sum())
def examine(m,levels,density=False):
    vals=m.iloc[:,4:]
    assert vals.notna().all().all()
    vals=vals.loc[:,vals.sum()>0]
    units={'sample':vals}
    for lev in levels:
        group=vals.groupby(m[lev])
        units[lev]=group.mean() if density else group.sum()
    ys=[]
    summary={}
    for lev,v in units.items():
        rel=v.div(v.sum(1).replace(0,np.nan),axis=0)
        a=v.gt(0).mean()
        b=rel.where(v>0).mean()
        ys.extend([a,b])
        summary[lev]=[len(v),int((v.sum(1)>0).sum()),float(spearmanr(a,b).statistic) if a.nunique()>1 else None,list(a.index[a==a.max()]),list(b.index[b==b.max()])]
    Y=pd.DataFrame(ys).T
    assert np.isfinite(Y.values).all()
    x=db.loc[vals.columns,['sensitivity_'+j for j in features]].dropna()
    exact=db.loc[vals.columns,features].dropna()
    out=dict(summary=summary,observed=Y.to_dict('split'),direct=list(exact.index),proxy_panel=list(x.index))
    if len(x)<6:return out
    y=Y.loc[x.index].values.T
    x0=x.values
    keep=x0.std(0)>0
    if density and np.linalg.matrix_rank(x0-x0.mean(0))<keep.sum():
        keep[2]=False # swimming and macroalgae identical or complementary
    x0=x0[:,keep]
    assert np.linalg.matrix_rank(x0-x0.mean(0))==x0.shape[1]
    un=(y.std(1)>1e-9).reshape(-1,2).all(1)
    y=y[np.repeat(un,2)]
    if not len(y):return out
    x0=(x0-x0.mean(0))/x0.std(0,ddof=1)
    y=(y-y.mean(axis=1,keepdims=True))/y.std(axis=1,keepdims=True)
    n=len(x)
    def loss(j):
        w=x0 if j<0 else np.delete(x0,j,axis=1)
        R=np.eye(n)-w@np.linalg.inv(w.T@w+(n-1)*np.eye(w.shape[1]))@w.T
        return R@R/n
    op=np.stack([loss(j)-loss(-1) for j in range(x0.shape[1])])
    def fit(z):
        s=(z[...,None,:]*z[...,None]).reshape(-1,n*n)@op.reshape(len(op),-1).T
        return s.reshape(*z.shape[:-1],len(op))
    def stat(s):
        delta=s[...,::2,:]-s[...,1::2,:]
        return ((delta-delta.mean(-2,keepdims=True))**2).sum((-2,-1))
    rng=np.random.default_rng(353)
    s=fit(y)
    out.update(rank=int(np.linalg.matrix_rank(x0)),features=list(np.array(features)[keep]),levels=list(np.array(list(units))[un]),loss=s.tolist(),
               beta=(y@x0@np.linalg.inv(x0.T@x0+(n-1)*np.eye(len(op)))).tolist())
    if sum(un)>1:
        null=np.concatenate([stat(fit(y[:,rng.random((500,n)).argsort(1)].transpose(1,0,2))) for _ in range(20)])
        out['interaction_p']=float((1+(null>=stat(s)-1e-10).sum())/10001)
    return out
result={}
for name,m,levels,density in [('AxIOM',ax,['site','zone','basin'],False),('MarineGEO',mg,['transect','site','basin'],True)]:
    for yr in [None,2007,2008] if not density else [None,2021,2022]:
        res=examine(m if yr is None else m[m.year==yr],levels,density)
        result[name+str(yr or '')]=res
        print(name,yr,len(res['observed']['index']),len(res['direct']),len(res['proxy_panel']),res.get('features'),res.get('interaction_p'))
        if yr is None:print(res['summary'],res.get('levels'),np.round(res.get('loss',[]),3))
pair=['Apherusa chiereghinii','Aora spinicornis']
vals=ax.iloc[:,4:]
prop=vals[pair].div(vals.sum(1).replace(0,np.nan),axis=0)
paired=prop[vals[pair].gt(0).all(axis=1)]
gaps=(paired.iloc[:,0]-paired.iloc[:,1]).groupby(ax.site).mean()
rng=np.random.default_rng(353)
diff=rng.choice(gaps.values,(10000,len(gaps))).mean(1)
result['cooccurring']=dict(n=len(paired),difference_by_site=gaps.to_dict(),mean=gaps.mean(),ci=np.quantile(diff,[.025,.975]).tolist(),
    by_year=(paired.iloc[:,0]-paired.iloc[:,1]).groupby(ax.year).mean().to_dict())
print(result['cooccurring'])
Path('external353.json').write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')

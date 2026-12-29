from pathlib import Path
import hashlib,itertools,json
import numpy as np,pandas as pd
src=Path('analysis/349_scales.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='516726dcda3001ad48c40ed24669a7657ab468cf1d9091c166f3d5b6452aec22'
exec(src.decode().split('res={')[0])
root=Path('data/354')
D=pd.read_csv('results/amphipods353.csv',index_col=0)
E=pd.read_csv(root/'evidence.csv')
assert set(E.taxon)<=set(D.index)
D=D.join(E.pivot(index='taxon',columns='axis',values='value').add_prefix('lit_'))
D['tube354']=D.habit.map({'Free':0,'Tube/burrow dweller':1}).fillna(D.best_tube).fillna(pd.to_numeric(D.lit_tube))
D.to_csv('amphipods354.csv',index_label='taxon')
def perm(y,x,b):
    # Between-site association with restricted environmental permutations
    a=pd.DataFrame(dict(y=y,x=x,b=b)).dropna()
    a=a[a.groupby('b').x.transform('size')>1]
    if len(a)<4:return None
    w=a[['x','y']]-a.groupby('b')[['x','y']].transform('mean')
    xx,yy=w.values.T
    if min(np.linalg.norm(xx),np.linalg.norm(yy))<1e-9:return None
    r=xx@yy/np.linalg.norm(xx)/np.linalg.norm(yy)
    rng=np.random.default_rng(354)
    ix=np.tile(np.arange(len(a)),(9999,1))
    for j in a.groupby('b').indices.values():
        ix[:,j]=j[rng.random((len(ix),len(j))).argsort(1)]
    p=(1+(abs(xx[ix]@yy)>=abs(xx@yy)-1e-10).sum())/10000
    return dict(sites=len(a),r=r,p=p,slope=xx@yy/(xx@xx))
def assay(m,site,region,env,traits):
    assert site.index.equals(m.index) and region.index.equals(m.index) and m.index.is_unique
    assert not m.isna().any().any() and (m>=0).all().all()
    detected=m.gt(0)
    freq=detected.groupby(site).mean()
    cover=(freq>0).astype(float)
    broad=(cover.sum()-cover+.5)/len(cover)
    other=broad.loc[site].set_axis(m.index)
    def metrics(cols,trait=None):
        v=m[cols]
        p=v.div(v.sum(axis=1).replace(0,np.nan),axis=0)
        ref=other[cols]*v.gt(0)
        q=ref.div(ref.sum(axis=1).replace(0,np.nan),axis=0)
        ok=(v.gt(0).sum(1)>=2)
        if trait is not None:
            ok &= v.gt(0).mul(trait,axis=1).sum(1).between(1,v.gt(0).sum(1)-1)
            return ((p-q)@trait).where(ok)
        return pd.DataFrame({'gap':.5*(p-q).abs().sum(1),'tilt':((p-v.gt(0).div(v.gt(0).sum(1),axis=0))*other).sum(1),'richness':v.gt(0).sum(1)},index=m.index).where(ok)
    s=metrics(m.columns)
    for trait in traits:
        v=traits[trait].reindex(m.columns).dropna()
        if v.nunique()==2:s[trait]=metrics(v.index,v)
    if "shootLength" in env:
        # Three transects per site-year, same reordering across repeated years.
        fl=s.join(env).join(mg[['transect','site','year']])
        fl=fl[fl.shootLength.notna()].groupby(['site','year','transect']).mean(numeric_only=True).sort_index()
        assert len(fl)==12 and (fl.groupby(level=[0,1]).size()==3).all()
        fw=fl-fl.groupby(level=[0,1]).transform("mean")
        local={}
        for var in ["shootDensity","shootLength"]:
            for end in ['gap','tilt','tube354']:
                if fl[end].isna().any():continue
                xx=fw[var].values.reshape(2,2,3)
                yy=fw[end].values.reshape(2,2,3)
                null=np.array([np.sum(xx[0][:,i]*yy[0])+np.sum(xx[1][:,j]*yy[1]) for i,j in itertools.product(list(itertools.permutations(range(3))),repeat=2)])
                obs=np.sum(xx*yy)
                local[var+'|'+end]=dict(r=obs/np.linalg.norm(xx)/np.linalg.norm(yy),p=np.mean(abs(null)>=abs(obs)-1e-10),slope=obs/(xx**2).sum())
        print("paired",local)
    else:local={}
    a=s.groupby(site).mean()
    b=region.groupby(site).first()
    ex=env.groupby(site).mean()
    tests={}; counts=s.notna().sum().to_dict()
    for nm in ex:
        for col in a:
            test=perm(a[col],ex[nm],b)
            if test: tests[nm+'|'+col]=test
    # Retest the gap after accounting for local richness as a linear covariate.
    for nm in ex:
        h=pd.concat([a.gap,a.richness,ex[nm],b],axis=1).dropna()
        w=h.iloc[:,:3]-h.iloc[:,:3].groupby(h.iloc[:,3]).transform('mean')
        if len(h)>4:
            vv=w.iloc[:,1].to_numpy()
            wr=w.values-np.outer(vv,vv@w.values)/max(1e-10,vv@vv)
            if np.std(wr[:,2])>1e-8 and np.std(wr[:,0])>1e-8:
                tests[nm+'|partial_r']=float(np.corrcoef(wr[:,0],wr[:,2])[0,1])
    print(len(m),counts)
    for nm,val in tests.items():print(nm,tuple(round(v,4) for v in val.values()) if isinstance(val,dict) else round(val,3))
    return dict(florida_within=local,samples=len(m),taxa=list(m.columns),counts=counts,tests=tests,site_table=json.loads(a.join(ex).to_json(orient='index')))
res={}
mg=pd.read_csv("data/353/marinegeo.csv",index_col=0)
def run():
    for name in ['axiom','marinegeo']:
        m=pd.read_csv('data/353/'+name+'.csv',index_col=0)
        if name=='axiom':
            env=pd.read_csv(root/'depth.csv',index_col=0).loc[m.index]
        else:
            env=pd.read_csv(root/'structure.csv',index_col=0).loc[m.transect,['shootDensity','shootLength']].set_axis(m.index)
        res[name]=assay(m.iloc[:,4:],m.site,m.basin,env,D[['tube354','macroalgae']])
    m=pd.read_csv('data/352/zen_sites.csv',index_col=0)
    coast=m.pop('coast')
    env=pd.read_csv(root/'zen.csv',index_col=0).loc[m.index]
    res['zen14']=assay(m,pd.Series(m.index,index=m.index),coast,env,D[['tube354','macroalgae']])
    # Original assay species. Median splits describe high vs low trait values, fixed before site comparison.
    tr=D.loc[keep,['best_dry_mg','best_eggs','best_loss_h','best_rate','best_tube']].copy()
    tr.best_loss_h=-tr.best_loss_h
    tr=(tr>tr.median()).astype(int)
    tr['best_tube']=D.loc[keep,'best_tube']
    env=pd.DataFrame({'shoot_density':z[k].map(u.set_index(k).DensityShootsMean),'log_algae':z.M,'log_grass':z.L})
    res['nep9']=assay(z[keep],z.site,z.region,env,tr)
    res['nep12']=assay(z[core12],z.site,z.region,env,D[['best_tube']])
core12=list(D.index[D.best_source.notna()])
run()
tests=[(x,k1,x['p']) for v in res.values() for group in ['tests','florida_within'] for k1,x in v[group].items() if isinstance(x,dict) and not k1.endswith('|richness')]
for i,(v,key,p0) in enumerate(sorted(tests,key=lambda x:x[2])):
    v['holm']=min(1,max((len(tests)-j)*p for j,p in enumerate(sorted(t[2] for t in tests)[:i+1])))
Path('environment354.json').write_text(json.dumps(res,allow_nan=False,indent=2)+'\n')

"""Partition log dominance on identical observations and design matrices."""
from pathlib import Path
import itertools,json
exec(Path('analysis/360_conditions.py').read_text().split('t.to_csv')[0])
shr=v.groupby(k)[['Crangon franciscorum','Crangon nigricauda']].sum().sum(axis=1)
add=pd.read_csv('data/361/additions.csv',index_col=0)
assert D.loc[add.index,'builder'].isna().all()
F=D.loc[D.index.intersection(V.columns.union(mat.columns))].copy()
diet=['macroalgae','microalgae','deposit','suspension','seagrass','dead_seagrass','animal']
F['mode']=t['mode']
F['material']=t.material.map(lambda a:'unknown' if a=='unknown' else ('blade' if a in ['algal thallus','blades or detritus'] else 'particles'))
F.loc[add.index,['mode','material']]=add[['mode','material']]
F.loc[F.builder==0,['mode','material']]='free'
new=add.index[add.structure=='tube']
old=D.builder.copy()
D.loc[new,'builder']=1
F['status']=D.builder
F.loc['Ampelisca agassizi','deposit']=np.nan
def audit():
    for a,b in itertools.combinations(F.dropna(subset=['status']).index,2):
        u,r=F.loc[a],F.loc[b]
        if not (u.status+r.status):continue
        diff=[i for i in diet if pd.notna(u[i]) and pd.notna(r[i]) and u[i]!=r[i]]
        complete=not F.loc[[a,b],diet].isna().any().any()
        for axis in ['mode','material']:
            if {u[axis],r[axis]} & {'unknown'} or pd.isna(u[axis]) or pd.isna(r[axis]):continue
            if u[axis]==r[axis] and complete and diff:kind='diet'
            elif u[axis]!=r[axis] and complete and not diff:kind='structure'
            else:continue
            row=dict(a=a,b=b,axis=axis,one=u[axis],two=r[axis],contrast=kind,changed='+'.join(diff))
            for name,Y,env in [('NEP',V,ne),('ZEN',mat,ze)]:
                idx=Y.reindex(columns=[a,b]).gt(0).all(axis=1)&env.d.gt(0)&env.epiphytes.ge(0)&env.m.ge(0)
                z=env[idx]
                row[name]=len(z)
                row[name+'_repeat']=int((z.groupby('block').size()>1).sum())
            yield row
auditdf=pd.DataFrame(audit())
auditdf.to_csv('contrasts361.csv',index=False)
def partition(Y,env,zen=False,moderate=True,reference='survey',pred=True):
    f=pairs(Y,env)
    f['p']=f.unit.map(ze.predation if zen else shr.gt(0).astype(float))
    if pred:f=f.dropna(subset=['p'])
    f=prepare(f)
    f=f[f.groupby('b').site.transform('nunique')>1].copy() if zen else match(f)
    for c in ['x','m','e','p']:f[c]-=f[c].mean()
    sets=[]
    res=dict(sites=f.site.nunique(),units=len(f),regions=sorted(f.region.unique()))
    for flag in [1,0]:
        A=Y.loc[f.unit,Y.columns.intersection(D.index[D.builder==flag])].to_numpy(float)
        A=A[:,(A>0).any(0)]
        assert (A>=0).all() and (A.sum(1)>0).all()
        sets.append(A)
        res['builders' if flag else 'free']=A.shape[1]
    def calc(omit):
        mask=(f.site!=omit).values
        h=f.loc[mask].copy()
        terms=[]
        for sign,A in zip([1,-1],sets):
            C=A[mask]
            P=(C>0).astype(float)
            def baseline(i):
                if reference=='median':
                    return np.array([np.median(x[x>0]) if x.max()>0 else 0 for x in C[i].T])
                return C[i].sum(0)/np.maximum(1,P[i].sum(0))
            base=np.zeros(len(C))
            for i in (h.groupby('region').indices.values() if reference=='region' else [np.arange(len(C))]):
                base[i]=P[i]@baseline(i)/P[i].sum(1)
            terms.extend([sign*np.log2(base),sign*np.log2(C.sum(1)/P.sum(1)/base)])
        h[['bc','ba','fc','fa']]=np.array(terms).T
        h['composition']=h.bc+h.fc
        h['abundance']=h.ba+h.fa
        assert np.allclose(h.y,h.composition+h.abundance)
        labels=['y','composition','abundance','bc','ba','fc','fa']
        def fit(r,g):
            x,e,m,p=r[['x','e','m','p']].to_numpy(float).T
            L=[x,e,m,x*e]
            if pred:L.append(p)
            if moderate:L.extend([x*m,e*m,x*e*m])
            w=demean(np.column_stack([*L,r[labels].to_numpy(float)]),r[g].to_numpy(str))
            beta,_,rank,_=np.linalg.lstsq(w[:,:len(L)],w[:,len(L):],rcond=None)
            if rank<len(L):return np.full(len(labels),np.nan)
            assert np.allclose(beta[:,0],beta[:,1]+beta[:,2])
            return beta[3]
        between=fit(h.groupby(['site','b'],as_index=False).mean(numeric_only=True),'b')
        vals={'between':between}
        if not zen:
            vals['within']=fit(h,'w')
            vals['gap']=vals['within']-between
        return {k:dict(zip(labels,w)) for k,w in vals.items()}
    full=calc('')
    drops=[calc(s) for s in sorted(f.site.unique())]
    for scale,params in full.items():
        out=res[scale]={}
        for k,a in params.items():
            if not np.isfinite(a):continue
            d=np.array([j[scale][k] for j in drops])
            r=out[k]=dict(beta=a)
            if np.isfinite(d).all():
                se=d.std()*np.sqrt(len(d)-1)
                err=student.ppf(.975,len(d)-1)*se
                r.update(ci=[a-err,a+err],stable=int((a*d>0).sum()))
    return res
results={}
for key,Y,env in [('NEP',V,ne),('ZEN',mat,ze)]:
    z=key=='ZEN'
    R=results[key]={}
    for label,extra,kw in [('original',[],{}),('expanded',new,{}),('region',new,dict(reference='region')),('median',new,dict(reference='median')),('additive',new,dict(moderate=False)),('no_pred',new,dict(pred=False)),('burrows',add.index,{}),('photis',list(new)+['Photis brevipes'],{})]:
        D['builder']=old.copy()
        if len(extra):D.loc[extra,'builder']=1
        R[label]=partition(Y,env,z,**kw)
    D['builder']=old.copy()
    D.loc[new,'builder']=1
    exec(Path('analysis/360_conditions.py').read_text().split('assert shr.sum()==17')[1].split('ans={}')[0])
    R['same_pair']=model(fixed_pairs(Y,env),z)
# Pair-specific intercepts absorb constant trait differences. Estimate whether a
# builder's relative epiphyte consumption modifies x:e after controlling for
# x:m, e:m, x:e:m and predator detection where variable.
def trials(Y,env,zen):
    a=fixed_pairs(Y,env)
    i,j=a.taxon.str.split(' vs ',expand=True).values.T
    a['z']=np.log1p(D.best_epi.reindex(i).values)-np.log1p(D.best_epi.reindex(j).values)
    a['p']=a.unit.map(ze.predation if zen else shr.gt(0).astype(float))
    a=prepare(a.dropna())
    a=a[a.groupby('b').site.transform('nunique')>1].copy() if zen else match(a)
    info=dict(units=a.unit.nunique(),sites=a.site.nunique(),pairs=sorted(a.taxon.unique()))
    if info['sites']<6:return info
    cols=['x','e','m','p','z','y']
    for c in cols[:-1]:a[c]-=a[c].mean()
    agg=a.groupby(['b','site'],as_index=False)[cols].mean()
    def fit(r,g,omit):
        h=r[r.site!=omit]
        x,e,m,p,z,y=h[cols].to_numpy(float).T
        X=[x,e,m,x*e,x*m,e*m,x*e*m,x*z,e*z,x*e*z]
        if a.p.nunique()>1:X.append(p)
        W=demean(np.column_stack([*X,y]),h[g].to_numpy(str))
        b,_,rank,_=np.linalg.lstsq(W[:,:-1],W[:,-1],rcond=None)
        if rank<len(X) or len(h)-h[g].nunique()<rank+2:return np.nan
        return b[9]
    def calc(omit):
        B=fit(agg,'b',omit)
        if zen:return [B]
        W=fit(a,'w',omit)
        return [B,W,W-B]
    drop=np.array([calc(s) for s in sorted(a.site.unique())])
    for name,beta,d in zip(['between','within','gap'],calc(''),drop.T):
        if not np.isfinite(beta):continue
        info[name]=dict(beta=beta)
        if np.isfinite(d).all():
            err=d.std()*np.sqrt(len(d)-1)*student.ppf(.975,len(d)-1)
            info[name]['ci']=[beta-err,beta+err]
    return info
for k1,y1,h1 in [('NEP',V,ne),('ZEN',mat,ze)]:
    results[k1]['feeding']=trials(y1,h1,k1=='ZEN')
Path('turnover361.json').write_text(json.dumps(results,indent=2,allow_nan=False))

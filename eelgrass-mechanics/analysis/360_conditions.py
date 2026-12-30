"""Moderation of paired interaction differences. Separate within and among data."""
from pathlib import Path
import json
exec(Path('analysis/359_reversal.py').read_text().split('def slope(')[0])
t=pd.read_csv('data/360/evidence.csv').set_index('taxon')
assert t.index.is_unique and set(t.index)==set(D.index[D.builder.eq(1)])
t=t.join(D[['macroalgae','deposit','suspension','lit_diet','extra_diet','best_epi','best_det','zen_source','best_source']])
t.to_csv('traits360.csv',float_format='%.7g')
shr=v.groupby(k)[['Crangon franciscorum','Crangon nigricauda']].sum().sum(axis=1)
assert shr.sum()==17
def model(f,zen=False,mod='m',exclude=False,local=False,reduced=False):
    f=f.copy()
    f['p']=f.unit.map(ze.predation if zen else shr.gt(0).astype(float))
    f=prepare(f.dropna(subset=['p']))
    if exclude:f=f[f.p==0]
    if not zen:f=match(f)
    else:f=f[f.groupby('b').site.transform('nunique')>1].copy()
    n=f.site.nunique()
    out=dict(n=n,units=f.unit.nunique(),regions=sorted(f.region.unique()),taxa=sorted(f.taxon.unique()),rows=len(f),positive_units=f.loc[f.p>0,'unit'].nunique())
    if n<6:return out
    u=f.drop_duplicates('unit')
    lo,hi=u[mod].quantile([.25,.75])
    out['levels']=[float(np.expm1(a) if mod=='m' else a) for a in [lo,hi]]
    for c in ['x','e','m','p']:f[c]=f[c]-u[c].mean()
    center=u[mod].mean()
    def design(r,g):
        x,e,m,p=r[['x','e','m','p']].to_numpy(float).T
        z=m if mod=='m' else p
        h=r[g].to_numpy(str)
        X=[x,e,m,x*e]
        if zen or (not exclude and f.p.nunique()>1):X.append(p)
        if local and g=='w':
            dx,de=demean(np.column_stack([x,e]),h).T
            X[3]=dx*de
            X.extend([dx*(e-de),de*(x-dx)])
        if not reduced:X.extend([x*z,e*z,X[3]*z])
        return np.column_stack([r.y,*X]),h,r.site.to_numpy(str)
    B=design(f.groupby(['site','b'],as_index=False)[['x','e','m','p','y']].mean(),'b')
    W=design(f,'w')
    def fit(data,omit):
        a,g,s=data
        i=s!=omit
        R=demean(a[i],g[i])
        b,_,rank,_=np.linalg.lstsq(R[:,1:],R[:,0],rcond=None)
        if rank<len(b) or len(R)-len(set(g[i]))<rank+2:return np.full(4,np.nan)
        if reduced:return np.array([b[3],np.nan,np.nan,np.nan])
        return np.array([b[3],b[3]+(lo-center)*b[-1],b[3]+(hi-center)*b[-1],b[-1]])
    def both(s):
        b=fit(B,s)
        if zen:return b
        w=fit(W,s)
        return np.r_[b,w,w-b]
    jack=np.array([both(s) for s in sorted(set(f.site))])
    labels=[a+'_'+c for a in ['between','within','difference'] for c in ['mean','low','high','modifier']]
    for name,val,drops in zip(labels,both(''),jack.T):
        if not np.isfinite(val):continue
        r=out[name]=dict(beta=val)
        if np.isfinite(drops).all():
            se=drops.std()*np.sqrt(n-1)
            err=se*student.ppf(.975,n-1)
            r.update(ci=[val-err,val+err],p=2*student.sf(abs(val/se),n-1),same_sign=int((drops*val>0).sum()))
    return out
ans={}
for key,Y,env,zen in [('NEP',V,ne,False),('ZEN',mat,ze,True)]:
    R=ans[key]={}
    a=pairs(Y,env)
    for label,frame in [('guild',a),('species',pairs(Y,env,split=True)),('sum',pairs(Y,env,all_counts=True))]:
        R[label]=model(frame,zen)
        R[label+'_additive']=model(frame,zen,reduced=True)
        if zen:R[label+'_pred']=model(frame,True,'p')
        else:
            R[label+'_exclude']=model(frame,exclude=True)
            R[label+'_local']=model(frame,local=True)
    for label,mask in dict(food=t.macroalgae.eq(1),nonfood=t.macroalgae.eq(0),blade=t['mode'].eq('blade'),surface=t['mode'].isin(['surface','flexible']),sediment=t['mode'].isin(['sediment','flexible']),known=t['mode'].ne('unknown'),particles=~t.material.isin(['unknown','algal thallus','blades or detritus']),lacertosa=t.index=='Ampithoe lacertosa').items():
        R[label]=model(pairs(Y,env,focal=t.index[mask]),zen)
    for sp in sorted(pairs(Y,env,split=True).taxon.unique()):
        R['omit '+sp]=model(pairs(Y.drop(columns=sp),env),zen)
    # Joint diet, material and anchoring contrasts. Unknown is excluded.
    a=prepare(pairs(Y,env,split=True))
    a['p']=a.unit.map(ze.predation if zen else shr.gt(0).astype(float))
    a['diet']=a.taxon.map(t.macroalgae)
    a['plant']=a.taxon.map(t['mode'].map(dict(blade=1,surface=0,sediment=0,flexible=0)))
    a['attach']=a.taxon.map(t['mode'].map(dict(blade=1,surface=1,sediment=0,flexible=1)))
    a=a.dropna()
    a=match(a) if not zen else a[a.groupby('b').site.transform('nunique')>1]
    info=R['joint']=dict(taxa=sorted(a.taxon.unique()),n=a.site.nunique(),units=a.unit.nunique())
    def joint(frame,g):
        x,e,m,p=frame[['x','e','m','p']].to_numpy().T
        X=[x,e,m,p,x*e]
        for h in ['diet','plant','attach']:
            z=frame[h].to_numpy()
            X.extend([x*z,e*z,x*e*z])
        group=frame[g].to_numpy(str)
        w=demean(np.column_stack([frame.y,*X]),group)
        b,_,rank,_=np.linalg.lstsq(w[:,1:],w[:,0],rcond=None)
        return [int(rank),len(X),len(frame)-len(set(group))],b[[7,10,13]]
    bb=a.groupby(['site','b'],as_index=False).mean(numeric_only=True)
    for label,r,g in [('between',bb,'b')]+([] if zen else [('within',a,'w')]):
        status,betas=joint(r,g)
        info[label+'_rank_terms_df']=status
        if status[0]==status[1] and status[2]>=status[1]+2:
            info[label+'_exploratory']=betas.tolist()
with open('conditions360.json','w') as fp:json.dump(ans,fp,indent=2,allow_nan=False)

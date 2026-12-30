"""Test joint habitat response with zeros retained. No pooling across surveys."""
from pathlib import Path
exec(Path('analysis/361_turnover.py').read_text().split('def audit():')[0])
assert v[V.columns].notna().all().all()
def panel(Y,env,zen=False,variant='main'):
    f=env.copy()
    f['p']=f.predation if zen else shr.gt(0).astype(float)
    f=f[f.d.gt(0)&f.epiphytes.ge(0)&f.m.ge(0)&f.p.notna()].copy()
    if variant=='no_shrimp':f=f[f.p==0].copy()
    if variant=='common':
        a=match(prepare(pairs(Y,env)))
        f=f.loc[f.index.intersection(a.unit)].copy()
    f['x']=np.log2(f.d)
    f['e']=f.epiphytes if variant in ['raw','common'] else np.log1p(f.epiphytes/f.loc[f.epiphytes>0,'epiphytes'].median())
    f['m']=np.log1p(f.m)
    for c in ['x','e','m','p']:f[c]-=f[c].mean()
    meta=dict(units=len(f),sites=f.site.nunique(),regions=sorted(f.region.unique()),pred_positive=int((env.predation.loc[f.index]>0).sum() if zen else shr.loc[f.index].gt(0).sum()))
    for i,key in enumerate(['free','build']):
        cols=Y.columns.intersection(D.index[D.builder==i])
        if variant=='no_caprella':cols=cols[~cols.str.startswith('Caprella ')]
        a=Y.loc[f.index,cols]
        assert a.notna().all().all() and a.ge(0).all().all()
        meta[key]=sorted(a.columns[a.sum()>0])
        n=a.sum(axis=1)
        f[key+'_seen']=n.gt(0).astype(float)
        f[key+'_rich']=a.gt(0).sum(axis=1)
        f[key+'_total']=np.log2(1+n)
        f[key+'_positive']=np.log2(n.where(n>0))
        f[key+'_mean']=np.log2(n.where(n>0)/f[key+'_rich'].replace(0,np.nan))
        meta[key+'_seen']=int(n.gt(0).sum())
    f['adv']=f.build_total-f.free_total
    f['coadv']=f.build_mean-f.free_mean
    f['seen_gap']=f.build_seen-f.free_seen
    outcomes=['free_seen','build_seen','seen_gap','free_rich','build_rich','free_total','build_total','adv']
    def run(h,ys):
        h=h.copy()
        if not zen:
            h=h[h.groupby('block').x.transform('nunique').gt(1)&h.groupby('block').e.transform('nunique').gt(1)]
        h=h[h.groupby('region').site.transform('nunique').gt(1)].copy()
        info=dict(n=len(h),sites=h.site.nunique(),regions=h.region.nunique())
        if info['sites']<10:return info
        def design(r,g):
            x,e,m,p=r[['x','e','m','p']].to_numpy(float).T
            group=r[g].to_numpy(str)
            if variant=='local' and g=='block':
                x,e,m=demean(np.column_stack([x,e,m]),group).T
            X=[x,e,x*e,m]
            if variant not in ['no_shrimp','no_pred'] and np.ptp(p)>0:X.append(p)
            if variant in ['macro','common']:X.extend([x*m,e*m,x*e*m])
            if variant=='pressure':X.extend([x*p,e*p,x*e*p])
            l,u=np.quantile(x,[.25,.75]);a,b=np.quantile(e,[.25,.75])
            support=[int(s.sum()) for s in [(x>=u)&(e>=b),(x<=l)&(e>=b),(x>=u)&(e<=a),(x<=l)&(e<=a)]]
            info[g+'_corners']=support
            # change high-high vs low-low, vs mixed, then difference-in-differences
            C=np.array([[u-l,b-a,u*b-l*a],[u-l,0,(u-l)*b],[0,b-a,(b-a)*u],[0,0,(u-l)*(b-a)],[0,0,1]])
            return np.column_stack([*X,r[ys].to_numpy(float)]),group,r.site.to_numpy(str),C,len(X)
        B=design(h.groupby(['site','region'],as_index=False)[['x','e','m','p']+ys].mean(),'region')
        if not zen:W=design(h,'block')
        def fit(des,omit):
            M,g,s,C,n=des
            ix=s!=omit
            R=demean(M[ix],g[ix])
            b,_,rank,_=np.linalg.lstsq(R[:,:n],R[:,n:],rcond=None)
            if rank<n or len(R)-len(set(g[ix]))<n+2:return np.full((5,len(ys)),np.nan)
            return C@b[:3]
        def both(omit):
            b=fit(B,omit)
            if zen:return np.array([b])
            w=fit(W,omit)
            return np.array([w,b,w-b])
        full=both('')
        drops=np.array([both(s) for s in sorted(h.site.unique())])
        ns=len(drops)
        err=drops.std(axis=0)*np.sqrt(ns-1)*student.ppf(.975,ns-1)
        for i,scale in enumerate(['between'] if zen else ['within','between','gap']):
            target=info[scale]={}
            for j,contrast in enumerate(['HH_LL','HH_LH','HH_HL','DID','xe']):
                if scale=='gap' and contrast!='xe':continue
                for k0,y in enumerate(ys):
                    est=full[i,j,k0];ci=err[i,j,k0]
                    if np.isfinite(est):
                        target.setdefault(y,{})[contrast]=[est,est-ci,est+ci] if np.isfinite(ci) else [est]
        return info
    meta['all']=run(f,outcomes)
    if variant in ['main','common','macro','no_caprella']:
        for y in ['free_positive','build_positive','coadv']:
            meta[y]=run(f[f[y].notna()],[y])
    return meta
out={}
for name,Y,env,z in [('NEP',V,ne,False),('ZEN',mat,ze,True)]:
    out[name]={i:panel(Y,env,z,i) for i in ['main','raw','macro','no_pred','no_caprella']+(['pressure'] if z else ['local','no_shrimp','common'])}
assert out['NEP']['main']['units']==473 and out['ZEN']['main']['units']==33
np.testing.assert_allclose(out['NEP']['common']['coadv']['gap']['coadv']['xe'][0]*pairs(V,ne).epiphytes.std(),6.5833523473,atol=1e-6)

# Compare observed combinations relative to the same block (or coast for ZEN).
# Include all complete transects when defining site means. Retain ties as low.
def observed(Y,env,zen=False):
    f=env.copy()
    f['p']=f.predation if zen else shr.gt(0).astype(float)
    f=f[f.d.gt(0)&f.epiphytes.ge(0)&f.m.ge(0)&f.p.notna()].copy()
    f['m']=np.log1p(f.m)
    a=Y.loc[f.index,Y.columns.intersection(D.index[D.builder==0])]
    b=Y.loc[f.index,Y.columns.intersection(D.index[D.builder==1])]
    c=a.loc[:,~a.columns.str.startswith('Caprella ')]
    for k0,A in [('free',a),('build',b),('other',c)]:
        f[k0+'_rich']=A.gt(0).sum(axis=1)
        f[k0+'_seen']=A.sum(axis=1).gt(0).astype(float)
        f[k0+'_total']=np.log2(1+A.sum(axis=1))
    f['adv']=f.build_total-f.free_total
    f['other_adv']=f.build_total-f.other_total
    f['share']=b.sum(axis=1)/(b.sum(axis=1)+a.sum(axis=1)).replace(0,np.nan)
    metrics=['free_seen','free_rich','free_total','build_seen','build_rich','build_total','adv','other_rich','other_total','other_adv']
    def fit(r,g,ys):
        r=r.copy()
        r['cell']=''
        for col in ['d','epiphytes']:
            r['cell']+=np.where(r[col]>r.groupby(g)[col].transform('median'),'H','L')
        z=r.cell.to_numpy()
        h=r[g].to_numpy(str)
        site=r.site.to_numpy(str)
        A=np.column_stack([z=='LH',z=='HL',z=='HH',r.m,r.p,r[ys].to_numpy()])
        def calc(mask):
            R=demean(A[mask],h[mask])
            coef,_,rank,_=np.linalg.lstsq(R[:,:5],R[:,5:],rcond=None)
            if rank<5:return np.full((5,len(ys)),np.nan)
            l,u,t=coef[:3]
            return np.array([t,t-l,t-u,t-(l+u)/2,t-l-u])
        b=calc(site!='')
        ds=np.array([calc(site!=s) for s in sorted(set(site))])
        err=ds.std(axis=0)*np.sqrt(len(ds)-1)*student.ppf(.975,len(ds)-1)
        res=dict(cells={i:int((z==i).sum()) for i in ['LL','LH','HL','HH']},sites=len(ds),blocks=len(set(h)))
        for i,label in enumerate(['HH_LL','HH_LH','HH_HL','HH_mixed','DID']):
            for j,y in enumerate(ys):
                est=b[i,j];ci=err[i,j]
                if np.isfinite(est):res.setdefault(y,{})[label]=[est,est-ci,est+ci] if np.isfinite(ci) else [est]
        return res
    answer={}
    for label,g in ([('between','region')] if zen else [('within','block'),('between','region')]):
        r=f if g=='block' else f.groupby(['region','site'],as_index=False)[metrics+['share','d','epiphytes','p','m']].mean()
        ans=fit(r,g,metrics)
        ans['fraction']=fit(r.dropna(subset=['share']),g,['share'])
        answer[label]=ans
    return answer
out['NEP']['observed']=observed(V,ne)
out['ZEN']['observed']=observed(mat,ze,True)
def rounded(o):
    if isinstance(o,dict):return {k:rounded(v) for k,v in o.items()}
    if isinstance(o,list):return [rounded(i) for i in o]
    return round(o,7) if isinstance(o,float) else o
Path('release362.json').write_text(json.dumps(rounded(out),allow_nan=False,separators=(',',':')))

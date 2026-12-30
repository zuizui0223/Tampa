"""Relative habitat response of documented clingers. Grip force is not observed."""
from pathlib import Path
exec(Path('analysis/362_release.py').read_text().split('def panel(')[0])
evidence=pd.read_csv('data/363/contact.csv',index_col=0)
assert evidence.index.is_unique and not len(evidence.index.difference(D.index))
T=D.loc[D.index.intersection(V.columns.union(mat.columns)),['builder','motility','zen_source','habit']].join(evidence)
T['builder_basis']=np.select([T.index.isin(new),T.builder.eq(1),T.builder.eq(0)],['361 tube records','356 builder','356 free'],default='unresolved')
T['contact']=T.contact.fillna('unknown')
T['documented']=T.contact.eq('cling')&T.evidence.isin(['behavior','morphology'])
for lab,Y in [('NEP',V),('ZEN',mat)]:T[lab+'_in_matrix']=T.index.isin(Y.columns)
T.index.name='taxon'
T.to_csv('traits363.csv',float_format='%.0f')
free=T[T.builder.eq(0)]
high=free.index[free.documented]
swim=free.index[free.motility.eq('Swimmer')]
crawl=free.index[(free.motility=='Crawler')&~free.documented&(free.contact=='unknown')]
off=high[~high.str.startswith('Caprella ')]
assert not len(high.intersection(swim))
cases={'main':(high,swim),'noncap':(off,swim),'observed_behavior':(high.intersection(free.index[free.evidence=='behavior']),swim),
       'contact_sources':(high,free.index[free.contact=='swimming']),'crawler_screen':(high,crawl),
       'noncap_crawler':(off,crawl),'noncap_proxy':(off.union(['Podocerus fulanus']),swim)}
def calculate(Y,env,zen,h,l,variant='median'):
    f=env.copy()
    f['p']=f.predation if zen else shr.gt(0).astype(float)
    f=f[f.d.gt(0)&f.epiphytes.ge(0)&f.m.ge(0)&f.p.notna()].copy()
    f['m']=np.log1p(f.m)
    available=Y.loc[f.index,Y.columns.intersection(T.index[T.builder.notna()])]
    total=available.sum(axis=1).replace(0,np.nan)
    data=[];pool={}
    for reg,r in f.groupby('region'):
        A=available.loc[r.index]
        cols=A.columns[A.sum()>0]
        H=sorted(cols.intersection(h));L=sorted(cols.intersection(l))
        if not H or not L:continue
        pool[reg]=[H,L]
        r=r.copy()
        for name,c in [('high',H),('ref',L)]:
            r[name+'_seen']=A[c].gt(0).mean(axis=1)
            r[name+'_share']=A[c].sum(axis=1)/len(c)/total.loc[r.index]
            r[name+'_log']=np.log2(A[c]+1).mean(axis=1)
        for y in ['seen','share','log']:r['delta_'+y]=r['high_'+y]-r['ref_'+y]
        data.append(r)
    res={'pools':pool}
    if not data:return res
    a=pd.concat(data)
    def design(r,g):
        if variant=='continuous':
            x=np.log2(r.d);e=np.log1p(r.epiphytes/r.loc[r.epiphytes>0,'epiphytes'].median())
            x=(x-x.quantile(.25))/(x.quantile(.75)-x.quantile(.25))
            e=(e-e.quantile(.25))/(e.quantile(.75)-e.quantile(.25))
        else:
            x=(r.d>r.groupby(g).d.transform('median')).astype(float)
            e=(r.epiphytes>r.groupby(g).epiphytes.transform('median')).astype(float)
        m=r.m-r.m.mean()
        X=[x,e,x*e,m]
        if variant!='no_pred' and r.p.nunique()>1:X.append(r.p)
        if variant=='macro':X.extend([x*m,e*m,x*e*m])
        keep=r[ys].notna().all(axis=1).to_numpy()
        return np.column_stack([*X,r[ys]])[keep],r[g].to_numpy(str)[keep],r.site.to_numpy(str)[keep],len(X)
    for label,metrics in [('all',['seen','log']),('composition',['share'])]:
        ys=[p+'_'+m for m in metrics for p in ['high','ref','delta']]
        z=a
        agg=z.groupby(['region','site'],as_index=False)[['d','epiphytes','m','p']+ys].mean()
        B=design(agg,'region')
        if not zen:W=design(z,'block')
        def fit(t,omit):
            A,g,s,n=t
            keep=s!=omit
            empty=np.full((3,len(ys)),np.nan)
            if not keep.any():return empty
            R=demean(A[keep],g[keep])
            if not np.isfinite(R).all():return empty
            b,_,rank,_=np.linalg.lstsq(R[:,:n],R[:,n:],rcond=None)
            if rank<n or len(R)-len(set(g[keep]))<n+2:return empty
            return np.array([b[0]+b[1]+b[2],b[0]/2+b[1]/2+b[2],b[2]])
        def both(s):
            b=fit(B,s)
            if zen:return np.array([b])
            w=fit(W,s)
            return np.array([w,b,w-b])
        full=both('')
        delete=np.array([both(s) for s in sorted(set(B[2]))])
        ns=len(delete)
        err=delete.std(axis=0)*np.sqrt(ns-1)*student.ppf(.975,ns-1)
        obj=res[label]=dict(n=len(z.dropna(subset=ys)),sites=ns)
        for i,key in enumerate(['between'] if zen else ['within','between','gap']):
            obj[key]={}
            for j,what in enumerate(['HH_LL','HH_mixed','interaction']):
                if variant!='median' and j==1:continue
                if variant=='continuous' and key=='gap':continue
                for k0,y in enumerate(ys):
                    b=full[i,j,k0];u=err[i,j,k0]
                    if not np.isfinite(b):continue
                    vals=[b,b-u,b+u] if np.isfinite(u) else [b]
                    obj[key].setdefault(what,{})[y]=[round(float(w),7) for w in vals]
    return res
out={}
for key,Y,E0,zen in [('NEP',V,ne,False),('ZEN',mat,ze,True)]:
    d=out[key]={}
    for case,(H,L) in cases.items():d[case]=calculate(Y,E0,zen,H,L)
    for sp,ref in [('Caprella californica','Pontogeneia rostrata'),('Caprella laeviuscula','Pontogeneia rostrata'),('Phtisica marina','Gammarus locusta'),('Paracaprella tenuis','Gammarus mucronatus')]:
        d['pair '+sp+' vs '+ref]=calculate(Y,E0,zen,[sp],[ref])
    for variant in ['continuous','macro','no_pred']:d[variant]=calculate(Y,E0,zen,high,swim,variant)
    for sp in high.intersection(Y.columns):
        if Y[sp].sum()==0:continue
        a=calculate(Y,E0,zen,high.drop(sp),swim)
        d['omit '+sp]={s:{y:a[label][s].get('HH_LL',{}).get(y) for y,label in [('delta_seen','all'),('delta_share','composition')]} for s in (['between'] if zen else ['within','between'])} if a['pools'] else {}
Path('grip363.json').write_text(json.dumps(out,allow_nan=False,separators=(',',':')))

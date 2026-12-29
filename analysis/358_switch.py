"""Conditional local dominance. Hold environment and animals to the same units."""
from pathlib import Path
exec(Path('analysis/357_dual.py').read_text().split('dual=[')[0])
from scipy.stats import t as student
E=pd.read_csv('data/358/evidence.csv').set_index('taxon')
assert E.index.is_unique
strict=E.index[E['class'].isin(['direct','compiled'])]
expanded=strict.union(E.index[E['class']=='mixed'])
assert len(strict)==8 and len(expanded)==9
v=q[~q[k].isin(bad)].copy()
v=v[v.groupby(k)[k].transform('size')==2]
V=v.groupby(k)[D.index.intersection(v.columns).tolist()].sum()
B=b.set_index(k).loc[V.index]
S=B.Region+'.'+B.SiteCode
A=v.groupby(k)['Macroalgae.WetMass.g'].mean()
ne=pd.DataFrame(dict(site=S,region=B.Region,d=B.DensityShootsMean,m=A,blade=B.BladeAreaMean,
    epiphytes=B.EpiphytePerAreaMean,block=S+'.'+B.Year.astype(str)+'.'+B.TidalHeight))
ze=pd.DataFrame(dict(site=mat.index,region=sites.Coast,d=density,m=sites['Mean.Macroalgae.g.m2'],
    blade=sites['Longest.Leaf.Length.cm.'],temperature=sites['Temperature.C'],predation=sites['Mean.Pred.Amphipod']))
mg=pd.read_csv('data/353/marinegeo.csv',index_col=0)
ax=pd.read_csv('data/353/axiom.csv',index_col=0)
for label,Y in [('ZEN',mat),('NEP',V),('MarineGEO',mg),('AxIOM',ax)]:
    E[label+'_positive_units']=[int(Y[s].gt(0).sum()) if s in Y else None for s in E.index]
E.to_csv('screen358.csv')
def fit(data,within=False,moderator='m',controls=(),local_product=False):
    g='block' if within else 'region'
    cols=list(dict.fromkeys(['site','region',g,'d','m','y',moderator,*controls]))
    f=data[cols].dropna().copy()
    f=f[f.groupby(g).d.transform('nunique')>1].copy()
    out=dict(n=len(f),sites=f.site.nunique(),blocks=f[g].nunique())
    if len(f)<6:return out
    x=np.log2(f.d)
    w=np.log1p(f[moderator]) if moderator in ['m','blade','epiphytes'] else f[moderator]
    if w.std()==0:return out
    z1=(w-w.mean())/w.std()
    h=pd.DataFrame(dict(y=f.y,x=x-x.mean(),z=z1,xz=(x-x.mean())*z1))
    if local_product:
        # Remove contextual interactions of the two group means with local deviations.
        mx=x.groupby(f[g]).transform('mean')
        mz=z1.groupby(f[g]).transform('mean')
        h['xz']=(x-mx)*(z1-mz)
        h['context_x']=(x-mx)*(mz-z1.mean())
        h['context_z']=(mx-x.mean())*(z1-mz)
    if moderator!='m':h['algae']=np.log1p(f.m)
    for c in controls:h[c]=np.log1p(f[c]) if c in ['blade','epiphytes'] else f[c]
    r=h-h.groupby(f[g]).transform('mean')
    X=r.values[:,1:];Y=r.y.values
    N,P=X.shape
    df=N-P-out['blocks']
    if df<3 or np.linalg.matrix_rank(X)<P:return out
    inv=np.linalg.inv(X.T@X)
    beta=inv@X.T@Y
    # Cluster sandwich with finite sample correction, site is the independent unit.
    scores=pd.DataFrame(X*(Y-X@beta)[:,None],index=f.index).groupby(f.site).sum().values
    G=len(scores)
    if G<6:return out
    cov=inv@scores.T@scores@inv*(G/(G-1))*((N-1)/df)
    df=min(df,G-1)
    def est(l):
        b=l@beta
        se=np.sqrt(max(0,l@cov@l))
        d=student.ppf(.975,df)*se
        return dict(beta=b,lo=b-d,hi=b+d,p=2*student.sf(abs(b)/se,df) if se else None)
    I=np.eye(P)
    out['interaction']=est(I[2])
    out['mean_slope']=est(I[0])
    if local_product:return out
    for name,p in [('low',.25),('high',.75)]:
        z0=z1.quantile(p)
        out[name]=dict(value=float(np.expm1(w.mean()+z0*w.std()) if moderator in ['m','blade','epiphytes'] else w.mean()+z0*w.std()),**est(I[0]+z0*I[2]))
    cut=-beta[0]/beta[2] if abs(beta[2])>1e-10 else np.inf
    if z1.min()<cut<z1.max():
        left=z1<cut
        overlap=set(f.loc[left,g])&set(f.loc[~left,g])
        out['crossing']=dict(value=float(np.expm1(w.mean()+cut*w.std()) if moderator in ['m','blade','epiphytes'] else w.mean()+cut*w.std()),below=int(left.sum()),above=int((~left).sum()),shared_blocks=len(overlap),
         density_overlap=[max(f.d[left].min(),f.d[~left].min()),min(f.d[left].max(),f.d[~left].max())])
    return out
def frame(m,env,top,ref):
    def avg(cols):
        a=m[m.columns.intersection(cols)]
        return a.where(a>0).mean(axis=1)
    y=np.log2(avg(top)/avg(ref))
    f=env.assign(y=y)
    return f[f.d.gt(0)&f.m.ge(0)&y.notna()]
def between(f):
    return f.groupby(['site','region'],as_index=False).mean(numeric_only=True)
def panel(m,env,nep=False):
    out={}
    free=D.index[D.builder.eq(0)]
    refs={'free':free,'eating_free':D.index[D.builder.eq(0)&D.macroalgae.eq(1)],
          'other_eating_builders':D.index[D.builder.eq(1)&D.macroalgae.eq(1)].difference(expanded),
          'nonalgal_diet_builders':D.index[D.builder.eq(1)&D.macroalgae.eq(0)]}
    for cat,top in [('strict',strict),('inclusive',expanded)]:
        if nep and cat=='inclusive':continue
        for key,ref in refs.items():
            f=frame(m,env,top,ref)
            a=between(f)
            result=dict(eligible=len(f),between=fit(a))
            if nep:result['within']=fit(f,True)
            if key=='free':
                result['per_region']=f.region.value_counts().to_dict()
                result['site_means']=json.loads(a.to_json(orient='records'))
                result['omit_region']={i:fit(a[a.region!=i]) for i in a.region.unique()}
                result['adjusted']=fit(a,controls=['blade'])
                result['regional']={i:fit(t) for i,t in a.groupby('region')}
                if nep:
                    result['within_adjusted']=fit(f,True,controls=['blade'])
                    result['within_omit_region']={i:fit(f[f.region!=i],True) for i in f.region.unique()}
                for mod in (['blade','epiphytes'] if nep else ['blade','predation','temperature']):
                    result['by_'+mod]=fit(a,False,mod)
                    if nep:result['within_'+mod]=fit(f,True,mod)
            out[cat+'_'+key]=result
    return out
out={'ZEN':panel(mat,ze),'NEP':panel(V,ne,True)}
# Single family of estimable moderator screens, no independent counting of nested ZEN subsets.
L=[]
for stage,key in [('ZEN','inclusive_free'),('NEP','strict_free')]:
    for name,r in out[stage][key].items():
        if name in ['between','within'] or name.startswith(('by_','within_blade','within_epiphytes')):
            if 'interaction' in r:L.append(r['interaction'])
adjusted=0
for i,r in enumerate(sorted(L,key=lambda d:d['p'])):
    adjusted=min(1,max(adjusted,(len(L)-i)*r['p']))
    r['holm']=adjusted
out['family_size']=len(L)
free=D.index[D.builder.eq(0)]
f=frame(V,ne,strict,free)
out['local_product']={m:fit(f,True,m,local_product=True) for m in ['m','epiphytes']}
out['epiphyte_deletion']={g:{'within':fit(a,True,'epiphytes'),'between':fit(between(a),False,'epiphytes')} for g in f.region.unique() for a in [f[f.region!=g]]}
a=frame(mat,ze,expanded,free).copy()
a['species']=np.where(mat.loc[a.index,'Ampithoe longimana']>0,'longimana','lacertosa')
a['region']=a.region+'.'+a.species
out['species_coast']=fit(a)
out['without_MX']=fit(a[~a.index.str.startswith('MX.')])
out['longimana_only']=fit(a[a.species=='longimana'])
out['leave_one_site']={}
for k0,d0 in [('ZEN',a),('NEP',between(f))]:
    vals=[fit(d0[d0.site!=i]) for i in d0.site.unique()]
    out['leave_one_site'][k0]={v:[t0[v]['beta'] for t0 in vals if v in t0] for v in ['interaction','mean_slope']}

Path('switch358.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

from pathlib import Path
exec(Path('analysis/356_density.py').read_text().split("D=pd.read_csv")[0])
D=pd.read_csv('results/amphipods356.csv',index_col=0)
dual=['Ampithoe lacertosa','Peramphithoe humeralis','Cymadusa filosa']
def fit(y,s,x,m,cluster=None):
    a=pd.DataFrame(dict(y=y,s=s,x=x,m=m,c=cluster if cluster is not None else s)).dropna()
    a=a[a.groupby('s').x.transform('nunique')>1]
    out=dict(n=len(a),blocks=a.s.nunique(),clusters=a.c.nunique())
    if len(a)<6:return out
    # One SD of log1p macroalgae. Reference is its analytic-sample mean.
    a['m']=(a.m-a.m.mean())/a.m.std()
    a['x']=a.x-a.x.mean()
    a['xm']=a.x*a.m
    w=a[['y','x','m','xm']]-a.groupby('s')[['y','x','m','xm']].transform('mean')
    if w.isna().any().any():return out
    Y=w.y.values
    X=w[['x','m','xm']].values
    rng=np.random.default_rng(357)
    for name,j,design in [('additive_density',0,X[:,:2]),('mean_density',0,X),('interaction',2,X)]:
        if len(a)-a.s.nunique()-design.shape[1]<3 or np.linalg.matrix_rank(design)<design.shape[1]:continue
        W=np.delete(design,j,axis=1)
        res=lambda v:v-W@np.linalg.lstsq(W,v,rcond=None)[0]
        xx=res(design[:,j])
        yy=res(Y)
        obs=xx@yy
        if cluster is None:
            ix=np.tile(np.arange(len(a)),(9999,1))
            for l in a.groupby('s').indices.values():
                ix[:,l]=l[rng.random((len(ix),len(l))).argsort(1)]
            null=yy[ix]@xx
        else:
            U=pd.Series(xx*yy,index=a.index).groupby(a.c).sum().values
            null=rng.choice([-1,1],size=(9999,len(U)))@U
        p=float((1+sum(abs(null)>=abs(obs)-1e-10))/10000)
        out[name]=dict(beta=obs/(xx@xx),p=p if cluster is None or a.c.nunique()>=6 else None)
    return out
def panel(Y,site,block,den,alg,stratum=None):
    assert all(t.index.equals(Y.index) for t in [site,block,den,alg])
    assert (Y>=0).all().all()
    mask=den.gt(0)&alg.ge(0)
    Y=Y.loc[mask]
    a=D.reindex(Y.columns)
    groups={'confirmed':Y.columns.intersection(dual),'plant_proxy':Y.columns.intersection(dual+['Ampithoe valida','Ampithoe longimana']),
    'feeding_builder':a.index[a.builder.eq(1)&a.macroalgae.eq(1)],'free':a.index[a.builder.eq(0)],
    'feeding_free':a.index[a.builder.eq(0)&a.macroalgae.eq(1)],
    'nonfeeding_builder':a.index[a.builder.eq(1)&a.macroalgae.eq(0)],
    'other_feeding_builder':a.index[a.builder.eq(1)&a.macroalgae.eq(1)].difference(dual)}
    means={}
    out=dict(matched=len(Y),sites=site[mask].nunique(),species={})
    for g,c in groups.items():
        sub=Y[c]
        out['species'][g]=list(sub.columns[sub.sum()>0])
        means[g]=sub.where(sub>0).mean(axis=1)
    S=site[mask]
    den=den[mask]
    alg=alg[mask]
    for top,bot in [('confirmed','free'),('confirmed','feeding_free'),('confirmed','other_feeding_builder'),('confirmed','nonfeeding_builder'),('plant_proxy','free'),('feeding_builder','free'),('feeding_builder','nonfeeding_builder')]:
        y=np.log2(means[top]/means[bot])
        d={'eligible':int(y.count())}
        if y.count():
            d['between']=fit(y.groupby(S).mean(),block[mask].groupby(S).first(),np.log2(den.groupby(S).mean()),np.log1p(alg.groupby(S).mean()))
            if top=='confirmed' and bot=='free':
                yy=y.groupby(S).mean()
                bb=block[mask].groupby(S).first()
                xx=np.log2(den.groupby(S).mean())
                mm=np.log1p(alg.groupby(S).mean())
                d['omit_region']={g:fit(yy[bb!=g],bb,xx,mm) for g in bb[yy.notna()].unique()}
                d['regional']={g:fit(yy[bb==g],bb,xx,mm) for g in bb[yy.notna()].unique()}
                d['site_values']=json.loads(pd.DataFrame(dict(response=yy,log2_density=xx,log1p_algae=mm,region=bb)).to_json(orient='index'))
                d['matched_environment']=fit(yy,bb,np.log2(den[y.notna()].groupby(S).mean()),np.log1p(alg[y.notna()].groupby(S).mean()))
            if stratum is not None:
                d['within']=fit(y,stratum[mask],np.log2(den),np.log1p(alg),S)
            d['by_region_n']=block.loc[y.dropna().index].value_counts().to_dict()
        out[top+'_vs_'+bot]=d
    return out
res={}
res['ZEN']=panel(mat,mat.index.to_series(),sites.Coast,density,sites['Mean.Macroalgae.g.m2'])
def nep(f):
    Y=f.groupby(k)[D.index.intersection(f.columns).tolist()].sum()
    t=b.set_index(k).loc[Y.index]
    site=t.Region+'.'+t.SiteCode
    return panel(Y,site,t.Region,t.DensityShootsMean,f.groupby(k)['Macroalgae.WetMass.g'].mean(),site+'.'+t.Year.astype(str)+'.'+t.TidalHeight)
res['NEP']=nep(z)
# No leaf allometry or disease data required. Exclude duplicate IDs and incomplete pairs.
v=q[~q[k].isin(bad)].copy()
v=v[v.groupby(k)[k].transform('size')==2]
res['expanded_NEP']=nep(v)
mg=pd.read_csv('data/353/marinegeo.csv',index_col=0)
m=mg.iloc[:,4:].groupby(mg.transect).mean()
t=mg.groupby('transect').first()
res['MarineGEO']=panel(m,t.site,t.basin,pd.read_csv('data/354/structure.csv',index_col=0).shootDensity.reindex(m.index),pd.read_csv('data/357/cover.csv',index_col=0).sum_recorded_cover.reindex(m.index),t.site+t.year.astype(str))
# Environmental panels with no species contrasts
ch=pd.read_csv('data/357/changuu.csv')
cw=pd.read_csv('data/357/chwaka.csv')
res['Changuu_total_only']=fit(np.log1p(ch.amphipods_m2),ch.cage+'-'+ch.nutrient,np.log2(ch.shoots_m2),np.log1p(ch.algae_dw_g_m2))
res['Chwaka_environment_only']=dict(rows=len(cw),group_cells=cw.groupby(['Site','Block','Exp treat']).ngroups)
tests=[res[p]['confirmed_vs_free'][layer][term] for p,layer in [('ZEN','between'),('expanded_NEP','between'),('expanded_NEP','within')] for term in ['mean_density','interaction']]
adj=0
for i,r in enumerate(sorted(tests,key=lambda t:t['p'])):
    adj=min(1,max(adj,r['p']*(len(tests)-i)))
    r['holm6']=adj
Path('dual357.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')

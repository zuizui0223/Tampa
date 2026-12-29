"""Exploratory trait x width x spatial marine exposure, conditional on fixed pools."""
from pathlib import Path
exec(Path('analysis/363_grip.py').read_text().split("T.to_csv")[0])
root=Path('data/364')
L=pd.read_csv(root/'landmarks.csv',index_col=0)
L['length']=np.hypot(L.dist_x-L.prox_x,L.dist_y-L.prox_y)/L.bar_px*L.bar_mm
L['length'].round(4).to_csv('legs364.csv')
assert hashlib.sha256(Path('results/marine341.csv').read_bytes()).hexdigest()=='5aa230e158b92897a505ad4dc80d8561bdc808b92ac0272f7af897586288bf2d'
marine=pd.read_csv('results/marine341.csv',index_col='site')
mar=json.loads((root/'zenmarine.json').read_text())
ne['width']=B.LongestBladeWidthMean
ze['width']=10*sites['Sheath.Width.cm.']
def prep(Y,env,z,v):
    f=env.copy()
    if z:
        f=f.loc[[s for s in f.index if v in mar[s]]].copy()
        for c,j in [(v,0),('km',1),('cell',2)]:
            f[c]=[mar[s][v][j] if j<2 else str(mar[s][v][2:]) for s in f.site]
    else:
        for c,j in [(v,v),('km',v+'_km'),('cell',v+'_cell')]:f[c]=f.site.map(marine[j])
    f['p']=f.predation if z else shr.gt(0).astype(float)
    f=f[f.width.between(.1,20)&f.d.gt(0)&f.m.ge(0)&f.epiphytes.ge(0)&f.p.notna()].copy()
    f['x']=np.log2(f.width)
    f['m']=np.log1p(f.m)
    f['d']=np.log2(f.d)
    f['e']=np.log1p(f.epiphytes/f.loc[f.epiphytes>0,'epiphytes'].median())
    h=f.drop_duplicates('site')
    r=h[v]-h.groupby('region')[v].transform('mean')
    f['h']=f.site.map(pd.Series((r/r.std()).values,index=h.site))
    return f
def model(Y,env,z,v,mode,legs=L.length):
    f=prep(Y,env,z,v)
    c=Y.columns.intersection(legs.index)
    c=c.intersection(T.index[T.builder.eq(0)&T.documented])
    if mode=='no_noncap':c=c[c.str.startswith('Caprella ')]
    if mode=='pair':c=c.intersection(['Caprella californica','Caprella laeviuscula'])
    if mode=='near':f=f[f.km<=5]
    denominator=Y[Y.columns.intersection(T.index[T.builder.notna()])].sum(axis=1)
    pools={};rows=[]
    for r,a in f.groupby('region'):
        pool=a.index
        if mode=='basin':pool=f.index[f.region.str.split('.').str[-1]==r.split('.')[-1]] if z else f.index
        taxa=c[Y.loc[pool,c].sum()>0]
        if len(taxa)<2 or a.site.nunique()<2:continue
        pools[r]=sorted(taxa)
        # Slope across species at each transect/site. The same regional species are retained at zeros.
        g=np.log2(legs.loc[taxa].to_numpy())
        g-=g.mean()
        coeff=g/(g@g)
        a=a.copy()
        A=Y.loc[a.index,taxa]
        a['seen']=A.gt(0).to_numpy(float)@coeff
        a['share']=(A.to_numpy(float)@coeff)/denominator.loc[a.index].replace(0,np.nan)
        a['count']=np.log2(1+A).to_numpy()@coeff
        rows.append(a)
    if not rows:return {}
    u=pd.concat(rows)
    res=dict(pools=pools,sites=u.site.nunique(),units=len(u),cells=u.cell.nunique(),width_range=[u.width.min(),u.width.max()])
    for y in ['seen','share','count']:
        a=u.dropna(subset=[y]).copy()
        b=a.groupby(['site','region','cell'],as_index=False)[['x','h','d','e','m','p',y]].mean()
        def design(t,within):
            gr=t['block' if within else 'region'].to_numpy(str)
            x=t.x.to_numpy();x=x-x.mean()
            h=t.h.to_numpy()
            X=[x*h,x]
            if not within:X.append(h)
            if mode!='minimal':X.extend([t.d,t.e,t.m])
            if mode!='minimal' and t.p.nunique()>1:
                p=demean(t.p.to_numpy()[:,None],gr).ravel()
                if np.ptp(p)>1e-10:X.append(t.p)
            return np.column_stack([*X,t[y]]),gr,t.cell.to_numpy(str),t.region.to_numpy(str)
        def fit(des,drop='',reg=''):
            U,G,C,R=des
            ix=(C!=drop)&(R!=reg)
            if ix.sum()-len(set(G[ix]))<U.shape[1]+1:return np.nan
            M=demean(U[ix],G[ix])
            co,_,rank,_=np.linalg.lstsq(M[:,:-1],M[:,-1],rcond=None)
            return co[0] if rank==len(co) else np.nan
        Z=design(b,False)
        if not z:W=design(a,True)
        def calc(**kw):
            bt=fit(Z,**kw)
            if z:return [bt]
            wi=fit(W,**kw)
            return [bt,wi,wi-bt]
        est=calc()
        drops=np.array([calc(drop=i) for i in sorted(set(a.cell))])
        regdrop=np.array([calc(reg=i) for i in sorted(set(a.region))])
        n=len(drops)
        out=res[y]=dict(units=len(a),sites=a.site.nunique(),cells=n)
        for j,key in enumerate(['between','within','gap'][:len(est)]):
            val=est[j]
            if not np.isfinite(val):continue
            d0=out[key]=dict(beta=val)
            if n>=6 and np.isfinite(drops[:,j]).all():
                err=drops[:,j].std()*np.sqrt(n-1)*student.ppf(.975,n-1)
                d0['ci']=[val-err,val+err]
            r=regdrop[:,j];r=r[np.isfinite(r)]
            if len(r):d0['omit_range']=[r.min(),r.max()]
    return res
out={}
for name,Y,f,z in [('NEP',V,ne,False),('ZEN',mat,ze,True)]:
    out[name]={}
    for v in ['wave','flow']:
        out[name][v]={m:model(Y,f,z,v,m) for m in ['main','minimal','pair','near','basin','no_noncap']}
        for sp in L.index.intersection(Y.columns):
            out[name][v]['omit '+sp]=model(Y,f,z,v,'main',L.length.drop(sp))
        rng=np.random.default_rng(364)
        sensitivity=[]
        for _ in range(50):
            # Digitization stress test, not a sampling distribution for grip size
            jitter=lambda: rng.uniform(-3,3,len(L))
            J=np.hypot(L.dist_x-L.prox_x+jitter()-jitter(),L.dist_y-L.prox_y+jitter()-jitter())*L.bar_mm/(L.bar_px+rng.uniform(-1,1,len(L)))
            r=model(Y,f,z,v,'main',J)
            sensitivity.append([r[y][s]['beta'] for y in ['seen','share'] for s in (['between'] if z else ['within','between'])])
        out[name][v]['pixel_range']=np.quantile(sensitivity,[0,1],axis=0).tolist()
Path('fit364.json').write_text(json.dumps(out,allow_nan=False,separators=(',',':')))

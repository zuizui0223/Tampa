"""Paired scale contrasts by site deletion, separately by survey."""
from pathlib import Path
exec(Path('analysis/358_switch.py').read_text().split('for label,Y')[0])
ze['epiphytes']=sites['Mean.Site.Std.Periphyton']
ze['block']=ze.site
root=Path('data/359')
def pairs(Y,env,trait='builder',focal=None,split=False,all_counts=False):
    tr=D[trait].reindex(Y.columns)
    free=tr[tr.eq(0)].index
    build=tr[tr.eq(1)].index
    if focal is not None:build=build.intersection(focal)
    def mean(cols):
        a=Y[cols]
        return a.sum(axis=1) if all_counts else a.where(a>0).mean(axis=1)
    ref=mean(free)
    frames=[]
    for g in (list(build) if split else ['guild']):
        top=mean([g]) if split else mean(build)
        ok=top.gt(0)&ref.gt(0)&env.d.gt(0)&env.m.ge(0)&env.epiphytes.ge(0)
        a=env.loc[ok,['site','region','block','d','epiphytes','m']].copy()
        a['unit']=a.index
        a['taxon']=g
        a['y']=np.log2(top[ok]/ref[ok])
        frames.append(a)
    return pd.concat(frames,ignore_index=True)
def fixed_pairs(Y,env):
    frames=[]
    for sp in Y.columns.intersection(D.index[D.builder.eq(0)]):
        aa=pairs(Y.drop(columns=Y.columns.intersection(D.index[D.builder.eq(0)]).difference([sp])),env,split=True)
        aa['taxon']=aa.taxon+' vs '+sp
        frames.append(aa)
    return pd.concat(frames,ignore_index=True)
def prepare(f,epi='linear'):
    f=f.copy()
    f['x']=np.log2(f.d)
    # One SD in original transect data shared by both levels
    a=f.epiphytes if epi=='linear' else np.log1p(f.epiphytes/f.loc[f.epiphytes>0,'epiphytes'].median())
    a0=a[~f.unit.duplicated()]
    f['e']=(a-a0.mean())/a0.std()
    f['m']=np.log1p(f.m)
    f['w']=f.taxon+'|'+f.block
    f['b']=f.taxon+'|'+f.region
    return f
def match(f):
    a=f[f.groupby('w').x.transform('nunique').gt(1)&f.groupby('w').e.transform('nunique').gt(1)]
    return a[a.groupby('b').site.transform('nunique').gt(1)].copy()
def demean(M,g):
    _,ix=np.unique(g,return_inverse=True)
    avg=np.zeros((ix.max()+1,M.shape[1]))
    np.add.at(avg,ix,M)
    return M-(avg/np.bincount(ix)[:,None])[ix]
def slope(a,g,local=False):
    y,x,e,m=a.T
    if local:
        dx,de=demean(a[:,1:3],g).T
        Z=np.column_stack([x,e,m,dx*(e-de),de*(x-dx),dx*de])
    else:Z=np.column_stack([x,e,m,x*e])
    W=demean(np.column_stack([y,Z]),g)
    if len(W)-len(np.unique(g))<Z.shape[1]+2:return np.nan
    coef,_,rank,_=np.linalg.lstsq(W[:,1:],W[:,0],rcond=None)
    return coef[-1] if rank==Z.shape[1] else np.nan
def summarize(f,paired=True,epi='linear'):
    f=prepare(f,epi)
    if paired:f=match(f)
    agg=f.groupby(['site','b'],as_index=False)[['y','x','e','m']].mean()
    ns=f.site.nunique()
    result=dict(sites=ns,units=f.unit.nunique(),rows=len(f),taxa=sorted(f.taxon.unique()),regions=sorted(f.region.unique()))
    if ns<6:return result
    def raw(frame,block):
        return (frame[['y','x','e','m']].to_numpy(float),frame[block].to_numpy(str),frame.site.to_numpy(str))
    A,G,S=raw(agg,'b')
    R,H,T=raw(f,'w')
    def estimate(omit):
        ii=~np.isin(S,omit);jj=~np.isin(T,omit)
        b0=slope(A[ii],G[ii])
        if not paired:return [b0]
        w0=slope(R[jj],H[jj])
        loc=slope(R[jj],H[jj],True)
        return [b0,w0,w0-b0,loc,loc-b0]
    full=estimate([])
    drop=np.array([estimate([s]) for s in sorted(f.site.unique())])
    names=['between','within','difference','local_product','local_difference'][:len(full)]
    for j,(name,val) in enumerate(zip(names,full)):
        if not np.isfinite(val):continue
        r=result[name]=dict(beta=val)
        if np.isfinite(drop[:,j]).all():
            se=np.std(drop[:,j],ddof=0)*np.sqrt(ns-1)
            q0=student.ppf(.975,ns-1)*se
            if se>0:r.update(lo=val-q0,hi=val+q0,p=2*student.sf(abs(val)/se,ns-1),drop_range=[drop[:,j].min(),drop[:,j].max()])
    if paired:
        result['omit_region']={g:[float(x) if np.isfinite(x) else None for x in estimate(part.site.unique())[:3]] for g,part in f.groupby('region') if ns-part.site.nunique()>=5}
    return result
def panel(m,env,paired):
    base=pairs(m,env)
    sp=pairs(m,env,split=True)
    out=dict(all_complete=int((env.d.gt(0)&env.epiphytes.ge(0)&env.m.ge(0)).sum()),coexist=len(base))
    for tag,f in [('guild',base),('species',sp),('total',pairs(m,env,all_counts=True)),('dweller',pairs(m,env,'dweller')),('lacertosa',pairs(m,env,focal=['Ampithoe lacertosa']))]:
        out[tag]=summarize(f,paired)
    out['fixed_pairs']=summarize(fixed_pairs(m,env),paired)
    out['compressed_epi']=summarize(base,paired,'log')
    out['each']={i:summarize(a,paired) for i,a in sp.groupby('taxon')}
    out['leave_species']={i:summarize(pairs(m.drop(columns=[i]),env),paired) for i in sp.taxon.unique()}
    if paired:
        out['species_leave_one']={i:summarize(sp[sp.taxon!=i]) for i in sp.taxon.unique()}
        out['all_between']=summarize(base,False)
        out['all_sites_within_by_site']=summarize(base.assign(block=base.site))
        matched=match(prepare(base))
        matched[['site','region','block','unit','d','epiphytes','x','e','m','y']].to_csv('matched359.csv',index=False,float_format='%.9g')
    return out
res={'NEP':panel(V,ne,True),'ZEN':panel(mat,ze,False)}
bc=pd.read_csv(root/'bc_quadrats.csv')
fil=pd.read_csv(root/'bc_filters.csv')
can=bc.merge(fil,on='Site',validate='many_to_one')
res['BC']={'quadrats':len(bc),'sites':bc.Site.nunique(),'same_site_quadrats':len(can),'sites_with_filters':can.Site.nunique(),'filters':int(fil['count'].sum())}
for trait in ['builder','dweller']:
    z0=D[trait].reindex(can.columns)
    positive=can[z0[z0.eq(1)].index].sum(axis=1)>0
    free=can[z0[z0.eq(0)].index].sum(axis=1)>0
    res['BC'][trait]=int((positive&free).sum())
sl=pd.read_csv(root/'st_lawrence.csv')
res['StLawrence']=dict(plot_periods=len(sl),density_chla=int(sl.iloc[:,[2,4]].notna().all(axis=1).sum()))
assert len(can)==24 and len(fil)==4
assert len(sl)==80
cat=pd.read_csv(root/'catalog.csv')
res['search']=dict(identifiers=len(cat),new=int(cat.new_identifier.sum()))
Path('reversal359.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')

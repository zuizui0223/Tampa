from pathlib import Path
import hashlib,itertools,json
import numpy as np,pandas as pd
src=Path('analysis/349_scales.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='516726dcda3001ad48c40ed24669a7657ab468cf1d9091c166f3d5b6452aec22'
exec(src.decode().split('res={')[0])
base=Path('data/355')
digests={'site_data.csv':'053bd861d5d69037b9121ab3b359510e48c8fd2e9dc8bbc12a7f7562e9202c31',
'species_matrix.csv':'10f1ac2f96d70d249f1950c97da679b1447ded34cede424cb5dce1a1d60b1c9f',
'trait_matrix.csv':'e3c5fb5085619a6f4d73d7973327a777f582368334171fdb7f8d37752cd0fc7a'}
def verified(name):
    p=base/name
    if hashlib.sha256(p.read_text().replace('\n','\r\n').encode('utf-8-sig')).hexdigest()!=digests[name]:raise ValueError('Recheck source version: '+name)
    return pd.read_csv(p,encoding='utf8',index_col=0)
sites,mat,traits=map(verified,digests)
sites=sites.rename(index={'LI':'LI.2','PO':'PO.A'}).loc[mat.index]
roster=pd.read_csv(base/'bco.csv',index_col=0).loc[mat.index]
np.testing.assert_allclose(roster.iloc[:,:2],sites[['Latitude','Longitude']],atol=.0001)
density=sites['Mean.Shoots.Zmarina.per.m2']
np.testing.assert_allclose(roster.iloc[:,2],density,atol=.05001)
assert len(sites)==len(mat)==42 and sites.index.is_unique and set(mat.index)==set(sites.index)
assert mat.columns.is_unique and traits.index.is_unique and set(mat.columns)==set(traits.index)
def names(x):
    return [' '.join([v.split('.')[0],v.strip('.').split('.')[-1]]) for v in x]
mat.columns=names(mat.columns)
traits.index=names(traits.index)
assert mat.columns.is_unique
old=pd.read_csv('data/352/zen_sites.csv',index_col=0).drop(columns='coast')
pd.testing.assert_frame_equal(old,mat.loc[old.index,old.columns],check_names=False,check_dtype=False)
genera=set('Accedomoera Allorchestes Ampelisca Amphilochus Ampithoe Aora Aoroides Apherusa Apolochus Bemlos Calliopius Caprella Corophium Crassicorophium Cymadusa Dexamine Dulichiella Echinogammarus Elasmopus Eogammarus Ericthonius Gammaropsis Gammarus Grandidierella Ischyrocerus Lembos Leptocheirus Melita Metacaprella Microdeutopus Microprotopus Monocorophium Paracaprella Paradexamine Parallorchestes Photis Phtisica Pleustes Podocerus Pontogeneia Protohyale Sinocorophium Stenothoe Sunamphitoe Unciola'.split())
mat=mat.loc[:,[s for s in mat.columns if s.split()[0] in genera]]
assert mat.notna().all().all() and (mat>=0).all().all()
traits=traits.loc[mat.columns]
def perm(y,x,b):
    # Between-site association with restricted environmental permutations
    a=pd.DataFrame(dict(y=y,x=x,b=b)).dropna()
    a=a[a.groupby('b').x.transform('size')>1]
    if len(a)<4:return None
    w=a[['x','y']]-a.groupby('b')[['x','y']].transform('mean')
    xx,yy=w.values.T
    if min(np.linalg.norm(xx),np.linalg.norm(yy))<1e-9:return None
    r=xx@yy/np.linalg.norm(xx)/np.linalg.norm(yy)
    rng=np.random.default_rng(355)
    ix=np.tile(np.arange(len(a)),(9999,1))
    for j in a.groupby('b').indices.values():
        ix[:,j]=j[rng.random((len(ix),len(j))).argsort(1)]
    p=(1+(abs(xx[ix]@yy)>=abs(xx@yy)-1e-10).sum())/10000
    return dict(sites=len(a),r=r,p=p,slope=xx@yy/(xx@xx))
D=pd.read_csv('results/amphipods354.csv',index_col=0)
E=pd.concat([pd.read_csv('data/'+str(i)+'/evidence.csv') for i in [355,356]])
traits.columns=pd.read_csv('data/352/zen_traits.csv',index_col=0).columns
D=D.reindex(D.index.union(traits.index))
assert set(E.taxon)<=set(D.index),set(E.taxon)-set(D.index)
D.loc[traits.index,traits.columns]=traits
D.loc[traits.index,'zen_source']='10.5683/SP3/L2KWCQ'
D=D.join(E.pivot(index='taxon',columns='axis',values='value').add_prefix('extra_'))
D['dweller']=D.habit.map({'Free':0,'Tube/burrow dweller':1}).fillna(D.tube354).fillna(pd.to_numeric(D.extra_build)).fillna(pd.to_numeric(D.extra_dwell))
positive=D.best_tube.eq(1)|D.extra_build.eq('1')|D.index.isin(['Apocorophium lacustre','Ampithoe longimana','Cymadusa compta','Ischyrocerus inexpectatus'])
assert D.loc[positive,'dweller'].eq(1).all()
D['builder']=D.dweller.where(positive|D.dweller.eq(0))
D.to_csv('amphipods356.csv',index_label='taxon')
print(D.shape,mat.shape,sites.Coast.value_counts(), D.loc[positive].index)
def local(a):
    g=a.dropna().copy()
    g=g[g.groupby('stratum').x.transform('nunique')>1]
    if g.empty:return None
    w=g[['x','y']]-g.groupby('stratum')[['x','y']].transform('mean')
    cross=(w.x*w.y).groupby(g.site).sum().values
    den=w.x@w.x
    n=len(cross)
    signs=np.random.default_rng(355).choice([-1,1],(9999,n))
    return dict(n_sites=n,n_units=len(w),slope=cross.sum()/den,
                site_flip_p=float((1+(abs(signs@cross)>=abs(cross.sum())-1e-10).sum())/10000) if n>=6 else None)
def test(tag,m,site,block,den,stratum=None):
    assert all(s.index.equals(m.index) and s.notna().all() for s in (site,block,den))
    assert (den>0).all() and (m>=0).all().all()
    result={}
    for col in ['builder','dweller']:
        v=D[col].reindex(m.columns).dropna()
        a=m[v.index]
        p=a.gt(0).astype(float)
        h=p.groupby(site).max().astype(int)
        q=p*((h.sum()-h+.5)/len(h)).loc[site].set_axis(a.index)
        ok=((p@v)>0)&((p@(1-v))>0)
        share=(a@v)/a.sum(1)
        ys=dict(excess=share-(q@v)/q.sum(1),share=share,
                log_mean_ratio=np.log2(((a@v)/(p@v))/((a@(1-v))/(p@(1-v)))))
        b=block.groupby(site).first()
        d=den.groupby(site).mean()
        r=dict(n_units=len(m),coexist=int(ok.sum()),positives=list(v[v==1].index),free=list(v[v==0].index))
        result[col]=r
        for name,y in ys.items():
            y=y.where(ok)
            t=y.groupby(site).mean()
            o=r[name]=dict(between=perm(t,np.log2(d),b))
            if stratum is not None:
                o['within']=local(pd.DataFrame(dict(y=y,x=np.log2(den),site=site,stratum=stratum)))
            if name=='excess':
                o['by_region']={key:perm(t[ix],np.log2(d[ix]),b[ix]) for key,ix in b.groupby(b).groups.items()}
                o['raw_density']=perm(t,d,b)
                if tag=='ZEN':
                    new=t.index.difference(old.index)
                    o['additional28']=perm(t[new],np.log2(d[new]),b[new])
                    o['initial14']=perm(t[old.index],np.log2(d[old.index]),b[old.index])
                    o['paired_prefix']=perm(t,np.log2(d),b.index.to_series().str.split('.').str[0])
                r['site_values']=json.loads(pd.DataFrame(dict(excess=t,density=d,region=b)).to_json(orient='index'))
            if tag=='ZEN':
                new=t.index.difference(old.index)
                o['additional28']=perm(t[new],np.log2(d[new]),b[new])
                o['paired_prefix']=perm(t,np.log2(d),b.index.to_series().str.split('.').str[0])
            print(tag,col,name,o)
    return result
out={'ZEN':test('ZEN',mat,mat.index.to_series(),sites.Coast,density)}
m=z.groupby(k)[D.index.intersection(z.columns).tolist()].sum()
meta=u.set_index(k).loc[m.index]
out['NEP']=test('NEP',m,meta.site,meta.region,meta.DensityShootsMean,meta.site+'_'+meta.Year.astype(str)+'_'+meta.TidalHeight)
mg=pd.read_csv('data/353/marinegeo.csv',index_col=0)
m=mg.iloc[:,4:].groupby(mg.transect).mean()
meta=mg.groupby('transect').first()
out['MarineGEO']=test('MG',m,meta.site,meta.basin,pd.read_csv('data/354/structure.csv',index_col=0).shootDensity.loc[m.index],meta.site+'_'+meta.year.astype(str))
for key in ['MarineGEO','AxIOM']:
    sub=D[D[key].eq(True)]
    out[key+'_coverage']={'n':len(sub),'new_literature':sorted(set(sub.index)&set(E.taxon)),'new_ZEN':sorted(set(sub.index)&(set(traits.index)-set(old.columns))),'builder_or_free':int(sub.builder.count()),'dweller_or_free':int(sub.dweller.count())}
def deletion():
    v=D.builder.reindex(mat.columns).dropna()
    res={}
    for taxon in v.index:
        vv=v.drop(taxon)
        a=mat[vv.index]
        h=a.gt(0).astype(float)
        q=h*((h.sum()-h+.5)/len(h))
        ok=((h@vv)>0)&((h@(1-vv))>0)
        y=(a@vv)/a.sum(1)-(q@vv)/q.sum(1)
        ratio=np.log2(((a@vv)/(h@vv))/((a@(1-vv))/(h@(1-vv))))
        res[taxon]={}
        for key,value in [('excess',y),('log_mean_ratio',ratio)]:
            r=perm(value.where(ok),np.log2(density),sites.Coast)
            res[taxon][key]=r
    return res
out['ZEN_deletion']=deletion()
# Sensitivity to the published coastline grouping and feeding guild.
for g in [0,1]:
    cols=D.index[D.macroalgae.eq(g)].intersection(mat.columns)
    out['diet_'+str(g)]=test('diet',mat[cols],mat.index.to_series(),sites.Coast,density)
sea=sites.Coast.copy()
sea.loc[['FR.A','FR.B']]='Mediterranean'
out['split_FR']=test('FR',mat,mat.index.to_series(),sea,density)
# Test the difference directly at sites where both diet strata support contrasts.
for key in ['excess','share','log_mean_ratio']:
    response=[]
    for g in [0,1]:
        v=D.loc[D.macroalgae.eq(g),'builder'].dropna()
        v=v[v.index.isin(mat.columns)]
        a=mat[v.index]
        h=a.gt(0).astype(float)
        q=h*((h.sum()-h+.5)/len(h))
        ok=((h@v)>0)&((h@(1-v))>0)
        share=(a@v)/a.sum(1)
        y=dict(excess=share-(q@v)/q.sum(1),share=share,
            log_mean_ratio=np.log2(((a@v)/(h@v))/((a@(1-v))/(h@(1-v)))))
        response.append(y[key].where(ok))
    diff=response[1]-response[0]
    out['diet_difference_'+key]=perm(diff,np.log2(density),sites.Coast)
Path('density356.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

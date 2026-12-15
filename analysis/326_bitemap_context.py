"""Exploratory regional prediction of paired bait loss. Whalen et al. doi:10.5061/dryad.8cz8w9gnm."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,urllib.request
base='https://raw.githubusercontent.com/mawhal/Bitemap_Whalen/2c1a72275ff781613067b3a27457b0ca5156ea60/Data/'
def src(name,path,sha):
    p=Path(name)
    if not p.exists():p.write_bytes(urllib.request.urlopen(base+path,timeout=60).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    return pd.read_csv(p,encoding='latin1').rename(columns={'Country':'region','Date':'date'})
bed=src('b0.csv','Environmental%20Data/BiteMap_Seagrass_bed_character.csv','1b0f96226b36d2c9d608adc850e7b8182756f6d499fa400f0f3825289176f4a1')
temp=src('b1.csv','Environmental%20Data/BiteMap_EnvironmentalData_Compilation_20190228.csv','0055a10babb19ce2247effaa9292fe22b86eb7330b0a416c2674cee4fa4b5766')
traits=src('b2.csv','processed/Bitemap_traits_clean_final.csv','72b17a66fb61fb5ee5482a88785b75fe31aa77fb0d232be4a07749b1e848d478')
fish=src('seine.csv','raw/seining/Bitemap_Seine_Data_20200104.csv','babf25dced413106ab1c24e4eb44196207094f70049aa2cc49df652e11a1f83a')
d=pd.DataFrame(json.loads(Path('results/video325.json').read_text())['assays'])
d.date=d.date.astype(int)
for k in ('late','early'):d[k]=d[k+'_G']-d[k+'_U']
keys=['region','date']
assert len(d)==99 and not d.duplicated(keys).any()
def match(a,hab,r):
    z=d.merge(a,on=keys)
    z=z[z.hab==hab]
    return z[dist(z.Lat,z.Long,z['lat_'+hab],z['lon_'+hab])<=r]
def dist(y,x,Y,X):
    return 111195*np.hypot(y-Y,(x-X)*np.cos(np.radians((y+Y)/2)))
temp['hab']=temp['Seagrass.Unveg'].map({'Unveg':'U','Seagrass':'G'})
fish['hab']=fish['Seagrass/Unveg'].str.strip().str.lower().map({'seagrass':'G','unveg':'U','unvegetated':'U'})
ix=fish.date<100000
fish.loc[ix,'date']=pd.to_datetime(fish.loc[ix,'date'],unit='D',origin='1899-12-30').dt.strftime('%Y%m%d').astype(int)
fish=fish[(fish.Phylum=='Chordata')&(fish.Abundance>0)].copy()
fish['sciName']=fish.Genus.str.strip()+' '+fish.Species.str.strip()
fish=fish[fish.sciName.str.fullmatch('[A-Z][a-z]+ [a-z]{3,}',na=False)&~fish.Species.str.strip().isin(['spp','unknown'])]
traits['active']=traits.act.map({'active':1.,'ambush':0.})
fish=fish.merge(traits[['sciName','active']],how='left',validate='m:1')
for k,c in [('height','canopyHeight'),('density','shootDensity.m2'),('cover','percentCover')]:
    bed[k]=bed[c].str.extract(r'(\d+)',expand=False).astype(float).rank(method='dense')
def join(r):
    b=d.merge(bed,on='region')
    b=b[dist(b.lat_G,b.lon_G,b.latDecimal,b.longDecimal)<=r]
    x=d.set_index(keys).copy()
    for k in ('height','density','cover'):
        g=b.groupby(keys)[k]
        x[k]=g.mean().where(g.nunique()==1)
    for h in ['G','U']:
        x['T'+h]=match(temp,h,r).groupby(keys).Temp.mean()
        f=match(fish,h,r).drop_duplicates(keys+['sciName']).groupby(keys).active
        x['A'+h]=f.mean().where(f.count()/f.size()>=.7)
    x['temperature']=(x.TG+x.TU)/2
    x['active']=x.AG-x.AU
    return x.reset_index()
def test(x,features,y='late',country=False):
    v=x.dropna(subset=features)
    a=v.groupby('region')[features+[y]].mean()
    names=list(a.index)
    group=a.index.str.split(' (',regex=False).str[0] if country else a.index
    n=len(a)
    result=dict(days=len(v),regions=n,folds=len(set(group)))
    if n<10:return result
    X=a[features].values
    Y=a[y].values
    pred=np.zeros(n)
    null=np.zeros(n)
    for name in sorted(set(group)):
        i=group!=name
        mu=X[i].mean(axis=0)
        sd=X[i].std(axis=0)
        Z=(X-mu)/np.where(sd>0,sd,1)
        null[~i]=Y[i].mean()
        beta=np.linalg.lstsq(Z[i],Y[i]-Y[i].mean(),rcond=None)[0] if len(features)==1 else np.linalg.solve(Z[i].T@Z[i]+np.eye(len(features))*len(Y[i]),Z[i].T@(Y[i]-Y[i].mean()))
        pred[~i]=null[~i]+Z[~i]@beta
    err=(Y-pred)**2
    baseerr=(Y-null)**2
    gain=100*(1-np.sqrt(err.mean()/baseerr.mean()))
    result.update(rmse=np.sqrt(err.mean()),baseline=np.sqrt(baseerr.mean()),gain=gain,better=int((err<baseerr).sum()))
    if len(features)==1:
        result.update(rho=a[features[0]].rank().corr(a[y].rank()),levels=int(a[features[0]].nunique()))
    return result
models=[[k] for k in ['height','density','cover','temperature','active']]+[['height','density','cover'],['height','density','cover','temperature']]
out={}
for r in [500,250,1000]:
    x=join(r)
    if r==500:out['rows']=json.loads(x.to_json(orient='records'))
    for label,z,y,nation in [('main',x,'late',False),('early',x,'early',False),('country',x,'late',True),('full',x[(x.n_G==x.r_G)&(x.n_U==x.r_U)],'late',False)]:
        if r!=500 and label!='main':continue
        out[str(r)+label]={'+'.join(f):test(z,f,y,nation) for f in models}
for k in models:
    n='+'.join(k)
    print(n,out['500main'][n], [round(out[t][n].get('gain',-999),1) for t in ['500early','500country','500full','250main','1000main']])
# Diagnostics for small-sample prediction. P maps region averages to out-of-fold predictions.
def check(x,f):
    a=x.dropna(subset=f).groupby('region')[f+['late']].mean()
    n=len(a)
    X=a[f].values
    y=a.late.values
    P=np.zeros((n,n))
    c=[]
    for i in range(n):
        keep=np.arange(n)!=i
        sd=X[keep].std(axis=0)
        z=(X-X[keep].mean(axis=0))/np.where(sd>0,sd,1)
        P[i,keep]=1/(n-1)+z[i]@np.linalg.pinv(z[keep].T@z[keep]+(n-1)*np.eye(len(f))*(len(f)>1))@z[keep].T
        c.append(test(x[x.region!=a.index[i]],f)['gain'])
    assert np.allclose(P.sum(axis=1),1)
    def gain(Y):
        return 100*(1-np.linalg.norm(Y-Y@P.T,axis=1)/np.linalg.norm((Y-Y.mean(axis=1,keepdims=True))*n/(n-1),axis=1))
    g=gain(y[None,:])[0]
    assert np.isclose(g,test(x,f)['gain'])
    null=gain(np.random.default_rng(326).permuted(np.tile(y,(9999,1)),axis=1))
    return dict(gain=g,perm_p=(1+int((null>=g).sum()))/10000,delete_min=min(c),delete_max=max(c),
                deleted=dict(zip(a.index,c)),observed=y.tolist(),predicted=(P@y).tolist())
x=join(500)
out['diagnostics']={'+'.join(f):check(x,f) for f in models}
for key,v in out['diagnostics'].items():print(key,[round(v[k],4) for k in ['gain','perm_p','delete_min','delete_max']])
for label,f in [('structure',models[-2]),('with_temp',models[-1]),('all_five',models[-1]+['active'])]:
    z=x.dropna(subset=f)
    out[label]={'+'.join(k):test(z,k) for k in models if set(k)<=set(f)}
    print(label,[(k,v['regions'],round(v.get('gain',-999),2)) for k,v in out[label].items()])
# Follow-up decomposition on identical rows. Not a causal mediation analysis.
def components(z):
    a=z.dropna(subset=['height']).groupby('region')[['height','late_G','late_U','late']].mean()
    X=a.height.to_numpy()
    Y=a[['late_G','late_U','late']].to_numpy()
    def slope(x,y):
        u=x-x.mean(axis=-1,keepdims=True)
        return (u[...,None]*y).sum(axis=-2)/(u**2).sum(axis=-1,keepdims=True)
    b=slope(X,Y)
    ix=np.random.default_rng(326).integers(len(X),size=(19999,len(X)))
    ix=ix[np.ptp(X[ix],axis=1)>0]
    ci=np.quantile(slope(X[ix],Y[ix]),[.025,.975],axis=0)
    assert np.isclose(b[0]-b[1],b[2])
    return dict(n=len(X),slope_G_U_gap=b.tolist(),ci=ci.tolist())
out['components']={k:components(z) for k,z in [('all',x),('with_temp',x.dropna(subset=['temperature'])),('full',x[(x.n_G==x.r_G)&(x.n_U==x.r_U)])]}
print(out['components'])
Path('context326.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')

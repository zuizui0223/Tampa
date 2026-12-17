"""ZEN 2014 and BiteMap. Paired meadow contrasts and regional predictions."""
import numpy as np,pandas as pd,hashlib,urllib.request,json
from pathlib import Path
base='https://raw.githubusercontent.com/mawhal/Bitemap_Whalen/2c1a72275ff781613067b3a27457b0ca5156ea60/Data/'
def read(file,url,sha):
    p=Path(file)
    if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    return pd.read_csv(p,encoding='latin1',na_values='nd')
z=read('zen14.csv','https://datadocs.bco-dmo.org/dataset/712069/file/1VVMOrXtMO4KM1/ZEN2_survey_sorted.csv','c2af785e48aa76f88834e6c96ab69f49f85feb0918a89f9ec0585680cb170034').sort_values(['Site_Code','Subsite'])
assert z.groupby('Site_Code').size().eq(2).all()
def pair(k):return z[k].to_numpy().reshape(-1,2)
def diff(a):return a[:,1]-a[:,0]
L,D,M=np.log2([pair(k) for k in ['Longest_Leaf_Length_cm','Mean_Shoots_Zmarina_per_m2','Above_Zmarina_g']])
lat,lon=np.radians([pair('Latitude'),pair('Longitude')])
km=12742*np.arcsin(np.sqrt(np.sin(diff(lat)/2)**2+np.cos(lat).prod(1)*np.sin(diff(lon)/2)**2))
opposite=diff(L)*diff(D)<0
codes=pair('Site_Code')[:,0]
def fit(X,y):return np.linalg.lstsq(X,y,rcond=None)[0]
def assess(X,y,base,groups=None,boot=9999):
    n=len(y)
    if groups is None:groups=np.arange(n)
    pred=np.zeros((n,2))
    for g in np.unique(groups):
        t=groups!=g
        for j,m in enumerate([X[:,:base],X]):
            pred[~t,j]=m[~t]@fit(m[t],y[t])
    err=abs(pred-y[:,None])
    rmse=np.sqrt((err**2).mean(0))
    r=np.random.default_rng(329).integers(n,size=(boot,n))
    A=X[r]
    ok=np.linalg.matrix_rank(A)==X.shape[1]
    B=(np.linalg.pinv(A[ok])@y[r[ok],None])[...,0]
    return dict(n=n,beta=fit(X,y).tolist(),ci=np.quantile(B,[.025,.975],axis=0).tolist(),valid=int(ok.sum()),rmse=rmse.tolist(),gain=100*(1-rmse[1]/rmse[0]),improved=int((err[:,1]<err[:,0]).sum()))
def metrics(mask):
    a=diff(M)[mask]*np.sign(diff(L)[mask])
    folded=2**abs(a)
    r=np.random.default_rng(329).choice(a,(19999,len(a))).mean(1)
    return dict(n=len(a),ratio=2**a.mean(),ci=(2**np.quantile(r,[.025,.975])).tolist(),median_fold=np.median(folded),within125=int((folded<=1.25).sum()),over2=int((folded>=2).sum()))
out={'counter':metrics(opposite),'parallel':metrics(~opposite),'near_counter':metrics(opposite&(km<=25)),'pairs':[]}
for i,k in enumerate(codes):
    out['pairs'].append(dict(code=k,km=km[i],opposite=bool(opposite[i]),leaf=L[i].tolist(),density=D[i].tolist(),mass=M[i].tolist()))
endpoints={'mass':M,'abundance':np.log2(1+pair('Mean_Std_Total_Abund')),'richness':pair('Mean_Epifaunal_Richness'),'meso_abund':np.log2(1+pair('Mean_Std_Total_Abund_Mesograzers')),'meso_rich':pair('Mean_Mesograzer_Richness'),'site_rich':pair('Site_Epifaunal_Richness')}
for mode in ['within','between','near25','noCR','pure','within_ocean']:
    use={'near25':km<=25,'noCR':codes!='CR','pure':pair('Above_OtherSeagrass_g').max(1)==0}.get(mode,np.ones(len(L),bool))
    trans=lambda v:(v.mean(1) if mode=='between' else diff(v))[use]
    out[mode]={}
    for key,Y in endpoints.items():
        controls=[np.ones(use.sum())] if mode=='between' else []
        if key!='mass':controls.append(trans(M))
        X=np.column_stack(controls+[trans(L),trans(D)])
        groups=pair('Ocean')[:,0][use] if mode=='within_ocean' else None
        out[mode][key]=assess(X,trans(Y),len(controls),groups,9999 if mode in ('within','between') else 999)
print(out['counter'],out['parallel'],out['near_counter'])
for k in endpoints:
    m=out['within'][k]
    print(k,np.round(m['beta'],3),np.round(m['ci'],3),[round(float(out[s][k]['gain']),2) for s in ['within','between','near25','noCR','pure','within_ocean']])
print('between',out['between']['mass'])
# Compare against single predictors. Contrast of coefficients tests equal exponent restriction.
out['incremental']={}
for label,mask in [('all',km>=0),('near25',km<=25)]:
    l,d,m=[diff(v)[mask] for v in (L,D,M)]
    res={}
    for name,X in [('length',np.c_[l,d]),('density',np.c_[d,l]),('sum',np.c_[l+d,l])]:
        res[name]=assess(X,m,1)
    for key in ['richness','site_rich','abundance','meso_rich']:
        res[key]=assess(np.c_[m,l,d],diff(endpoints[key])[mask],2)
    out['incremental'][label]=res
    print(label,[(k,round(float(v['gain']),2)) for k,v in res.items()],res['sum'])
# Separate fish dataset. Same site and day, pooled across hauls, 20 distance units.
f=read('seine.csv',base+'raw/seining/Bitemap_Seine_Data_20200104.csv','babf25dced413106ab1c24e4eb44196207094f70049aa2cc49df652e11a1f83a')
b=read('bed.csv',base+'Environmental%20Data/BiteMap_Seagrass_bed_character.csv','1b0f96226b36d2c9d608adc850e7b8182756f6d499fa400f0f3825289176f4a1')
f['hab']=f['Seagrass/Unveg'].str.lower().str.strip().map({'seagrass':'G','unveg':'U','unvegetated':'U'})
f['site']=f['Site Name'].str.lower().str.strip().str.replace('_',' ',regex=False)
b['site']=b.siteName.str.lower().str.strip().str.replace('_',' ',regex=False)
f['fish']=f.Abundance.where(f.Phylum=='Chordata',0)
key=['Country','site']
g=f.groupby(key+['Date','hab','Time'])
assert g.Distance.nunique().eq(1).all() and g.size().sum()==len(f)
w=g.agg(n=('fish','sum'),effort=('Distance','first')).groupby(level=[0,1,2,3]).sum()
r=np.log1p(w.n*20/w.effort).unstack().dropna()
y=(r.G-r.U).rename('catch').reset_index()
for k,c in [('leaf','canopyHeight'),('dens','shootDensity.m2')]:
    b[k]=b[c].str.extract(r'(\d+)',expand=False).astype(float).rank(method='dense')
h=b.groupby(key)[['leaf','dens']].agg(lambda v:v.iloc[0] if v.nunique()==1 else np.nan).dropna()
s=y.merge(h.reset_index(),on=key,validate='m:1')
t=s.groupby(key)[['leaf','dens','catch']].mean().groupby(level=0).mean()
X=np.c_[np.ones(len(t)),t.leaf,t.dens]
out['fish']=dict(days=len(s),sites=len(s.groupby(key)),regions=len(t),higher=int((t['catch']>0).sum()),
    regional=assess(X,t['catch'].values,1),national=assess(X,t['catch'].values,1,t.index.str.split(' (',regex=False).str[0].values),table=t.to_dict('index'))
print('fish',str(out['fish'])[:900])
W=np.log2(pair('Sheath_Width_cm'))
l,d,w,m=map(diff,[L,D,W,M])
out['width']=assess(np.c_[l,d,w],m,2)
out['width_diff']=assess(np.c_[w,l+d,l],m,2)
out['delete']={}
for i,k in enumerate(codes):
    t=np.arange(len(l))!=i
    out['delete'][k]=assess(np.c_[l[t]+d[t],l[t]],m[t],1,boot=99)['gain']
out['mass_ocean']={}
for oc in ['Pacific','Atlantic']:
    t=pair('Ocean')[:,0]==oc
    out['mass_ocean'][oc]=assess(np.c_[l[t]+d[t],l[t]],m[t],1)
print(out['width'],out['width_diff'],min(out['delete'].values()),max(out['delete'].values()))
print(out['mass_ocean'])
out['width_added']={}
for name,t in [('all',km>=0),('near25',km<=25),('noCR',codes!='CR'),('pure',pair('Above_OtherSeagrass_g').max(1)==0)]:
    out['width_added'][name]=assess(np.c_[l+d,w][t],m[t],1)
print(out['width_added'])
out['width_fauna']={k:assess(np.c_[m,l+d,w],diff(endpoints[k]),1) for k in ['richness','abundance','meso_rich','meso_abund']}
print({k:v['gain'] for k,v in out['width_fauna'].items()})
Path('biomass329.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

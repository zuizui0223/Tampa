from pathlib import Path
import numpy as np,pandas as pd,requests,hashlib,io
from scipy.stats import t
Path('out').mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
r=requests.get('https://datadocs.bco-dmo.org/dataset/724015/file/l880lRkF2gvLEO/crustacean_survival.csv',timeout=50)
r.raise_for_status()
assert hashlib.sha256(r.content).hexdigest()=='3de12972e709f6a856e60e6d8cbf6fd81cf824edb7d907c453301e3e42d596fb'
a=pd.read_csv(io.BytesIO(r.content)).query('Taxon=="Amphipod"').copy()
for k in ['Size_mm','Status','Starting_shoot_dens','Calc_shoot_dens','Epiphyte_biomass']:a[k]=pd.to_numeric(a[k],errors='coerce')
assert len(a)==2341 and a.Status.isin([0,1]).all()
a['surv']=100*(1-a.Status)
a['size']=a.Size_mm
keys=['Site','Basin','Patch_location','Shoot_reduction']
log('audit',a.isna().sum().to_dict())
log('sites',a.groupby('Site')['size'].agg(['size','count','nunique','min','mean','max']).round(2).to_dict('index'))
raw=a.groupby(keys).surv.agg(['mean','count']).reset_index()
raw.to_csv('out/treatments.csv',index=False)
log('raw',raw.groupby(keys[2:])['mean'].mean().round(3).to_dict())
def ci(label,z):
 z=np.array(z);m=z.mean(0);se=z.std(0,ddof=1)/np.sqrt(len(z));d=t.ppf(.975,len(z)-1)*se
 log(label,len(z),np.round(np.stack([m,m-d,m+d,(z>0).sum(0)],-1),3).tolist())

p=raw.pivot(index=keys[:2],columns=keys[2:],values='mean')
edge=p.Edge-p.Interior
ci('edge',np.c_[edge.mean(axis=1),edge[['Amb','Fifty','Eighty']]])
log('site_surv',p.mean(axis=1).round(2).to_dict())
d=a.groupby('Site').filter(lambda g:g['size'].notna().all() and g['size'].nunique()>1).copy()
log('included',len(d),d.Site.nunique())
d['small']=d['size']<=d.groupby('Site')['size'].transform('median')
d['z']=d.groupby('Site')['size'].transform(lambda x:(x-x.mean())/x.std())
q=d.groupby(keys+['small']).surv.agg(['mean','count'])
q.to_csv('out/split.csv')
for tr in ['Eighty','Fifty']:
 f=q['mean'].unstack('Shoot_reduction')
 v=(f.Amb-f[tr]).unstack(['Patch_location','small']).dropna()
 sm=(v.Edge[True]+v.Interior[True])/2
 lg=(v.Edge[False]+v.Interior[False])/2
 ci(tr,np.c_[sm,lg,sm-lg,v.Edge[True]-v.Edge[False],v.Interior[True]-v.Interior[False]])
 log('split',tr,(sm-lg).round(2).to_dict())
for mode in ['all','vary','matched','adjust']:
 rows=[]
 for (site,basin),g in d.groupby(keys[:2]):
  if mode!='all' and g.surv.nunique()==1:continue
  if mode in ['matched','adjust']:g=g.dropna(subset=['Starting_shoot_dens','Epiphyte_biomass'])
  e=(g.Patch_location=='Edge').astype(float)-.5
  z=g.z
  h=g.Shoot_reduction.map({'Amb':1.,'Fifty':.375,'Eighty':0.})
  X=np.c_[np.ones(len(g)),e,z,z*e,h,h*e,h*z,h*z*e]
  if mode=='adjust':
   for k in ['Starting_shoot_dens','Epiphyte_biomass']:
    w=np.log1p(g[k])
    if w.nunique()>1:X=np.c_[X,w-w.mean()]
  if np.linalg.matrix_rank(X)<X.shape[1]:continue
  b=np.linalg.lstsq(X,g.surv,rcond=None)[0]
  rows.append([site,basin,len(g),b[4]-b[6],b[4]+b[6],-2*b[6],-2*b[6]-b[7],-2*b[6]+b[7],-2*b[7]])
 m=pd.DataFrame(rows,columns=['site','basin','n','small','large','difference','edge_diff','interior_diff','interaction'])
 m.to_csv('out/'+mode+'.csv',index=False)
 ci(mode,m.iloc[:,3:])
 if mode=='all':
  for k,g in m.groupby('basin'):ci(k,g.difference)
  log('loo',[(m.difference.sum()-x)/(len(m)-1) for x in [float(m.difference.max()),float(m.difference.min())]])

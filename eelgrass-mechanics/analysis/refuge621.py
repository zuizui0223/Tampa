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
b=raw.pivot(index=keys[:3],columns=keys[3],values='mean')
b['half']=b.Amb-b.Fifty;b['heavy']=b.Amb-b.Eighty
v=b[['half','heavy']].unstack()
ci('thin',v.groupby(level=0).sum().values.reshape(-1,2,2).mean(2))
ci('position',v)
ci('edge-minus-interior',b.xs('Edge',level=2)[['half','heavy']]-b.xs('Interior',level=2)[['half','heavy']])
d=a.dropna(subset=['size']).copy()
d['z']=d.groupby('Site')['size'].transform(lambda x:(x-x.mean())/x.std())
d['rank']=d.groupby('Site')['size'].rank(pct=True)-.5
def slopes(d,x):
 rows=[]
 for group,g in d.groupby(keys):
  Z=np.c_[np.ones(len(g)),g[x]]
  if len(g)<5 or not np.isfinite(Z).all() or np.linalg.matrix_rank(Z)<2:continue
  rows.append([*group,len(g),*np.linalg.lstsq(Z,g.surv,rcond=None)[0]])
 return pd.DataFrame(rows,columns=keys+['n','mean','slope'])
for x in ['z','rank']:
 s=slopes(d,x);s.to_csv('out/'+x+'.csv',index=False)
 log('cells',x,s.groupby('Site').size().to_dict())
 u=s.pivot(index=keys[:3],columns=keys[3],values='slope')
 u['heavy']=u.Eighty-u.Amb;u['half']=u.Fifty-u.Amb
 for label,h in [('heavy',u.heavy),('half',u.half),('size',u[['Amb','Fifty','Eighty']].mean(axis=1,skipna=False))]:
  p=h.unstack().dropna()
  if len(p)<2:continue
  ci(x+label,np.c_[p.mean(axis=1),p.Edge,p.Interior,p.Edge-p.Interior])
  if x=='z':log('per',label,p.mean(axis=1).round(2).to_dict())

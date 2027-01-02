import numpy as np,pandas as pd,requests,json,io,hashlib
from pathlib import Path
def emit(*x):print('R502',json.dumps(x,allow_nan=False))
r=requests.get('https://ndownloader.figshare.com/files/10270155',timeout=40)
assert hashlib.sha256(r.content).hexdigest()=='31e073a6da5e064f7c4aaa7066117dee66c010d749e0b14829f4a925affb2e8e'
a=pd.read_csv(io.BytesIO(r.content))
out=Path('archive502');out.mkdir(exist_ok=True)
a['pop']=a.Plant_ID.str.split('_').str[0]
emit('raw',len(a),a.Plant_ID.nunique(),a['pop'].nunique(),a.isna().sum().to_dict())
d=a.dropna(subset=['No.Choice_Amphipod_Size_mm','mg.wm','dm.wm.ratio','pop']).copy()
d['L']=d['No.Choice_Amphipod_Size_mm'];d['dry']=d['mg.wm']*d['dm.wm.ratio'];d['rate']=d.dry/d.L
emit('kept',len(d),int((d.rate<0).sum()),d.L.describe().to_dict(),d.rate.describe().to_dict())
g=d.groupby('pop').rate.agg(['mean','count','std'])
emit('pops',g.to_json())
g.to_csv(out/'food_origins.csv')
rng=np.random.default_rng(502)
idx=pd.factorize(d['pop'])[0];cnt=np.bincount(idx)
def stat(y):
 return float(np.sum(np.bincount(idx,weights=y-y.mean())**2/cnt)/np.sum((y-y.mean())**2))
for x in [d.rate,d.rate.clip(lower=0),d.dry]:
 y=x.to_numpy()
 obs=stat(y);emit('eta',obs,(1+sum(stat(rng.permutation(y))>=obs for i in range(4999)))/5000)
for key,url in [('BCO','https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_743755.csv'),('fig','https://api.figshare.com/v2/articles/5809323'),('defense','https://api.figshare.com/v2/articles/22871732'),('breadth','https://api.figshare.com/v2/articles/22871324')]:
 try:
  r=requests.get(url,timeout=18)
  if key=='BCO':
   b=pd.read_csv(io.BytesIO(r.content),skiprows=[1])
   emit(key,len(b),b.head(1).to_csv(index=False),hashlib.sha256(r.content).hexdigest())
   (out/'bco.csv').write_bytes(r.content)
  else:
   j=r.json();emit(key,j['description'][:360],[(f['id'],f['name']) for f in j['files']][:12])
 except Exception as e:emit('error',str(e)[:120])

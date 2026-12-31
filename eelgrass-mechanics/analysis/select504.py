import numpy as np,pandas as pd,requests,json,io,hashlib
from pathlib import Path
def emit(*x):print('R504',json.dumps(x,allow_nan=False))
r=requests.get('https://ndownloader.figshare.com/files/10270155',timeout=40)
assert hashlib.sha256(r.content).hexdigest()=='31e073a6da5e064f7c4aaa7066117dee66c010d749e0b14829f4a925affb2e8e'
a=pd.read_csv(io.BytesIO(r.content))
out=Path('archive504');out.mkdir(exist_ok=True)
a['pop']=a.Plant_ID.str.split('_').str[0]
emit('raw',len(a),a.Plant_ID.nunique(),a['pop'].nunique(),a.isna().sum().to_dict())
d=a.dropna(subset=['No.Choice_Amphipod_Size_mm','mg.wm','dm.wm.ratio','pop']).copy()
d['L']=d['No.Choice_Amphipod_Size_mm'];d['dry']=d['mg.wm']*d['dm.wm.ratio'];d['rate']=d.dry/d.L
emit('kept',len(d),int((d.rate<0).sum()),d.L.describe().to_dict(),d.rate.describe().to_dict())

r=requests.get('https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_743755.csv',timeout=45)
b=pd.read_csv(io.BytesIO(r.content),skiprows=[1])
assert len(b)==len(a)
emit('IDs',len(set(b.Plant_ID)&set(a.Plant_ID)),sorted(set(b.Plant_ID)-set(a.Plant_ID))[:6],sorted(set(a.Plant_ID)-set(b.Plant_ID))[:6])
emit('row_alignment',int((b.Plant_ID==a.Plant_ID).sum()),int(np.isclose(b.No_Choice_Amphipod_Size_mm,a['No.Choice_Amphipod_Size_mm']).sum()))
emit('crosscheck',len(b),int(np.isclose(b.mg_wm,a['mg.wm'],equal_nan=True).sum()),int(np.isclose(b.dm_wm_ratio,a['dm.wm.ratio'],equal_nan=True).sum()))
for x,resp in [(a,'mg.wm'),(d,'rate'),(d,'dry')]:
 y=x[resp].values
 p=pd.get_dummies(x['pop'],dtype=float).values
 L=x['No.Choice_Amphipod_Size_mm'].values
 initial=x['No.Choice_Initial_Weight_mg'].values
 B=np.column_stack([np.ones(len(y)),L,L*L,initial])
 def calc(X):
  Q=np.linalg.qr(X,mode='reduced')[0]
  res=y-Q@(Q.T@y)
  return res, (res/(1-(Q**2).sum(1)))**2
 r0,e0=calc(B)
 X=np.column_stack([B,p[:,1:]])
 r1,e1=calc(X)
 emit('loo',resp,len(y),float(1-r1@r1/(r0@r0)),float(1-e1.mean()/e0.mean()),int((p.T@(e1-e0)<0).sum()))
d.groupby('pop').rate.agg(['mean','count','std']).to_csv(out/'bycode.csv')

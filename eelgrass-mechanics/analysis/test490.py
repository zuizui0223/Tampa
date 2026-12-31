import io,numpy as np,pandas as pd,json,hashlib
from pathlib import Path
def emit(*a):print('R490',json.dumps(a,default=str))
def read(k):
 import requests
 b=requests.get('https://doi.pangaea.de/10.1594/PANGAEA.'+['931118','930967','931114','931119'][k-1]+'?format=textfile',timeout=45).content
 assert hashlib.sha256(b).hexdigest()==["79f72831f633446ccecb676dae4d0b95c3858914ae5365b080226c5b2be46724","1dcb6cdeea700f4b779e630691d852817fad007f80c179354870913523ca0f8e","2b65f9d65708cdce1c7e6f203ceaa32ad7f3758da1edc31900d526be2f1aa1f6","cc86685d5eb78b462c46dee246567de8b82361b4ef9fcb63a76a1a5386f19420"][k-1]
 d=pd.read_csv(io.StringIO(b.decode().split('*/')[-1]),sep='\t')
 d['j']=d.Plot.str.extract(r'^P(\d+)')[0].astype(int)
 emit('data',k,len(d),hashlib.sha256(b).hexdigest(),d.groupby('Period').size().to_dict())
 return d
e,a,g,h=[read(k) for k in range(1,5)]
cols=list(a.columns[12:20])
a['total']=a[cols].sum(axis=1,min_count=8)
def per(d,t):
 z=d[d.Period==t].set_index('j')
 assert z.index.is_unique
 return z
def scale(x):return (x-x.mean(0))/x.std(0)
t=per(g,'T2').iloc[:,[2,3,4,5,8,9]].copy()
t.columns=['density','nutrient','shade','treat','growth','chl']
t['baseline']=per(e,'T1').iloc[:,8]
assert (t.treat==per(e,'T1').Treat.reindex(t.index)).all()
emit('shoot',h.groupby(['Date/Time','Period']).size().to_string())
for k in ['T1','T2','T3']:
 x=per(a,k)
 emit('mismatch',k,int((t.treat!=x.Treat.reindex(t.index)).sum()))
 for c in cols+['total']:t[k+c]=x[c]
emit('joined',len(t),t.isna().sum().sum(),t.treat.value_counts().to_dict())

from scipy.stats import t as td
for k in ['T1','T2','both']:
 for group in ['total','minusPH','G. oceanicus [#]','P. holbolli [#]']:
  stages=['T1','T2'] if k=='both' else [k]
  if group=='G. oceanicus [#]' and k!='T2':continue
  E=scale(np.log1p(t.baseline)).values
  design=[pd.get_dummies(t.treat,dtype=float).values,E]
  for v in stages:
   n=t[v+group] if group!='minusPH' else t[v+'total']-t[v+'P. holbolli [#]']
   N=scale(np.log1p(n)).values
   design.extend([N,E*N])
  X=np.column_stack(design)
  for y in ['growth','chl']:
   Y=scale(t[y] if y=='growth' else np.log1p(t[y])).values
   b=np.linalg.lstsq(X,Y,rcond=None)[0]
   A=np.linalg.pinv(X)
   err=(Y-X@b)/(1-(X*A.T).sum(1))
   cov=(A*err**2)@A.T
   critical=td.ppf(.975,len(t)-X.shape[1])
   L=np.zeros((5,len(b)));L[:, -2:]=[[1,0],[0,1],[1,-1],[1,1],[1,E.max()]]
   h=critical*np.sqrt(np.diag(L@cov@L.T))
   emit(k,group,y,np.column_stack([L@b,L@b-h,L@b+h]).round(4).tolist(),int((E>b[-2]/(-b[-1])).sum()),round(float(E.max()),3))

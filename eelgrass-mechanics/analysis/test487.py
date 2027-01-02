import io,numpy as np,pandas as pd,json,hashlib
from pathlib import Path
def emit(*a):print('R487',json.dumps(a,default=str))
def read(k):
 b=Path('out/p'+str(k)).read_bytes()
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
for k in ['T1','T2']:
 for c in ['total']+cols:
  for y in ['growth','chl']:
   u=t.dropna(subset=[k+c,'baseline',y]).copy()
   n=u[k+c]
   if (n>0).sum()<6:continue
   E=scale(np.log1p(u.baseline)).values
   N=scale(np.log1p(n)).values
   Y=scale(u[y] if y in ['growth','change'] else np.log1p(u[y])).values
   X=np.column_stack([pd.get_dummies(u.treat,dtype=float),E,N,E*N])
   def fit(i):return np.linalg.lstsq(X[i],Y[i],rcond=1e-8)[0][-2:]
   b=fit(n>=0)
   loo=np.stack([fit(u.index!=i) for i in u.index])
   emit(k,c,y,len(n),int((n>0).sum()),*[v.round(4).tolist() for v in (b,loo.min(0),loo.max(0))])

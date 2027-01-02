import json,pandas as pd,numpy as np,io
from pathlib import Path
def emit(*x):print('R516',json.dumps(x,allow_nan=False))
def rd(n):
 return pd.read_csv(io.StringIO(Path('data508/'+str(n)).read_text().split('*/')[-1].strip()),sep='\t')

f=rd(930967)


def key(a):return a.assign(id=a.Plot.str.extract(r'(\d+)')[0].astype(int))
f=key(f)
e=key(rd(931118)).set_index('id').sort_index()
y=key(rd(931114)).set_index('id').sort_index()
m=key(rd(931119))
assert (e.Treat==y.Treat).all()
for k,g in f.groupby('Period'):
 assert (g.set_index('id').sort_index().Treat==e.Treat).all()
for k,g in m.groupby('Period'):emit('density',k,len(g),g.id.nunique(),int((g.Treat.values==e.loc[g.id].Treat.values).sum()))
A=pd.get_dummies(e.Treat,dtype=float).values
def z(x):return (x-x.mean())/x.std()
E=z(np.log1p(e.iloc[:,-1].values))
for label,idx in [('all',range(12,20)),('no_ph',list(range(12,18))+[19]),('gammarus',range(14,18))]:
 f['sub']=f.iloc[:,list(idx)].sum(1)
 c=f.pivot(index='id',columns='Period',values='sub')
 early=(c.T1>0);late=(c.T2>0);recur=(early&late).to_numpy()
 same=np.any(np.stack([(f.pivot(index='id',columns='Period',values=f.columns[i])[['T1','T2']]>0).all(1).to_numpy() for i in idx]),0)
 emit('n',label,int(early.sum()),int(late.sum()),int(recur.sum()),int(same.sum()),int((c.T3>0).sum()))
 for kind,v in [('any',recur),('same',same)]:
  X=np.column_stack([A,E,np.log1p(c.T1),np.log1p(c.T2),v])
  for name,obs in [('growth',z(y.iloc[:,-3].to_numpy())),('chl',z(np.log1p(y.iloc[:,-2].to_numpy())))]:
   def fit(mask):
    if np.linalg.matrix_rank(X[mask])<X.shape[1]:return None
    return np.linalg.lstsq(X[mask],obs[mask],rcond=None)[0][-1]
   b=fit(np.ones(len(X),bool))
   vals=[fit(np.arange(len(X))!=i) for i in range(len(X))]
   emit('fit',label,kind,name,b,min(vals) if None not in vals else None,max(vals) if None not in vals else None)

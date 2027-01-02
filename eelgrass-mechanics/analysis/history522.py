import json,pandas as pd,numpy as np,io
from pathlib import Path
def emit(*x):print('R522',json.dumps(x,allow_nan=False))
d=pd.read_excel('data508/877809',sheet_name=0)
d.columns='meadow time co2 nutrients treatment tank rep detritus ulva recruit area leaves bites ncp cr flowering'.split()

from scipy.stats import spearmanr,binomtest
from itertools import product,permutations
d['wk']=d.time.map({'Initial':0,'week 1':1,'week 2':2,'week 3':3,'week 4':4,'week 6':6})
assert not d.duplicated(['meadow','treatment','tank','wk']).any()
def wide(m,x):
 return d[d.meadow==m].pivot(index=['treatment','tank'],columns='wk',values=x).values

u,b,a=[wide('High',i) for i in ['ulva','bites','area']]
for i in [4,5]:
 mask=u[:,i]==0
 for name,x in [('prev',u[:,i-1]),('integrated',np.trapezoid(u[:,:i],x=[0,1,2,3,4][:i],axis=1))]:
  for label,y in [('marks',b[:,i]),('delta',b[:,i]-b[:,i-1]),('LAIchange',a[:,i]/a[:,i-1]-1)]:
   for kind in ['adjust','equal']:
    keep=np.ones(8,bool) if kind=='adjust' else mask
    if keep.sum()<5:continue
    v=x[keep];z=y[keep]
    X=np.column_stack([np.ones(len(v)),u[keep,i]])
    def resid(x):return x-X@np.linalg.lstsq(X,x,rcond=None)[0]
    vv=resid(v);zz=resid(z)
    rho=np.corrcoef(vv,zz)[0,1]
    out=[np.corrcoef(np.delete(vv,j),np.delete(zz,j))[0,1] for j in range(len(v))]
    exact=None
    if kind=='equal':
     perm=np.array(list(permutations(range(len(v)))))
     exact=float(np.mean(abs(zz[perm]@vv)>=abs(zz@vv)-1e-10))
    emit(i,name,label,kind,len(v),rho,exact,min(out),max(out))
   if i==5 and label=='marks':emit('data',name,x[mask].tolist(),y[mask].tolist())

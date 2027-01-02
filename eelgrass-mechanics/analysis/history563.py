import json,pandas as pd,numpy as np,io
from pathlib import Path
def emit(*x):print('R563',json.dumps(x,allow_nan=False))
d=pd.read_excel('data508/877809',sheet_name=0)
d.columns='meadow time co2 nutrients treatment tank rep detritus ulva recruit area leaves bites ncp cr flowering'.split()

from scipy.stats import spearmanr,binomtest
from itertools import product,permutations
d['wk']=d.time.map({'Initial':0,'week 1':1,'week 2':2,'week 3':3,'week 4':4,'week 6':6})
assert not d.duplicated(['meadow','treatment','tank','wk']).any()
def wide(m,x):
 return d[d.meadow==m].pivot(index=['treatment','tank'],columns='wk',values=x).values

u,b,a=[wide('High',i) for i in ['ulva','bites','area']]
wk=np.array([0,1,2,3,4,6])
for m in ['High','Low']:
 u,b,a=[wide(m,i) for i in ['ulva','bites','area']]
 for k in range(8):emit('tank',m,k,u[k].tolist(),b[k,1:].tolist(),a[k].tolist())
 if m=='Low':continue
 for thresh in [0,.1,.25,.5]:
  first=lambda x:np.where(x.any(1),wk[x.argmax(1)],99)
  dep=first(u<=thresh*u[:,0,None])
  bite=first(b>0)
  loss=first(a<=a[:,0,None]*.5)
  emit('event',thresh,dep.tolist(),bite.tolist(),loss.tolist(),int((bite<dep).sum()),int((bite==dep).sum()),int((bite>dep).sum()))
  for y in [b[:,-1]-b[:,3],a[:,-1]/a[:,3]-1]:
   if np.std(dep)==0 or dep.max()==99:continue
   ix=np.array([np.arange(8).reshape(4,2)[np.arange(4)[:,None],np.array(o)[:,None]^np.arange(2)].ravel() for o in product([0,1],repeat=4)])
   r=np.corrcoef(dep,y)[0,1]
   emit('effect',thresh,r,float(np.mean([abs(np.corrcoef(dep[j],y)[0,1])>=abs(r)-1e-10 for j in ix])))

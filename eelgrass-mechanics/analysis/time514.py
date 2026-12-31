import json,pandas as pd,numpy as np,io
from pathlib import Path
def emit(*x):print('R514',json.dumps(x,allow_nan=False))
d=pd.read_excel('data508/877809',sheet_name=0)
d.columns='meadow time co2 nutrients treatment tank rep detritus ulva recruit area leaves bites ncp cr flowering'.split()

from scipy.stats import spearmanr,binomtest
from itertools import product,permutations
d['wk']=d.time.map({'Initial':0,'week 1':1,'week 2':2,'week 3':3,'week 4':4,'week 6':6})
assert not d.duplicated(['meadow','treatment','tank','wk']).any()
def wide(m,x):
 return d[d.meadow==m].pivot(index=['treatment','tank'],columns='wk',values=x).values

for m in ['High','Low']:
 u,b,a=[wide(m,x) for x in ['ulva','bites','area']]
 for tag,g in [('relative',a[:,2:]/a[:,1:-1]-1),('log',np.diff(np.log(.01+a[:,1:]))),('absolute',np.diff(a[:,1:]))]:
  for name,q in [('bites',b[:,1:-1]),('ulva',u[:,1:-1])]:
   x=q[::2]-q[1::2];y=g[::2]-g[1::2]
   if not np.any(x):continue
   z=(x*y).sum(1)
   S=np.array(list(product([-1,1],repeat=4)))
   emit('block',m,tag,name,float(z.sum()/(x*x).sum()),float(np.mean(abs(S@z)>=abs(z.sum())-1e-10)),np.sign(z).tolist())
  if m=='High':
   x=b[:,4];y=g[:,-1]
   r=[np.corrcoef(np.delete(x,j),np.delete(y,j))[0,1] for j in range(8)]
   emit('omit',tag,min(r),max(r),np.corrcoef(x,y)[0,1])
 if m=='High':
  emit('timing',int((a[:,2]<a[:,0]).sum()),int((b[:,2]==0).sum()),int(((a[:,2]<a[:,0])&(b[:,2]==0)).sum()))
  emit('diffs',((a[::2,5]/a[::2,4]-a[1::2,5]/a[1::2,4])*(b[::2,4]-b[1::2,4])).tolist())

def rd(n):
 return pd.read_csv(io.StringIO(Path('data508/'+str(n)).read_text().split('*/')[-1].strip()),sep='\t')


a=rd(830714)
a['warm']=a.Treat.str.startswith('warming')
a['g']=~a.Treat.str.contains('no mesograzers')
for k,q in a.groupby(['warm',a.columns[1]]):
 y=q.iloc[:,4].to_numpy()
 t=q.g.values
 assert len(y)==10 and t.sum()==5
 from itertools import combinations
 obs=y[t].mean()-y[~t].mean()
 null=[2*(y[list(ii)].mean()-y.mean()) for ii in combinations(range(10),5)]
 emit('sweden',str(k),float(y[t].mean()/y[~t].mean()-1),float(np.mean(abs(np.array(null))>=abs(obs)-1e-10)))

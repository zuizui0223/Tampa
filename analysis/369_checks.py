"""Check sensitivity to repeated sites and to reference-year availability."""
from pathlib import Path
import pandas as pd,numpy as np,json
p=pd.read_csv('paired369.csv')
tr=pd.read_csv('traits369.csv',index_col=0)
cols=['documented_clinger','swimmer','builder','brood']
def screen(d):
 x=d.join(tr,on='species').dropna(subset=cols)
 z=x.groupby('species')[cols+['delta']].mean()
 A=np.column_stack([np.ones(len(z)),z[cols]])
 rank=int(np.linalg.matrix_rank(A))
 return dict(n=len(z),rank=rank,coef=None if rank!=5 or len(z)<=5 else dict(zip(cols,np.linalg.lstsq(A,z.delta,rcond=None)[0][1:])))
r={}
for c in [.1,.5,1]:
 d=p[p.after+p.before>0].copy()
 d['delta']=np.log((d.after+c)/(d.before+c))
 out={'pooled':screen(d),'sites':{i:screen(d[d.site!=i]) for i in d.site.unique()},'regions':{i:screen(d[~d.site.str.startswith(i)]) for i in ['WA','BB','OR']}}
 r[str(c)]=out
# juvenile colonization in independent tanks, conditional on source. No pseudo-replication across treatments.
from itertools import combinations
f=pd.read_csv('filosa369.csv')
q=f[f.test=='Habitat Quality_lab']
r['lab']={}
for src in ['artificial','natural']:
 g=q[q.treatment.str.startswith(src+'.')]
 x=g.value.values
 m=g.treatment.str.endswith('.natural')
 assert len(x)==12 and m.sum()==6
 diff=x[m].mean()-x[~m].mean()
 def stat(j):
  i=np.zeros(12,dtype=bool);i[list(j)]=True
  return x[i].mean()-x[~i].mean()
 null=np.array([stat(j) for j in combinations(range(12),6)])
 r['lab'][src]=dict(natural=x[m].mean(),artificial=x[~m].mean(),difference=diff,p_two_sided=float(np.mean(abs(null)>=abs(diff)-1e-12)))
print('LAB369',r['lab'])
Path('checks369.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')

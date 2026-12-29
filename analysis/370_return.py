"""Describe directly observed zero-to-positive transitions and conditional spatial contrasts."""
import numpy as np,pandas as pd,itertools,json
d=pd.read_csv('matched370.csv')
n=pd.read_csv('data/370/network.csv',index_col=0)
out={}
for j,h in d.groupby('swimmer'):
 x=h.middle==0
 out['swimmer'+str(int(j))]=dict(total=len(h),zero=int(sum(x)),next_seen=int(sum(x&(h['last']>0))),seen_zero_seen=int(sum(x&(h['last']>0)&(h.pre>0))),decline=int(sum(h.middle<h.pre)),up_after_decline=int(sum((h.middle<h.pre)&(h['last']>h.middle))))
# Partial out trait x local habitat. These correlated predictors are descriptive.
H=d[['documented_clinger','swimmer','builder','brood']].to_numpy()
F=pd.get_dummies(pd.DataFrame(dict(s=d.site,t=d.region+d.species)),dtype=float)
def z(m):return np.log2(1+n.loc[d.site,m].to_numpy())[:,None]*H
for m,base in [('reachable_ha','local_ha'),('aligned_ha','reachable_ha'),('separate_ha','local_ha')]:
 def fit(y,prev):
  Z=np.column_stack([F,prev,z(base)])
  M=np.eye(len(d))-Z@np.linalg.pinv(Z)
  assert np.linalg.matrix_rank(M@z(m),tol=1e-8)==4
  return np.linalg.lstsq(M@z(m),M@y,rcond=None)[0]
 first=fit(d.middle,d.pre)
 second=fit(d['last'],d.middle)
 out[m+'_given_'+base]=dict(first=first.tolist(),second=second.tolist(),delta=(second-first).tolist())
out['log_area_correlation']=np.log2(1+n.loc[d.site.unique(),['local_ha','reachable_ha']]).corr().iat[0,1]
print(json.dumps(out,indent=2))
open('return370.json','w').write(json.dumps(out,indent=2)+'\n')

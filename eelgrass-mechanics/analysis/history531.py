import numpy as np,pandas as pd,json
from scipy.stats import t
def emit(*x):print('R531',json.dumps(x,allow_nan=False))
p=pd.read_csv('paired524.csv')
p['sy']=p.site1+p.Year.astype(str)
sp=['Ampithoe lacertosa','Ampithoe valida','Aoroides columbiae','Grandidierella japonica','Ischyrocerus anguipes']
for j in sp:p[j]=np.log1p(p[j+'1'])
p['amp']=np.log1p(p.amp1)
p['area_delta']=p.A1-p.A0
p['density_delta']=p.D1-p.D0
rng=np.random.default_rng(531)
def fit(d,cov,target,resp='mean1',wb=False,group='block1'):
 d=d.dropna(subset=cov+[resp])
 X=d[cov].copy()
 X=(X-X.mean())/X.std(ddof=0)
 if wb:
  B=X.groupby(d.sy).transform('mean')
  X=(X-B).add_suffix('_W').join(B.add_suffix('_B'))
 X=np.column_stack([X,pd.get_dummies(d[group],dtype=float)])
 y=d[resp].values
 idx=[cov.index(j) for j in target]
 if wb:idx+=[i+len(cov) for i in idx]
 G=pd.get_dummies(d.site1,dtype=float).values.T
 m=len(G)
 pin=np.linalg.pinv(X)
 beta=pin@y;res=y-X@beta
 scores=G@(pin.T*res[:,None])
 se=np.linalg.norm(scores,axis=0)*np.sqrt(m/(m-1)*(len(d)-1)/(len(d)-np.linalg.matrix_rank(X)))
 pv=2*t.sf(abs(beta/np.maximum(1e-10,se)),m-1)
 region=[]
 for r in d.Region1.unique():
  k=d.Region1!=r
  region.append((np.linalg.pinv(X[k])@y[k])[idx])
 wild=[]
 for j in idx:
  Z=np.delete(X,j,axis=1);Q=np.linalg.pinv(Z)
  a=G@((X[:,j]-Z@(Q@X[:,j]))*(y-Z@(Q@y)))
  sim=rng.choice([-1,1],size=(9999,len(a)))@a
  wild.append((1+int((abs(sim)>=abs(a.sum())-1e-10).sum()))/10000)
 return [len(d),m,np.linalg.matrix_rank(X).item(),X.shape[1],*[v[idx].round(5).tolist() for v in [beta,se,pv]],wild,np.min(region,0).round(4).tolist(),np.max(region,0).round(4).tolist()]
for lag,g in p.groupby('lag'):
 base=['U1','A1','D1','E1','M1']
 for h in [None,'all11','all101','av11','al11']:
  d=g.dropna(subset=base+['M0','E0','mean1']+([h] if h else [])).copy()
  if not len(d):continue
  for j in 'ME':
   d[j+'drop']=(d[j+'0']-d[j+'1']).clip(lower=0)
   d[j+'rise']=(d[j+'1']-d[j+'0']).clip(lower=0)
  emit('support',lag,h,len(d),d.site1.nunique(),{j:d[d[j+'drop']>0].groupby('Region1').size().to_dict() for j in 'ME'})
  for j,k in [('M','E'),('E','M')]:
   x=base+[k+'0',j+'drop',j+'rise']
   target=[j+'drop',j+'rise']
   if h:
    for v in x[3:]:d[v+'H']=(d[v]-d[v].mean())*(d[h]-d[h].mean())
    x=x+[h]+[v+'H' for v in x[3:]]
    target=[v+'H' for v in target]
   if (d[x].std()==0).any():continue
   r=fit(d,x,target)
   if r[2]==r[3]:emit('piece',lag,h,j,*r)

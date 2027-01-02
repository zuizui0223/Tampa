from history567 import *
import pandas as pd
def out(*x):print('R570',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
p=pd.read_csv('paired524.csv')
d=p[p.lag==2].dropna(subset=['U1','A1','D1','M1','E1','M0','E0','mean1','mean0','A0','D0']).reset_index(drop=True)
assert len(set(h['ids']))==178
idx=pd.Index(h['ids']).get_indexer(d.transect_unique_code0)
d=d.loc[idx>=0].reset_index(drop=True)
idx=idx[idx>=0]
n=d[[j+'0' for j in h['names'][feed]]].values
N=n.sum(1)
both=(N>0)&(d.M0.values>0)
out('sample',len(d),d.site1.nunique(),d.Region1.value_counts().to_dict(),both.sum(),n.sum(0).tolist())
def cv(y,ix,X,z,grp):
 losses=[]
 for j in grp[ix].unique():
  train=ix&(grp!=j);test=ix&(grp==j)
  vals=[]
  for matrix in [X,np.column_stack([X,z])]:
   sd=matrix[train].std(0)
   xx=np.clip((matrix-matrix[train].mean(0))/np.maximum(sd,1e-8),-3,3)
   Z=np.column_stack([np.ones(len(d)),pd.get_dummies(d.Region1,dtype=float),xx])
   P=np.eye(Z.shape[1])*5;P[0,0]=0
   bb=np.linalg.solve(Z[train].T@Z[train]+P,Z[train].T@y[train])
   vals.extend([np.mean((Z[test]@bb-y[test])**2),bb[-1]])
  losses.append(vals)
 l=np.array(losses)
 return [float(l[:,0].mean()),float(l[:,2].mean()),int((l[:,2]<l[:,0]).sum()),float(np.median(l[:,3])),int((l[:,3]>0).sum())]

for s in [1,4,7,10]:
 a=animal(s)
 v=flow(s)
 for k in [0,.5,1,2]:
  t=cross(v,.1,k)
  m,b,y=paired(a,t)
  held=(n*b[idx]).sum(1)
  late=(n*y[idx]).sum(1)*both
  risk=np.log1p(late)
  for g in ['BB','SD','all','clean']:
   ix=both&((d.Region1==g).values if g in ['BB','SD'] else h['clean'][s][idx] if g=='clean' else True)
   out('support',s,k,g,ix.sum(),n[ix].sum(0).tolist(),(late[ix]>held[ix]*.5).sum(),(late[ix]>0).sum(),late[ix].sum()/max(held[ix].sum(),1e-12))
  X=np.column_stack([d[['U1','A0','D0','M0','E0','mean0']],np.log1p(N),np.log1p(held),np.where(d.M0>0,t[idx],0),both*1.,np.log1p(held)*both])
  for ix in [np.ones(len(d),bool),both]:
   out('scar',s,k,ix.sum(),d.site1[ix].nunique(),*cv((d.mean1-d.mean0).values,ix,X,risk,d.site1))

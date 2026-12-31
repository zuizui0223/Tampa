from history567 import *
import pandas as pd
def out(*x):print('R571',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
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


# Positive lobe first, then negative. Distance in shoot spacings.
def legs(s,skew=.2,c=.1,res=2048):
 phase=np.arange(res)*2*np.pi/res
 u=h['u'][:,:,None]*[1,1,1.5,1.5][s//3]
 v=u*(np.sin(phase)-skew*np.cos(2*phase))/np.hypot(1,skew)+[0,.04,0,.04][s//3]
 m=.585*h['p']/gap[:,None]
 return [np.where(w>=c,w,0).mean(2)*m for w in (v,-v)]
def burst(F,R,K,pc,reach):
 # first burst that leaves origin neighborhood. Track every integer crossing.
 high=F+(K-1)*np.maximum(F-R,0)
 low=K*np.minimum(F-R,0)
 z=((high>=1)|(low<=-1))[i[:,None],o]
 t=np.where(z.any(1),z.argmax(1),140)
 j=o[i,np.minimum(139,t)]
 f,r=F[i,j],R[i,j]
 x=np.zeros(178)
 free=np.ones(178)
 lost=np.zeros((178,len(reach)))
 stuck=np.zeros(178)
 def outside(y):
  return (np.abs(y[:,None])>=1)&(np.abs(y[:,None])*gap[:,None]>np.array(reach))
 for step in range(K):
  for dx in (f,-r):
   y=x+dx
   sign=np.sign(dx)
   hits=np.floor(sign*y+1e-12)-np.floor(sign*x+1e-12)
   first=np.floor(sign*x+1e-12)+1
   for k in range(int(hits.max())):
    w=free*pc*(hits>k)
    lost+=w[:,None]*outside(sign*(first+k))
    stuck+=w
    free-=w
   x=y
 assert np.allclose(stuck+free,1)
 lost+=free[:,None]*outside(x)
 lost[t==140]=0
 assert (lost>=0).all() and (lost<=1+1e-9).all()
 return t,lost,((t<140)&(abs(x)<1))
if __name__=='__main__':
 reach=[0,.038,.07,.108]
 common=h['clean'][[1,4,7,10]].all(0)
 for s in [1,4,7,10]:
  a=animal(s)
  for skew in [.2,0]:
   F,R=legs(s,skew)
   if skew==0 and s in [1,7]:
    assert np.allclose(F,R)
    R=F.copy()
   for K in [1,3,10,30]:
    for pc in [0,.25,.75]:
     t,l,back=burst(F,R,K,pc,reach)
     _,b,y=paired(a,t)
     if skew==.2 and K==1:assert np.array_equal(t,cross(flow(s,2048),.1))
     for g in (['all','common',*np.unique(reg)] if K in [1,10] and skew==.2 else ['all']):
      ix=i>=0 if g=='all' else common if g=='common' else reg==g
      q=(l[ix].T@y[ix].sum(1))/b[ix].sum()
      assert np.all(np.diff(q)<=1e-10)
      out('burst',s,skew,K,pc,g,ix.sum(),(t[ix]<140).sum(),back[ix].sum(),l[ix].sum(0).round(4).tolist(),q.round(6).tolist())

from history571 import *
def log(*x):print('R581',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
sw=pd.read_csv('results/swim572.csv')
assert len(sw)==18 and sw.species.nunique()==6
w=1/sw.groupby('species').speed_cm_s.transform('size').values/6
speeds=sw.speed_cm_s.values/100
common=h['clean'][[1,4,7,10]].all(0)


# Exhaustive finite-ring validation for the packed maximum and random expectation.
from itertools import product
from math import comb
from scipy.ndimage import maximum_filter1d
for size in range(3,11):
 rings=np.array(list(product([0,1],repeat=size)))
 for length in range(1,size+1):
  starts=1-maximum_filter1d(1-rings,size=length,axis=1,mode='wrap')
  brute=sum(np.roll(rings,-j,axis=1) for j in range(length))==length
  assert np.array_equal(starts.sum(1),brute.sum(1))
  for k in range(size+1):
   rates=starts[rings.sum(1)==k].mean(1)
   assert np.isclose(rates.mean(),comb(k,length)/comb(size,length))
   assert np.isclose(rates.max(),1 if k==size else max(0,k-length+1)/size)
log('rings',3,10)
for s in [1,10]:
 x=np.full((178,4,22,18,2,4),np.nan)
 for job in range(4) if s==1 else range(4,8):
  r=np.load('panels/win579-'+str(job)+'/win579.npz')
  assert np.array_equal(h['ids'],r['ids']) and np.array_equal(h['names'][feed],r['sp'])
  x[tuple(r['tasks'].T)]=r['x']
 assert np.isfinite(x).all()
 err=abs(x[:,:,0]-h['ratio'][s][:,:,:,:,feed]).max()
 log('error',s,err)
 delta=abs(x[:,:,0]-h['ratio'][s][:,:,:,:,feed])
 log('diff',s,delta.mean(),delta.mean((0,1,2,3)).tolist(),(delta.max((2,3,4))>1e-8).sum(),delta[h['clean'][s]].max(),delta[h['clean'][s]].mean(),np.unravel_index(delta.argmax(),delta.shape))
 # use internally matched three-cycle peak survival in every field term
 def animal(s):
  z=x[:,:,0][i[:,None],o].cumprod(1).mean((2,3))
  return np.concatenate([np.ones((178,1,4)),z],1)
 freq=np.array([70,56,12,2])/140
 area=(x.mean((3,4))*freq[None,:,None,None]).sum(1)
 t,L,_=burst(*legs(s),10,.25,speeds)
 a=animal(s)
 _,b,y=paired(a,t)
 held=(n*b[idx]).sum(1)
 late=(n*y[idx]).sum(1)*(L@w)[idx]*both
 late[late<1e-8]=0
 t0=cross(flow(s),.1)
 X=np.column_stack([d[['U1','A0','D0','M0','E0','mean0']],np.log1p(N),np.log1p(held),np.where(d.M0>0,t0[idx],0),both*1.,np.log1p(held)*both])
 # cumulative retained weight in each bin after the first passage
 A=np.zeros_like(x[:,:,0])
 B=np.zeros_like(A)
 surv=np.ones_like(A[:,0])
 for k in range(140):
  bins=o[:,k]
  surv*=x[i,bins,0]
  A[i,bins]+=surv*(k>t)[:,None,None,None]
  B[i,bins]+=surv
 assert np.allclose(A.sum(1).mean((1,2)),y)
 clean=h['clean'][s][idx]

 exact=delta.max((1,2,3,4))<1e-8
 def deficit(m):
  ratio=np.divide(x[:,:,m],x[:,:,1],out=np.zeros_like(A),where=x[:,:,1]>0)
  return (n*((B*(1-ratio)).sum(1).mean((1,2)))[idx]).sum(1)
 later=d[[j+'1' for j in h['names'][feed]]].values.sum(1)
 change=np.log1p(later)-np.log1p(N)


 for f,start in [(50,2),(25,12)]:
  for sec,m in [(.25,start+1),(1,start+4),(2,start+7)]:
   real,packed,random=m,m+1,m+2
   for seq in [[1,start,packed,real],[1,start,packed,random]]:
    assert np.diff(x[:,:,seq],axis=2).max()<1e-9
   main=f==50 and sec==1
   for group,mask in [('all',i>=0),('match',exact),('common',common)]+([(g,reg==g) for g in np.unique(reg)] if main else []):
    if mask.any():
     u=area[mask][:,[1,start,packed,real,random]]
     log('area',s,f,sec,group,mask.sum(),u.mean((0,2)).tolist())
     if main and group=='all':log('taxa',s,u.mean(0).tolist())
   inst=deficit(start)
   edge=np.maximum(0,deficit(packed)-inst)
   frag=np.maximum(0,deficit(real)-deficit(packed))
   rnd=np.maximum(0,deficit(random)-deficit(packed))
   assert np.allclose(inst+edge+frag,deficit(real))
   log('support',s,f,sec,(frag>1e-9).sum(),d.site1[frag>1e-9].nunique(),inst.sum(),edge.sum(),frag.sum(),rnd.sum())
   Z=np.column_stack([X,np.log1p(inst)])
   C=np.column_stack([Z,np.log1p(edge)])
   V=np.column_stack([C,np.log1p(n),(N>0).astype(float),np.log1p(N)**2])
   frag[frag<1e-9]=0
   for tag,base,z in [('packed',Z,edge),('order',Z,edge+frag),('shuffle',Z,edge+rnd),('fragment',C,frag),('packed_adjust',np.column_stack([Z,np.log1p(n),(N>0)*1.,np.log1p(N)**2]),edge)]:
    for label,mask in [('all',N>=0)]+([('exact',exact[idx]),('withoutC',d.site1.values!='BB.C'),('strict',clean&exact[idx]),('BB',d.Region1.values=='BB'),('SD',d.Region1.values=='SD')] if main else []):
     if d.site1[mask].nunique()<3:continue
     log('test',s,f,sec,tag,label,mask.sum(),(z[mask]>1e-9).sum(),*cv(change,mask,base,np.log1p(z),d.site1))
   if main:
    for sub in [i>=0,common]:
     u=area[sub]
     l=u[:,start]-u[:,packed]
     r=u[:,packed]-u[:,real]
     q=u[:,packed]-u[:,random]
     log('fraction',s,sub.sum(),l.sum()/(l+r).sum(),r.sum()/q.sum(),(r.mean(1)>1e-9).sum(),np.quantile(r.mean(1),[0,.5,.9,.99,1]).tolist())

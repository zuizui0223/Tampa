from history567 import *
def out(*x):print('R569',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
# Invert one forward excursion at the sampled phases.
def critical(v):
 w=np.maximum(0,np.sort(v,axis=2)[:,:,::-1])
 reachable=np.cumsum(w,2)*.585*h['p'][:,:,None]/w.shape[2]>=gap[:,None,None]
 q=np.max(w*reachable,axis=2)
 assert (cross(v,.1)==np.where((q[i[:,None],o]>=.1).any(1),(q[i[:,None],o]>=.1).argmax(1),140)).all()
 return .5*1025*q**2
common=h['clean'][[1,4,7,10]].all(0)
for s in [1,4,7,10]:
 v=flow(s)
 a=animal(s)
 P=critical(v)
 pm=P.max(1)
 for g in ['all','common',*np.unique(reg)]:
  ix=i>=0 if g=='all' else common if g=='common' else reg==g
  t=cross(v,.1)
  m,b,y=paired(a,t)
  out('base',s,g,ix.sum(),(pm[ix]==0).sum(),np.quantile(pm[ix],[.25,.5,.75]).round(4).tolist(),(t[ix]<140).sum(),y[ix].sum()/b[ix].sum(),(y[ix]>.5*b[ix]).sum())
 # F0 = 5.125 Pa times reference CdA. Ratios, not fitted.
 for name,n,wrap,weak,B,drag in [('reference',1,1,4,0,1),('branches',2,1,4,0,1),('wrap',1,2,4,0,1),('break',2,2,.5,0,1),('lift',1,1,4,.8,1),('area',1,1,4,0,2),('offset',2,1,4,0,2)]:
  limit=min(n*wrap,weak)
  c=.1*np.sqrt(np.sqrt(limit**2-B**2)/drag)
  t=cross(v,c)
  m,b,y=paired(a,t)
  out('factor',s,name,c,(t<140).sum(),m.mean((0,1)).tolist(),y.sum()/b.sum())
 for steps in [128,1024,2048]:
  out('phase',s,steps,(cross(flow(s,steps),.1)!=cross(v,.1)).sum())
 for k in [.5,1,2]:
  for f in [.5,.585,.67]:
   t=cross(v,.1,k,f)
   m,b,y=paired(a,t)
   out('distance',s,k,f,(t<140).sum(),y.sum()/b.sum())

from history571 import *
def log(*x):print('R572',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
sw=pd.read_csv('results/swim572.csv')
assert len(sw)==18 and sw.species.nunique()==6
w=1/sw.groupby('species').speed_cm_s.transform('size').values/6
speeds=sw.speed_cm_s.values/100
common=h['clean'][[1,4,7,10]].all(0)
for s in [1,4,7,10]:
 a=animal(s)
 t0=cross(flow(s),.1)
 _,b,y0=paired(a,t0)
 held=(n*b[idx]).sum(1)
 old=np.log1p((n*y0[idx]).sum(1)*both)
 X=np.column_stack([d[['U1','A0','D0','M0','E0','mean0']],np.log1p(N),np.log1p(held),np.where(d.M0>0,t0[idx],0),both*1.,np.log1p(held)*both])
 for K in [1,3,10,30]:
  F,R=legs(s)
  for pc in [0,.25,.75]:
   times=[0,.25,1,3]
   t,L,back=burst(F,R,K,pc,np.concatenate([speeds*j for j in times]))
   _,_,y=paired(a,t)
   for tm,l in zip(times,(L.reshape(178,len(times),18)@w).T):
    Y=y*l[:,None]
    late=(n*Y[idx]).sum(1)*both
    z=np.log1p(late)
    ix=both
    log('q',s,K,pc,tm,*[Y[m].sum()/b[m].sum() for m in [i>=0,common,reg=='BB',reg=='OR',reg=='SD',reg=='WA']],(late>held*.5).sum(),late.sum()/held[ix].sum(),(Y.sum(0)/b.sum(0)).tolist())
    for mask in [np.ones(len(d),bool),both]:
     target=(d.mean1-d.mean0).values
     raw=cv(target,mask,X,z,d.site1)
     incr=cv(target,mask,np.column_stack([X,old]),z,d.site1)
     log('cv',s,K,pc,tm,mask.sum(),raw[0],incr[0],*raw[1:],*incr[1:])

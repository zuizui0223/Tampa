"""v638: missing arms of the v632 experiment; identical solver and support."""
import sys, subprocess
from pathlib import Path
scenario, part = map(int,sys.argv[1:3])
assert scenario in (4,5,6,7) and part in range(4)
flex632=[.5,2.,.5,2.,.5,2.,.5,2.][scenario]
speed632=[1.,1.,1.5,1.5,1.,1.,1.5,1.5][scenario]
flow632=[0.,0.,.04,.04,.04,.04,0.,0.][scenario]
src=Path('analysis/physics465.py').read_text().replace('double bulk=u,','double bulk=u+'+str(flow632)+',')
Path('physics632.py').write_text(src)
subprocess.run(['python','physics632.py','5'],check=True)
from sim405 import *
x=np.load('metric454.npz')
assert list(x['ids'])==list(aa.id) and list(x['taxa'])==species
mask=np.isfinite(x['combined'][:,:,0])
valid=mask&(mask[:,::-1].cumsum(1)[:,::-1]<=140)
assert (valid.sum(1)==140).all()
rank=np.where(valid,U,np.inf).argsort(1).argsort(1)
bins=np.digitize(rank,[70,126,138])
record=np.empty((178,4),int)
for i in range(178):
 for j in range(4):
  ids=np.flatnonzero((bins[i]==j)&valid[i])
  record[i,j]=ids[np.argmin(abs(U[i,ids]-np.median(U[i,ids])))]
# Observed complete-case size support and the original v492 A. valida length.
sizes=np.array([3.402,4.5,5.5,6.5,7.5,8.5,9.5,10.5,11.5,12.5,13.179])
shape=pairs[:,list(length.index).index('Ampithoe valida')]
ns=len(sizes)
params=np.array([[l,h,1.,0.,.15] for k in range(2) for l in sizes for h in (shape[k,0],1-shape[k,0])])
lever=np.repeat(np.repeat(shape[:,1],ns),2)[:,None]
m0=params[:,0,None];pivot=params[:,1,None]
strength=np.stack([g*(m0/10)**alpha for alpha,g in grid])
def calc(task):
 i,j=task;r=aa.iloc[i];l=r.L;w=r.b
 u=U[i,record[i,j]]*speed632;t=period[i,record[i,j]]
 base=[u,t,l,w,thick,ei*flex632]
 s=np.arange(101)*l*10
 feasible=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 def integrate(z):return np.trapezoid(z.astype(float),dx=.01,axis=-1).reshape(-1,2,ns,2).mean(-1)
 G=integrate(feasible)
 def solve(N):
  stats=np.zeros(5);o=np.zeros((3,len(params),101,2))
  status=fn(*base,7,N,12,3,1,params,len(params),o,stats)
  if status or not np.isfinite(o).all() or not np.isfinite(stats).all() or stats[0]<-1.1e-9 or stats[4]>.35:return None
  req=np.maximum(o[:,:,:,0],2*o[:,:,:,1]/(lever*m0))
  ret=np.stack([np.divide(integrate((v<=strength)&feasible),G,out=np.zeros((18,2,ns)),where=G>0) for v in req])
  return ret.mean(0),stats,G
 N=600;res=solve(N)
 while res is None and N<4800:
  N*=2;res=solve(N)
 if res is None:return None
 return res
indices=np.arange(part,178,4)
tasks=[(i,j) for i in indices for j in range(4)]
with ThreadPoolExecutor(3) as ex: vals=list(ex.map(calc,tasks))
ok=np.array([v is not None for v in vals]).reshape(len(indices),4)
rr,stat,geom=map(np.stack,zip(*(v if v is not None else (np.full((18,2,ns),np.nan),np.full(5,np.nan),np.full((1,2,ns),np.nan)) for v in vals)))
rat=rr.reshape(len(indices),4,18,2,ns)
assert np.nanmin(rat)>=-1e-9 and np.nanmax(rat)<=1+1e-9
rat=np.clip(rat,0,1)
stats=stat.reshape(len(indices),4,5)
gs=geom.reshape(len(indices),4,2,ns)
freq=np.array([70,56,12,2])
weekly=np.prod(rat**freq[None,:,None,None,None],axis=1)
single=np.average(rat,axis=1,weights=freq)
cum=[]
for row,i in enumerate(indices):
 v=rat[row,bins[i,valid[i]]]
 cum.append(np.cumprod(v,axis=0).mean(0))
cumulative=np.stack(cum)
clean=ok.all(1)&(stats[:,:,2]<.01).all(1)&(stats[:,:,3]==0).all(1)
print('R638MECH',json.dumps([scenario,part,len(indices),int(ok.all(1).sum()),int(clean.sum()),sizes.tolist()]),flush=True)
np.savez_compressed('size632.npz',indices=indices,ids=aa.id.to_numpy(str)[indices],region=aa.region.to_numpy(str)[indices],site=aa.site.to_numpy(str)[indices],sizes=sizes,grid=grid,weekly=weekly,single=single,cumulative=cumulative,geometry=gs.mean(1),ok=ok,clean=clean)


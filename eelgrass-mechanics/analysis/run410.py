from sim405 import *
import subprocess
# Export all 3 final cycles without changing the dynamics.
src=Path('analysis/beam405.cpp').read_text()
assert src.count('if(np)instant(')==1
src=src.replace('if(np)instant(', 'if(!np)copy(sig,sig+404,out+404*(it-N*(cycles-recordN)));else instant(')
Path('trace.cpp').write_text(src+'\n'+Path('analysis/trace410.cpp').read_text())
subprocess.run('g++ -O3 -shared -fPIC trace.cpp -o trace.so'.split(),check=True)
lib410=ct.CDLL('./trace.so')
runbeam=lib410.solve405
runbeam.argtypes=fn.argtypes
replay=lib410.replay410
replay.argtypes=[ct.c_double,ct.c_int,ptr,ptr,ct.c_int,ptr,ptr]
replay.restype=None
rank=U.argsort(1).argsort(1)
bins=np.digitize(rank,[84,151,165])
record=np.empty((178,4),int)
for i,r in enumerate(aa.itertuples()):
 for j in range(4):
  ids=np.flatnonzero((bins[i]==j)&valid[i])
  if not len(ids):ids=np.flatnonzero(bins[i]==j)
  record[i,j]=ids[np.argmin(abs(U[i,ids]-np.median(U[i,ids])))]
freq=np.stack([((bins==j)&valid).sum(1) for j in range(4)],axis=1)
def solve(task):
 i,j,flex=task
 r=aa.iloc[i];l=r.L;w=r.b;u=U[i,record[i,j]];t=period[i,record[i,j]]
 s=np.arange(101)*l*10
 feasible=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 def integ(x):return np.trapezoid(x.astype(float),dx=.01,axis=-1).reshape(-1,2,6,2).mean(-1)
 def calc(on):
  for N in [600,1200,2400]:
   k=np.empty((3,N,101,4));stats=np.zeros(5)
   status=runbeam(u,t,l,w,thick,ei*flex,7,N,12,3,on,params,0,k,stats)
   if not status and np.isfinite(k).all() and stats[4]<.35 and (not on or stats[0]>=-1.1e-9):break
  else:raise ValueError((task,on,stats))
  diag=np.zeros(2);o=np.zeros((3,3,len(params),101,2))
  replay(u,N,k,params,len(params),o,diag)
  req=np.maximum(o[...,0],2*o[...,1]/(lever*m0))
  hold=np.stack([integ((x<=strength[2::3])&feasible)/integ(feasible) for x in req.reshape(9,len(params),101)]).reshape(3,3,6,2,6).mean(1)
  return hold,o[...,0].mean(axis=(1,2,3)),np.r_[stats,diag,N]
 bed=calc(1);free=calc(0) if bed[2][3]>0 else bed
 return np.concatenate([free[0],bed[0]]),np.r_[free[1],bed[1]],np.stack([free[2],bed[2]]),[i,j,flex,u,t,l,w,1000*w*u**2*l**3/ei,t*1.875104**2*np.sqrt(ei/(1000*w*thick+1000*np.pi*w**2/4))/(2*np.pi*l*l),freq[i,j]]
part=int(sys.argv[1])
tasks=[(i,j,k) for i in range(part,178,8) for j in range(4) for k in [.5,2]]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
H,D,Q,X=map(np.stack,zip(*res))
assert np.isfinite(H).all() and np.isfinite(Q).all()
np.savez_compressed(f'trace410_{part}.npz',H=H,D=D,Q=Q,X=X,region=aa.region.to_numpy(str),site=aa.site.to_numpy(str),ids=aa.id.to_numpy(str),species=np.array(species))
print('DONE410',json.dumps([part,len(H),int((Q[:,1,3]>0).sum())]))

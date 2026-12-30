from sim405 import *
lib=ct.CDLL('./beam421.so')
beam=lib.solve421;beam.argtypes=fn.argtypes
loads=lib.loads421;loads.argtypes=[ct.c_int,ptr,ptr,ct.c_int,ptr];loads.restype=None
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
 i,j,flex,N=task
 r=aa.iloc[i];l=r.L;w=r.b;u=U[i,record[i,j]];t=period[i,record[i,j]]
 s=np.arange(101)*l*10
 feasible=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 def integ(x):return np.trapezoid(x.astype(float),dx=.01,axis=-1).reshape(-1,2,6,2).mean(-1)
 k=np.empty((3,N,101,4));stats=np.zeros(34)
 status=beam(u,t,l,w,thick,ei*flex,7,N,12,3,1,params,0,k,stats)
 assert not status and np.isfinite(k).all() and stats[0]>=-1.1e-9 and stats[4]<.35,task
 o=np.zeros((3,len(params),101,2))
 loads(N,k,params,len(params),o)
 def fit(y):return np.mean(integ(y*feasible)/integ(feasible),axis=1)
 D=np.stack([fit(o[...,0]),fit(o[...,1])],axis=1)
 H=stats[13:].reshape(3,7).copy()
 X=[i,j,flex,N,u,t,l,w,1000*w*u**2*l**3/ei,t*1.875104**2*np.sqrt(ei/(1000*w*thick+1000*np.pi*w**2/4))/(2*np.pi*l*l),freq[i,j]]
 return H,D,stats[:13],X
part=int(sys.argv[1])
if len(sys.argv)>2:
 tag=422
 U=np.column_stack([mu*x for x in [.8,1,1.2] for y in [.75,1,1.25]])
 period=np.column_stack([pt*y for x in [.8,1,1.2] for y in [.75,1,1.25]])
 record=np.broadcast_to(np.arange(9),(178,9))
 freq=np.broadcast_to(count[:,None],(178,9))
else:tag=421
tasks=[(i,j,k,N) for i in range(part,178,16) for j in range(record.shape[1]) for k in [.5,2] for N in [600,1200]]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
H,D,Q,X=map(np.stack,zip(*res))
assert all(np.isfinite(z).all() for z in [Q,H,D,X])
np.savez_compressed(f'en{tag}_{part}.npz',H=H,D=D,Q=Q,X=X,region=aa.region.to_numpy(str),site=aa.site.to_numpy(str),ids=aa.id.to_numpy(str),species=np.array(species))
print('OK',tag,part,len(X))

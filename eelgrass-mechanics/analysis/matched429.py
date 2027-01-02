from sim405 import *
lib=ct.CDLL('./beam429.so')
beam=lib.solve429;beam.argtypes=fn.argtypes+[ct.c_double]
loads=lib.loads421;loads.argtypes=[ct.c_int,ptr,ptr,ct.c_int,ptr];loads.restype=None
Ca0,R0=426.3640141796807,.7849110025075073
low,high=[blade.sort_values('EI').iloc[round(q*(len(blade)-1))] for q in [.1,.9]]
# Field L and b. Thickness and EI scenarios, never site measurements.
design=[(Ca0/1.44,R0,thick,ei,1.),(Ca0,.8*R0,thick,ei,1.),(Ca0,R0,thick,ei,1.),(Ca0*(1.3/1.2)**2,R0,thick,ei,1.)]
design+=[(Ca0,R0,v.thickness/1000,v.EI,1.) for v in [low,high]]
design+=[(Ca0,R0,thick,ei,c) for c in [.5,1.5]]
design+=[(Ca0,R0,thick,high.EI,1.),(Ca0,R0,high.thickness/1000,ei,1.)]
def solve(task):
 i,j,flex,stage=task
 ca,R,d,E,cm=design[j]
 r=aa.iloc[i];l=r.L;w=r.b
 ma=cm*1000*np.pi*w**2/4
 u=np.sqrt(ca*E/(1000*w*l**3))
 t=R*2*np.pi*l**2/1.875104**2*np.sqrt((1000*w*d+ma)/E)
 excursion=u*t/(2*np.pi*l)
 assert abs(excursion-R*np.sqrt(ca*(d+cm*np.pi*w/4)/l)/1.875104**2)<1e-10
 assert np.isclose(ca,1000*w*u**2*l**3/E) and np.isclose(R,t*1.875104**2*np.sqrt(E/(1000*w*d+ma))/(2*np.pi*l*l))
 s=np.arange(101)*l*10
 feasible=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 def integ(x):return np.trapezoid(x.astype(float),dx=.01,axis=-1).reshape(-1,2,6,2).mean(-1)
 nm,N,cy=[(7,600,12),(8,1200,24),(10,2400,36)][stage]
 k=np.empty((3,N,101,4));stats=np.zeros(34)
 status=beam(u,t,l,w,d,E*flex,nm,N,cy,3,1,params,0,k,stats,cm)
 assert not status and np.isfinite(k).all() and stats[0]>=-1.1e-9 and stats[4]<.35,(task,status,stats[:5])
 o=np.zeros((3,len(params),101,2));loads(N,k,params,len(params),o)
 def fit(y):return np.mean(integ(y*feasible)/integ(feasible),axis=1)
 D=np.stack([fit(o[...,0]),fit(o[...,1])],axis=1)
 H=stats[13:].reshape(3,7).copy()
 a=U[i,valid[i]];p=period[i,valid[i]]
 within=(a.min()<=u<=a.max() and p.min()<=t<=p.max())
 dist=np.min(np.maximum(abs(a/u-1),abs(p/t-1)))
 X=[i,j,flex,stage,u,t,l,w,d,E,cm,ma,ca,R,excursion,within,dist]
 return H,D,stats[:13],X
def save(tasks,tag):
 with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
 if res:H,D,Q,X=map(np.stack,zip(*res))
 else:H=D=Q=X=np.empty(0)
 assert all(np.isfinite(z).all() for z in [Q,H,D,X])
 np.savez_compressed(f'match{tag}_{part}.npz',H=H,D=D,Q=Q,X=X,region=aa.region.to_numpy(str),site=aa.site.to_numpy(str),ids=aa.id.to_numpy(str),species=np.array(species))
 print('OK',tag,part,len(X))
if __name__=='__main__':
 part=int(sys.argv[1]);tag=int(sys.argv[2])
 tasks=[(i,j,k,r) for i in range(part,178,16) for j in (range(4) if tag==429 else range(4,10)) for k in [.5,2] for r in [0,1]]
 save(tasks,tag)

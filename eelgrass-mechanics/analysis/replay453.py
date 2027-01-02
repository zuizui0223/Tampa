from field448 import *
@lru_cache(None)
def currents(s):
 a=[]
 for y in range(2019,2025):
  p=Path(f'currents440/{s}_{y}.npy')
  a.append(np.load(p)[:,0] if p.exists() else np.full((years==y).sum(),np.nan))
 return np.concatenate(a)
m.lib.setCurrent.argtypes=[m.ct.c_double]
m.lib.setCurrent.restype=None
radar={}
files=sorted(Path().glob('hfr450_*.json'))
assert len(files)==8
for p in files:
 for stamp,digest,*points in json.load(open(p)):
  for reg,lat,lon,dist,u,v in points:radar[reg,pd.Timestamp(stamp)]=(np.hypot(u,v),dist)
def speed(i,stamp):
 reg=m.aa.iloc[i].region
 if reg in ['BB','OR']:return radar.get((reg,stamp),(np.nan,np.nan))
 return currents(station(i))[time.get_loc(stamp)],0
C=np.array([[speed(i,t) for t in pd.date_range(pd.Timestamp(r.date)-pd.Timedelta(days=7),periods=168,freq='h')] for i,r in enumerate(m.aa.itertuples())])
def new(task):
 i,j=task
 m.lib.setCurrent(.1*C[i,j,0])
 return solve_hour(task)
def verify(task):
 i,h=task
 v,d=speed(i,time[h])
 if not np.isfinite(v):return [i,h,None,None]
 m.lib.setCurrent(.1*v)
 return [i,h,float(v),run(i,h)[0]]
part=int(sys.argv[1])
use=m.valid&np.isfinite(C[:,:,0])
jobs=list(zip(*np.where(use)))[part::20]
q=pd.read_csv('annual441_draws.csv').query('code==-1')
with ThreadPoolExecutor(3) as pool:
 A=np.array(list(pool.map(new,jobs)))
 audit=list(pool.map(verify,list(zip(q.i,q.h))[part::20]))
print('C453',json.dumps([part,len(jobs),int(np.isfinite(A[:,0]).sum()),audit]))
np.savez_compressed(f'replay453_{part}.npz',A=A,jobs=jobs,C=C)

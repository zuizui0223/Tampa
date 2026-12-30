from seasons439 import *
m.lib.setCurrent.argtypes=[m.ct.c_double]
m.lib.setCurrent.restype=None
@lru_cache(None)
def currents(s):
 a=[]
 for y in range(2019,2025):
  p=Path(f'currents440/{s}_{y}.npy')
  a.append(np.load(p)[:,0] if p.exists() else np.full((years==y).sum(),np.nan))
 return np.concatenate(a)
def pair(r):
 i,h,b,n,reg,s,base=r[:7]
 v=currents(s)[h]
 m.lib.setCurrent(.1*v)
 z=run(i,h)
 return [i,h,n,s,float(v),base,z[0],z[1]]
rows=sum((json.load(open(p)) for p in sorted(Path().glob('season439_*.json'))),[])
assert len(rows)==sum(1 for i in range(178) for t in draw(i))
jobs=[r for r in rows if np.isfinite(currents(r[5])[r[1]])]
part=int(sys.argv[1])
with ThreadPoolExecutor(3) as ex:out=list(ex.map(pair,jobs[part::12]))
for s in [46088,46266]:
 t=[r for r in out if r[3]==s]
 print('C443',json.dumps([part,s,len(t),sum(r[5]==1 for r in t),sum(r[6]==1 for r in t),sum(r[5]<0 for r in t),sum(r[6]<0 for r in t),sum(r[7] for r in t)]))
 for r in t:
  if r[6]==1:print('H443',json.dumps(r))
json.dump(out,open(f'pair443_{part}.json','w'))

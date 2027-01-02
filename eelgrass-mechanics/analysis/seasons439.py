import matched429 as m
from pathlib import Path
import numpy as np,pandas as pd,json,sys
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
# South Bay Table 2.1 Jan/Apr/Jul (two-year mean)/Oct. Table 2 of
# doi:10.1029/2020WR027747 pooled April and August material values.
profiles=[(.38,.21/.395,.285e-3,8.3e-7*.21/.31),(.54,.31/.395,.285e-3,8.3e-7),(1.,1.,.36e-3,2.3e-6),(.46,.25/.395,.285e-3,8.3e-7*.25/.31)]
time=pd.date_range('2019-01-01','2025-01-01',freq='h',inclusive='left')
season=(time.month.to_numpy()%12)//3
years=time.year.to_numpy()
def station(i):
 r=m.aa.iloc[i]
 return int(m.st.loc[(r.site,r.date)])
@lru_cache(None)
def ocean(s):
 parts=[]
 for y in range(2019,2025):
  p=Path(f'buoy438/{s}_{y}.npy')
  parts.append(np.load(p) if p.exists() else np.full(((years==y).sum(),2),np.nan))
 a=np.vstack(parts);assert len(a)==len(time)
 return a
def draw(i):
 hs=ocean(station(i))[:,0]
 for y in range(2019,2025):
  for q in range(4):
   ids=np.flatnonzero((years==y)&(season==q)&np.isfinite(hs))
   if not ids.size:continue
   # Force-independent within-stratum random draw. H is monotonic in excursion.
   ids=ids[np.argsort(hs[ids],kind='stable')]
   rng=np.random.default_rng([439,i,y,q])
   for b,block in enumerate(np.split(ids,[int(.8*len(ids)),int(.98*len(ids))])):
    if len(block):yield (i,int(rng.choice(block)),b,len(block))
def forcing(i,h,mode=0):
 r=m.aa.iloc[i];height,T=ocean(station(i))[h]
 L,b,d,E=profiles[season[h] if mode!=1 else 2]
 L*=r.L;b*=r.b
 if mode==2:d,E=m.thick,m.ei
 X=.05*height*np.sqrt(r.d)
 u=.1*np.pi*height/T*(1+(r.d*b*L+r.m/(1+r.m))*X/(1+X))**-.5
 return L,b,d,E,u,T
# Same equations and body-fit rule as 429 with time-specific geometry.
src=Path('analysis/matched429.py').read_text().split('def solve(task):')[1].split('def save(')[0]
src=src[src.index(' s=np.arange'):src.index(' a=U[i,valid')].replace('params,0,k,stats,cm','params,0,k,stats,1.')
scope=vars(m).copy()
exec('def simulate(l,w,d,ei_dummy,u,t,flex,stage):\n E=ei_dummy;task=()\n'+src+' return H,D,stats[:13]',scope)
simulate=scope['simulate']
def run(i,h,mode=0):
 args=forcing(i,h,mode)
 if args[0]*1000<=m.m0.max():return [-2,0]
 loads=[];sp=[];drift=0.;contact=0.;err=0.
 for stage in range(3):
  try:H,D,Q=map(np.stack,zip(*(simulate(*args,f,stage) for f in [.5,2])))
  except (AssertionError,ValueError):return [-2,0]
  y=np.concatenate([H[:,:,:2],D.mean(-1)],axis=-1).mean(1)
  if not np.isfinite(y).all() or (y<=0).any():return [-2,0]
  drift=max(drift,Q[:,2].max());contact=max(contact,Q[:,3].max())
  err=max(err,(Q[:,11]/(Q[:,7]+Q[:,12])).max())
  loads.append(y);sp.append(D.mean(1))
  pct=100*(y[0]/y[1]-1)
  signs=bool((pct[:2]<-1).all() and (pct[2:]>1).all())
  if not signs:return [0,int(stage>0),int(drift>=.01 or contact>0 or err>=.01)]
  if drift>=.01 or contact>0 or err>=.01:return [-1,1]
 if abs(np.stack(loads)/loads[1]-1).max()>=.05:return [-1,1]
 ss=np.stack(sp)
 return [1,1,*((ss[:,0]>1.01*ss[:,1]).all((0,1))).astype(int).tolist(),*pct.tolist()]
def one(task):
 i,h,b,n=task
 z=run(i,h)
 return [i,h,b,n,str(m.aa.iloc[i].region),station(i),*z]
if __name__=='__main__':
 part=int(sys.argv[1])
 jobs=[z for i in range(178) for z in draw(i)]
 with ThreadPoolExecutor(3) as ex:out=list(ex.map(one,jobs[part::32]))
 print('COUNT439',json.dumps([part,len(jobs),len(out),sum(r[6]==1 for r in out)]))
 json.dump(out,open(f'season439_{part}.json','w'),allow_nan=False)

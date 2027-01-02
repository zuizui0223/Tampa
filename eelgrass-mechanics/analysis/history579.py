import sys,subprocess
from pathlib import Path
job=int(sys.argv[1])
q492=[1,10][job//4]
sys.argv[1]=str(q492)
beam=Path('analysis/beam405.cpp').read_text()
old='if(np)instant(sig,params,np,1,out+2*101*np*(it/N-cycles+recordN));'
assert beam.count(old)==1
Path('trace579.cpp').write_text(beam.replace(old,old+'\n    if(np && it/N==cycles-1)instant(sig,params,np,1,out+2*101*np*(recordN+(it%N)*200/N));'))
flex492=[.5,1.,2.][q492%3]
speed492=[1,1,1.5,1.5][q492//3]
flow492=[0,.04,0,.04][q492//3]
src492=Path('analysis/physics465.py').read_text().replace('double bulk=u,','double bulk=u+'+str(flow492)+',')
Path('physics492.py').write_text(src492.replace('analysis/beam405.cpp','trace579.cpp'))
subprocess.run(['python','physics492.py','5'],check=True)
from predict451 import *
from sim405 import *
scenario=int(sys.argv[1]);sys.argv[1]='1.0'

x=np.load('metric454.npz')
assert list(x['ids'])==list(aa.id) and list(x['taxa'])==species
A=x['combined'];mask=np.isfinite(A[:,:,0])
keep=mask&(mask[:,::-1].cumsum(1)[:,::-1]<=140)
assert (keep.sum(1)==140).all()
valid=keep
count=valid.sum(1)

assay=pd.read_csv('results/amphipods356.csv',index_col=0).dropna(subset=['best_epi','best_eel','length_mm'])
assay=assay.iloc[[0,1,3,10]]
cfg=[]
for sp,row in assay.iterrows():
 shape=pairs[:,list(length.index).index(sp)] if sp in length.index else np.median(pairs,axis=1)
 cfg.append(shape)
params=np.array([[l,h,1.,0.,.15] for k in range(2) for l,shape in zip(assay.length_mm,cfg) for h in (shape[k,0],1-shape[k,0])])
lever=np.repeat(np.array(cfg)[:,:,1].T.ravel(),2)[:,None]
m0=params[:,0,None];pivot=params[:,1,None]
strength=np.stack([g*(m0/10)**alpha for alpha,g in grid])
rank=np.where(valid,U,np.inf).argsort(1).argsort(1)
bins=np.digitize(rank,[70,126,138])
record=np.empty((178,4),int)
for i in range(178):
 for j in range(4):
  ids=np.flatnonzero((bins[i]==j)&valid[i])
  record[i,j]=ids[np.argmin(abs(U[i,ids]-np.median(U[i,ids])))]
from scipy.ndimage import maximum_filter1d
import json
arch=np.load('pair566.npz')
assert list(arch['ids'])==list(aa.id)
amp,per=arch['u'],arch['p']
def calc(task):
 i,j=task
 r=aa.iloc[i];l=r.L;w=r.b;u=amp[i,j]*speed492;t=per[i,j]
 s=np.arange(101)*l*10
 ok=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 for N in [600,1200,2400,4800]:
  stats=np.zeros(5)
  o=np.zeros((203,len(params),101,2))
  status=fn(u,t,l,w,thick,ei*flex492,7,N,12,3,1,params,len(params),o,stats)
  if not status and np.isfinite(o).all() and np.isfinite(stats).all() and stats[0]>=-1.1e-9 and stats[4]<=.35:break
 else:raise ValueError(task)
 assert np.allclose(o[2],o[3:].max(0))
 force=o[:,:,:,0];torque=2*o[:,:,:,1]/(lever*m0)
 load=np.maximum(force,torque)
 eligible=(load[2]<=strength)&ok
 def avg(x):return x.sum(-1).reshape(18,2,4,2).mean(-1)
 def frac(x):return avg(x*eligible)/avg(np.broadcast_to(ok,eligible.shape))
 ref=np.stack([avg((x<=strength)&ok)/avg(np.broadcast_to(ok,eligible.shape)) for x in load[:3]]).mean(0)
 # average over possible start phases via empirical CDF, including cycle wrap
 def chance(x,bins,factor):
  z=maximum_filter1d(x[3:],size=bins,axis=0,mode='wrap') if bins>1 else x[3:]
  z=np.sort(z,axis=0)
  lo=np.zeros_like(eligible,dtype=int);hi=lo+200
  for k in range(8):
   m=(lo+hi)//2
   yes=np.take_along_axis(z,m.clip(max=199),axis=0)<=factor*strength
   lo,hi=np.where(yes,np.minimum(m+1,hi),lo),np.where(yes,hi,m)
  assert np.array_equal(lo,hi)
  return lo
 metrics=[ref,frac(1)]
 for f in [.5,.75]:
  k=chance(load,1,f)
  metrics.append(frac(k/200))
  for sec in [.25,1,2]:
   b=int(np.ceil(sec*200/t))
   assert 1<b<=200
   actual=chance(load,b,f)/200
   # Circular contiguous control and exact uniform permutation expectation
   packed=np.where(k==200,1,np.maximum(k-b+1,0)/200)
   perm=np.prod(np.clip((np.arange(201)[:,None]-np.arange(b))/(200-np.arange(b)),0,1),axis=1)[k]
   assert np.all(actual<=packed+1e-10) and np.all(packed<=k/200+1e-10)
   assert np.all(perm<=packed+1e-10)
   metrics.extend([frac(actual),frac(packed),frac(perm)])
 return np.stack(metrics)
tasks=[(i,j) for i in range(job%4,178,4) for j in range(4)]
with ThreadPoolExecutor(3) as ex:values=np.stack(list(ex.map(calc,tasks)))
print('R579',json.dumps([job,values.shape,assay.index.tolist()]))
np.savez_compressed('win579.npz',x=values,ids=aa.id.to_numpy(str),tasks=tasks,sp=assay.index.to_numpy(str))

import sys,subprocess
from pathlib import Path
job=int(sys.argv[1])
q492=1
sys.argv[1]=str(q492)
beam=Path('analysis/beam405.cpp').read_text()
old='if(np)instant(sig,params,np,1,out+2*101*np*(it/N-cycles+recordN));'
assert beam.count(old)==1
new="""if(np){
 int slot=(it%(recordN*N))*100/N;
 instant(sig,params,np,1,out+2*101*np*slot);
 for(int j=0;j<=100;j++){
 sig[4*j]=bulk*(1+shear*(.02*j-1));sig[4*j+1]=sig[4*j+2]=sig[4*j+3]=0;
 }
 instant(sig,params,np,1,out+2*101*np*(slot+recordN*100));
}"""
beam=beam.replace(old,new).replace('it==N*(cycles-1)-1','it==N*(cycles-recordN)-1')
Path('trace598.cpp').write_text(beam)
src=Path('analysis/physics465.py').read_text().replace('analysis/beam405.cpp','trace598.cpp')
src=src.replace('double bulk=u,dbulk=du,Z=0;', 'int pos=np*5+2*(it%(N*recordN));u=params[pos];du=params[pos+1];double bulk=u,dbulk=du,Z=0;')
Path('drive598.py').write_text(src)
subprocess.run(['python','drive598.py','5'],check=True)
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
import json
from scipy.ndimage import maximum_filter1d
from scipy.signal import resample
arch=np.load('pair566.npz')
assert list(arch['ids'])==list(aa.id)
bank=np.load('bank584.npz')

def calc(task):
 i,dist,order,reverse,refine=task
 kind=kinds[dist];rep=0
 r=aa.iloc[i];l=r.L;w=r.b;u=arch['u'][i,3];t=arch['p'][i,3]
 pos=np.arange(101)*l*10
 ok=(pos>=pivot*m0)&(l*1000-pos>=(1-pivot)*m0)
 z=bank[kind]
 j=(i+rep*max(1,len(z)//2))%len(z)
 y=z[j]
 for N in [600,1200,2400,4800]:
  if refine and N<1200:continue
  raw=resample(y,N*6)
  raw=(raw-raw.mean())*u/(np.sqrt(2)*raw.std())
  spec=abs(np.fft.rfft(raw))
  if order==1:
   # Iterative amplitude-adjusted Fourier surrogate. Finish on exact histogram.
   rng=np.random.default_rng(598000+10*i+dist)
   ysort=np.sort(raw)
   vel=rng.permutation(raw)
   for _ in range(100):
    zf=np.fft.rfft(vel)
    ordered=np.fft.irfft(spec*zf/np.maximum(abs(zf),1.e-20))
    vel[np.argsort(ordered)]=ysort
   assert np.array_equal(np.sort(vel),ysort)
  else:
   cap=np.quantile(abs(raw),.95)
   vel=np.clip(raw,-cap,cap)
   vel=(vel-vel.mean())*raw.std()/vel.std()
  assert np.isclose(vel.std(),raw.std())
  sp=abs(np.fft.rfft(vel))
  diag=[float(abs(vel).max()/u),float(np.linalg.norm(sp-spec)/np.linalg.norm(spec)),float(np.corrcoef(vel,raw)[0,1])]
  slope=np.fft.irfft(np.fft.rfft(vel)*(2j*np.pi*np.fft.rfftfreq(len(vel),t/N)))
  par=np.r_[params.ravel(),np.stack([vel,slope],1).ravel()].reshape(-1,5)
  stats=np.zeros(5)
  o=np.zeros((1200,len(params),101,2))
  status=fn(u,t,l,w,thick,ei,7,N,18,6,1,par,len(params),o,stats)
  if not status and np.isfinite(o).all() and np.isfinite(stats).all() and stats[0]>=-1.1e-9 and stats[4]<=.35:break
 else:return [i,dist,order,reverse,refine,0]
 def evaluate(p):
  force=p[:,:,:,0];torque=2*p[:,:,:,1]/(lever*m0)
  load=np.maximum(force,torque)
  def avg(a):return ((a*ok).sum(-1)/ok.sum(-1)).reshape(-1,2,4,2).mean((0,1,3))
  eligible=load.max(0)<=strength
  result=[avg(force.std(0)),avg(torque.std(0)),avg(load.std(0)),avg(load.max(0)),avg(eligible)]
  for sec in [0,1]:
   z=maximum_filter1d(load,size=max(1,int(np.ceil(sec*100/t))),axis=0,mode='wrap')
   z=np.sort(z,axis=0)
   lo=np.zeros_like(eligible,dtype=int);hi=lo+600
   for _ in range(10):
    m=(lo+hi)//2
    yes=np.take_along_axis(z,m.clip(max=599),axis=0)<=.5*strength
    lo,hi=np.where(yes,np.minimum(m+1,hi),lo),np.where(yes,hi,m)
   assert np.array_equal(lo,hi)
   result.append(avg(eligible*lo/600))
  return np.stack(result).tolist()
 mass=1000*w*thick+1000*np.pi*w*w/4
 t0=2*np.pi*l**2*np.sqrt(mass/ei)/1.875104**2
 ca=1000*w*u*u*l**3/ei
 return [i,dist,order,reverse,refine,N,ca,t/t0,stats.tolist(),evaluate(o[:600]),evaluate(o[600:]),diag]
kinds=['regular','irregular','turbulent']
tasks=[(i,d,k,0,0) for i in range(job,178,6) for d in [1,2] for k in [1,2]]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(calc,tasks))
print('R598',json.dumps([job,len(res),sum(bool(q[5]) for q in res),assay.index.tolist()]))
Path('sim598.json').write_text(json.dumps(res))

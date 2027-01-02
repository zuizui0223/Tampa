import sys,subprocess
from pathlib import Path
sys.argv.append("0")
job=0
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
Path('trace596.cpp').write_text(beam)
src=Path('analysis/physics465.py').read_text().replace('analysis/beam405.cpp','trace596.cpp')
src=src.replace('double bulk=u,dbulk=du,Z=0;', 'int pos=np*5+2*(it%(N*recordN));u=params[pos];du=params[pos+1];double bulk=u,dbulk=du,Z=0;')
Path('drive596.py').write_text(src)
subprocess.run(['python','drive596.py','5'],check=True)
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
 i,kind,rep,refine,modes,cycles,bed,fac=task
 r=aa.iloc[i];l=r.L;w=r.b;u=arch['u'][i,3];t=arch['p'][i,3]*fac
 pos=np.arange(101)*l*10
 ok=(pos>=pivot*m0)&(l*1000-pos>=(1-pivot)*m0)
 z=bank[kind]
 j=(i+rep*max(1,len(z)//2))%len(z)
 y=z[j]
 for N in [600,1200,2400,4800]:
  if N!=refine:continue
  vel=resample(y,N*6)
  vel=(vel-vel.mean())*u/(np.sqrt(2)*vel.std())
  slope=np.fft.irfft(np.fft.rfft(vel)*(2j*np.pi*np.fft.rfftfreq(len(vel),t/N)))
  par=np.r_[params.ravel(),np.stack([vel,slope],1).ravel()].reshape(-1,5)
  stats=np.zeros(5)
  o=np.zeros((1200,len(params),101,2))
  status=fn(u,t,l,w,thick,ei,modes,N,cycles,6,bed,par,len(params),o,stats)
  if not status and np.isfinite(o).all() and np.isfinite(stats).all() and (not bed or stats[0]>=-1.1e-9) and stats[4]<=.35:break
 else:return [i,kind,rep,refine,j,0]
 pred=.05*params[:,0,None]**2*(1+.2*(2*np.arange(101)/100-1))**2*np.max(abs(vel))**2
 assert np.allclose(o[600:,:,:,0].max(0),pred,rtol=1e-9,atol=1e-11)
 def evaluate(p):
  force=p[:,:,:,0];torque=2*p[:,:,:,1]/(lever*m0)
  load=np.maximum(force,torque)
  def avg(a):return ((a*ok).sum(-1)/ok.sum(-1)).reshape(-1,2,4,2).mean((0,1,3))
  eligible=load.max(0)<=strength
  P=abs(np.fft.rfft(load,axis=0))**2
  P[1:-1]*=2
  assert np.allclose(P[1:].sum(0)/600**2,load.var(0),atol=1.e-12)
  result=[load.std(0),np.sqrt(P[16:].sum(0))/600,load.max(0)]
  for sec in [1]:
   z=maximum_filter1d(load,size=max(1,int(np.ceil(sec*100/t))),axis=0,mode='wrap')
   z=np.sort(z,axis=0)
   lo=np.zeros_like(eligible,dtype=int);hi=lo+600
   for _ in range(10):
    m=(lo+hi)//2
    yes=np.take_along_axis(z,m.clip(max=599),axis=0)<=.5*strength
    lo,hi=np.where(yes,np.minimum(m+1,hi),lo),np.where(yes,hi,m)
   assert np.array_equal(lo,hi)
   result.append((eligible*lo/600).mean(0))
  return np.stack(result)
 a=evaluate(o[:600]);b=evaluate(o[600:])
 gain=a[0]/b[0];da=100*(a[3]-b[3])
 def summarize(z):
  hi=(a[1]>1.05*b[1])&(a[1]-b[1]>.01*b[0])
  return [float(v) for v in [np.mean(hi[z]),np.mean((hi&(da<-.5))[z]),np.mean((hi&(da>.5))[z]),np.mean((da<-.5)[z]),np.mean((a[2]>1.05*b[2])[z]),np.mean(((a[2]>1.05*b[2])&(da<-.5))[z]),np.mean(((a[1]-b[1])/b[0])[z]),gain[z].max(),da[z].min()]]
 info=[summarize(ok)]+[summarize(ok&(pos>=l*1000*lo)&(pos<l*1000*hi)) for lo,hi in [(0,.25),(.25,.5),(.5,.75),(.75,1)]]
 mass=1000*w*thick+1000*np.pi*w*w/4
 t0=2*np.pi*l**2*np.sqrt(mass/ei)/1.875104**2
 ca=1000*w*u*u*l**3/ei
 return [i,kind,rep,refine,j,N,ca,t/t0,stats.tolist(),info,[[int((ok[p]&(a[1][p]>1.05*b[1][p])&(a[1][p]-b[1][p]>.01*b[0][p])&(da[p]<-.5)).sum()) for p in range(16)],[float(da[p][ok[p]].min()) for p in range(16)]],6*t/t0/np.argmax(abs(np.fft.rfft(y))),t,u]


raw=sum([json.loads(p.read_text()) for p in sorted(Path('panels').glob('*/sim592.json'))],[])
cases=[(q[0],q[1],q[2]) for q in raw if q[9][0][1]>0 or q[9][0][5]>0]
assert len(cases)>0
for task in cases:
 for fac in [.9,1.,1.05,1.1,1.2,1.3]:
  for N,m,c,bed in [(1200,7,18,1),(2400,7,30,1),(2400,8,30,1)]+([(1200,7,18,0)] if fac==1 else []):
   q=calc((*task,N,m,c,bed,fac))
   if not q[5]:print('R596',json.dumps([*task,fac,N,m,c,bed,0]));continue
   hits=np.array(q[10][0]).reshape(2,4,2).sum((0,2))
   loss=np.array(q[10][1]).reshape(2,4,2).min((0,2))
   print('R596',json.dumps([*task,fac,N,m,c,bed,q[5],q[8],q[9][0],hits.tolist(),loss.tolist()]))

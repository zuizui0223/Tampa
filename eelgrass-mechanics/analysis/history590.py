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
Path('trace590.cpp').write_text(beam)
src=Path('analysis/physics465.py').read_text().replace('analysis/beam405.cpp','trace590.cpp')
src=src.replace('double bulk=u,dbulk=du,Z=0;', 'int pos=np*5+2*(it%(N*recordN));u=params[pos];du=params[pos+1];double bulk=u,dbulk=du,Z=0;')
Path('drive590.py').write_text(src)
subprocess.run(['python','drive590.py','5'],check=True)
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
 i,kind,rep,refine=task
 l=.403;w=.0048
 ca=[10,100,1000,3000,10000,30000][i//6]
 u=np.sqrt(ca*ei/(1000*w*l**3))
 mass=1000*w*thick+1000*np.pi*w*w/4
 t=[.025,.05,.1,.25,.5,1][i%6]*2*np.pi*l**2*np.sqrt(mass/ei)/1.875104**2
 pos=np.arange(101)*l*10
 ok=(pos>=pivot*m0)&(l*1000-pos>=(1-pivot)*m0)
 z=bank[kind]
 power=abs(np.fft.rfft(z))**2
 j=int(np.argsort(power[:,13:].sum(1)/power.sum(1))[len(z)*(rep+1)//4])
 y=z[j]
 for N in [600,1200,2400,4800]:
  if refine and N<1200:continue
  vel=resample(y,N*6)
  vel=(vel-vel.mean())*u/(np.sqrt(2)*vel.std())
  slope=np.fft.irfft(np.fft.rfft(vel)*(2j*np.pi*np.fft.rfftfreq(len(vel),t/N)))
  par=np.r_[params.ravel(),np.stack([vel,slope],1).ravel()].reshape(-1,5)
  stats=np.zeros(5)
  o=np.zeros((1200,len(params),101,2))
  status=fn(u,t,l,w,thick,ei,7,N,18,6,1,par,len(params),o,stats)
  if not status and np.isfinite(o).all() and np.isfinite(stats).all() and stats[0]>=-1.1e-9 and stats[4]<=.35:break
 else:return [i,kind,rep,refine,j,0]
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
 return [i,kind,rep,refine,j,N,ca,t/t0,stats.tolist(),evaluate(o[:600]),evaluate(o[600:]),6*t/t0/np.argmax(abs(np.fft.rfft(y))),t,u]

tasks=[(i,k,r,0) for i in range(36) for k in ['regular','irregular','turbulent'] for r in range(3)]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(calc,tasks))
for i in range(36):
 for k in ['regular','irregular','turbulent']:
  g=[v for v in res if v[0]==i and v[1]==k and v[5]]
  if not g:continue
  f,b=[np.array([v[j] for v in g]) for j in [9,10]]
  dl=np.log(f[:,2]/b[:,2]).mean(1)
  da=100*(f[:,6]-b[:,6]).mean(1)
  print('R590',json.dumps([k,i,len(g),g[0][6],g[0][7],sum(int(v[8][2]<.01 and v[8][3]==0) for v in g),dl.tolist(),da.tolist()]))
Path('sim590.json').write_text(json.dumps(res))

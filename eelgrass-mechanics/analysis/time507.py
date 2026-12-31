import sys,subprocess
from pathlib import Path
q492=int(sys.argv[1])
flex492=[.5,1.,2.][q492%3]
speed492=[1,1,1.5,1.5][q492//3]
flow492=[0,.04,0,.04][q492//3]
src492=Path('analysis/physics465.py').read_text().replace('double bulk=u,','double bulk=u+'+str(flow492)+',')
Path('physics492.py').write_text(src492)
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
assert len(assay)==11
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

def emit(*x):print('R507',json.dumps(x))
order=bins[valid].reshape(178,140)
v=np.load('panels/shard492-0/keep492.npz')
assert np.array_equal(v['ids'],x['ids'])
reg=v['region']
def bal(a):return np.mean([a[reg==k].mean(0) for k in np.unique(reg)],0)
def avg(a):return bal(a).mean((0,1))
t=[]
for k in range(12):
 r=np.load(f'panels/shard492-{k}/keep492.npz')
 assert np.array_equal(r['names'],v['names']) and np.array_equal(r['ids'],v['ids'])
 state=np.ones_like(r['weekly'])
 total=np.zeros_like(state)
 for j in range(140):
  state*=r['ratio'][np.arange(178),order[:,j]]
  total+=state
 assert np.allclose(state,r['weekly'])
 t.append(total)
t=np.stack(t)
emit('species',v['names'].tolist())
for k in range(0,12,3):
 diff=t[k]-t[k+2]
 emit('avg',k,*[avg(q).round(4).tolist() for q in [t[k],t[k+2],diff]],(bal(diff)>1e-7).sum((0,1)).tolist())
 for j in [1,3]:
  emit('region',k,v['names'][j],{p:float(diff[reg==p,:,:,j].mean()) for p in np.unique(reg)})
  for cut in [24,48,72,96,120]:
   h=t[k,:,:,:,j];l=t[k+2,:,:,:,j]
   emit('cross',k,j,cut,*[float(bal(y).mean()) for y in [(h>cut)&(l<=cut),(l>cut)&(h<=cut)]])
np.savez_compressed('time507.npz',t=t,ids=v['ids'],region=reg,names=v['names'],order=order)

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
record=np.empty((178,4),int)
for i in range(178):
 for j in range(4):
  ids=np.flatnonzero((bins[i]==j)&valid[i])
  record[i,j]=ids[np.argmin(abs(U[i,ids]-np.median(U[i,ids])))]
code=Path('analysis/sim405.py').read_text().split('def run(task):')[1].split(' # Full stress')[0]
code=code.replace('u=states[j][i];t=pt[i]','u=U[i,record[i,j]]*speed492;t=period[i,record[i,j]]').replace('2,6,2','2,11,2').replace('assert res is not None,task','if res is None:return None')
exec('def calc492(task):'+code+' return ret.mean(0),stats,G\n')
with ThreadPoolExecutor(3) as ex:values=list(ex.map(calc492,[(i,j,flex492) for i in range(178) for j in range(4)]))
ok=np.array([x is not None for x in values]).reshape(178,4)
rr,stat,geom=map(np.stack,zip(*(v if v is not None else (np.full((18,2,11),np.nan),np.full(5,np.nan),np.full((2,11),np.nan)) for v in values)))
ratio=rr.reshape(178,4,18,2,11)
freq=np.array([70,56,12,2])
weekly=np.prod(ratio**freq[None,:,None,None,None],axis=1)
flags=stat.reshape(178,4,5)
clean=ok.all(1)&(flags[:,:,2]<.01).all(1)&(flags[:,:,3]==0).all(1)
print('R492',json.dumps([q492,flex492,speed492,flow492,int(ok.all(1).sum()),int(clean.sum()),assay.index.tolist()]))
np.savez_compressed('keep492.npz',ratio=ratio,weekly=weekly,clean=clean,ok=ok,stat=flags,region=aa.region.to_numpy(str),ids=aa.id.to_numpy(str),names=assay.index.to_numpy(str),grid=grid,geometry=geom)

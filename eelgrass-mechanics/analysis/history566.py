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
def emit(*x):print('R566',json.dumps(x,default=lambda x:x.item()))
r=[np.load('panels/shard492-'+str(i)+'/keep492.npz') for i in range(12)]
assert all(list(v['ids'])==list(aa.id) for v in r)
order=bins[valid].reshape(178,140)
hour=np.tile(np.arange(168),(178,1))[valid].reshape(178,140)
u=np.take_along_axis(U,record,axis=1)
p=np.take_along_axis(period,record,axis=1)
emit('grid',r[0]['grid'].tolist(),aa.columns.tolist(),r[0]['names'].tolist())
emit('wave',np.quantile(u,[0,.1,.5,.9,1],axis=0).tolist(),np.quantile(p,[0,.5,1]).tolist())
emit('clean',[int(x['clean'].sum()) for x in r],np.unique(r[0]['region'],return_counts=True)[1].tolist())
emit('dims',aa[['L','b','d']].describe().to_dict(),ei,thick)
np.savez_compressed('pair566.npz',order=order,hour=hour,u=u,p=p,grid=r[0]['grid'],ids=r[0]['ids'],region=r[0]['region'],names=r[0]['names'],clean=np.stack([x['clean'] for x in r]),ratio=np.stack([x['ratio'] for x in r]),L=aa.L.values,width=aa.b.values,density=aa.d.values,EI=ei)

import numpy as np,pandas as pd,json,itertools
from pathlib import Path
def emit(*x):print('R495',json.dumps(x,allow_nan=False))
files=[np.load(f'panels/shard492-{i}/keep492.npz') for i in range(12)]
z=files[0];sp=z['names'];region=z['region'];grid=z['grid']
assert all(np.array_equal(x['ids'],z['ids']) and np.array_equal(x['names'],sp) for x in files)
d=pd.read_csv('results/amphipods356.csv',index_col=0).loc[sp]
direct=d.best_eel.values>0
tube=d.best_tube.values==1
cap=np.char.startswith(sp,'Caprella')
known=np.isin(sp,[v['taxon'] for v in json.load(open('data/381/landmarks.json'))])
assert direct.sum()==4 and (d.best_epi>0).all()
good=np.stack([x['ok'].all(1) for x in files]).all(0)
clean=np.stack([x['clean'] for x in files]).all(0)
weekly=np.stack([x['weekly'] for x in files]).reshape(12,178,36,11)
single=np.stack([np.average(x['ratio'],axis=1,weights=[70,56,12,2]) for x in files]).reshape(12,178,36,11)
assert np.isfinite(weekly[:,good]).all() and np.nanmax(weekly)<1.000001
emit('support',int(good.sum()),int(clean.sum()),sp.tolist(),known.tolist(),region[good].size)

obs=pd.read_csv('results/posture495.csv')
assert obs.n.sum()==120 and len(pd.read_csv('results/independent495.csv'))==9
assert (obs.iloc[:,1:5].sum(1)==100).all()
i,j=[list(sp).index('Ampithoe '+t) for t in ['sectimana','valida']]
assert tube[i] and tube[j] and d.length_mm.iloc[i]==d.length_mm.iloc[j]
for name,mask in [('all',good),('clean',clean)]+[(k,good&(region==k)) for k in np.unique(region)]:
 groups=[mask&(region==k) for k in np.unique(region)]
 emit('n',name,[int(m.sum()) for m in groups])
 a=np.mean([weekly[:,m].mean(1) for m in groups if m.any()],axis=0)
 def report(k,b):
  emit(name,k,(100*b.mean(1)).round(5).tolist(),(b>1e-8).sum(1).tolist(),(b< -1e-8).sum(1).tolist())
 report('pair',a[:,:,i]-a[:,:,j])
 X=np.column_stack((np.ones(len(sp)),np.log(d.length_mm),tube,~direct))
 report('adj',a@np.linalg.pinv(X)[-1])
 for omit in ['none','Ampithoe lacertosa','Caprella']:
  sel=~np.char.startswith(sp,omit)
  epi,eel=[np.average(a[:,:,sel],axis=2,weights=d[k].values[sel]) for k in ['best_epi','best_eel']]
  report('gap_'+omit,epi-eel)
  if omit=='none':
   for k,y in [('epi',epi),('eel',eel),('contrast',epi-eel)]:report('soft_minus_stiff_'+k,y[::3]-y[2::3])

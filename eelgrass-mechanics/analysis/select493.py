import numpy as np,pandas as pd,json,itertools
from pathlib import Path
def emit(*x):print('R493',json.dumps(x,allow_nan=False))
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
def summary(a,use,what):
 # Equal species within feeding group and equal transects within region.
 def avg(m):
  return np.mean([a[:,m&(region==r)].mean(1) for r in np.unique(region[m])],0)
 h=avg(use)
 def report(k,v):
  delta=100*(v[:,:,~direct&k].mean(2)-v[:,:,direct&k].mean(2))
  emit(what,kname,delta.mean(1).round(5).tolist(),(delta>1e-8).sum(1).tolist(),(delta.reshape(12,6,6).mean(2)).round(5).tolist())
 for kname,k in [('all',np.ones(11,bool)),('builders',tube),('free',~tube),('noncap',~cap),('known',known),('known5',known&~cap)]:
  report(k,h)
 for r in np.unique(region[use]):
  v=avg(use&(region==r))
  emit(what,r,(100*(v[:,:,~direct].mean(2)-v[:,:,direct].mean(2))).mean(1).round(5).tolist())
 for k in ['best_epi','best_eel']:
  emit(what,k,np.average(h.mean(1),axis=1,weights=d[k]).round(6).tolist())
 emit(what,'species',h.mean(1).round(6).tolist())
 diff=100*(h[:,:,~direct].mean(2)-h[:,:,direct].mean(2))
 emit(what,'flex', (diff[::3]-diff[2::3]).mean(1).round(5).tolist(),((diff[::3]-diff[2::3])>0).sum(1).tolist())
 for i in [1,9,10,11]:
  s=h[i].mean(0)
  def gap(k):return s[~k].mean()-s[k].mean()
  null=[gap(np.isin(np.arange(11),j)) for j in itertools.combinations(range(11),4)]
  leave=[s[~direct&(sp!=u)].mean()-s[direct&(sp!=u)].mean() for u in sp]
  emit(what,'perm',i,float(np.mean(np.abs(null)>=abs(gap(direct))-1e-12)),min(leave),max(leave))
summary(weekly,good,'week')
summary(single,good,'single')
if clean.any():summary(weekly,clean,'clean')

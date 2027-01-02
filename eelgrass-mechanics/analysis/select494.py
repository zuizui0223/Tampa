import numpy as np,pandas as pd,json,itertools
from pathlib import Path
def emit(*x):print('R494',json.dumps(x,allow_nan=False))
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
f=pd.read_csv('panel475.csv')
counts=f.pivot(index='id',columns='taxon',values='num').loc[z['ids']]
keep=np.isin(sp,counts.columns)
assert keep.sum()==5
count=counts.reindex(columns=sp,fill_value=0).values
assert np.all(tube[keep])
meta=f.drop_duplicates('id').set_index('id').loc[z['ids']]
r=np.stack([x['ratio'] for x in files])
def balanced(v):
 return np.mean([v[:,good&(region==k)].mean(1) for k in np.unique(region)],axis=0)
for frac in [0,.25,.5,.75,1]:
 a=np.prod((r+(1-r)*frac*tube)**np.array([70,56,12,2])[None,None,:,None,None,None],axis=2).reshape(12,178,36,11)
 h=balanced(a)
 diff=100*(h[:,:,~direct].mean(2)-h[:,:,direct].mean(2))
 emit('tube',frac,diff.mean(1).round(4).tolist(),(diff>0).sum(1).tolist())
for k,mask in [('all',np.ones(11,bool)),('noncap',~cap),('field5',keep)]:
 h=balanced(weekly)
 gap=100*(h[:,:,~direct&mask].mean(2)-h[:,:,direct&mask].mean(2))
 for name,idx in [('beta2',grid[:,0].repeat(2)==2),('P57',np.arange(36)%2==0),('wide',np.arange(36)%2==1)]:
  emit('test',k,name,gap[:,idx].mean(1).round(5).tolist())
 for i in np.flatnonzero(mask):
  sel=mask&(sp!=sp[i])
  v=h.mean(1)
  emit('out',k,sp[i],(100*(v[:,~direct&sel].mean(1)-v[:,direct&sel].mean(1))).round(5).tolist())
# Measured feeding groups versus contemporaneous abundance within site and date
from scipy.stats import spearmanr
c=count[:,keep&direct].sum(1)
b=count[:,keep&~direct].sum(1)
W=weekly[1].mean(1)
delta=W[:,keep&~direct].mean(1)-W[:,keep&direct].mean(1)
for reg in ['BB','WA','SD','OR']:
 ok=(region==reg)&good
 emit('observed',reg,int(ok.sum()),int(c[ok].sum()),int(b[ok].sum()),int((ok&(c>0)&(b>0)).sum()))
for k,m in [('all',good),('BB',good&(region=='BB')),('BBactive',good&(region=='BB')&(c+b>0))]:
 t=meta.iloc[np.flatnonzero(m)].copy()
 t['delta']=delta[m]
 t['balance']=np.log1p(b[m])-np.log1p(c[m])
 t['epi']=np.log1p(t.epiphytes*1000)
 t['macro']=np.log1p(t.m)
 t['blade']=np.log1p(t.area)
 t['stock']=np.log(t.d)
 t['upper']=(t.tide=='U').astype(float)
 fields=['delta','epi','macro','blade','stock','upper','balance']
 a=(t[fields]-t.groupby(['site','date'])[fields].transform('mean')).values
 a=a/np.maximum(a.std(0),1e-9)
 def fit(m):return np.linalg.lstsq(a[m,:-1],a[m,-1],rcond=1e-8)[0][0]
 omit=[fit(t.site!=j) for j in t.site.unique()]
 emit('association',k,len(t),fit(t.site.notna()),min(omit),max(omit))

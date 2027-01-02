from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
u=pd.read_csv('pred/pair.csv')
bins=['0.5','0.71','1','1.4','2','2.8','4','5.6']
p,q=[u[u.sp==sp].set_index('sample.id',verify_integrity=True) for sp in ['Cymadusa compta','Ampithoe longimana']]

allrows=pd.read_csv('raw/rows.csv')
bad=allrows[allrows['species.name.revised'].isin(u.sp)&allrows[bins].isna().any(axis=1)]['sample.id']
shared=set(p.location)&set(q.location)
bags=allrows.loc[(allrows.epiphytes>=0)&allrows.location.isin(shared)&~allrows['sample.id'].isin(bad)].drop_duplicates('sample.id').set_index('sample.id')
excluded=u[u.location.isin(shared)&~u['sample.id'].isin(bags.index)]
log('excluded',excluded[['sample.id','sp']].values.tolist())
assert excluded['sample.id'].isin(bad).all()
assert p.index.intersection(q.index).isin(bags.index).all()
B=np.log2(bags['Zostera marina']);Y=np.log2(bags.epiphytes+.001)
w=(bags.hs-.4)/.2;day=(pd.to_datetime(bags.date,format='%m/%d/%y').dt.dayofyear-float((u.day-10*u.time).median()))/10
bags['event']=bags.buoy.astype(str)+'_'+bags.date
i=p.index.intersection(q.index)
c=np.stack([d[bins].reindex(bags.index,fill_value=0).values for d in (p,q)])
log('bag',len(bags),bags.location.nunique(),bags.event.nunique(),len(i),c.sum((1,2)).tolist())

assert len(bags)==208 and c.sum()==1822
sal=bags.location.map(u.groupby('location').sal.first())
y=Y-Y.groupby(bags.location).transform('mean')
x=B-B.groupby(bags.location).transform('mean')
log('support',bags.hs.min(),bags.hs.max(),sal.gt(0).sum(),c.sum(1).tolist())
assert bags.groupby('location').hs.nunique().max()==1

d=pd.read_csv('pred/sizes.csv')
log('species',d.groupby('sp').agg({'N':'sum','location':'nunique','event':'nunique','tube':'mean','animal':'mean','algae':'mean'}).to_dict('index'))

# Five taxa with full support for the small-bin models in 624
taxa=['Ampithoe longimana','Caprella penantis','Cymadusa compta','Elasmopus levis','Gammarus mucronatus']
def fit(g,mode):
 n=g[bins].values
 R=np.c_[n[:,0],n[:,1:3].sum(1),n[:,3:].sum(1),n[:,1],n[:,2]]*100/n.sum(1)[:,None]
 x=g.xw;y=g.yw;w=g.wave
 X=np.c_[x,y,w*x,w*y,g.time*x]
 if mode=='salt':X=np.c_[X,g.salt*x]
 if mode=='simple':X=X[:,:3]
 Z=np.c_[X,pd.get_dummies(g.location,dtype=float)]
 wt=g.N.values[:,None]**(.25 if mode!='equal' else 0)
 b,_,k,_=np.linalg.lstsq(Z*wt,R*wt,rcond=None)
 if k<Z.shape[1]:return None
 return np.stack([b[0],b[2],b[0]-0.5*b[2],b[0]+1.5*b[2]])
outrows=[]
for mode in ['full','equal','simple','salt']:
 g=d[d.sp.isin(taxa)].copy()
 if mode=='salt':g=g[g.sal>0]
 for lab,names in [('five',taxa),('E',['Elasmopus levis']),('other',[s for s in taxa if s!='Elasmopus levis'])]:
  h=g[g.sp.isin(names)]
  def avg(h):
   bs=[fit(h[h.sp==s],mode) for s in names]
   if any(b is None for b in bs):return None
   return np.mean(bs,axis=0)
  b=avg(h)
  jk=[avg(h[h.event!=e]) for e in h.event.unique()]
  loo=[avg(h[h.location!=e]) for e in h.location.unique()]
  if b is None or any(j is None for j in jk+loo):
   log('rank',lab,mode);continue
  err=t.ppf(.975,len(jk)-1)*np.std(jk,axis=0)*np.sqrt(len(jk)-1)
  z=np.stack([b,b-err,b+err,np.min(loo,0),np.max(loo,0)],axis=2)
  for j,term in enumerate(['grass','grass_wave','at030','at070']):
   for k,bin in enumerate(['min','mid','large','071','1']):
    outrows.append([mode,lab,term,bin,*z[j,k]])
   if mode=='full' or j==1:log(mode,lab,term,z[j,:3].round(2).tolist())
pd.DataFrame(outrows,columns=['mode','taxa','term','class','estimate','lo','hi','looMin','looMax']).to_csv(out/'joint.csv',index=False)

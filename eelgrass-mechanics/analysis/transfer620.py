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
def outcomes(c):
 g=np.stack([c[:,:,0],c[:,:,1:3].sum(2),c[:,:,:3].sum(2),c[:,:,3:].sum(2),c.sum(2)],axis=2)
 return np.concatenate([np.log2(1+g),(g>0)*100],axis=2)
names=['min','mid','small','large','total']
names+=['present_'+x for x in names]
def solve(mask,mode):
 X=np.c_[B,Y,w*B]
 if mode=='full':X=np.c_[X,w*Y,day*B]
 z=np.c_[X[mask],pd.get_dummies(bags.location[mask],dtype=float)]
 assert np.linalg.matrix_rank(z)==z.shape[1]
 b=np.stack([np.linalg.lstsq(z,d[mask],rcond=None)[0][0] for d in outcomes(c)])
 return np.vstack([b,b[0]-b[1]])
res=[]
for name,m in [('both',bags.index.isin(i)),('either',np.any(c.sum(2)>0,axis=0)),('listed',np.ones(len(bags),bool))]:
 log('set',name,m.sum())
 for mode in ['base','full']:
  b=solve(m,mode);jk=np.stack([solve(m&(bags.event!=g).values,mode) for g in bags.event[m].unique()])
  err=t.ppf(.975,len(jk)-1)*jk.std(0)*np.sqrt(len(jk)-1)
  for j,label in enumerate(names):
   z=np.c_[b[:,j],(b-err)[:,j],(b+err)[:,j]]
   log(name,mode,label,z.round(3).tolist())
   for sp,row in zip(['C','A','diff'],z):res.append([name,mode,label,sp,*row])
pd.DataFrame(res,columns=['set','model','response','species','slope','low','high']).to_csv(out/'size_counts.csv',index=False)

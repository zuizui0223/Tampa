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
lo=c[:,:,0];mid=c[:,:,1:3].sum(2);hi=c[:,:,3:].sum(2)
r=np.log2(1+c);m=np.log2(1+mid)
R=np.stack([m-r[:,:,0],m-np.log2(1+hi),r[:,:,1]-r[:,:,0],r[:,:,2]-r[:,:,0],r[:,:,2]-r[:,:,3],np.log2(1+mid/2)-r[:,:,0],100*((mid>0).astype(int)-(lo>0)),m,r[:,:,0],np.log2(1+hi)],axis=-1)
names=['mid-min','mid-large','071-min','1-min','1-14','equalbin','detect','mid','min','large']
res=[]
for mode,mask in [('full',np.ones(len(bags),bool)),('either',(c.sum((0,2))>0)),('both',bags.index.isin(i)),('salt',sal.gt(0).values),('epi',np.ones(len(bags),bool)),('plain',np.ones(len(bags),bool))]:
 X=np.c_[x,y,w*x,w*y,day*x]
 if mode=='salt':X=np.c_[X,x*(sal-20)/5]
 if mode=='epi':X=np.c_[X,x*y]
 if mode=='plain':X=X[:,:2]
 def solve(a):
  Z=np.c_[X[a],pd.get_dummies(bags.location[a],dtype=float)]
  assert np.linalg.matrix_rank(Z)==Z.shape[1]
  b=np.stack([np.linalg.lstsq(Z,d[a],rcond=None)[0][:X.shape[1]] for d in R])
  return np.stack([b[1],b[0],b[1]-b[0]])
 b=solve(mask)
 jk=np.stack([solve(mask&(bags.event!=g).values) for g in bags.event[mask].unique()])
 loo=np.stack([solve(mask&(bags.location!=g).values) for g in bags.location[mask].unique()])
 err=t.ppf(.975,len(jk)-1)*jk.std(0)*np.sqrt(len(jk)-1)
 log('n',mode,mask.sum(),len(jk),len(loo))
 for j,label in enumerate(names):
  for k,term in enumerate(['grass','epi','wave_grass','wave_epi','date_grass',mode+'_grass'][:X.shape[1]]):
   z=np.stack([b,b-err,b+err,loo.min(0),loo.max(0)],axis=-1)[:,k,j]
   for sp,row in zip(['A','C','A-C'],z):res.append([mode,label,term,sp,*row])
   if (mode=='full' and k in [0,2]) or (j<2 and k in [0,5]):log(mode,label,term,z.round(4).tolist())
pd.DataFrame(res,columns=['model','response','term','species','estimate','lower','upper','loo_min','loo_max']).to_csv(out/'contrasts.csv',index=False)

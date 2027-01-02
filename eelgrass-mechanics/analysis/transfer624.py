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

res=[]
def run(g,name,kind):
 n=g[bins].values
 mid=n[:,1:3].sum(1)
 den=n[:,:3].sum(1) if kind=='small' else n.sum(1)
 valid=den>0
 g=g.loc[valid].copy();den=den[valid]
 if g.event.nunique()<4:return
 X=g.xw.values;Y=g.yw.values;w=g.wave.values
 R=np.c_[mid[valid],n[valid,0],n[valid,3:].sum(1)]*100/den[:,None]
 def fit(mask,mode):
  D=np.c_[X,Y,w*X,w*Y,g.time.values*X]
  if mode=='plain':D=D[:,:2]
  wt=(den[mask]**.25 if mode=='weighted' else np.ones(mask.sum()))[:,None]
  Z=np.c_[D[mask],pd.get_dummies(g.location[mask],dtype=float)]
  b,_,rank,_=np.linalg.lstsq(Z*wt,R[mask]*wt,rcond=None)
  if rank<Z.shape[1]:return None
  return b[:D.shape[1]]
 for mode in ['weighted','equal','plain']:
  b=fit(np.ones(len(g),bool),mode)
  jk=[fit(g.event.values!=e,mode) for e in g.event.unique()]
  if b is None or any(h is None for h in jk):continue
  err=t.ppf(.975,len(jk)-1)*np.std(jk,axis=0)*np.sqrt(len(jk)-1)
  for j,term in enumerate(['grass','epi','wave_grass','wave_epi','day_grass'][:len(b)]):
   z=np.c_[b[j],b[j]-err[j],b[j]+err[j]]
   for k,label in enumerate(['mid','min','large'][:1 if kind=='small' else 3]):
    res.append([name,kind,len(g),len(jk),mode,term,label,*z[k]])
   if (j==0 or (j==2 and mode=='weighted')):log(name,kind,len(g),len(jk),mode,term,z[0].round(2).tolist())
for sp,g in d.groupby('sp'):
 for kind in ['small','all']:run(g,sp,kind)
pd.DataFrame(res,columns=['species','denominator','bags','events','model','term','numerator','slope','lower','upper']).to_csv(out/'composition.csv',index=False)

# Exact partition of the paired slope using a common reference positive catch
decomp=[]
for name,n in [('min',c[:,:,0]),('mid',c[:,:,1:3].sum(2)),('large',c[:,:,3:].sum(2))]:
 def parts(mask):
  X=np.c_[x,y,x*w,y*w,x*day][mask]
  Z=np.c_[X,pd.get_dummies(bags.location[mask],dtype=float)]
  h=n[:,mask].T
  v=np.log2(1+h)
  ref=v[h>0].mean()
  b=np.linalg.lstsq(Z,np.c_[v,(h>0)*ref],rcond=None)[0][0]
  total=b[1]-b[0];occ=b[3]-b[2]
  return np.array([total,occ,total-occ,ref])
 m=np.ones(len(bags),bool)
 b=parts(m);jk=np.stack([parts((bags.event!=e).values) for e in bags.event.unique()])
 err=t.ppf(.975,len(jk)-1)*jk.std(0)*np.sqrt(len(jk)-1)
 z=np.c_[b,b-err,b+err]
 log('partition',name,z.round(4).tolist())
 for term,row in zip(['total','detection','deviation','reference'],z):decomp.append([name,term,*row])
pd.DataFrame(decomp,columns=['group','part','estimate','lower','upper']).to_csv(out/'partition.csv',index=False)

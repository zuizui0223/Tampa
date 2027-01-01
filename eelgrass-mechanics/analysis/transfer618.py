from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
u=pd.read_csv('pred/pair.csv')
bins=['0.5','0.71','1','1.4','2','2.8','4','5.6']
p,q=[u[u.sp==sp].set_index('sample.id',verify_integrity=True) for sp in ['Cymadusa compta','Ampithoe longimana']]
i=p.index.intersection(q.index)
p,q=p.loc[i],q.loc[i]
assert len(i)==73 and p.N.sum()+q.N.sum()==1633
assert p[['location','grass','epi','event']].equals(q[['location','grass','epi','event']])
log('support',p.groupby('location').size().to_dict(),p.hs.min(),p.hs.max(),p.grass.median(),p.event.nunique())
def mat(d):
 n=d[bins].to_numpy();f=100*n/d.N.to_numpy()[:,None]
 log('counts',d.sp.iloc[0],n.sum(0).tolist())
 return np.c_[f,f[:,3:].sum(1),d['rank'],np.log2(1+n[:,:3].sum(1)),np.log2(1+n[:,3:].sum(1)),f[:,2:].sum(1),f[:,4:].sum(1),f@np.log2(np.array(bins,float)),np.log2(d.N+1)]
names=bins+['large','rank','smallN','largeN','ge1','ge2','logMesh','allN']
R=np.array([mat(p),mat(q)])
x,y,w=p.xw.values,p.yw.values,p.wave.values
def solve(mask,mode):
 slopes=[]
 for d,r in zip([p,q],R):
  X=np.c_[x,y]
  if mode!='plain':X=np.c_[X,w*x]
  if mode in ['full','617','salt']:X=np.c_[X,w*y,p.time*x]
  if mode=='salt':X=np.c_[X,p.salt*x]
  z=np.c_[X,pd.get_dummies(p.location[mask],dtype=float).reindex(p.index,fill_value=0).values][mask]
  wt=(d.N.to_numpy()**.25 if mode=='617' else np.ones(len(p)))[mask,None]
  b,_,k,_=np.linalg.lstsq(z*wt,r[mask]*wt,rcond=None)
  if k<z.shape[1]:raise ValueError(mode)
  slopes.append(b[0])
 return np.stack([*slopes,slopes[0]-slopes[1]])
result=[]
for mode in ['617','base','plain','full','salt']:
 mask=(p.sal>0).values if mode=='salt' else np.ones(len(i),bool)
 est=solve(mask,mode)
 if mode=='617':assert abs(est[2,8]-19.58)<.02
 loo=np.stack([solve(mask&(p.location!=g).values,mode) for g in p.location[mask].unique()])
 jk=np.stack([solve(mask&(p.event!=g).values,mode) for g in p.event[mask].unique()])
 m=len(jk);err=t.ppf(.975,m-1)*jk.std(0)*np.sqrt(m-1)
 for j,name in enumerate(names):
  r=np.stack([est,est-err,est+err,loo.min(0),loo.max(0)],2)[:,j,:]
  log(mode,name,r.round(3).tolist())
  for key,row in zip(['C','A','C-A'],r):result.append([mode,name,key,*row])
pd.DataFrame(result,columns=['spec','outcome','species','estimate','low','high','omit_min','omit_max']).to_csv(out/'paired.csv',index=False)

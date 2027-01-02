from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
bins=['0.5','0.71','1','1.4','2','2.8','4','5.6']
d=pd.read_csv('pred/sizes.csv')
taxa=['Ampithoe longimana','Caprella penantis','Cymadusa compta','Elasmopus levis','Gammarus mucronatus']
log('summary',len(d),d.N.sum(),d.location.nunique(),d.event.nunique())
for sp,g in d.groupby('sp'):
 n=g[bins].sum().values
 log('counts',sp,n.astype(int).tolist(),(100*n.cumsum()/n.sum()).round(1).tolist())
def shares(p,breaks):
 hi=p.cumsum();lo=hi-p
 return np.maximum(0,np.minimum(hi[:,None],breaks[1:])-np.maximum(lo[:,None],breaks[:-1]))/np.maximum(p[:,None],1e-12)
def fit(g,mode):
 n=g[bins].values
 p=n.sum(0)/n.sum()
 F=p.cumsum()-p/2
 M=shares(p,np.linspace(0,1,5))
 L=np.log2(np.array(bins,float))
 R=n@np.column_stack([np.eye(8),M,100*F/100,L/100,M[:,1:3].sum(1),[0,1,1,0,0,0,0,0],M[:,1:3].sum(1)-[0,1,1,0,0,0,0,0],((F>=.25)&(F<.75)).astype(float)])*100/g.N.values[:,None]
 x=g.xw;y=g.yw;w=g.wave
 X=np.c_[x,y,w*x,w*y,g.time*x]
 if mode=='plain':X=X[:,:2]
 if mode=='salt':X=np.c_[X,g.salt*x]
 Z=np.c_[X,pd.get_dummies(g.location,dtype=float)]
 wt=g.N.values[:,None]**(.25 if mode!='equal' else 0)
 b,_,k,_=np.linalg.lstsq(Z*wt,R*wt,rcond=None)
 if k<Z.shape[1]:return None
 return b[[0,2]] if mode!='plain' else b[[0]]

from itertools import combinations
def score(h,names,mode,k):
 a=[];p=[]
 for sp in names:
  g=h[h.sp==sp]
  if len(g)==0:return
  b=fit(g,mode)
  if b is None:return
  a.append(b[:,:8]);p.append(g[bins].sum().values/g.N.sum())
 a=np.stack(a);p=np.stack(p)
 breaks=np.linspace(0,1,k+1)
 common=shares(p.mean(0),breaks)
 def sim(v):
  den=np.linalg.norm(v,axis=2,keepdims=True)
  if den.min()<1e-7: return None
  v=v/den
  return np.mean([(v[i]*v[j]).sum(axis=1) for i,j in combinations(range(len(v)),2)],axis=0)
 fixed=sim(a@common);rel=sim(np.stack([x@shares(y,breaks) for x,y in zip(a,p)]))
 if fixed is None or rel is None:return
 return np.stack([fixed,rel,rel-fixed],axis=1)
rows=[]
for mode in ['full','equal','plain','salt']:
 for names in [taxa,sorted(d.sp.unique())]:
  if len(names)>5 and mode!='plain':continue
  h=d[d.sp.isin(names)]
  if mode=='salt':h=h[h.sal>0]
  for k in [4,8]:
   b=score(h,names,mode,k)
   jk=[score(h[h.event!=e],names,mode,k) for e in h.event.unique()]
   loo=[score(h,[s for s in names if s!=sp],mode,k) for sp in names]
   if b is None or any(x is None for x in jk+loo):
    log('unsupported',mode,len(names),k);continue
   err=t.ppf(.975,len(jk)-1)*np.std(jk,axis=0)*np.sqrt(len(jk)-1)
   for j,term in enumerate(['grass','wave'][:len(b)]):
    z=np.stack([b,b-err,b+err,np.min(loo,0),np.max(loo,0)],axis=-1)[j]
    log(mode,len(names),k,term,z.round(3).tolist())
    for lab,row in zip(['fixed','rank','difference'],z):rows.append([mode,len(names),k,term,lab,*row])
pd.DataFrame(rows,columns=['model','species','bins','term','scale','mean','lower','upper','dropSpMin','dropSpMax']).to_csv(out/'alignment.csv',index=False)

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
labels=bins+['Q1','Q2','Q3','Q4','rank','logmesh','central','fixed','gap','whole']
res=[]
for mode in ['full','equal','plain','salt']:
 for sp in sorted(d.sp.unique())+['five','seven']:
  names=taxa if sp=='five' else sorted(d.sp.unique()) if sp=='seven' else [sp]
  h=d[d.sp.isin(names)]
  if mode=='salt':h=h[h.sal>0]
  def avg(h):
   a=[fit(h[h.sp==s],mode) for s in names if (h.sp==s).any()]
   if len(a)!=len(names) or any(x is None for x in a):return None
   return np.mean(a,axis=0)
  b=avg(h)
  jk=[avg(h[h.event!=e]) for e in h.event.unique()]
  if b is None or any(v is None for v in jk):continue
  err=t.ppf(.975,len(jk)-1)*np.std(jk,axis=0)*np.sqrt(len(jk)-1)
  for j,term in enumerate(['grass','wave'][:len(b)]):
   z=np.c_[b[j],b[j]-err[j],b[j]+err[j]]
   if mode=='full' or sp in ['five','seven','Elasmopus levis']:log(mode,sp,term,z[8:].round(2).tolist())
   for label,row in zip(labels,z):res.append([mode,sp,term,label,*row])
pd.DataFrame(res,columns=['model','species','term','outcome','slope','lower','upper']).to_csv(out/'ranks.csv',index=False)

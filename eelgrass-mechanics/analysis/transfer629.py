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

def fit(g,ref,mode):
 n=g[bins].values
 q=np.empty((len(g),4))
 for loc,I in g.groupby('location').indices.items():
  train=n[g.location.values!=loc] if ref=='external' else n
  p=(train.sum(0)+.01)/(train.sum()+.08)
  q[I]=n[I]@shares(p,np.linspace(0,1,5))
 assert np.allclose(q.sum(1),g.N)
 mid=q[:,1:3].mean(1);ends=q[:,[0,3]].mean(1)
 R=np.c_[q,mid,ends,mid-ends,g.N]
 if mode!='raw':
  R=np.log2(1+R[:,[0,1,2,3,4,5,7]])
  R=np.c_[R[:,:6],R[:,4]-R[:,5],R[:,6]]
 x=g.xw;y=g.yw;w=g.wave
 X=np.c_[x,y,w*x,w*y,g.time*x]
 if mode=='plain':X=X[:,:2]
 Z=np.c_[X,pd.get_dummies(g.location,dtype=float)]
 b,_,k,_=np.linalg.lstsq(Z,R,rcond=None)
 assert k==Z.shape[1]
 return b[0]
res=[]
for mode in ['full','plain','raw']:
 for ref in ['external','pooled']:
  names=sorted(d.sp.unique()) if mode=='plain' else taxa
  h=d[d.sp.isin(names)]
  def calc(f):
   b=np.stack([fit(f[f.sp==sp],ref,mode) for sp in names])
   return np.vstack([b,b.mean(0),np.mean([a for a,sp in zip(b,names) if sp in taxa],axis=0)])
  b=calc(h)
  jk=np.stack([calc(h[h.event!=e]) for e in h.event.unique()])
  err=t.ppf(.975,len(jk)-1)*np.std(jk,axis=0)*np.sqrt(len(jk)-1)
  for name,z in zip(names+['all','five'],np.stack([b,b-err,b+err],axis=-1)):
   if name=='five' or (ref=='external' and (name=='all' or mode=='full')):log(mode,ref,name,z.round(3).tolist())
   for lab,row in zip(['Q1','Q2','Q3','Q4','middle','tails','difference','total'],z):res.append([mode,ref,name,lab,*row])
pd.DataFrame(res,columns=['model','reference','species','group','estimate','lo','hi']).to_csv(out/'counts.csv',index=False)

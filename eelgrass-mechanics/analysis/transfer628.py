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
 R=np.c_[q,q[:,1:3].sum(1),n[:,1:3].sum(1)]*100/g.N.values[:,None]
 x=g.xw;y=g.yw;w=g.wave
 X=np.c_[x,y,w*x,w*y,g.time*x]
 if mode=='plain':X=X[:,:2]
 Z=np.c_[X,pd.get_dummies(g.location,dtype=float)]
 wt=g.N.values[:,None]**.25
 b,_,k,_=np.linalg.lstsq(Z*wt,R*wt,rcond=None)
 assert k==Z.shape[1]
 return b[0]
h=d[d.sp.isin(taxa)]
res=[]
for mode in ['full','plain']:
 for ref in ['pooled','external']:
  def calc(f):return np.stack([fit(f[f.sp==sp],ref,mode) for sp in taxa])
  b=calc(h)
  jk=np.stack([calc(h[h.event!=e]) for e in h.event.unique()])
  lo=np.stack([calc(h[h.location!=e]) for e in h.location.unique()])
  log(mode,ref,'individual',b[:,4].round(3).tolist())
  for sp in ['none']+taxa:
   I=np.array(taxa)!=sp
   m=b[I].mean(0)
   err=t.ppf(.975,len(jk)-1)*np.std(jk[:,I].mean(1),0)*np.sqrt(len(jk)-1)
   r=lo[:,I].mean(1)
   z=np.c_[m,m-err,m+err,r.min(0),r.max(0)]
   log(mode,ref,sp,z[4].round(3).tolist(),z[2].round(3).tolist())
   for lab,row in zip(['Q1','Q2','Q3','Q4','central','fixed'],z):res.append([mode,ref,sp,lab,*row])
pd.DataFrame(res,columns=['model','ref','omit','group','est','lower','upper','minLocation','maxLocation']).to_csv(out/'external.csv',index=False)

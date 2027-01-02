from predict451 import *
from sim405 import *
scenario=int(sys.argv[1]);sys.argv[1]='1.0'

x=np.load('metric454.npz')
assert list(x['ids'])==list(aa.id) and list(x['taxa'])==species
A=x['combined'];mask=np.isfinite(A[:,:,0])
keep=mask&(mask[:,::-1].cumsum(1)[:,::-1]<=140)
assert (keep.sum(1)==140).all()
valid=keep
count=valid.sum(1)
source=Path('analysis/real409.py').read_text().split('def means(')[0]
source=source.replace('rank=U.argsort','rank=np.where(valid,U,np.inf).argsort').replace('[84,151,165]','[70,126,138]')
exec(source.replace('from sim405 import *','valid=keep;count=valid.sum(1)'))
assert (freq.sum(1)==140).all()
import zlib,base64
i=f.jj.values;s=pd.Index(species).get_indexer(f.taxon)
ag=G[i,:,s]*f.area.values[:,None]
adj=(np.log1p(ag[:,None,:]*hold[i,:,:,s])-np.log1p(ag[:,None,:])).reshape(len(f),36)
z=f[['id','region','site','taxon','seen','share','d','prehs','predpd','epiphytes','m','pred','tide','area']].copy()
z['num']=[V.loc[k,t] for k,t in zip(z.id,z.taxon)]
z['date']=aa.date.values[i]
assert len(z)==1068 and np.array_equal(z.num>0,z.seen)
z=pd.concat([z.reset_index(drop=True),pd.DataFrame(adj).add_prefix('a_')],axis=1)
Path('out').mkdir(exist_ok=True)
exact=np.log1p(ag[:,None,:]*hold[i,:,:,s]).reshape(len(f),36)
z=pd.concat([z,pd.DataFrame(exact).add_prefix('eff_')],axis=1)
z.to_csv('panel475.csv',index=False)
def log(*x): print('AUD '+' '.join(map(str,x)))
import numpy as np,pandas as pd,json,sys
from scipy.special import expit
from scipy.optimize import minimize
f=pd.read_csv('panel475.csv')
assert len(f)==1068 and f.id.nunique()==178 and f.taxon.nunique()==6
f['epi']=np.log1p(f.epiphytes*1000)
f['macro']=np.log1p(f.m*1000)
f['blade']=np.log1p(f.area)
f['density']=np.log(f.d)
f['upper']=f.tide.eq('U').astype(float)
f['H']=f.filter(regex='^a_').mean(axis=1)
f['logN']=np.log1p(f.num)
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 base=np.column_stack([pd.get_dummies(z.taxon,dtype=float),z[['density','epi','macro','pred','upper','blade']],np.log(z[['prehs','predpd']])])
 bio=z[['epi','macro','pred']].values
 hold=z.filter(regex='^a_').values
 for axis in ['region','pair']:
  z['pair']=np.where(z.region.isin(['OR','WA']),'north','south')
  P=np.zeros((len(z),5))
  for key in z[axis].unique():
   test=z[axis].eq(key).values;train=~test
   def scale(X):
    a=X[train];return (np.clip(X,a.min(0),a.max(0))-a.mean(0))/np.maximum(a.std(0),1e-8)
   def fit(X):
    X=np.column_stack([np.ones(len(y)),scale(X)])
    A=X[train];b=y[train];pen=np.full(X.shape[1],5.);pen[0]=.001
    def loss(t):
     v=A@t
     return (np.logaddexp(0,v)-v*b).sum()+.5*t@(pen*t),A.T@(expit(v)-b)+pen*t
    res=minimize(loss,np.zeros(len(pen)),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'maxiter':500})
    assert res.success or max(abs(res.jac))<.001
    return expit(X[test]@res.x)
   P[test,0]=fit(base)
   P[test,1]=fit(base[:,:6])
   for h,area_eff in zip(hold.T,z.filter(regex='^eff_').values.T):
    P[test,2]+=fit(np.column_stack([base,h]))/36
    P[test,3]+=fit(np.column_stack([base[:,:11],area_eff,base[:,12:]]))/36
    P[test,4]+=fit(np.column_stack([base[:,:6],area_eff]))/36
  e=pd.DataFrame((P-y[:,None])**2,index=z.index)
  site=e.groupby([z.region,z.site]).mean()
  R=site.groupby(level=0).mean()
  for name,row in [('mean',R.mean()),*R.iterrows()]:log(target,axis,name,row.round(8).tolist(),(100*(1-row/row[0])).round(2).tolist())
  if axis=='region':
   for sp,ixs in z.groupby('taxon').groups.items():
    log('taxon',target,sp,e.loc[ixs].groupby([z.region,z.site]).mean().groupby(level=0).mean().mean().round(7).tolist())
   rng=np.random.default_rng(605)
   draws=np.mean([v.values[rng.integers(len(v),size=(3000,len(v)))].mean(1) for _,v in site.groupby(level=0)],axis=0)
   log('CI',target,np.percentile(100*(1-draws[:,2:4]/draws[:,0:1]),[2.5,97.5],axis=0).round(3).tolist())
  pd.DataFrame(P,index=z.index).join(z[['id','region','site','taxon',target]]).to_csv('out/'+axis+target+'.csv')

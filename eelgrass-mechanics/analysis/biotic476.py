import numpy as np,pandas as pd,json,sys
from scipy.special import expit
from scipy.optimize import minimize
mode=int(sys.argv[1])
f=pd.read_csv('panel475.csv')
assert len(f)==1068 and f.id.nunique()==178 and f.taxon.nunique()==6
f['epi']=np.log1p(f.epiphytes*1000)
f['macro']=np.log1p(f.m*1000)
f['blade']=np.log1p(f.area)
f['density']=np.log(f.d)
f['upper']=f.tide.eq('U').astype(float)
f['H']=f.filter(regex='^a_').mean(axis=1)
f['logN']=np.log1p(f.num)
trait=pd.read_csv('results/amphipods356.csv',index_col=0)
f['feeding']=f.taxon.map(trait.best_epi)
def emit(*args):print('R476',json.dumps([mode,*args],allow_nan=False))
def std(x):
 x=np.array(x,float);return (x-x.mean(0))/np.maximum(x.std(0),1e-9)
def local(z):
 g=[z.site,z.date,z.taxon]
 def demean(x):
  a=pd.DataFrame(x,index=z.index)
  return (a-a.groupby(g).transform('mean')).values
 X=std(demean(z[['H','epi','macro','pred','blade','density','upper']]))
 h=X[:,0]
 products=std(demean(X[:,1:5]*h[:,None]))
 D=np.column_stack([X,products])
 if z.feeding.notna().all():
  w=std(z.feeding)
  D=np.column_stack([D,w[:,None]*np.column_stack([X,products])])
 Y=demean(z[['seen','share','logN']])
 def fit(mask):return np.linalg.lstsq(D[mask],Y[mask],rcond=1e-8)[0]
 k=np.arange(7,11) if D.shape[1]==11 else np.array([18])
 full=fit(np.ones(len(z),bool))[k]
 loo=np.stack([fit(z.site!=s)[k] for s in z.site.unique()])
 reg=np.stack([fit(z.region!=s)[k] for s in sorted(z.region.unique())])
 return [a.round(6).tolist() for a in [full,loo.min(0),loo.max(0),reg]]
z=f.dropna(subset=['share']).copy()
emit('local',local(z))
emit('support',int(f.drop_duplicates('id').pred.sum()),int(z.id.nunique()),int(z.groupby(['site','date']).ngroups))
for sp in f.taxon.unique():emit('localomit',sp,local(z[z.taxon!=sp])[0])
for alt in ['no_shrimp','raw_macro','presence_macro']:
 t=z.copy()
 if alt=='no_shrimp':t=t[t.pred==0]
 if alt=='raw_macro':t['macro']=np.log1p(t.m)
 if alt=='presence_macro':t['macro']=(t.m>0).astype(float)
 emit('sensitivity',alt,local(t)[0])
q=z.dropna(subset=['feeding'])
emit('feeding',local(q))
for sp in q.taxon.unique():emit('omit',sp,local(q[q.taxon!=sp])[0])
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 base=np.column_stack([pd.get_dummies(z.taxon,dtype=float),z[['density','epi','macro','pred','upper','blade']],np.log(z[['prehs','predpd']])])
 bio=z[['epi','macro','pred']].values
 hold=z.filter(regex='^a_').values
 for axis in ['region','site']:
  P=np.zeros((len(z),12))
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
   B=scale(bio)
   area=B*scale(z.blade.values)[:,None]
   P[test,0]=fit(base)
   P[test,1]=fit(np.column_stack([base,area[:,0]]))
   P[test,2]=fit(np.column_stack([base,area[:,1]]))
   P[test,3]=fit(np.column_stack([base,area[:,:2]]))
   for h in hold.T:
    X=np.column_stack([base,h])
    H=B*scale(h)[:,None]
    for j,extra in enumerate([H[:,:0],H[:,0],H[:,1],H[:,:2],area[:,0],area[:,1],area[:,:2],np.column_stack([area[:,:2],H[:,:2]])]):
     P[test,j+4]+=fit(np.column_stack([X,extra]))/36
  err=pd.DataFrame((P-y[:,None])**2,index=z.index)
  site=err.groupby([z.region,z.site]).mean()
  R=site.groupby(level=0).mean()
  for name,row in [('balanced',R.mean()),*R.iterrows()]:
   emit(target,axis,name,row.round(9).tolist())
  for left,right in [(0,4),(3,10),(4,10),(10,11),(10,8),(10,9)]:
   rng=np.random.default_rng(475)
   pairs=site.iloc[:,[left,right]]
   draws=np.mean([v.values[rng.integers(len(v),size=(4000,len(v)))].mean(1) for _,v in pairs.groupby(level=0)],axis=0)
   emit('sites',target,axis,left,right,len(site),int((site[right]<site[left]).sum()),np.percentile(100*(1-draws[:,1]/draws[:,0]),[2.5,97.5]).round(3).tolist())
# Saturate species-specific slopes, compare those slopes with feeding by permuting taxon identities
from itertools import permutations
def contrasts(q):
 cols=['epi','macro','pred','blade','density','upper']
 group=[q.site,q.date]
 def center(x):
  a=pd.DataFrame(x,index=q.index)
  return (a-a.groupby(group).transform('mean')).values
 env=std(center(q[cols]))
 obs=q[['id','taxon','seen','logN','share','H']].copy()
 h=std(center(q.H.groupby(q.id).transform('mean')))
 prod=std(center(h*env[:,:4]))
 X=np.column_stack([env,h,prod])
 Y=q[['seen','logN','share']].values
 yy=Y-pd.DataFrame(Y,index=q.index).groupby(q.id).transform('mean').values
 yy=yy-pd.DataFrame(yy,index=q.index).groupby([q.site,q.date,q.taxon]).transform('mean').values
 names=sorted(q.taxon.unique())
 slopes=[]
 for sp in names:
  mask=q.taxon==sp
  slopes.append(np.linalg.lstsq(X[mask],yy[mask],rcond=1e-8)[0])
 slopes=np.array(slopes)
 scores=trait.loc[names,'best_epi'].values
 test=std(scores)@slopes.reshape(len(names),-1)/len(names)
 null=np.array(list(permutations(std(scores))))@slopes.reshape(len(names),-1)/len(names)
 pv=(abs(null)>=abs(test)-1e-10).mean(0)
 return test.reshape(-1,3)[[0,6,7]],pv.reshape(-1,3)[[0,6,7]]
a,p=contrasts(q)
loo=np.stack([contrasts(q[q.site!=k])[0] for k in q.site.unique()])
emit('contrast',a.tolist(),p.tolist(),loo.min(0).tolist(),loo.max(0).tolist())

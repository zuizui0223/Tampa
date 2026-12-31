import numpy as np,pandas as pd,json
from scipy.stats import t
def emit(*x): print('R536',json.dumps(x,allow_nan=False,default=int))
p=pd.read_csv('paired524.csv')
sp=[x for x in pd.read_csv('results/amphipods356.csv',index_col=0).index if x+'1' in p]
base=['U1','A1','D1','M1','E1','M0','E0']
d=p[p.lag==2].dropna(subset=base+['mean1']).reset_index(drop=True)
assert len(d)==164 and len(sp)==23
def fit(a,cols,y='mean1',targets=['M0'],w=True):
 a=a.dropna(subset=cols+[y])
 x=a[cols];x=(x-x.mean())/x.std(ddof=0)
 x["M0"]=x.M0*(a.M0.std(ddof=0)/d.M0.std(ddof=0))
 X=np.column_stack([x,pd.get_dummies(a.Region1,dtype=float)])
 Y=a[y].values
 wt=np.sqrt(a.n.to_numpy()) if w else np.ones(len(a))
 X=X*wt[:,None];Y=Y*wt
 if np.linalg.matrix_rank(X)<X.shape[1]:return None
 pi=np.linalg.pinv(X)
 b=pi@Y
 h=(X*pi.T).sum(1)
 if h.max()>.999999:return None
 se=np.linalg.norm(pi*((Y-X@b)/(1-h)),axis=1)
 vals=[]
 for v in targets:
  i=cols.index(v);vals.append([round(float(k),6) for k in (b[i],se[i],2*t.sf(abs(b[i]/se[i]),len(a)-len(b)))])
 return [len(a),len(b),*vals]
g=d.groupby('site1')
a=g.mean(numeric_only=True);a['Region1']=g.Region1.first();a['n']=g.size()
def counts(i):
 return g[[j+i for j in sp]].sum().values
C,D=counts('0'),counts('1')
P,Q=[x/np.maximum(1,x.sum(1,keepdims=True)) for x in [C,D]]
a['turn']=abs(P-Q).sum(1)/2
a['loss']=((C>0)&(D==0)).sum(1)
a['gain']=((C==0)&(D>0)).sum(1)
a['jacc']=(a.loss+a.gain)/((C+D)>0).sum(1)
a['N0']=np.log1p(a.amp0);a['N1']=np.log1p(a.amp1)
tr=pd.read_csv('results/amphipods356.csv',index_col=0).loc[sp]
f=tr.best_eel.fillna(0).values>0
for i,X in enumerate([P,Q]):
 a['leaf'+str(i)]=X[:,f].sum(1)
 a['known'+str(i)]=X[:,tr.best_eel.notna()].sum(1)
a['shift']=a.leaf1-a.leaf0
a['drop']=g.apply(lambda v:(v.M0-v.M1).clip(lower=0).mean(),include_groups=False)
a['switch']=a['drop']*a.leaf1
B=np.sqrt(Q)-np.sqrt(P)
u,z,v=np.linalg.svd(B-B.mean(0),full_matrices=False)
for i in range(3):a['pc'+str(i)]=u[:,i]*z[i]
emit('empty',a.index[D.sum(1)==0].tolist())
b=a[D.sum(1)>0]
for cols in [[],['turn','jacc'],['leaf0','leaf1','known1'],['gain','loss']]:
 emit('nonempty',cols,fit(b,base+cols,targets=['M0']+cols))
for j in np.where(f)[0]:
 emit('persist',sp[j],int(((C[:,j]>0)&(D[:,j]>0)).sum()),int(((d[sp[j]+'0']>0)&(d[sp[j]+'1']>0)).sum()))
a['change']=a.mean1-a.mean0
emit('delta',fit(a,base,y='change'))
emit('reverse',fit(a,base,y='mean0',targets=['M1','M0']))
for z in [0,1]:
 a['lagM']=a['M'+str(z)]
 a['lagE']=a['E'+str(z)]
emit('stripped',fit(a,['M0','M1','E1','E0'],targets=['M0','M1']))
for j in [0,1]:
 rem=[c for c in base if c not in ['A1','D1','U1']][:4]
 emit('baseline',j,fit(a,rem+['A'+str(j),'D'+str(j)],targets=['M0','M1']))
rng=np.random.default_rng(529)
def fit(d,cov,target,resp='mean1',wb=False,group='block1'):
 d=d.dropna(subset=cov+[resp])
 X=d[cov].copy()
 X=(X-X.mean())/X.std(ddof=0)
 if wb:
  B=X.groupby(d.sy).transform('mean')
  X=(X-B).add_suffix('_W').join(B.add_suffix('_B'))
 X=np.column_stack([X,pd.get_dummies(d[group],dtype=float)])
 y=d[resp].values
 idx=[cov.index(j) for j in target]
 if wb:idx+=[i+len(cov) for i in idx]
 G=pd.get_dummies(d.site1,dtype=float).values.T
 m=len(G)
 pin=np.linalg.pinv(X)
 beta=pin@y;res=y-X@beta
 scores=G@(pin.T*res[:,None])
 se=np.linalg.norm(scores,axis=0)*np.sqrt(m/(m-1)*(len(d)-1)/(len(d)-np.linalg.matrix_rank(X)))
 pv=2*t.sf(abs(beta/np.maximum(1e-10,se)),m-1)
 region=[]
 for r in d.Region1.unique():
  k=d.Region1!=r
  region.append((np.linalg.pinv(X[k])@y[k])[idx])
 wild=[]
 for j in idx:
  Z=np.delete(X,j,axis=1);Q=np.linalg.pinv(Z)
  a=G@((X[:,j]-Z@(Q@X[:,j]))*(y-Z@(Q@y)))
  sim=rng.choice([-1,1],size=(9999,len(a)))@a
  wild.append((1+int((abs(sim)>=abs(a.sum())-1e-10).sum()))/10000)
 return [len(d),m,np.linalg.matrix_rank(X).item(),X.shape[1],*[v[idx].round(5).tolist() for v in [beta,se,pv]],wild,np.min(region,0).round(4).tolist(),np.max(region,0).round(4).tolist()]

for label,names in [('valida',['Ampithoe valida']),('lacertosa',['Ampithoe lacertosa']),('leaf',list(tr.index[f])),('epiphyte',list(tr.index[(~f)&tr.best_eel.notna()]))]:
 X,Y=[d[[j+i for j in names]].values for i in '01']
 d['persist']=np.log1p((Y*(X>0)).sum(1))
 d['new']=np.log1p((Y*(X==0)).sum(1))
 d['prior']=np.log1p(X.sum(1))
 for resource in 'ME':
  d['drop']=(d[resource+'0']-d[resource+'1']).clip(lower=0)
  d['persistX']=d['drop']*d.persist
  d['newX']=d['drop']*d.new
  support=d[(d.persist>0)&(d['drop']>0)]
  emit('support',label,resource,len(support),support.site1.nunique(),support.Region1.nunique())
  if len(support)<4 or d.newX.max()==0:continue
  for group in ['block1','site1']:
   emit('diet',label,resource,group,*fit(d,base+['mean0','prior','drop','persist','new','persistX','newX'],['persistX','newX'],group=group))

import numpy as np,pandas as pd,json
from scipy.stats import t
def emit(*x): print('R534',json.dumps(x,allow_nan=False,default=int))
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
emit('summary',int(C.sum()),int(D.sum()),int((C>0).sum()),int((D>0).sum()),int(a.gain.sum()),int(a.loss.sum()),a[['turn','jacc','leaf0','leaf1','known0','known1']].mean().to_dict(),float(sum(z[:3]**2)/sum(z**2)),tr.index[f].tolist(),C.sum(1).min(),D.sum(1).min())
groups={'total':['N0','N1'],'turn':['turn','jacc'],'axes':['pc0','pc1','pc2'],'role':['leaf0','leaf1','known1'],'switch':['drop','leaf1','switch'],'initial':['mean0','D0','A0'],'morph':['LongestBladeWidthMean0','LongestBladeLengthMean0','PercentSeagrassMean0'],'other':['snail1','iso1','fam1'],'gain':['gain','loss']}
for label,vs in {'base':[],**groups}.items():
 emit('model',label,fit(a,base+vs,targets=['M0']+vs),fit(a,base+vs,w=False))
for j in ['turn','jacc','gain','loss','leaf1','shift','N1','known1','mean0']:
 emit('path',j,fit(a,base,y=j))

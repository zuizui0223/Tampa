import pandas as pd,numpy as np,json,itertools
from scipy.stats import t as student
def emit(*x):print('R526',json.dumps(x,allow_nan=False))
p=pd.read_csv('paired524.csv').query('lag==2').copy()
p['sy']=p.site1+p.Year.astype(str)
p['av']=np.log1p(p['Ampithoe valida1'])
p['al']=np.log1p(p['Ampithoe lacertosa1'])
p['amp']=np.log1p(p.amp1)
def run(d,h,group='block1',control=False,endpoint='mean1',mode='both',weighted=False):
 f=['M0','E0'] if mode=='both' else [mode+'0']
 cov=['U1','A1','D1','E1','M1']+(['snail1','iso1','fam1','mean0','A0','D0'] if control else [])
 if h:cov+=[h]
 if endpoint=='change':cov+=['mean0'] if not control else []
 d=d.dropna(subset=[endpoint]+f+cov)
 if len(d)<14:return
 def calc(d):
  z=lambda x:(x-x.mean())/x.std(ddof=0) if x.std(ddof=0)>1e-8 else x*0
  X=d[cov+f].apply(z)
  if h:
   for j in ['M1','E1']+f:X[j+'H']=X[j]*X[h]
  targets=[j+('H' if h else '') for j in f]
  C=np.column_stack([pd.get_dummies(d[group],dtype=float),X.drop(columns=targets)])
  V=X[targets].to_numpy()
  y=d[endpoint].values
  w=np.sqrt(d.count1.values) if weighted else np.ones(len(d))
  A=np.column_stack([C,V])*w[:,None];Y=y*w
  pin=np.linalg.pinv(A,rcond=1e-9)
  if np.linalg.matrix_rank(A)-np.linalg.matrix_rank(C)!=len(f):return
  B=pin@Y
  k=len(f);R=Y-A@B
  G=pd.get_dummies(d.site1,dtype=float).values.T
  m=len(G)
  if m<2 or len(d)<=np.linalg.matrix_rank(A):return
  se=np.linalg.norm(G@(pin[-k:].T*R[:,None]),axis=0)*np.sqrt(m/(m-1)*(len(d)-1)/(len(d)-np.linalg.matrix_rank(A)))
  return B[-k:],se,student.sf(abs(B[-k:]/np.maximum(se,1e-10)),m-1)*2
 r=calc(d)
 if r is None:return
 loo=[t[0] for j in d.site1.unique() if (t:=calc(d[d.site1!=j])) is not None]
 if not loo:return
 emit(h,group,control,endpoint,mode,weighted,len(d),int(d.count1.sum()),d.site1.nunique(),*[v.round(6).tolist() for v in [*r,np.min(loo,0),np.max(loo,0)]])
p['change']=p.mean1-p.mean0
for region,t in p.groupby('Region1'):
 y=t.dropna(subset=['M1','M0','E1','E0','mean1','A1','D1'])
 emit('region',region,len(y),int(y.count1.sum()),int(y.sum1.sum()),int((y.M0>y.M1).sum()),int((y.E0>y.E1).sum()))
for group in ['block1','sy']:
 for h in [None,'all11','all101','all10','al11','av11']:
  for c in [False,True]:run(p,h,group,c)
  if h in [None,'all11','all101','all10']:
   run(p,h,group,weighted=True)
   run(p,h,group,endpoint='change')
for name,t in [('lessM',p[p.M0>p.M1]),('lessE',p[p.E0>p.E1]),('nodeath',p[p.M1==0]),('both',p[(p.M0>p.M1)&(p.E0>p.E1)])]:
 emit('subset',name)
 for h in [None,'all11','all101']:
  run(t,h)
  run(t,h,control=True)
emit('extra')
for ep in ['al','av','amp','fam1','snail1','iso1']:
 run(p,None,endpoint=ep)
for j in range(12):run(p,'all'+str(j)+'1')

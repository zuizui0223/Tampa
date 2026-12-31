import pandas as pd,numpy as np,json,itertools
from scipy.stats import t as student
def emit(*x):print('R527',json.dumps(x,allow_nan=False))
p=pd.read_csv('paired524.csv').copy()
p['sy']=p.site1+p.Year.astype(str)
p['av']=np.log1p(p['Ampithoe valida1'])
p['al']=np.log1p(p['Ampithoe lacertosa1'])
p['amp']=np.log1p(p.amp1)
def run(d,h,group='block1',control=False,endpoint='mean1',mode='both',weighted=False):
 f=['M0','E0'] if mode=='both' else [mode+'0']
 cov=['U1','A1','D1','E1','M1']+(['snail1','iso1','fam1'] if control else [])
 if h:cov+=[h]
 if pre:cov+=['mean0','A0','D0']
 if extra:cov+=['E2sq','M2sq','EM']
 if mzero:cov.remove('M1')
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
 emit(lag,name,pre,extra,h,group,control,endpoint,mode,weighted,len(d),int(d.count1.sum()),d.site1.nunique(),*[v.round(6).tolist() for v in [*r,np.min(loo,0),np.max(loo,0)]])
p['M2sq']=p.M1**2;p['E2sq']=p.E1**2;p['EM']=p.E1*p.M1
for lag,g in p.groupby('lag'):
 for name,t in [('all',g),('drop',g[g.M0>g.M1]),('zero',g[g.M1==0]),('epiDrop',g[g.E0>g.E1])]:
  mzero=name=='zero'
  a=t.dropna(subset=['mean1','M0','E0','E1','M1','A1','D1'])
  emit('support',lag,name,len(a),a.site1.nunique(),int(a.count1.sum()),int((a.M0>0).sum()),int((a.M0==0).sum()),a.groupby('Region1').size().to_dict())
  for pre,extra in [(False,False),(False,True),(True,False)]:
   if pre and lag==1:continue
   for group in ['block1','sy']:
    for ctrl in [True,False]:run(t,None,group,ctrl)
  pre=False;extra=False
  for h in ['all11','all101','all10','all100']:
   if name!='zero':run(t,h)

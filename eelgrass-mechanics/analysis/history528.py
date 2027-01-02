import pandas as pd,numpy as np,json
from scipy.special import expit
def emit(*x):print('R528',json.dumps(x,allow_nan=False))
p=pd.read_csv('paired524.csv')
for lag,g in p.groupby('lag'):
 for holder in [None,'all11','all101','all10']:
  for ctrl in [False,True]:
   cov=['U1','A1','D1','E1','M1']+(['snail1','iso1','fam1'] if ctrl else [])+([holder] if holder else [])
   d=g.dropna(subset=['mean1','M0','E0']+cov)
   y=d.mean1.values
   mat=d[cov+['M0','E0']].values
   for axis in ['site1','Region1']:
    for pen in [1,5,20]:
     loss=[]
     for a in d[axis].unique():
      train=(d[axis]!=a).values
      def scale(x):
       sd=x[train].std(0)
       return np.clip((x-x[train].mean(0))/np.maximum(sd,1e-7),-3,3)*(sd>1e-7)
      x=scale(mat)
      extra=scale(x[:,3:5]*x[:,[-3]]) if holder else np.empty((len(x),0))
      b=np.column_stack([np.ones(len(x)),x[:,:-2],extra])
      if axis=='site1':b=np.column_stack([b,pd.get_dummies(d.block1,dtype=float).values])
      else:b=np.column_stack([b,(d.Year==2020).values])
      c=np.column_stack([b,x[:,-2:]])
      models=[b,c]
      if holder:models+=[np.column_stack([c,scale(x[:,-2:]*x[:,[-3]])])]
      def score(X):
       P=pen*np.eye(X.shape[1]);P[0,0]=0
       coef=np.linalg.solve(X[train].T@X[train]+P,X[train].T@y[train])
       return np.mean((y[~train]-np.clip(X[~train]@coef,0,1))**2)
      loss.append([score(X) for X in models])
     l=np.array(loss)
     emit(lag,holder,ctrl,axis,pen,len(d),len(l),l.mean(0).round(7).tolist(),(l[:,1:]<l[:,:-1]).sum(0).tolist())

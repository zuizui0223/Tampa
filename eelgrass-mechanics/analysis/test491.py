import numpy as np,pandas as pd,json
def emit(*x):print('R491',json.dumps(x))
traits=pd.read_csv('results/amphipods356.csv',index_col=0)
a=traits.dropna(subset=['best_epi','best_eel'])
emit('paired',len(a),int((a.best_epi>0).sum()),int((a.best_eel>0).sum()),a.index[a.best_eel>0].tolist())
def scale(x):return (x-x.mean(0))/x.std(0)
for mode in [0,5]:
 f=pd.read_csv('panel'+str(mode)+'/panel475.csv')
 f['year']=pd.to_datetime(f.date).dt.year
 f['H']=f.filter(regex='^a_').mean(axis=1)
 f['E']=np.log1p(f.epiphytes*1000)
 f['M']=np.log1p(f.m)
 f['A']=np.log1p(f.area);f['D']=np.log(f.d)
 f['G']=f.taxon.map(a.best_epi)*f.num
 f['B']=f.taxon.map(a.best_eel)*f.num
 co=['G','B','num'];by=['region','site','tide','year']
 t=f.groupby(by+['id']).agg({**{k:'mean' for k in ['H','E','M','A','D']},**{k:'sum' for k in co}}).reset_index()
 z=t.groupby(by).mean(numeric_only=True).reset_index()
 z[co]=np.log1p(z[co])
 w=z.copy();w.year+=1
 p=w.merge(z,on=by,suffixes=('0','1'),validate='1:1')
 assert len(p)==30 and p.site.nunique()==13

 y=p[['A1','D1','E1']].values
 base=p[['H0','E0','M0','A0','D0','G0','B0']].values
 block=pd.get_dummies(p.region+p.year.astype(str),dtype=float).values
 emit(mode,'correlation',np.corrcoef(base[:,-2:].T)[0,1])
 def design(train,inter):
  X=(base-base[train].mean(0))/np.maximum(base[train].std(0),1e-8)
  if inter:
   I=(X[:,:3,None]*X[:,None,5:7]).reshape(len(X),6)
   X=np.column_stack([X,(I-I[train].mean(0))/np.maximum(I[train].std(0),1e-8)])
  return np.column_stack([block,X])
 for lam in [1,5,20]:
  def fit(train,inter):
   X=design(train,inter)
   P=np.eye(X.shape[1])*lam;P[:block.shape[1],:block.shape[1]]=0
   b=np.linalg.pinv(X[train].T@X[train]+P)@X[train].T@y[train]
   return X@b
  for axis in ['site']:
   err=[]
   for k in sorted(p[axis].unique()):
    m=(p[axis]!=k).values
    if axis=='site' and not (block[m].sum(0)>0).all():continue
    err.append([np.mean((fit(m,j)[~m]-y[~m])**2,axis=0) for j in [0,1]])
   if err:
    mse0,mse1=np.mean(err,axis=0)
    emit(mode,lam,axis,len(err),(100*(1-mse1/mse0)).round(3).tolist())

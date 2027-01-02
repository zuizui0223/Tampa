import numpy as np,pandas as pd,json
def emit(*x):print('R498',json.dumps(x,allow_nan=False))
f=pd.read_csv('panel475.csv')
f['year']=pd.to_datetime(f.date).dt.year
f['E']=np.log1p(f.epiphytes*1000);f['M']=np.log1p(f.m)
f['A']=np.log1p(f.area);f['D']=np.log(f.d)
by=['region','site','tide','year']
files=[np.load(f'panels/shard492-{i}/keep492.npz') for i in range(12)]
for sp in ['Ampithoe valida','Ampithoe lacertosa','Aoroides columbiae','Grandidierella japonica','Ischyrocerus anguipes']:
 t=f[f.taxon==sp].copy()
 for k in [1,9,10,11]:
  v=files[k]
  assert v['ok'].all()
  t['H'+str(k)]=t.id.map(dict(zip(v['ids'],v['weekly'][:,:,:,list(v['names']).index(sp)].mean((1,2)))))
 z=t.groupby(by)[['A','D','E','M','num','H1','H9','H10','H11']].mean().reset_index()
 z['N']=np.log1p(z.num)
 w=z.copy();w.year+=1
 p=w.merge(z,on=by,suffixes=('0','1'),validate='1:1')
 assert len(p)==30 and p.site.nunique()==13 and not p.isna().any().any()
 emit('support',sp,int((p.N0>0).sum()),int(p[p.N0>0].site.nunique()),p[p.N0>0].region.value_counts().to_dict())
 y=p[['A1','D1','E1']].values
 block=pd.get_dummies(p.region+p.year.astype(str),dtype=float).values
 for k in [1,9,10,11]:
  base=p[['A0','D0','E0','M0','H'+str(k)+'0','N0']].values
  for lam in [1,5,20]:
   def fit(train,m):
    def scale(x):return (x-x[train].mean(0))/np.maximum(x[train].std(0),1e-7)
    X=scale(base)
    v=X[:,2:5];n=X[:,5:]
    cols=[X,scale(n*v[:,:2]),scale(n*v[:,2:]),scale(v[:,:2]*v[:,2:]),scale(n*v[:,:2]*v[:,2:])]
    X=np.column_stack([block]+[cols[i] for i in [[0],[0,1],[0,1,2,3],[0,1,2,3,4]][m]])
    penalty=np.eye(X.shape[1])*lam;penalty[:block.shape[1],:]=0
    b=np.linalg.solve(X[train].T@X[train]+penalty,X[train].T@y[train])
    return X@b
   err=[]
   for j in p.site.unique():
    tr=(p.site!=j).values
    if (block[tr].sum(0)==0).any():continue
    err.append(np.array([((fit(tr,m)[~tr]-y[~tr])**2).mean(0) for m in range(4)]))
   a=np.array(err)
   emit('loss',sp,k,lam,len(err),a.mean(0).tolist(),(a[:,3]<a[:,2]).sum(0).tolist())

import numpy as np,pandas as pd,json
def emit(*x):print('R503',json.dumps(x,allow_nan=False))
f=pd.read_csv('panel475.csv')
f['year']=pd.to_datetime(f.date).dt.year
f['E']=np.log1p(f.epiphytes*1000);f['M']=np.log1p(f.m)
f['A']=np.log1p(f.area);f['D']=np.log(f.d)
by=['region','site','tide','year']
files=[np.load(f'panels/shard492-{i}/keep492.npz') for i in range(12)]
db=pd.read_csv('results/choice501.csv')
assert len(db)==44 and db.taxon.nunique()==4
for name,g in db.groupby('assay'):
 if name.startswith('choice'):
  v=g.set_index('item').value.astype(float)
  emit('menu',name,v.idxmax(),v.max()/v.sum(),v.reindex(['Ulva','Gracilaria']).sum()/v.sum())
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
 block=np.ones((len(p),1))
 y=y-p[['A0','D0','E0']].values
 for k in [1,9,10,11]:
  base=p[['A0','D0','E0','M0','H'+str(k)+'0','N0']].values
  for lam in [1,5,20]:
   def fit(train,m):
    def scale(x):return np.clip((x-x[train].mean(0))/np.maximum(x[train].std(0),1e-7),-3,3)*(x[train].std(0)>1e-7)
    X=scale(base)
    v=X[:,2:5];n=X[:,5:]
    cols=[X,scale(n*v[:,:2]),scale(n*v[:,2:]),scale(v[:,:2]*v[:,2:]),scale(n*v[:,:2]*v[:,2:])]
    X=np.column_stack([block]+[cols[i] for i in [[0],[0,3],[0,1,2,3],[0,1,2,3,4]][m]])
    penalty=np.eye(X.shape[1])*lam;penalty[:block.shape[1],:]=0
    b=np.linalg.solve(X[train].T@X[train]+penalty,X[train].T@y[train])
    return X@b

   for axis in ['site','region']:
    err=[];sl=[]
    for j in sorted(p[axis].unique()):
     tr=(p[axis]!=j).values
     err.append(np.array([((fit(tr,m)[~tr]-y[~tr])**2).mean(0) for m in range(4)]))
     if k==1 and lam==5:
      original=base[:,5].copy()
      lo=fit(tr,3)
      base[~tr,5]+=0.01
      sl.extend([[p.iloc[i].site,p.iloc[i].region,float(original[i]),*base[i,2:5].tolist(),*r.tolist()] for i,r in zip(np.flatnonzero(~tr),((fit(tr,3)-lo)/.01)[~tr])])
      base[:,5]=original
    if sl:emit('slopes',sp,axis,sl)
    a=np.array(err)
    emit(axis,sp,k,lam,len(err),a.mean(0).tolist(),(a[:,3]<a[:,2]).sum(0).tolist())
    if axis=='region' and lam==5 and k==1:emit('regions',sp,sorted(p.region.unique()),a.tolist())

import numpy as np,pandas as pd,json
def emit(*x):print('R510',json.dumps(x,allow_nan=False))
f=pd.read_csv('panel475.csv')
f['year']=pd.to_datetime(f.date).dt.year
f['E']=np.log1p(f.epiphytes*1000);f['M']=np.log1p(f.m)
f['A']=np.log1p(f.area);f['D']=np.log(f.d)
by=['region','site','tide','year']

v=np.load('panels/time507.npz')
for sp in ['Ampithoe lacertosa','Ampithoe valida','Aoroides columbiae','Grandidierella japonica','Ischyrocerus anguipes']:
 t=f[f.taxon==sp].copy()
 t['P']=(t.m>0).astype(float)
 for k in range(12):t['H'+str(k)]=t.id.map(dict(zip(v['ids'],v['t'][k,:,:,:,list(v['names']).index(sp)].mean((1,2)))))
 z=t.groupby(by)[['A','D','E','M','P','num']+['H'+str(k) for k in range(12)]].mean().reset_index()
 z['N']=np.log1p(z.num)
 z['P']=(z.P>0).astype(float)
 w=z.copy();w.year+=1
 p=w.merge(z,on=by,suffixes=('0','1'),validate='1:1')
 assert len(p)==30 and not p.isna().any().any()
 y=(p[['A1','D1','E1']].values-p[['A0','D0','E0']].values)
 occ=p.N0.values>0
 emit('support',sp,int(occ.sum()),int((occ&(p.P0==0)).sum()),int((occ&(y[:,2]<0)).sum()))
 for food in ['M0','P0']:
  for k in [1,4,7,10]:
   base=p[['A0','D0','E0',food,'H'+str(k)+'0','N0']].values
   for axis in ['site','region']:
    mem=[]
    for j in sorted(p[axis].unique()):
     train=(p[axis]!=j).values
     def scale(x):return np.clip((x-x[train].mean(0))/np.maximum(x[train].std(0),1e-7),-3,3)*(x[train].std(0)>1e-7)
     def design(h,n):
      b=base.copy();b[~train,4]=h[~train];b[~train,5]=n[~train]
      X=scale(b);r=X[:,2:4];t=X[:,4:5];u=X[:,5:]
      return np.column_stack([np.ones(len(p)),X,scale(t*r),scale(u*r),scale(u*t),scale(u*t*r)])
     X=design(base[:,4],base[:,5])
     hh=[p['H'+str(i)+'0'].values for i in [k-1,k+1]]
     pairs=[(design(h,base[:,5])-design(h,base[:,5]*0)) for h in hh]
     def fit(x,lam):
      P=np.eye(x.shape[1])*lam;P[0,0]=0
      return np.linalg.solve(x[train].T@x[train]+P,x[train].T@y[train])
     for lam in [1,5,20]:
      b=fit(X,lam)
      a=[((x[~train]@fit(x,lam)-y[~train])**2).mean(0) for x in (X[:,:9],X[:,:-2],X)]
      mem.append([lam,*np.array(a).ravel()])
      if lam==5 and k==10 and food=='P0':
       for i in np.flatnonzero(~train&occ):emit('contrast',sp,axis,p.site[i],p.tide[i],int(p.year[i]),int(p.P0[i]),float(p.E0[i]),y[i].round(5).tolist(),*[float(h[i]) for h in hh],*[(x[i]@b).round(5).tolist() for x in pairs])
    a=np.array(mem)
    for lam in [1,5,20]:emit('err',sp,axis,food,k,lam,a[a[:,0]==lam,1:].mean(0).reshape(3,3).round(7).tolist())

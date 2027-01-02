import numpy as np,pandas as pd,json
def emit(*x):print('R486',json.dumps(x))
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
 for outcome in ['A','D','E']:
  for n in co:
   y=scale(p[outcome+'1']).values
   X=scale(p[['H0','E0','M0','A0','D0',n+'0']]).values
   B=pd.get_dummies(p.region+p.year.astype(str),dtype=float).values
   Q=X[:,:3]*X[:,5,None]
   Z=np.column_stack([B,X,Q])
   def fit(mask):return np.linalg.lstsq(Z[mask],y[mask],rcond=1e-8)[0][-4:]
   b=fit(p.site.notna())
   loo=np.stack([fit(p.site!=k) for k in p.site.unique()])
   lor=np.stack([fit(p.region!=k) for k in sorted(p.region.unique())])
   slopes=np.column_stack([np.ones(len(p)),X[:,:3]])@np.vstack([b,loo,lor]).T
   def cv(Zraw):
    loss=[]
    for k in p.site.unique():
     m=(p.site!=k).values
     if not (B[m].sum(0)>0).all():continue
     Xraw=p[['H0','E0','M0','A0','D0',n+'0']].values
     X=(Xraw-Xraw[m].mean(0))/np.maximum(Xraw[m].std(0),1e-9)
     if Zraw.shape[1]==Z.shape[1]:
      I=X[:,:3]*X[:,5,None]
      X=np.column_stack([X,(I-I[m].mean(0))/np.maximum(I[m].std(0),1e-9)])
     X=np.column_stack([B,X]);pen=np.eye(X.shape[1])*5;pen[:B.shape[1],:B.shape[1]]=0
     pred=X[~m]@np.linalg.solve(X[m].T@X[m]+pen,X[m].T@y[m])
     loss.append(np.mean((y[~m]-pred)**2))
    return np.mean(loss)
   emit(mode,outcome,n,b.round(4).tolist(),lor.round(4).tolist(),int((slopes[:,0]>0).sum()),int((slopes.min(1)>0).sum()),int((slopes.max(1)<0).sum()),round(100*(1-cv(Z)/cv(Z[:,:-3])),2))

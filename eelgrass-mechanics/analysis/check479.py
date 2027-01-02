from pathlib import Path
exec(Path('analysis/biotic476.py').read_text().split('def local')[0].replace('R476','R479'))
z=f.copy()
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 base=np.column_stack([pd.get_dummies(z.taxon,dtype=float),z[['density','epi','macro','pred','upper','blade']],np.log(z[['prehs','predpd']])])
 bio=z[['epi','macro','pred']].values
 hold=z.filter(regex='^a_').values
 for axis in ['region','site']:
  P=np.zeros((len(z),6))
  for key in z[axis].unique():
   test=z[axis].eq(key).values;train=~test
   def scale(X):
    a=X[train];return (np.clip(X,a.min(0),a.max(0))-a.mean(0))/np.maximum(a.std(0),1e-8)
   def fit(X):
    X=np.column_stack([np.ones(len(y)),scale(X)])
    A=X[train];b=y[train];pen=np.full(X.shape[1],5.);pen[0]=.001
    def loss(t):
     v=A@t
     return (np.logaddexp(0,v)-v*b).sum()+.5*t@(pen*t),A.T@(expit(v)-b)+pen*t
    res=minimize(loss,np.zeros(len(pen)),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'maxiter':500})
    assert res.success or max(abs(res.jac))<.001
    return expit(X[test]@res.x),res.x[-1]
   B=scale(bio)
   area=B*scale(z.blade.values)[:,None]
   quad=np.column_stack([B[:,0]**2,scale(z.blade.values)**2])
   beta=[]
   for hh in hold.T:
    X=np.column_stack([base,hh])
    for j,XX in enumerate([X,np.column_stack([X,area[:,0]]),np.column_stack([X,quad]),np.column_stack([X,quad,area[:,0]]),np.column_stack([X,area[:,1]]),np.column_stack([X,quad,area[:,1]])]):
     est,beta1=fit(XX)
     if j==3:beta.append(beta1)
     P[test,j]+=est/36
   emit(target,axis,str(key),'slope',np.mean(beta))
  err=pd.DataFrame((P-y[:,None])**2,index=z.index)
  site=err.groupby([z.region,z.site]).mean()
  R=site.groupby(level=0).mean()
  for name,row in [('balanced',R.mean()),*R.iterrows()]:emit(target,axis,name,row.tolist())
f['year']=pd.to_datetime(f.date).dt.year; f['pod']=f.num*f.feeding.isna(); f['five']=f.num*f.feeding.notna()
z=f[f.region=='SD'].groupby(['site','tide','year','id']).agg({'pod':'sum','epi':'mean','five':'sum'}).groupby(level=[0,1,2]).mean().reset_index()
z[['pod','five']]=np.log1p(z[['pod','five']])
a=z.copy();a.year+=1
p=a.merge(z,on=['year','site','tide'],suffixes=('0','1'))
for target in ['pod','five']:
 for x,y in [('epi',target),(target,'epi')]:
  for adj in [0,1,2]:
   X=std(p[[x+'0',y+'0']])
   Y=std(p[y+'1'])
   D=np.column_stack([X,np.ones(len(p)),p.year==2021,p.tide=='U'])
   if adj==1:D=np.column_stack([D,pd.get_dummies(p.site,dtype=float)])
   if adj==2:D=np.column_stack([D,pd.get_dummies(p.site+p.tide,dtype=float)])
   def slope(mask):return float(np.linalg.lstsq(D[mask],Y[mask],rcond=1e-8)[0][0])
   emit('sd',x,y,adj,slope(np.ones(len(p),bool)),[slope(p.site!=s) for s in p.site.unique()])

from predict451 import *
x=np.load('metric454.npz')
assert list(x['ids'])==list(m.aa.id)
A=x['combined'];features=feats(A,.03);rows=[]
for target in ['seen','share','conditional']:
 z=m.f.dropna(subset=['share' if target!='seen' else 'seen']).copy()
 if target=='conditional':z=z[z.seen>0].copy()
 i=z.jj.to_numpy();s=pd.Index(m.species).get_indexer(z.taxon)
 y=z['seen' if target=='seen' else 'share'].to_numpy()
 for axis in ['region','site']:
  cat=pd.get_dummies(z.taxon,dtype=float).values
  env=np.column_stack([cat,np.log(z.d),np.log1p(z.area),np.log1p(z.epiphytes*1000),np.log1p(z.m*1000),z.pred,z.tide.eq('U')]).astype(float)
  cols={'null':cat,'habitat':env}
  for k,fs in [('peak',['peak']),('hours',['hours']),('rest',['rest']),('time',['hours','rest']),('full',['peak','hours','rest'])]:
   cols[k]=np.column_stack([env]+[features[c][i,s] for c in fs])
  err=[]
  for name,X in cols.items():
   pred=np.empty(len(z))
   for key in z[axis].unique():
    test=z[axis].eq(key).to_numpy();train=~test
    pred[test]=m.predict(X,y,train,test,5)
   err.append((pred-y)**2)
  err=np.array(err)
  for r in ['all',*sorted(z.region.unique())]:
   inc=z.region.eq(r).to_numpy() if r!='all' else np.ones(len(z),bool)
   v=err[:,inc].mean(1)
   print('V455',json.dumps([target,axis,r,int(inc.sum()),v.tolist(),(100*(1-v/v[1])).round(4).tolist()]))

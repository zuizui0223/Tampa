from predict451 import *
from sim405 import *
sys.argv[1]='1.0'

x=np.load('metric454.npz')
assert list(x['ids'])==list(aa.id) and list(x['taxa'])==species
A=x['combined'];mask=np.isfinite(A[:,:,0])
keep=mask&(mask[:,::-1].cumsum(1)[:,::-1]<=140)
assert (keep.sum(1)==140).all()
valid=keep
count=valid.sum(1)
source=Path('analysis/real409.py').read_text().split('def means(')[0]
source=source.replace('rank=U.argsort','rank=np.where(valid,U,np.inf).argsort').replace('[84,151,165]','[70,126,138]')
exec(source.replace('from sim405 import *','valid=keep;count=valid.sum(1)'))
assert (freq.sum(1)==140).all()
ff=feats(np.where(keep[:,:,None],x['wave'],np.nan),.03)
mc=feats(np.where(keep[:,:,None],A,np.nan),.03)
ff.update({'pC':mc['peak'],'hC':mc['hours'],'rC':mc['rest']})
allrows=[]
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 i=z.jj.values;s=pd.Index(species).get_indexer(z.taxon)
 y=z[target].values
 cat=pd.get_dummies(z.taxon,dtype=float).values
 base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U'),np.log1p(z.area)]).astype(float)
 ag=G[i,:,s]*z.area.values[:,None]
 mods={k:(np.log1p(ag[:,None,:]*v[i,:,:,s])-np.log1p(ag[:,None,:])).reshape(len(z),36) for k,v in [('hold',hold),('capture',capture)]}
 for axis in ['region','site']:
  w=z[['id','region','site','taxon']].copy();w['observed']=y
  for key in z[axis].unique():
   test=z[axis].eq(key).values;train=~test
   def fit(X):return predict(np.clip(X,X[train].min(0),X[train].max(0)),y,train,test,5)
   w.loc[test,'species']=fit(cat);w.loc[test,'area']=fit(base)
   for k,v in mods.items():w.loc[test,k]=np.mean([fit(np.column_stack([base,col])) for col in v.T],0)
   for k,cols in [('peakC',['pC']),('timeC',['hC','rC']),('peak',['peak']),('time',['hours','rest']),('full',['peak','hours','rest'])]:
    w.loc[test,k]=fit(np.column_stack([base]+[ff[c][i,s] for c in cols]))
  err=w.iloc[:,5:].sub(y,axis=0)**2
  assert err.notna().all().all()
  loss=err.groupby([w.region,w.site]).mean().groupby(level=0).mean()
  for key,row in [('balanced',loss.mean()),('pooled',err.mean()),*loss.iterrows()]:
   print('R463',json.dumps([target,axis,key,len(y),row.to_dict()]))
  w['axis']=axis;w['target']=target;allrows.append(w)
pd.concat(allrows).to_csv('unified463.csv',index=False)

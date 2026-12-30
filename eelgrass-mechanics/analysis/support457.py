from predict451 import *
import inspect
x=np.load('metric454.npz')
assert list(x['ids'])==list(m.aa.id)
A=x['combined'];W=x['wave'];rows=[]
# Remove observation effort as a predictor while keeping the other baseline terms.
src=inspect.getsource(score)
assert ',np.isfinite(A[i,:,0]).sum(1)' in src
exec(src.replace(',np.isfinite(A[i,:,0]).sum(1)',''))
for tag,V in [('noN',A),('waveNoN',W)]:
 for axis in ['site','region']:
  score(V,tag,rows,.03,axis)
orig=m.predict
def limit(X,y,train,test,ridge):
 return orig(np.clip(X,X[train].min(0),X[train].max(0)),y,train,test,ridge)
m.predict=limit
for tag,V in [('boundNoN',A),('waveBoundNoN',W)]:
 for u in [.02,.03,.05]:score(V,tag,rows,u,'region')
# Same number of most recent valid hours. Missing hours still break recovery.
mask=np.isfinite(A[:,:,0])
n=int(mask.sum(1).min())
keep=mask&((mask[:,::-1].cumsum(1)[:,::-1])<=n)
assert (keep.sum(1)==n).all()
print('L457',json.dumps([n]))
for tag,V in [('equalC',A),('equalW',W)]:
 for axis in ['site','region']:score(np.where(keep[:,:,None],V,np.nan),tag,rows,.03,axis)
pd.concat(rows).to_csv('support457.csv',index=False)

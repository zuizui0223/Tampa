from predict451 import *
import inspect
W=wave();B=np.full_like(W,np.nan);done=np.zeros(W.shape[:2],bool)
for part in range(20):
 q=np.load(f'replay453_{part}.npz')
 i,j=q['jobs'].T
 assert not done[i,j].any()
 B[i,j]=q['A'][:,:6]
 done[i,j]=True
 C=q['C']
assert np.array_equal(done,m.valid&np.isfinite(C[:,:,0]))
paired=np.isfinite(W[:,:,0])&np.isfinite(B[:,:,0])
M=np.where(paired[:,:,None],B,W)
region=m.aa.region.to_numpy()
for reg in sorted(set(region)):
 a=region==reg
 sel=done[a];v=C[a][sel];idx=np.where(a)[0]
 print('D454',json.dumps([reg,int(m.valid[a].sum()),int(sel.sum()),int(paired[a].sum()),int((paired[a].sum(1)>=120).sum()),len(idx),np.median(v,axis=0).tolist() if len(v) else None,int(np.unique(np.array([pd.Timestamp(m.aa.iloc[i].date).value//3600000000000-168+j for i,j in zip(*np.where(done&a[:,None]))])).size)]))
rows=[]
for u in [.02,.03,.05]:
 for axis in ['region','site']:score(M,'merged',rows,u,axis)
# Identical actually coincident hours only, restricted to BB and OR with >=120 hours
ids=np.flatnonzero(np.isin(region,['BB','OR'])&(paired.sum(1)>=120))
if len(set(region[ids]))==2:
 for label,X in [('pairedW',W),('pairedC',B)]:
  x=np.where(paired[:,:,None],X,np.nan)
  x[~np.isin(np.arange(178),ids)]=W[~np.isin(np.arange(178),ids)]
  score(x,label,rows,.03,'site',ids)
original=m.predict
def bounded(X,y,train,test,ridge):
 return original(np.clip(X,X[train].min(0),X[train].max(0)),y,train,test,ridge)
m.predict=bounded
for label,X in [('boundW',W),('boundC',M)]:
 for u in [.02,.03,.05]:score(X,label,rows,u,'region')
m.predict=original
for t in rows:
 if t.tag.iloc[0]!='merged' or t.speed.iloc[0]!=.03:continue
 y=t.observed
 key=t[t.split.iloc[0]]
 naive=y.groupby(key).transform('sum')
 size=y.groupby(key).transform('size')
 t['naive']=(y.sum()-naive)/(len(t)-size)
 for r,b in t.groupby('region'):
  err=b[['naive','base','peak','hours','rest','time']].sub(b.observed,axis=0)**2
  print('J454',json.dumps([t.split.iloc[0],t.outcome.iloc[0],r,float(b.observed.mean()),float(b.base.mean()),err.mean().tolist()]))
 for field in ['site','taxon']:
  err=t[['base','peak','hours','rest','time']].sub(y,axis=0)**2
  a=err.groupby(t[field]).mean()
  print('G454',json.dumps([t.split.iloc[0],t.outcome.iloc[0],field,len(a),a.lt(a.base,axis=0).sum().tolist(),int((a.peak<a.time).sum())]))
pd.concat(rows).to_csv('metric454.csv',index=False)
np.savez_compressed('metric454.npz',wave=W,combined=M,paired=paired,offshore=C,ids=m.aa.id.to_numpy(str),taxa=np.array(m.species))
# Conditional uncertainty in the out-of-fold errors. Resample whole sites within each region.
for t in rows:
 if t.tag.iloc[0] not in ('merged','boundC','pairedC','pairedW'):continue
 if t.speed.iloc[0]!=.03:continue
 names=['base','peak','hours','rest','time','full']
 err=t[names].sub(t.observed,axis=0)**2
 a=err.groupby([t.region,t.site]).sum()
 rng=np.random.default_rng(454)
 total=0
 for reg,g in a.groupby(level=0):
  total+=g.values[rng.integers(len(g),size=(3000,len(g)))].sum(1)
 vals=100*(1-total[:,1:]/total[:,0,None])
 diff=100*(total[:,1]-total[:,4])/total[:,0]
 print('I454',json.dumps([t.tag.iloc[0],t.split.iloc[0],t.outcome.iloc[0],len(a),np.quantile(np.column_stack([vals,diff]),[.025,.975],axis=0).round(4).tolist()]))
# Identify extrapolation relative to the other three regions.
z=m.aa.copy()
x=pd.DataFrame({'logD':np.log(z.d),'logHs':np.log(z.prehs),'logT':np.log(z.predpd),'epi':np.log1p(z.epiphytes*1000),'macro':np.log1p(z.m*1000),'pred':z.pred,'upper':z.tide.eq('U').astype(float),'logArea':np.log1p(z.area),'n':np.isfinite(W[:,:,0]).sum(1)})
for r in sorted(z.region.unique()):
 fit=x[z.region!=r];test=x[z.region==r]
 print('X454',json.dumps([r,((test<fit.min())|(test>fit.max())).sum().to_dict(),((test-fit.mean())/fit.std().replace(0,1)).median().round(2).to_dict()]))

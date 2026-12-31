from history571 import *
def log(*x):print('R576',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
sw=pd.read_csv('results/swim572.csv')
assert len(sw)==18 and sw.species.nunique()==6
w=1/sw.groupby('species').speed_cm_s.transform('size').values/6
speeds=sw.speed_cm_s.values/100
common=h['clean'][[1,4,7,10]].all(0)


for s in [1,10]:
 x=np.full((178,4,13,18,2,4),np.nan)
 for job in range(4) if s==1 else range(4,8):
  r=np.load('panels/win575-'+str(job)+'/win575.npz')
  assert np.array_equal(h['ids'],r['ids']) and np.array_equal(h['names'][feed],r['sp'])
  x[tuple(r['tasks'].T)]=r['x']
 assert np.isfinite(x).all()
 err=abs(x[:,:,0]-h['ratio'][s][:,:,:,:,feed]).max()
 log('error',s,err)
 delta=abs(x[:,:,0]-h['ratio'][s][:,:,:,:,feed])
 log('diff',s,delta.mean(),delta.mean((0,1,2,3)).tolist(),(delta.max((2,3,4))>1e-8).sum(),delta[h['clean'][s]].max(),delta[h['clean'][s]].mean(),np.unravel_index(delta.argmax(),delta.shape))
 # use internally matched three-cycle peak survival in every field term
 def animal(s):
  z=x[:,:,0][i[:,None],o].cumprod(1).mean((2,3))
  return np.concatenate([np.ones((178,1,4)),z],1)
 for seq in [[1,2,3,4,5],[1,6,7,8,9],[1,10,4],[1,11,4]]:
  assert np.diff(x[:,:,seq],axis=2).max()<1e-9
 freq=np.array([70,56,12,2])/140
 area=(x.mean((3,4))*freq[None,:,None,None]).sum(1)
 log('phase',s,abs(area[:,4]-area[:,12]).max())
 for g in ['all','common','BB','OR','SD','WA']:
  mask=i>=0 if g=='all' else common if g=='common' else reg==g
  log('area',s,g,mask.sum(),area[mask].mean((0,2)).round(7).tolist())
 log('taxa',s,area[:,[1,2,4,5]].mean(0).round(6).tolist())
 log('peakbin',s,x[:,3].mean((0,2,3,4)).round(7).tolist())
 t,L,_=burst(*legs(s),10,.25,speeds)
 a=animal(s)
 _,b,y=paired(a,t)
 held=(n*b[idx]).sum(1)
 late=(n*y[idx]).sum(1)*(L@w)[idx]*both
 late[late<1e-8]=0
 t0=cross(flow(s),.1)
 X=np.column_stack([d[['U1','A0','D0','M0','E0','mean0']],np.log1p(N),np.log1p(held),np.where(d.M0>0,t0[idx],0),both*1.,np.log1p(held)*both])
 # cumulative retained weight in each bin after the first passage
 A=np.zeros_like(x[:,:,0])
 B=np.zeros_like(A)
 surv=np.ones_like(A[:,0])
 for k in range(140):
  bins=o[:,k]
  surv*=x[i,bins,0]
  A[i,bins]+=surv*(k>t)[:,None,None,None]
  B[i,bins]+=surv
 assert np.allclose(A.sum(1).mean((1,2)),y)
 clean=h['clean'][s][idx]
 for m in [1,2,3,4,5,6,8,9,10,11]:
  ratio=np.divide(x[:,:,m],x[:,:,1],out=np.zeros_like(A),where=x[:,:,1]>0)
  if m==1:ratio[:]=1
  post=(A*ratio).sum(1).mean((1,2))
  adj=(n*post[idx]).sum(1)*(L@w)[idx]*both
  adj[adj<1e-8]=0
  if m==1:assert np.allclose(adj,late)
  log('weight',s,m,adj.sum()/late.sum(),(B*ratio).sum()/B.sum())
  for name,mask in [('all',N>=0),('both',both),('clean',clean),('eligible',clean&both)]:
   if d.site1[mask].nunique()<3:continue
   z=np.log1p(adj)
   target=(d.mean1-d.mean0).values
   raw=cv(target,mask,X,z,d.site1)
   inc=cv(target,mask,np.column_stack([X,np.log1p(late)]),np.log1p(np.maximum(0,late-adj)),d.site1)
   log('cv',s,m,name,*raw,*inc)
  if m==4:
   later=d[[j+'1' for j in h['names'][feed]]].values.sum(1)
   change=np.log1p(later)-np.log1p(N)
   block=(n*((B*(1-ratio)).sum(1).mean((1,2)))[idx]).sum(1)
   for name,mask in [('all',N>=0),('both',both),('clean',clean),('eligible',clean&both)]:
    if d.site1[mask].nunique()<3:continue
    for tag,target in [('abundance',change),('epi',(d.E1-d.E0).values),('scars',(d.mean1-d.mean0).values)]:
     for label,z in [('separation',np.log1p(late)),('blocked',np.log1p(block))]:
      log('follow',s,name,tag,label,*cv(target,mask,X,z,d.site1))
    log('adjust',s,name,*cv((d.mean1-d.mean0).values,mask,np.column_stack([X,change,d.E1-d.E0,d.M1-d.M0]),np.log1p(late),d.site1))
   for g in d.site1.unique():
    mask=d.site1.values!=g
    log('omit',s,g,*cv((d.mean1-d.mean0).values,mask,np.column_stack([X,np.log1p(late)]),np.log1p(np.maximum(0,late-adj)),d.site1))

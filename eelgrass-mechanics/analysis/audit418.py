import numpy as np,pandas as pd,json
from pathlib import Path
store={}
def emit(key,obj):
 store[key]=obj
 print('A418',json.dumps([key,obj],default=lambda v:v.tolist(),allow_nan=False))
def read(tag,n,R):
 files=[np.load(p) for p in sorted(Path('.').glob(f'en{tag}_*.npz'))]
 meta={k:files[0][k] for k in ['ids','region','site','species']}
 assert all(np.array_equal(f[k],v) for f in files for k,v in meta.items())
 raw=[np.concatenate([f[k] for f in files]) for k in ['X','H','D','Q','B']]
 x=raw[0];ix=np.lexsort(tuple(x[:,i] for i in [3,2,1,0]))
 x,h,d,q,b=[a[ix].reshape(178,n,2,len(R),*a.shape[1:]) for a in raw]
 assert np.array_equal(x[...,:4].reshape(-1,4),[[i,j,k,r] for i in range(178) for j in range(n) for k in [.5,2] for r in R])
 return meta,x[:,:,0,0],h,d,q,b
def avg(z,r=None):
 if r is None:r=reg
 return np.mean([z[r==k].mean(0) for k in np.unique(r)],axis=0)
def byreg(z):return np.stack([z[reg==k].mean(0) for k in regions])
def parts(z):
 # last axis fundamental+DC, plus harmonics, full, plus residual only
 f,h,a,r=np.moveaxis(z,-1,0)
 return np.stack([f,(h-f+a-r)/2,(r-f+a-h)/2,a],axis=-1)
def gap(z):return parts(z[...,0,:]-z[...,1,:])
def energy(q):
 wd,wi,gross,damp,cw,de,local,absbed=np.moveaxis(q[...,5:],-1,0)
 scale=gross+absbed
 assert (scale>0).all()
 return local/scale,np.abs(de-wd-wi+damp-cw)/scale
def metrics(h,d):
 # transect x state x resolution x metric x EI x stage
 hh=h.mean(axis=(-3,-2,-1))*100
 return np.concatenate([hh[...,None],d.mean(-1)],axis=-1).transpose(0,1,3,5,2,4)
def analyze(tag,n,R):
 global reg,regions
 m,x,h,d,q,b=read(tag,n,R)
 reg=m['region'];regions=np.unique(reg)
 err,net=energy(q)
 y=metrics(h,d);z=gap(y)
 ratios=100*b/b.sum(-1,keepdims=True)
 e=err[:,:,:,-1].max(2);no=(q[:,:,:,-1,3]==0).all(2)
 stable=e<.01
 fine=z[:,:,-1]
 for ri,r in enumerate(R):
  def qu(a):return np.quantile(a,[.5,.9,.95,.99,1])
  emit(f'qc{tag}_{r}',[qu(err[...,ri]),qu(net[...,ri]),int((err[...,ri]>.01).sum()),int((q[...,ri,3]>0).sum()),int((q[...,ri,2]>=.01).sum()),int((q[...,ri,9]>1e-14).sum())])
  emit(f'power{tag}_{r}',avg(ratios[:,:,:,ri].mean(1)))
  emit(f'gap{tag}_{r}',avg(z[:,:,ri].mean(1)))
  emit(f'load{tag}_{r}',avg(y[:,:,ri].mean(1)))
 if len(R)>1:
  delta=abs(z[:,:,1,:,3]-z[:,:,0,:,3])
  emit('refine'+str(tag),[float((err[...,1]<err[...,0]).mean()),np.quantile(delta,[.5,.9,.99,1],axis=(0,1)),np.mean(abs(ratios[:,:,:,1]-ratios[:,:,:,0]),axis=(0,1,2))])
  rel=abs(y[:,:,1,:, :,2]-y[:,:,0,:,:,2])/np.maximum(y[:,:,1,:,:,2],1e-12)
  stable&=(rel[:,:,1:].max(axis=(2,3))<.05)
 emit('state'+str(tag),avg(fine[:,:,:,3]))
 emit('end'+str(tag),[avg(fine[:,-1]),byreg(fine[:,-1,: ,3]),avg(ratios[:,-1,:,-1])])
 emit('species'+str(tag),avg((d[:,-1,0,-1,2]-d[:,-1,1,-1,2])))
 emit('regions'+str(tag),byreg(fine[:,:,:,3]))
 # Cauchy/period strata. Average states within each transect before pooling.
 bins=np.digitize(x[:,:,8],[10,100,1000,10000])*3+np.digitize(x[:,:,9],[.1,1])
 def subset(mask):
  ok=mask.any(1)
  if not ok.any():return []
  a=(fine*mask[...,None,None]).sum(1)[ok]/mask.sum(1)[ok,None,None]
  return [int(mask.sum()),int(ok.sum()),len(np.unique(reg[ok])),avg(a,reg[ok])[:,3],float((a[:,1,3]>0).mean())]
 for k in np.unique(bins):
  mask=(bins==k)&(x[:,:,10]>0)
  emit(f'bin{tag}_{k}',[subset(mask),subset(mask&stable&no)])
 emit('sensitivity'+str(tag),[subset(stable),subset(stable&no),subset(stable&no&(q[:,:,:,-1,2]<.01).all(2))])
 rows=[]
 for i in range(178):
  for j in range(n):
   for l in range(2):
    for ri in range(len(R)):
     rows.append([m['ids'][i],reg[i],m['site'][i],j,[.5,2][l],R[ri],*x[i,j,4:],*q[i,j,l,ri],err[i,j,l,ri],net[i,j,l,ri],*b[i,j,l,ri],*y[i,j,ri,:,l].ravel()])
 cols='id region site state EI steps U T L width Ca R hours minY angle drift contact step Wdrag Winertia gross damping Wbed dE residual_abs absbed closure net DC fundamental h2 h3 higher residual'.split()
 pd.DataFrame(rows,columns=cols+[a+'_'+b for a in ['hold','force','moment','required'] for b in ['fund','locked','full','res']]).to_csv(f'audit418_{tag}.csv',index=False)
 if tag==415:
  emit('axes',[regions.tolist(),m['species'].tolist()])
  w=(h**x[:,:,10,None,None,None,None,None,None]).prod(1)
  ref=json.load(open('results/deflection409.json'))['409']['MECH']
  for l,k in enumerate([.5,2]):
   assert np.allclose(byreg(w[:,l,0,2].mean((1,2))),np.array(next(z[2] for z in ref if z[0]==k and z[1]=='hold'))[:,2],atol=1e-10,rtol=0)
  for ri,r in enumerate(R):
   u=w[:,:,ri].mean((-3,-2,-1))*100
   emit('week'+str(r),[avg(u),avg(gap(u)),byreg(gap(u)),avg(gap(w[:,:,ri].mean((-3,-2)).transpose(0,3,1,2)*100))])
 return m,x,y,ratios,err,q
A=analyze(415,4,[600,1200])
B=analyze(416,9,[600,1200])
C=analyze(417,2,[1200])
for j,(tag,P) in enumerate([(415,A),(416,B)]):
 assert all(np.array_equal(P[0][k],C[0][k]) for k in P[0])
 assert np.allclose(P[1][:,-1,4:],C[1][:,j,4:])
 old=P[2][:,-1,-1];new=C[2][:,j,-1]
 # Identify load direction robust to time, modes and longer transient.
 ok=(np.maximum(P[4][:,-1,:,-1],C[4][:,j,:,-1])<.01).all(1)
 for y in [P[2][:,-1,0],new]:
  ok&=(abs(y[:,1:,:,2]/old[:,1:,:,2]-1)<.05).all((1,2))
 no=(np.maximum(P[5][:,-1,:,-1,3],C[5][:,j,:,-1,3])==0).all(1)
 emit('late'+str(tag),[avg(gap(new)),avg(C[3][:,j,:,0]),int(ok.sum()),int((ok&no).sum()),avg(gap(old)[ok],reg[ok]),avg(gap(new)[ok],reg[ok]),avg(gap(new)[ok&no],reg[ok&no])])
json.dump(store,open('audit418.json','w'),default=lambda v:v.tolist(),allow_nan=False)
# Load change relative to the stiff reference, symmetric margin of one percent of stiff load.
for tag,P in [(415,A),(416,B)]:
 x,y,err=P[1:3]+(P[4],)
 soft=y[:,:,-1,1:,0,2];stiff=y[:,:,-1,1:,1,2]
 frac=100*(soft/stiff-1)
 ys=y[:,:,: ,1:,:,2]
 ok=(err[:,:,:,-1].max(2)<.01)&(abs(ys[:,:,0]/ys[:,:,1]-1).max((2,3))<.05)
 emit('pct'+str(tag),100*(avg(soft)/avg(stiff)-1))
 emit('weight'+str(tag),avg(P[5][:,:,:,-1,5:11].mean(1)))
 if tag==416:
  for step in [1,3]:
   pairs=[(j,j+step) for j in range(9) if (j%3<2 if step==1 else j<6)]
   for t in [0,2]:
    records=[]
    for sign in [1,-1]:
     ids=[];coords=[]
     for j,k in pairs:
      mask=(sign*frac[:,j,t]<-1)&(sign*frac[:,k,t]>1)&ok[:,j]&ok[:,k]
      ids.extend(np.flatnonzero(mask));coords.extend(np.column_stack([x[mask,j,8:10],x[mask,k,8:10]]))
     records.append([len(ids),len(set(ids)),[int((reg[np.unique(ids).astype(int)]==r).sum()) for r in regions],np.median(coords,axis=0) if ids else []])
    emit(f'switch{step}_{t}',records)
json.dump(store,open('audit418.json','w'),default=lambda v:v.tolist(),allow_nan=False)

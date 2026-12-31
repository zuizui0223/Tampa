import numpy as np,pandas as pd,json
from pathlib import Path
def log(*args):print('R599',json.dumps(args,default=lambda x:x.item(),allow_nan=False))
h=np.load('pair566.npz')
site=np.array(['.'.join(x.split('.')[:2]) for x in h['ids']])
reg=h['region']
log('sites',len(set(site)),sorted(set(site)))
raw={}
for v,count in [(597,1920),(598,712)]:
 rows=sum([json.loads(p.read_text()) for p in Path('panels').glob(f'sim{v}-*/sim{v}.json')],[])
 log('runs',v,len(rows),sum(x[5]==0 for x in rows))
 assert len(rows)==count
 for q in rows:
  i,d,o,r,f,N=q[:6]
  key=(v,d,o,r,f)
  if key not in raw:raw[key]=np.full((178,4,13),np.nan)
  if not N:continue
  a,b=np.array(q[9]),np.array(q[10])
  raw[key][i]=np.column_stack([100*a[6],100*b[6],100*(a[6]-b[6]),np.log(a[2]/b[2]),100*(a[4]-b[4]),np.full((4,1),N),np.tile([q[8][2],q[8][3],*q[11],q[6],q[7]],(4,1))])
def get(d,o,r=0,f=0,v=597):return raw[(v,d,o,r,f)]
def eligible(*zs):
 ok=np.stack([z[:,0,5] for z in zs])
 keep=np.isfinite(ok).all(0)&(np.ptp(ok,axis=0)==0)
 clean=keep&np.logical_and.reduce([(z[:,0,6]<.01)&(z[:,0,7]==0) for z in zs])
 return keep,clean
def stats(z):
 return [float(z.mean()),float(np.median(z)),float(np.mean(z>1e-7)),float(np.mean(z< -1e-7))]
def ci(z,mask):
 rng=np.random.default_rng(599)
 totals=np.zeros(3000);sizes=np.zeros(3000)
 for g in np.unique(reg[mask]):
  names=np.unique(site[mask&(reg==g)])
  sam=rng.integers(len(names),size=(3000,len(names)))
  totals+=np.array([z[mask&(site==j)].sum() for j in names])[sam].sum(1)
  sizes+=np.array([(mask&(site==j)).sum() for j in names])[sam].sum(1)
 return np.quantile(totals/sizes,[.025,.975]).tolist()
def split(A,B,C,D):
 return np.stack([D-A,((C-A)+(D-B))/2,((B-A)+(D-C))/2,D-C-B+A],-1)
for k in [1,2]:
 a,b,c,d=get(0,0),get(0,k),get(k,0),get(k,k)
 keep,clean=eligible(a,b,c,d)
 assert np.allclose(a[keep,:,8],b[keep,:,8]) and np.allclose(c[keep,:,8],d[keep,:,8])
 for label,z in zip(['RR','RX','XR','XX'],[a,b,c,d]):
  log('cell',k,label,keep.sum(),z[keep,:,:5].mean((0,1)).tolist(),z[keep,0,8:11].mean(0).tolist())
 effects=split(a,b,c,d)
 assert np.allclose(effects[keep,:,:,0],effects[keep,:,:,1]+effects[keep,:,:,2])
 for label,mask in [('all',keep),('clean',clean)]+[(g,keep&(reg==g)) for g in np.unique(reg)]:
  if mask.sum()==0:continue
  for j in ([0,1,2,3,4] if label in ['all','clean'] else [2]):
   z=effects[:,:,j].mean(1)
   log('part',k,label,j,mask.sum(),z[mask].mean(0).tolist(),[ci(x,mask) for x in z.T] if j==2 and label in ['all','clean'] else None)
 for tag,x,y in [('R',a,b),('X',c,d)]:
  dif=(y-x)[keep,:,:5].mean(1)
  log('order',k,tag,dif.mean(0).tolist(),np.median(abs(dif),0).tolist(),np.mean(dif[:,2]>0))
 for label,mask in [('same',keep),('strict',clean)]:
  if mask.any():
   v=effects[:,:,2].mean(1)
   leave=np.array([v[mask&(site!=j)].mean(0) for j in np.unique(site[mask])])
   log('omit',k,label,leave.min(0).tolist(),leave.max(0).tolist())
 for sp in range(4):log('taxon',k,sp,effects[keep,sp,2].mean(0).tolist())
 for mode,q in [('reverse',get(k,k,1)),('phase',get(k,1,v=598)),('clip',get(k,2,v=598))]:
  good,strict=eligible(d,q)
  for label,m in [('all',good),('clean',strict)]:
   if m.sum()==0:continue
   dif=(q[m,:,:5]-d[m,:,:5]).mean(1)
   log('control',k,mode,label,m.sum(),dif.mean(0).tolist(),np.median(abs(dif),0).tolist(),ci((q[:,:,2]-d[:,:,2]).mean(1),m),np.quantile(q[m,0,9],[.1,.5,.9]).tolist(),q[m,0,8].mean())
 refined=[get(x,y,f=1) for x,y in [(0,0),(0,k),(k,0),(k,k)]]
 sam,_=eligible(*refined)
 sam&=keep&(a[:,0,5]<refined[0][:,0,5])
 if sam.any():
  err=(split(*refined)[sam,:,2]-effects[sam,:,2]).mean(1)
  log('refinement',k,sam.sum(),np.quantile(abs(err),[.5,.9,1],axis=0).tolist())
 for j in [0,1,2]:
  ix=keep&(np.digitize(a[:,0,11],[100,1000])==j)
  if ix.any():log('ca',k,j,ix.sum(),effects[ix,:,2].mean((0,1)).tolist())
rows=[]
for key,z in raw.items():
 for i,x in enumerate(z):
  if np.isfinite(x).all():rows.append([*key,h['ids'][i],*x.mean(0)])
pd.DataFrame(rows,columns='run dist order reverse refine transect flex rigid gain logratio retention N drift contact peak diag1 diag2 Ca T'.split()).to_csv('matched599.csv.gz',index=False)

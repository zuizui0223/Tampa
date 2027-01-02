import numpy as np,pandas as pd,json
from pathlib import Path
def log(*args):print('R601',json.dumps(args,default=lambda x:x.item(),allow_nan=False))
h=np.load('pair566.npz')
site=np.array(['.'.join(x.split('.')[:2]) for x in h['ids']])
reg=h['region']
log('sites',len(set(site)),sorted(set(site)))
raw={}
for v,count in [(597,1920),(600,1246)]:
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
 arms=[[get(x,y,v=v) for x,y in [(0,0),(0,k),(k,0),(k,k)]] for v in [597,600]]
 keep,clean=[np.logical_and.reduce(xs) for xs in zip(*[eligible(*zs) for zs in arms])]
 for label,arr in [('first',arms[0]),('second',arms[1]),('pooled',np.mean(arms,0))]:
  effects=split(*arr)
  for tag,mask in [('all',keep),('clean',clean)]+[(g,keep&(reg==g)) for g in np.unique(reg)]+[('Ca'+str(j),keep&(np.digitize(arr[0][:,0,11],[100,1000])==j)) for j in range(3)]:
   if not mask.any():continue
   z=effects[:,:,2].mean(1)
   log('contrast',k,label,tag,mask.sum(),z[mask].mean(0).tolist(),(z[mask]>0).sum(0).tolist(),[ci(x,mask) for x in z.T] if tag in ['all','clean'] else None)
  if label=='pooled':
   for j in [0,1,3,4]:
    z=effects[:,:,j].mean(1)
    log('other',k,j,z[keep].mean(0).tolist())
   for j in range(4):
    log('species',k,j,effects[keep,j,2].mean(0).tolist())
   for j,x in enumerate(arr):log('arm',k,j,x[keep,:,:5].mean((0,1)).tolist())
   for g in sorted(set(site)):
    sel=keep&(site!=g)
    log('omit',k,g,effects[sel,:,2].mean((0,1)).tolist())
   for g in ['BB','OR','SD','WA']:
    sel=keep&(reg==g)
    log('regional',k,g,[x[sel,:,:3].mean((0,1)).tolist() for x in arr])
   a,b,c,d=arr
   for name,z1,z2 in [('R',a,b),('X',c,d)]:
    log('direct',k,name,(z2-z1)[keep,:,:5].mean((0,1)).tolist())
   table=pd.DataFrame({'record':h['ids'],'region':reg,'meadow':site,'comparable':keep,'strict':clean})
   for j,name in enumerate(['net','distribution','order','interaction']):
    table[name]=effects[:,:,2,j].mean(1)
   table.to_csv(f'contrast601_{k}.csv',index=False)

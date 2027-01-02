import matched429 as m
import numpy as np,json
m.part=0
records=[];tasks=[]
for i,r in enumerate(m.aa.itertuples()):
 w=r.b;l=r.L
 for j in [2,3]:
  ca,R=m.design[j][:2]
  E=m.blade.EI.to_numpy()
  d=m.blade.thickness.to_numpy()/1000
  u=np.sqrt(ca*E/(1000*w*l**3))
  t=R*2*np.pi*l*l/1.875104**2*np.sqrt((1000*w*d+1000*np.pi*w*w/4)/E)
  a=m.U[i,m.valid[i]];p=m.period[i,m.valid[i]]
  dist=np.maximum(abs(a/u[:,None]-1),abs(p/t[:,None]-1))
  k,h=np.unravel_index(dist.argmin(),dist.shape)
  n=int((dist.min(1)<=.2).sum())
  records.append([i,j,r.region,dist[k,h],n])
  if not n:continue
  key=len(m.design)
  m.design.append((ca,R,d[k],E[k],1.))
  tasks.append((i,key,j,k,u[k],t[k],a[h],p[h],n))
for j in [2,3]:
 for r in ['BB','OR','SD','WA']:
  z=[d for i,b,g,d,n in records if b==j and g==r]
  print('A434',json.dumps([j,r,len(z),min(z),np.median(z),*[sum(int(v<=cut) for v in z) for cut in [.1,.2,.3]]]))
def check(task):
 i,key,j,k,u,t,a,p,n=task
 runs=[]
 for stage in range(3):
  h,d,q,x=map(np.stack,zip(*(m.solve((i,key,f,stage)) for f in [.5,2])))
  y=np.concatenate([h[:,:,:2],d.mean(-1)],axis=-1).mean(1)
  runs.append([y,q])
 y,q=map(np.stack,zip(*runs))
 pct=100*(y[:,0]/y[:,1]-1)
 clean=(q[...,2]<.01).all() and not q[...,3].any() and (q[...,11]/(q[...,7]+q[...,12])<.01).all() and abs(y/y[1]-1).max()<.05
 good=clean and (pct[:,:2]<-1).all() and (pct[:,2:]>1).all()
 return [int(i),j,m.aa.iloc[i].region,int(k),u,t,a,p,n,bool(clean),bool(good),pct[-1].tolist()]
with m.ThreadPoolExecutor(3) as ex:
 for z in ex.map(check,tasks):print('B434',json.dumps(z))

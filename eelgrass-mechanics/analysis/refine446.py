from seasons439 import *
data=pd.read_csv('annual441_draws.csv')
tasks=data.query('code == -1')
assert len(tasks)==454
exec('def fine(l,w,d,E,u,t,flex,stage):\n task=()\n'+src.replace('7,600,12','8,1200,24').replace('8,1200,24),(8,1200,24),(10,2400,36','8,1200,24),(10,2400,36),(12,3600,48')+' return H,D,stats[:13]',scope)
def refine(r):
 i,h=r.i,r.h
 args=forcing(i,h)
 out=[];quality=[]
 for k in range(3):
  try:H,D,Q=map(np.stack,zip(*(scope['fine'](*args,f,k) for f in [.5,2])))
  except (AssertionError,ValueError):return [i,h,r.region,r.n,'invalid']
  y=np.concatenate([H[:,:,:2],D.mean(-1)],axis=-1).mean(1)
  if not np.isfinite(y).all() or (y<=0).any():return [i,h,r.region,r.n,'invalid']
  quality.append([Q[:,2].max(),Q[:,3].max(),(Q[:,11]/(Q[:,7]+Q[:,12])).max()])
  out.append(y)
 a=np.array(out);p=100*(a[:,0]/a[:,1]-1)
 sign=((p[:,:2]<-1).all(1)&(p[:,2:]>1).all(1))
 d,c,e=np.max(quality,axis=0);delta=abs(a/a[1]-1).max()
 code='contact' if c>0 else 'drift' if d>=.01 else 'energy' if e>=.01 else 'mesh' if delta>=.05 else 'yes' if sign.all() else 'no' if not sign.any() else 'mixed'
 return [i,h,r.region,r.n,code,d,c,e,delta,p.tolist()]
part=int(sys.argv[1])
with ThreadPoolExecutor(3) as pool:rows=list(pool.map(refine,list(tasks.itertuples())[part::24]))
json.dump(rows,open(f'refine446_{part}.json','w'),allow_nan=False)
print('A446',json.dumps([part,[r[:5] for r in rows]]))

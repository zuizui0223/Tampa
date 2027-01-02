from pathlib import Path
src428=Path('analysis/joint421.py').read_text().split('part=int(sys.argv')[0]
assert src428.count('7,N,12,3,1')==1
exec(src428.replace('7,N,12,3,1','nm,N,cycles,3,1'))
part=int(sys.argv[1])
U=np.column_stack([mu*t for t in [1.2,1.25,1.3]])
period=np.column_stack([pt*1.25]*3)
record=np.broadcast_to(np.arange(3),(178,3))
freq=np.broadcast_to(count[:,None],(178,3))
cases=[(i,j) for i in range(part,178,16) for j in range(3)]
for nm,cycles,N in [(8,24,1200),(10,36,2400)]:
 tasks=[(i,j,f,N) for i,j in cases for f in [.5,2]]
 with ThreadPoolExecutor(3) as ex: res=list(ex.map(solve,tasks))
 retain=[]
 for ncase,(i,j) in enumerate(cases):
  h,d,q,x=map(np.stack,zip(*res[2*ncase:2*ncase+2]))
  z=np.concatenate([h[:,:,:2],d.mean(-1)],axis=-1).mean(1)
  assert np.isfinite(z).all()
  pct=100*(z[0]/z[1]-1)
  spp=100*(d[0].mean(0)/d[1].mean(0)-1)
  candidate=(pct[:2]<-1).all() and (pct[2:]>1).all()
  if candidate:retain.append((i,j))
  print('X428',json.dumps([i,j,nm,aa.iloc[i].region,*x[0,[8,9]],pct.tolist(),q[:,2].max(),q[:,3].max(),(q[:,11]/(q[:,7]+q[:,12])).max(),z.tolist(),spp.tolist()]))
 cases=retain

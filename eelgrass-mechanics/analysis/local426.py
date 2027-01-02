from pathlib import Path
source426=Path('analysis/joint421.py').read_text().split('part=int(sys.argv')[0]
assert source426.count('7,N,12,3,1')==1
exec(source426.replace('7,N,12,3,1','nm,N,cycles,3,1'))
assert aa.iloc[6].region=='BB'
part=int(sys.argv[1])
facU=np.linspace(1.,1.3,7);facT=np.linspace(1.,1.375,7)
U=np.column_stack([mu*facU[part]]*7)
period=np.column_stack([pt*t for t in facT])
record=np.broadcast_to(np.arange(7),(178,7))
freq=np.broadcast_to(count[:,None],(178,7))
for nm,cycles,N in [(8,24,1200),(10,36,2400)]:
 tasks=[(6,j,f,N) for j in range(7) for f in [.5,2]]
 with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
 for j in range(7):
  h,d,q,x=map(np.stack,zip(*res[2*j:2*j+2]))
  z=np.concatenate([h[:,:,:2],d.mean(-1)],axis=-1).mean(1)
  assert np.isfinite(z).all()
  speciesgap=100*(d[0].mean(0)/d[1].mean(0)-1)
  print('L426',json.dumps([part,j,nm,*x[0,[4,5,8,9]],(100*(z[0]/z[1]-1)).tolist(),q[:,2].max(),q[:,3].max(),(q[:,11]/(q[:,7]+q[:,12])).max(),z.tolist(),speciesgap.tolist()]))

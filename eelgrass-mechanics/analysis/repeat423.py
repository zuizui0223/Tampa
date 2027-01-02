from pathlib import Path
# Independent spatial and transient sensitivity, conditional on the initial screen.
source423=Path('analysis/joint421.py').read_text()
assert source423.count('7,N,12,3,1')==1
exec(source423.split('part=int(sys.argv')[0].replace('7,N,12,3,1','8,N,24,3,1'))
part=int(sys.argv[1])
chosen=[]
for tag,nstate in [(421,4),(422,9)]:
 for file in sorted(Path('.').glob(f'en{tag}_*.npz')):
  with np.load(file) as data:
   assert np.array_equal(data['ids'],aa.id.to_numpy(str))
   X0=data['X'].reshape(-1,2,2,11)
   D0=data['D'].reshape(-1,2,2,3,2,6).mean(axis=(3,5))
   for meta,z in zip(X0,D0):
    if (z[0,1]>1.01*z[1,1]).any():
     chosen.append((tag,int(meta[0,1,0]),int(meta[0,1,1]),*meta[0,1,[4,5,10]]))
chosen.sort()
U=np.array([[z[3] for z in chosen]]*178)
period=np.array([[z[4] for z in chosen]]*178)
freq=np.array([[z[5] for z in chosen]]*178)
record=np.broadcast_to(np.arange(len(chosen)),U.shape)
tasks=[(chosen[j][1],j,k,1200) for j in range(part,len(chosen),12) for k in [.5,2]]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
print('SELECT',len(chosen),len(tasks))
if res:
 H,D,Q,X=map(np.stack,zip(*res))
 assert all(np.isfinite(z).all() for z in [Q,H,D,X])
 keys=np.array([chosen[j][:3] for i,j,k,N in tasks])
 np.savez_compressed(f'late423_{part}.npz',H=H,D=D,Q=Q,X=X,keys=keys)
else:np.savez_compressed(f'late423_{part}.npz',keys=np.empty((0,3)))

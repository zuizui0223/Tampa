from pathlib import Path
exec(Path('analysis/run410.py').read_text().split('part=int(sys.argv')[0])
# Independent interventions on reference Ca and T/T1 at each transect.
U=np.column_stack([mu*x for x in [.8,1,1.2] for y in [.75,1,1.25]])
period=np.column_stack([pt*y for x in [.8,1,1.2] for y in [.75,1,1.25]])
record=np.broadcast_to(np.arange(9),(178,9))
freq=np.broadcast_to(count[:,None],(178,9))
part=int(sys.argv[1])
tasks=[(i,j,k) for i in range(part,178,12) for j in range(9) for k in [.5,2]]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
H,D,Q,X=map(np.stack,zip(*res))
assert np.isfinite(H).all() and np.isfinite(Q).all()
np.savez_compressed(f'trace411_{part}.npz',H=H,D=D,Q=Q,X=X,region=aa.region.to_numpy(str),site=aa.site.to_numpy(str),ids=aa.id.to_numpy(str),species=np.array(species))
print('DONE411',json.dumps([part,len(H),int((Q[:,1,3]>0).sum())]))

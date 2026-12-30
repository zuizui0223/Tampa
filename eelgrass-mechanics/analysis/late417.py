from pathlib import Path
# Late-window + spatial refinement for top speed bin and high/long grid endpoint.
src=Path('analysis/spectrum415.py').read_text()
assert src.count('7,N,12,3,1')==1
exec(src.split('part=int(sys.argv')[0].replace('7,N,12,3,1','8,N,24,3,1'))
part=int(sys.argv[1])
u0=U[np.arange(178),record[:,3]];t0=period[np.arange(178),record[:,3]]
U=np.column_stack([u0,1.2*mu]);period=np.column_stack([t0,1.25*pt])
freq=np.column_stack([freq[:,3],count])
record=np.broadcast_to(np.arange(2),(178,2))
tasks=[(i,j,k,1200) for i in range(part,178,8) for j in [0,1] for k in [.5,2]]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
H,D,Q,B,X=map(np.stack,zip(*res))
assert all(np.isfinite(z).all() for z in [Q,B,H,D,X])
np.savez_compressed(f'en417_{part}.npz',H=H,D=D,Q=Q,B=B,X=X,region=aa.region.to_numpy(str),site=aa.site.to_numpy(str),ids=aa.id.to_numpy(str),species=np.array(species))

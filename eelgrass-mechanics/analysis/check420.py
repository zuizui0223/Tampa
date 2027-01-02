from pathlib import Path
src=Path('analysis/spectrum415.py').read_text()
exec(src.split('part=int(sys.argv')[0].replace('7,N,12,3,1','8,N,24,3,1'))
U=np.column_stack([mu*x for x in [.8,1,1.2] for y in [.75,1,1.25]])
period=np.column_stack([pt*y for x in [.8,1,1.2] for y in [.75,1,1.25]])
record=np.broadcast_to(np.arange(9),(178,9))
freq=np.broadcast_to(count[:,None],(178,9))
# v419 selected clean, repeatable, >1% transitions. Selection frozen before refinement.
edges=[[0,1,2],[45,1,2],[9,3,4],[10,3,4],[11,3,4],[16,3,4],[26,3,4],[8,4,5],[12,4,5],[15,4,5],[7,6,7],[32,6,7],[6,7,8],[24,7,8],[0,0,3],[14,0,3],[44,0,3],[45,0,3],[9,1,4],[10,1,4],[11,1,4],[14,1,4],[16,1,4],[26,1,4],[44,1,4],[45,1,4],[8,2,5],[9,2,5],[10,2,5],[12,2,5],[15,2,5],[16,2,5],[8,3,6],[10,3,6],[12,3,6],[13,3,6],[15,3,6],[16,3,6],[26,3,6],[7,4,7],[8,4,7],[15,4,7],[32,4,7],[6,5,8],[7,5,8],[24,5,8],[171,5,8]]
part=int(sys.argv[1])
tasks=sorted({(i,j,k,1200) for i,a,b0 in edges if i%6==part for j in (a,b0) for k in (.5,2)})
def run(task):
 H,D,Q,B,X=solve(task)
 return [task[0],task[1],task[2],aa.iloc[task[0]].region,X[8],X[9],Q[2],Q[3],Q[11]/(Q[7]+Q[12]),(B/B.sum()).tolist(),D[:,0].mean(1).tolist(),D[2,0].tolist()]
with ThreadPoolExecutor(3) as ex:
 for row in ex.map(run,tasks):print('T420',json.dumps(row))

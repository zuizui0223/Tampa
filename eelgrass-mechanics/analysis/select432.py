import matched429 as m
import numpy as np
from pathlib import Path
m.part=int(m.sys.argv[1])
edges=[]
for file in sorted(Path().glob('match4[23][90]_*.npz')):
 with np.load(file) as z:
  mask=z['X'][:,3]==1
  h=z['H'][mask].mean(1).reshape(-1,2,7)
  d=z['D'][mask].mean(1).reshape(-1,2,2,6)
  x=z['X'][mask].reshape(-1,2,17)
  for a,b,t in zip(h,d,x):
   i,j=map(int,t[0,:2])
   if j in [2,3]:continue
   if (a[0,:2]<.99*a[1,:2]).all() and ((b[0]>1.01*b[1]).all(0).any() or (b[0].mean(1)>1.01*b[1].mean(1)).all()):
    edges.append((i,j))
assert len(list(Path().glob('match4[23][90]_*.npz')))==32
tasks=[(i,j,k,2) for i,j in sorted(edges)[m.part::12] for k in [.5,2]]
m.save(tasks,432)

import matched429 as m
import numpy as np,json,sys
from concurrent.futures import ThreadPoolExecutor
def pair(z):
 i,j=z
 stack=[];flag=[]
 for k in range(3):
  try:
   H,D,Q,X=map(np.stack,zip(*(m.solve((i,j,f,k)) for f in [.5,2])))
  except (AssertionError,ValueError):return [i,j,'invalid']
  y=np.concatenate([H[:,:,:2],D.mean(-1)],axis=-1).mean(1)
  stack.append(y);flag.append(D.mean(1))
  p=100*(y[0]/y[1]-1)
  if not ((p[:2]<-1).all() and (p[2:]>1).all()):return [i,j,'sign']
  if Q[:,3].max()>0:return [i,j,'contact']
  if Q[:,2].max()>=.01 or (Q[:,11]/(Q[:,7]+Q[:,12])).max()>=.01:return [i,j,'quality']
 if abs(np.stack(stack)/stack[1]-1).max()>=.05:return [i,j,'mesh']
 a=np.array(flag)
 return [i,j,'pass',p.tolist(),int((a[:,0]>1.01*a[:,1]).all((0,1)).sum())]
q=int(sys.argv[1]);jobs=[(i,j) for i in range(178) for j in [2,3]]
with ThreadPoolExecutor(3) as pool:rows=list(pool.map(pair,jobs[q%4::4]))
print('R465',json.dumps([q,rows]))

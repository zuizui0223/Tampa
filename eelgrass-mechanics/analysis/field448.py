from seasons439 import *
def inputs(i,j):
 r=m.aa.iloc[i]
 return (r.L,r.b,.36e-3,2.3e-6,m.U[i,j],m.period[i,j])
def solve_hour(v):
 i,j=v
 if not m.valid[i,j]:return [np.nan]*7
 args=inputs(i,j)
 for k in [0,1]:
  try:H,D,Q=simulate(*args,1.,k)
  except (AssertionError,ValueError):continue
  if np.isfinite(D).all() and Q[2]<.01 and not Q[3] and Q[11]<.01*(Q[7]+Q[12]):
   return [*D[:,0,:].max(0),k]
 return [np.nan]*6+[-1]
if __name__=='__main__':
 part=int(sys.argv[1]);ids=np.arange(178)[part::24]
 with ThreadPoolExecutor(3) as pool:
  A=np.array(list(pool.map(solve_hour,[(i,j) for i in ids for j in range(168)]))).reshape(len(ids),168,7)
 print('B448',json.dumps([part,int(m.valid[ids].sum()),int(np.isfinite(A[:,:,0]).sum()),int((A[:,:,6]==1).sum())]))
 np.savez_compressed(f'field448_{part}.npz',A=A,ids=ids,labels=m.aa.id.to_numpy(str)[ids])

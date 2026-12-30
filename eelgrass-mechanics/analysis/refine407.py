from sim405 import *
# Test both EI endpoints at 1,200 steps for *both* states in the main tail comparisons.
def fine405(i,j,flex):
 r=aa.iloc[i];l=r.L;w=r.b;u=states[j][i];t=pt[i]
 s=np.arange(101)*l*10
 feasible=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 def integ(x):return np.trapezoid(x.astype(float),dx=.01,axis=-1).reshape(-1,2,6,2).mean(-1)
 stats=np.zeros(5);o=np.zeros((3,len(params),101,2))
 status=fn(u,t,l,w,thick,ei*flex,7,1200,12,3,1,params,len(params),o,stats)
 assert not status and np.isfinite(o).all() and stats[0]>=-1.1e-9 and stats[4]<.35,(i,j,flex,stats)
 req=np.maximum(o[:,:,:,0],2*o[:,:,:,1]/(lever*m0))
 return np.stack([integ((x<=strength)&feasible)/integ(feasible) for x in req]).mean(0)
case=int(sys.argv[1]); print('CASE407',case,names[case])
def one(i):
 ret=[]
 for flex in [.5,2.]:
  S=1.
  for j,w in plans[case]:S=S*fine405(i,j,flex)**(w*count[i])
  ret.append(S.reshape(6,3,2,6))
 return ret
with ThreadPoolExecutor(3) as ex:out=np.array(list(ex.map(one,range(178))))
gain=out[:,0]-out[:,1]
diff=gain[:,:,2]-gain[:,:,0]
x=np.stack([gain[:,:,0],gain[:,:,2],diff],axis=-1).mean(axis=(1,2))
reg=np.stack([x[aa.region.values==r].mean(0) for r in ['BB','OR','SD','WA']])
print('CHECK407',json.dumps([names[case],reg.mean(axis=(0,1)).tolist(),reg.mean(1).tolist(),reg.mean(0).tolist()]))
np.savez_compressed('refine407_'+names[case]+'.npz',survival=out,ids=aa.id.to_numpy(str))

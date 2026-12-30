from pathlib import Path
import sys
exec(Path('analysis/402_field.py').read_text().split('# Representative observed pairs')[0])
count=valid.sum(1)
def avg(x):return (x*valid).sum(1)/count
mu=avg(U);sd=np.sqrt(avg((U-mu[:,None])**2));pt=avg(period)
names=['constant','half','full','frequent','rare','lower','higher']
states=[mu];plans=[[(0,1.)]]
for loc,factor,q in [(1,.5,.1),(1,1,.1),(1,1,.25),(1,1,.05),(.8,1,.1),(1.2,1,.1)]:
 lo=loc*mu-factor*sd*np.sqrt(q/(1-q));hi=loc*mu+factor*sd*np.sqrt((1-q)/q)
 assert np.all(lo>0) and np.allclose((1-q)*lo+q*hi,loc*mu)
 assert np.allclose((1-q)*(lo-loc*mu)**2+q*(hi-loc*mu)**2,(factor*sd)**2)
 plans.append([(len(states),1-q),(len(states)+1,q)])
 states.extend([lo,hi])
fn=ct.CDLL('./beam405.so').solve405
fn.argtypes=[ct.c_double]*6+[ct.c_int]*5+[ptr,ct.c_int,ptr,ptr]
mot=pd.read_csv('results/amphipods356.csv',index_col=0).motility
species=sorted(f.taxon.unique())
ix=[list(length.index).index(sp) for sp in species]
params=P.reshape(2,n,2,5)[:,ix].reshape(-1,5).copy()
lever=span.reshape(2,n,2)[:,ix].reshape(-1,1)
m0=params[:,0,None];pivot=params[:,1,None]
strength=np.stack([g*(m0/10)**alpha for alpha,g in grid])
ei=blade.EI.median();thick=blade.thickness.median()/1000
def run(task):
 i,j,flex=task
 r=aa.iloc[i];l=r.L;w=r.b;u=states[j][i];t=pt[i];base=[u,t,l,w,thick,ei*flex]
 s=np.arange(101)*l*10
 feasible=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 def integrate(x):
  return np.trapezoid(x.astype(float),dx=.01,axis=-1).reshape(-1,2,6,2).mean(-1)
 G=integrate(feasible)
 def solve(N,cycles,modes,save):
  stats=np.zeros(5)
  o=np.zeros((save,len(params),101,2))
  status=fn(*base,modes,N,cycles,save,1,params,len(params),o,stats)
  if status or not np.isfinite(o).all() or not np.isfinite(stats).all() or stats[0]<-1.1e-9 or stats[4]>.35:
   return None
  req=np.maximum(o[:,:,:,0],2*o[:,:,:,1]/(lever*m0))
  ret=np.stack([integrate((x<=strength)&feasible)/G for x in req])
  return ret,stats
 N=600;res=solve(N,12,7,3)
 while res is None and N<4800:
  N*=2;res=solve(N,12,7,3)
 assert res is not None,task
 ret,stats=res
 # Full stress-state comparisons, identical transects. No fallback to other waves.
 check=[]
 for step,cy,mo,do in [(2*N,12,7,j in (4,8) and flex==1),(N,20,8,j==8 and flex==1)]:
  if do:
   alt=solve(step,cy,mo,3)
   while alt is None and step<4800:
    step*=2;alt=solve(step,cy,mo,3)
   assert alt is not None,('refinement',task,step,cy,mo)
   check.append(alt[0].mean(0))
  else:check.append(ret.mean(0))
 return ret.mean(0),ret[-1],*check,np.r_[stats,N,np.abs(ret[-1]-ret[0]).mean()]
if __name__=='__main__' and len(sys.argv)==3:
 flex=float(sys.argv[1]);part=int(sys.argv[2])
 tasks=[(i,j,flex) for i in range(part,178,2) for j in range(len(states))]
 with ThreadPoolExecutor(3) as ex:values=list(ex.map(run,tasks))
 rr,last,refine,longer,stats=map(np.stack,zip(*values))
 assert (rr>=0).all() and (rr<=1).all()
 print('SOLVE405',flex,part,len(tasks),stats[:,0].min(),stats[:,5].max(),flush=True)
 np.savez_compressed('sim405_'+str(flex)+'_'+str(part)+'.npz',ids=aa.id.to_numpy(str),tasks=tasks,rr=rr,last=last,refine=refine,longer=longer,stats=stats)

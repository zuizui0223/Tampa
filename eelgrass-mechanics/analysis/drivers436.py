"""Hold material fixed when changing forcing. All indices are zero based."""
from pathlib import Path
import matched429 as m
import numpy as np,json
hits=json.loads(Path('results/support435.json').read_text())
cases=[]
def add(label,i,j,k,u,t):
 r=m.aa.iloc[i]
 if k<0:d,E=m.thick,m.ei
 else:
  v=m.blade.iloc[k];d,E=v.thickness/1000,v.EI
 ca=1000*r.b*u*u*r.L**3/E
 R=t*1.875104**2*np.sqrt(E/(1000*r.b*d+1000*np.pi*r.b**2/4))/(2*np.pi*r.L**2)
 cases.append((label,i,j,k,len(m.design)))
 m.design.append((ca,R,d,E,1.))
for i,j,reg,k,u,t,a,p,*_ in hits['B434']:
 assert m.aa.iloc[i].region==reg
 for name,s,v in [('target',u,t),('speed',a,t),('period',u,p),('hour',a,p),('fixedA',a,t*u/a),('fixedB',u*t/p,p)]:
  add(name,i,j,k,s,v)
# Two distinct observed extremes using all valid-height hours, not rank-bin proxies.
for i in range(178):
 for label,val in [('maxU',m.U[i]),('maxX',m.U[i]*m.period[i])]:
  j=int(np.argmax(np.where(m.valid[i],val,-np.inf)))
  add(label,i,j,-1,m.U[i,j],m.period[i,j])
def run(case):
 label,i,j,k,key=case
 ys=[];qs=[];ss=[]
 for stage in range(3):
  try:h,d,q,x=map(np.stack,zip(*(m.solve((i,key,f,stage)) for f in [.5,2])))
  except AssertionError:return [label,i,j,k,'invalid',stage]
  ys.append(np.concatenate([h[:,:,:2],d.mean(-1)],axis=-1).mean(1))
  ss.append(100*(d[0].mean(0)/d[1].mean(0)-1))
  qs.append(q)
 y,q,sp=map(np.stack,(ys,qs,ss))
 assert np.isfinite(y).all() and (y>0).all()
 pct=100*(y[:,0]/y[:,1]-1)
 qc=[q[...,2].max(),q[...,3].max(),(q[...,11]/(q[...,7]+q[...,12])).max(),abs(y/y[1]-1).max()]
 clean=qc[0]<.01 and not qc[1] and qc[2]<.01 and qc[3]<.05
 signs=(pct[:,:2]<-1).all(1)&(pct[:,2:]>1).all(1)
 if label in ['target','hour']:
  old=next(z for z in hits['B434' if label=='target' else 'H435'] if z[0]==i and z[1]==j and (label=='target' or z[4]==k))
  assert np.allclose(pct[-1],old[11 if label=='target' else 7],atol=1.e-5)
 return [label,i,j,k,m.aa.iloc[i].region,x[0,[4,5,12,13,14]].tolist(),pct[-1].tolist(),bool(clean),bool(signs.all()),bool(clean and signs.all()),int((sp>1).all((0,1)).sum()),qc,sp[-1].tolist()]
with m.ThreadPoolExecutor(3) as pool:
 for row in pool.map(run,cases[int(m.sys.argv[1])::16]):
  print('D436',json.dumps(row,allow_nan=False),flush=True)

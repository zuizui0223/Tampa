from pathlib import Path
import numpy as np,pandas as pd,ctypes as ct,json
src=Path('analysis/385_feed.py').read_text()
exec(src[src.index('db=json'):src.index('def calc')])
sweep=ct.CDLL('./sweep.so').sweep
sweep.argtypes=[ptr]+[ct.c_double]*6+[ct.c_int]*4+[ptr]
sweep.restype=ct.c_int
keys=pd.read_csv('data/376/keys.csv')
rows=[];audit=[]
def arrivals(k,u,t,b,ws,vc,delta=0,ny=250,nx=2000,stride=2):
 out=np.zeros(20)
 for ph in (0,300):assert sweep(k,u,t,b,ws,vc,delta,ph,ny,nx,stride,out)==0
 out=out.reshape(2,10)/2
 assert (out[0]<=out[1]+1e-15).all() and out[0].sum()>0
 return out
# analytic solution for rigid vertical strip
rigid=np.zeros((600,101,4))
y=arrivals(rigid,.1,2,.004,0,0)
assert abs(y[0].sum()/(.15*.004*.2/np.pi)-1)<.01
assert abs(y[1].sum()/y[0].sum()-2)<.01
def bins(a):
 return ((a[...,1:]+a[...,:-1])/2).reshape(*a.shape[:-1],10,10).mean(-1)
for i,r in keys.iterrows():
 k=np.load('kin/%d.npy'%i)
 leaf=blade.iloc[int(r.key)]
 b=leaf.width/1000
 speed=np.hypot(k[:,:,0],k[:,:,1])
 drag=bins(speed.max(0)**2)
 assert np.argmin(speed.max(0))==r.drag
 q=int(np.argmin(drag))
 o=np.zeros((len(P),101,2))
 lib.body(k,P,len(P),1,o)
 g=.05*m/10
 ratios=np.maximum(o[:,:,0]/g,o[:,:,1]/(.5*span*g*m))
 access=bins((fit&(ratios<=1)).astype(float)).reshape(2,4,4,10).mean(2)
 flow=bins((fit&(ratios<=1))*speed.mean(0)).reshape(2,4,4,10).mean(2)
 for delta in [0.,.015,.05]:
  H=arrivals(k,r.U,r['T'],b,0.,0.,delta)[0]
  H/=H.sum()
  # Fixed leaf kinematics. Incoming concentration and detachment sensitivities
  # apply after contact. Not a vertically resolved shear simulation.
  v2=bins((speed**2).mean(0))
  for loss in [0.,.5,2.,8.]:
   z=loss*v2/.05**2
   keep=(1-np.exp(-np.maximum(z,1e-10)))/np.maximum(z,1e-10)
   a=H*keep
   h=a/a.sum()
   for zone,B in [('whole',np.arange(10)),('inner',np.arange(1,9))]:
    peak=B[h[B].argmax()]
    quiet=B[drag[B].argmin()]
    rows.append(dict(key=int(r.key),plant=int(leaf.plant),i=i,delta=delta,loss=loss,zone=zone,peak=peak,quiet=quiet,match=int(quiet==peak),rel=h[quiet]/h[peak],within=int(abs(quiet-peak)<=1),retained=a.sum(),gain75=h[7]/h[peak],base=h[0],at75=h[7],pen=h@access[1,3],cal=h@access[0,3]))
a=pd.DataFrame(rows)
a.to_csv('space389.csv',index=False)
for tag,t in a.groupby(['delta','loss','zone']):
 x=t.groupby(['plant','key']).mean(numeric_only=True).groupby(level=0).mean()
 print('SENS389',json.dumps([*tag,int(t.match.sum()),int(t.within.sum()),t.peak.value_counts().to_dict(),x.mean().round(6).to_dict()],default=float))

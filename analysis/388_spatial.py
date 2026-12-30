from pathlib import Path
import numpy as np,pandas as pd,ctypes as ct,json
src=Path('analysis/385_feed.py').read_text()
exec(src[src.index('db=json'):src.index('def calc')])
sweep=ct.CDLL('./sweep.so').sweep
sweep.argtypes=[ptr]+[ct.c_double]*5+[ct.c_int]*4+[ptr]
sweep.restype=ct.c_int
keys=pd.read_csv('data/376/keys.csv')
rows=[];audit=[]
def arrivals(k,u,t,b,ws,vc,ny=250,nx=2000,stride=2):
 out=np.zeros(20)
 for ph in (0,300):assert sweep(k,u,t,b,ws,vc,ph,ny,nx,stride,out)==0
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
 for mode,ws,vc in [('passive',0.,0.),('slow',.001,0.),('fast',.01,0.),('cross',.001,.003)]:
  hit,gross=arrivals(k,r.U,r['T'],b,ws,vc)
  H=hit/hit.sum()
  if mode=='slow' and i%10==0:
   fine=arrivals(k,r.U,r['T'],b,ws,vc,500,4000,1)[0]
   audit.append([i,abs(fine.sum()/hit.sum()-1),abs(fine/fine.sum()-H).sum()/2])
  row=dict(i=i,key=int(r.key),plant=int(leaf.plant),mode=mode,U=r.U,T=r['T'],drag=int(r.drag),quiet=q,peak=int(H.argmax()),ratio=hit.sum()/gross.sum(),near=H[q],at75=H[7],base=H[0],tip=H[9],peak_share=H.max(),overlap=H[q]/H.max(),total_ml=1e6*hit.sum())
  for j in range(10):row['H'+str(j)]=H[j]
  for j,lab in enumerate(['cal','pen']):
   f=flow[j,0]
   row[lab+'filter']=f[q]/f.max() if f.max()>0 else np.nan
   row[lab+'flat']=access[j,3].mean()
   row[lab+'hit']=H@access[j,3]
   row[lab+'rear']=H@access[j,2]
  rows.append(row)
a=pd.DataFrame(rows)
a.to_csv('space388.csv',index=False)
print('CHECK388',json.dumps([len(a),len(audit),np.quantile(np.array(audit)[:,1:],[.5,.95,1],axis=0).tolist()]))
def summarize(y):
 x=y.groupby(['plant','key']).mean(numeric_only=True).groupby(level=0).mean()
 return dict(n=len(y),plants=len(x),drag50=float(y.drag.median()),same=int((y.quiet==y.peak).sum()),plantLow=int((x.near<.1).sum()),medRatio=float(y.ratio.median()),means=x.drop(columns=['i']).mean().round(7).to_dict())
for mode,y in a.groupby('mode'):
 print('MODE388',json.dumps([mode,summarize(y)]))
for (u,t),y in a[a['mode']=='slow'].groupby(['U','T']):
 print('WAVE388',json.dumps([u,t,summarize(y)]))

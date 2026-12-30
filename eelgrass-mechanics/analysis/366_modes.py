"""Flume contrasts and conditional mechanical scenarios. SI except noted."""
import pandas as pd,numpy as np,json
from pathlib import Path
R={}
a=pd.read_csv('waves366.csv')
assert len(a)==672 and a.peak.count()==532
def stats(x):
 x=np.array(x);x=x[np.isfinite(x)]
 return dict(n=len(x),below=int(sum(x<1)),median=float(np.median(x)),q=np.quantile(x,[.25,.75]).tolist())
# Same downstream sensor, same vertical position, period, incident height and depth
for v in ['rms','peak']:
 for m in [1,2]:
  for loc,keep in [('low',a.z<=10.5),('upper',a.z>=25.7)]:
   t=a[keep].pivot(index=['T','H','depth','z'],columns=['adv','m'],values=v)
   rat=t[4,m]/t[4,0]
   norm=rat/(t[1,m]/t[1,0])
   w=rat.groupby(level=['T','H','depth']).median().dropna()
   R[v+str(m)+loc]=dict(raw=stats(rat),by_wave=stats(w),upstream_adjusted=stats(norm),by_T={str(k):stats(r) for k,r in w.groupby(level='T')})
# Single mode cantilever. First harmonic equivalent drag iterated with local relative velocity.
def blade(U,T,L,b,d,EI,rho,cd=2,cm=1):
 w=2*np.pi/T
 x=(np.arange(32)+.5)/32
 p=x*x*(3-x)/2
 av=lambda r:np.mean(r,axis=-1,keepdims=True)
 ma=cm*1000*np.pi*b*b/4
 ms=rho*b*d
 mf=1000*b*d
 k=3*EI/L**4+(1000-rho)*9.81*b*d/L*av((1-x)*(3*x-1.5*x*x)**2)
 r=0j
 for _ in range(60):
  c=4/(3*np.pi)*1000*b*cd*U*np.abs(1-r*p)
  v=(av(c*p)+1j*w*(mf+ma)*av(p))/(av(c*p*p)+1j*(w*(ms+ma)*av(p*p)-k/w))
  r=.5*(r+v)
 # r = tip speed / water speed as complex phasor
 force=av(c*(1-r*p)+1j*w*(mf+ma*(1-r*p)))
 rigid=4/(3*np.pi)*1000*b*cd*U+1j*w*(mf+ma)
 return r,abs(force/rigid),abs(v-r)
# Luhar & Nepf table 1 and Fig 11. No assignment of overlapping symbols to wave IDs.
u=np.array([.05,.101,.154,.206,.089,.167,.066,.128])[:,None]
period=np.array([2]*4+[1.4]*2+[1.1]*2)[:,None]
lab=[]
for row in pd.read_csv('data/366/fig11.csv').itertuples(index=False):
 E,d,rho=(.93e9,.0004,950) if row.material=='HDPE' else (5e5,.0019,670)
 b=.02;L=row.length_cm/100;ei=E*b*d**3/12
 y=np.array(row[2:])
 obs=10**((237.4-y)/406.8)
 r,F,err=blade(u,period,L,b,d,ei,rho)
 ca=1000*b*u**2*L**3/ei
 lab.append(dict(mat=row.material,cm=row.length_cm,EI=ei,Ca=[ca.min(),ca.max()],median=np.median(obs),above110=int(sum(obs>1.1)),pred=np.median(F),large_motion=int(sum((abs(r)*u*period/(2*np.pi*L)>.3).ravel()))))
R['lab']=lab
# Flexible vs fixed blade, weak vs strong grip. Peak drag only.
# Independent factorial grid with a reference 15 cm blade and 10 mm2 projected animal.
def run(name,U,T,EI,b=.0035,d=.00028,L=.15,cd=2,cm=1,pos=1,weak=.05):
 r,F,err=blade(U,T,L,b,d,EI,1000,cd,cm)
 p=pos**2*(3-pos)/2
 amp=abs(1-p*r)**2
 fixed=.5*1000*1e-5*U**2*1000
 flex=amp*fixed
 valid=(abs(r)*U*T/(2*np.pi*L)<=.30)&(err<1e-5)
 def regime(g):
  return np.select([amp>1.1,(fixed>g+1e-12)&(fixed<=2*g)&(flex<=g),(fixed>2*g+1e-12)&(flex>g)&(flex<=2*g)],['amplification','substitution','complement'],'other')
 vals=np.broadcast_arrays(U,T,EI,amp,fixed,flex,valid,regime(weak))
 f=pd.DataFrame(dict(zip(['U','T','EI','ratio','fixed_mN','flex_mN','valid','mode'],[x.ravel() for x in vals])))
 ok=f[f.valid]
 R[name]=dict(n=len(f),valid=len(ok),counts=ok['mode'].value_counts().to_dict(),max_error=float(np.max(err)))
 if name in ['grid','forcing','zostera']:
  f.to_csv(name+'366.csv',index=False,float_format='%.8g')
  R[name]['ranges']={k:{c:[v[c].min(),v[c].max()] for c in ['U','T','EI','ratio']} for k,v in ok.groupby('mode')}
U=np.round(np.arange(.03,.401,.005),4)[:,None,None,None]
T=np.array([1.1,1.4,2,3,4,5])[None,:,None,None]
EI=np.geomspace(1e-8,1e-4,41)[None,None,:,None]
for label,kw in [('grid',{}),('mid',dict(pos=.5)),('cd1',dict(cd=1)),('cd3',dict(cd=3)),('short',dict(L=.10)),('long',dict(L=.20)),('low',dict(weak=.025)),('high',dict(weak=.1)),('added',dict(cm=2))]:
 run(label,U,T,EI,**kw)
z=pd.read_csv('data/365/paired.csv')
def col(c):return z[c].to_numpy()[None,:,None]
o=a.query('adv==4 and z<=10.5').dropna(subset=['rms'])
run('forcing',o.rms.to_numpy()[:,None,None]*np.sqrt(2),o['T'].to_numpy()[:,None,None],EI.reshape(1,-1,1))
run('zostera',o.rms.to_numpy()[:,None,None]*np.sqrt(2),o['T'].to_numpy()[:,None,None],col('EI'),b=col('width')/1000,d=col('thickness')/1000)
Path('modes366.json').write_text(json.dumps(R,indent=2,allow_nan=False,default=int)+'\n')
# Large rotations. Separate measured blade force benchmark from predicted animal drag.
import ctypes as ct
lib=ct.CDLL('./rod366.so')
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.solve.argtypes=[ct.c_int,ptr,ptr,ct.c_int]
lib.solve.restype=None
def rod(U,T,ei,b=.0035,d=.00028,L=.15,rho=1000,cd=2,cm=1,K=4,N=180):
 A=np.ascontiguousarray(np.stack(np.broadcast_arrays(U,T,L,b,d,ei,rho,cd,cm,K),axis=-1).reshape(-1,10),dtype=float)
 out=np.empty((len(A),5))
 lib.solve(len(A),A,out,N)
 assert np.isfinite(out).all()
 df=pd.DataFrame(A,columns='U T L b d EI rho cd cm K'.split())
 df[['tip','middle','force','angle','drift']]=out
 df['ok']=(df.angle<np.pi/2)&(df.drift<.01)
 return df
for rec in lab:
 hd=rec['mat']=='HDPE'
 t=rod(u,period,rec['EI'],.02,.0004 if hd else .0019,rec['cm']/100,950 if hd else 670)
 rec['rod']=t.force.median()
 rec['stable']=int(t.ok.sum())
def classify(t,label):
 f=5*t.U**2
 s=R[label]={'n':len(t),'ok':int(t.ok.sum())}
 for col in ['tip','middle']:
  for g in [.025,.05,.1]:
   y=f*t[col]
   k=col+str(g)
   t[k]=np.select([~t.ok,t[col]>1.10,(f>g+1e-12)&(f<=2*g+1e-12)&(y<=g),(f>2*g+1e-12)&(y>g)&(y<=2*g)],['excluded','amplification','substitution','complement'],'other')
   s[k]=t[k].value_counts().to_dict()
 t.to_csv(label+'366.csv',index=False,float_format='%.8g')
U0=o.rms.to_numpy()[:,None]*np.sqrt(2);T0=o['T'].to_numpy()[:,None]
def measured(**kw):
 t=rod(U0,T0,z.EI.values,z.width.values/1000,z.thickness.values/1000,**kw)
 t['probe_row']=np.repeat(o.index,len(z));t['plant_key_row']=np.tile(z.index,len(o))
 return t
for k,kw in [('rod',{}),('rodSoft',dict(K=2)),('rodStiff',dict(K=8)),('rodShort',dict(L=.1)),('rodLong',dict(L=.2))]:
 t=measured(**kw)
 if k=='rod':
  chk=measured(N=360)
  R['step_max_delta']=float((t.tip-chk.tip).abs().max())
 classify(t,k)
classify(rod(np.arange(3,41,1)[:,None,None]/100,T.ravel()[None,:,None],EI.ravel()),'rotation')
Path('modes366.json').write_text(json.dumps(R,indent=2,allow_nan=False,default=int)+'\n')

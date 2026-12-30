import ctypes as ct
import pandas as pd,numpy as np,json
from pathlib import Path
c=pd.read_csv('data/376/keys.csv')
z=pd.read_csv('data/365/paired.csv')
b=pd.read_csv('data/376/body.csv')
lib=ct.CDLL('./loads.so')
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
lib.body.argtypes=[ptr,ptr,ct.c_int,ct.c_int,ptr]
lib.body.restype=None
params=[]
for r in b.itertuples():
 factor={'mm':1,'aino_proxy':.9*r.mm/4.7,'ratio4.70':.9*r.mm/4.7,'ratio4.86':.9*r.mm/4.86,'ratio4.95':.8*r.mm/4.95}[r.basis]
 v,w,x=np.array([r.V,r.VI,r.VII])*factor/r.mm
 legs=np.array([x+w+v/2,x+w/2,x/2])
 for posture in [0,90]:
  params.append((r.taxon+' '+r.sex,r.mm,legs.mean(),legs[0]-legs[-1],posture,.15))
for L in [3,5,7,10,12,15,20]:
 for angle in [0,45,90]:
  params.append(('standard',L,.17,.20,angle,.15))
for angle in [0,90]:
 for pivot in [.10,.25]:
  params.append(('pivot',10,pivot,.20,angle,.15))
 for axial in [.05,.5]:
  params.append(('axial',10,.17,.20,angle,axial))
P=pd.DataFrame(params,columns=['name','mm','pivot','span','angle','axial'])
P.to_csv('models376.csv',index=False)
L=P.mm.values[:,None];angle=np.deg2rad(P.angle.values[:,None])
par=np.ascontiguousarray(np.column_stack([L,P['pivot'],np.cos(angle),np.sin(angle),P.axial]))
def loads(k,stride):
 out=np.zeros((len(P),101,2))
 lib.body(k,par,len(P),stride,out)
 return out
def quant(y):return np.round(np.percentile(y,[10,50,90]),6).tolist()
t=(np.arange(600)+.5)*2*np.pi/600
sn=np.sin(t)[:,None];cs=np.cos(t)[:,None]
peak=lambda x:(x*x).max(0)
mse=lambda x:(x*x).mean(0)
ph=[];F=[];errors=[]
for i,r in c.iterrows():
 k=np.load('kin/%d.npy'%i)
 rx,ry=k[:,:,0]/r.U,k[:,:,1]/r.U
 v=sn-rx
 A=2*(v*sn).mean(0);B=2*(v*cs).mean(0)
 amp=np.hypot(A,B)
 lag=np.degrees(np.arctan2(-B,A))
 rem=v-sn*A-cs*B
 ampterm=.5*(1-amp)**2;phase=amp-A
 y=mse(ry);harm=mse(rem)
 assert np.allclose(mse(rx)+y,ampterm+phase+harm+y,atol=1e-10)
 total=peak(np.hypot(rx,ry))
 assert total.argmin()==r.drag
 ph.append(np.stack([amp,lag,ampterm,phase,harm,y,total,peak(rx),peak(sn*(1-amp)-rem),peak(sn*(1-A)-cs*B),ampterm+phase+harm+y],1))
 out=loads(k,3)
 F.append(out)
 if i%10==0:errors.append(abs(out-loads(k,1)))
F=np.array(F);ph=np.array(ph)
R={'stride_error':np.max(errors,axis=(0,1,2)).tolist()}
for j in [25,50,75,100,'minimum']:
 h=ph[:,j] if j!='minimum' else ph[np.arange(len(c)),c.drag]
 R[str(j)]=np.median(h,axis=0).tolist()
R['argmins']=[quant(ph[:,:,i].argmin(1)) for i in [2,3,6,7,8,9,10]]
for j in [50,100]:
 d=ph[:,j,2:6]-ph[:,75,2:6]
 R['decomp'+str(j)]=[d.mean(0).tolist(),float(d.sum(1).mean()),int((d.sum(1)>0).sum())]
R['at75']=dict(amp=quant(ph[:,75,0]),abs_lag=quant(abs(ph[:,75,1])))
pd.DataFrame(np.median(ph,axis=0),columns='ratio lag amp phase residual vertical peak horizontal no_lag fundamental energy'.split()).to_csv('phase376.csv',index=False)
s=np.arange(101)*1.5
a=L*P['pivot'].values[:,None];span=L*P.span.values[:,None]
fit=(s>=np.maximum(a*np.cos(angle),span/2))&(150-s>=np.maximum((L-a)*np.cos(angle),span/2))
weights=np.ones(101);weights[[0,-1]]=.5
area=z.width.values[c.key]*150
rows=[]
for tag,G,sp in [('base',.05,1),('weak',.025,1),('strong',.1,1),('linear',.05*L/10,1),('square',.05*(L/10)**2,1),('narrow',.05,.5),('wide',.05,1.5)]:
 force=F[:,:,:,0]<=G
 moment=F[:,:,:,1]<=G*span*sp/2
 geom=fit if sp==1 else (s>=np.maximum(a*np.cos(angle),span*sp/2))&(150-s>=np.maximum((L-a)*np.cos(angle),span*sp/2))
 def frac(mask):return (mask*weights).sum(2)/100
 p=frac(force&moment&geom);f=frac(force&geom)
 if tag=='base':
  np.savez_compressed('body376.npz',F=F,phase=ph,fraction=p)
  for angle0 in [0,45,90]:
   H=p[:,(P.name=='standard')&(P.angle==angle0)]
   R['size'+str(angle0)]=[int((H[:,0]>H[:,-1]).sum()),int((np.diff(H,axis=1)<=1e-8).all(1).sum())]
 for i in P.index:
  rows.append([tag,i,p[:,i].mean(),f[:,i].mean(),(p[:,i]*area).mean(),int((p[:,i]==0).sum()),np.median(F[:,i,75,0]),np.median(F[:,i,75,1])])
res=pd.DataFrame(rows,columns='case id combined force_only mm2 zero F75 M75'.split()).join(P,on='id')
res.to_csv('area376.csv',index=False)
R['standard']={k:np.round(h.combined.values,5).tolist() for k,h in res[res.name=='standard'].groupby('case')}
R['taxa']=res[res['case'].eq('base')].iloc[:12][['combined','force_only','mm2','zero']].round(5).values.tolist()
print('STATS376',json.dumps(R,allow_nan=False))
Path('summary376.json').write_text(json.dumps(R,indent=2,allow_nan=False))
# Analytic check of constant crossflow and lever arm.
static=np.zeros((600,101,4));static[:,:,0]=.1
r=loads(static,3)
idx=P.angle==0
assert np.allclose(r[idx,0,0],.05*P.mm[idx]**2*.01)
assert np.allclose(r[idx,0,1],r[idx,0,0]*P.mm[idx]*(.5-P['pivot'][idx]))
assert len(c)==296

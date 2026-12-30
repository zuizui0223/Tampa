from pathlib import Path
src377=Path('analysis/367_field.py').read_text()
exec(src377.split('h=V.columns.intersection(high)')[0])
exec('from scipy.special import expit'+src377.split('from scipy.special import expit')[1].split('def cv(')[0])
import subprocess,json,ctypes as ct
from concurrent.futures import ThreadPoolExecutor
a['area']=B.BladeAreaMean
a=a[a.area.gt(0)].copy()
pool=V.columns.intersection(T.index[T.builder.notna()])
tot=V.loc[a.index,pool].sum(axis=1)
length=pd.read_csv('results/amphipods356.csv',index_col=0).length_mm.reindex(pool).dropna()
length=length[length.gt(0)&V.loc[a.index,length.index].sum().gt(0)]
print('inputs',len(a),length.to_dict(),flush=True)
mm=length.to_numpy(float)
lib=ct.CDLL('./loads.so')
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
lib.body.argtypes=[ptr,ptr,ct.c_int,ct.c_int,ptr]
lib.body.restype=None
pivots=[.17,.35,.5]
P=np.array([[m,p,1.,0.,.15] for p in pivots for m in mm])
blade=pd.read_csv('data/365/paired.csv')
def compute(args):
 scale,r=args
 u=scale*np.pi*r.prehs/r.predpd
 inp=f'{u} {r.predpd} {r.L} {r.b} {blade.thickness.median()/1000} {blade.EI.median()} 1000 2 1 .02 7 600 12\n'
 run=subprocess.run(['./motion'],input=inp.encode(),capture_output=True)
 if run.returncode==2:return None
 run.check_returncode()
 k=np.frombuffer(run.stdout,dtype=float).reshape(600,101,4)
 assert np.isfinite(k).all()
 o=np.zeros((len(P),101,2))
 lib.body(k,P,len(mm),1,o)
 s=np.arange(101)*10*r.L
 m=mm[:,None]
 g=.05*m/10
 results=[]
 for p,block in zip(pivots,np.split(o,3)):
  fit=(s>=p*m)&(1000*r.L-s>=(1-p)*m)
  force=block[:,:,0]<=g
  for span in [.2,.3] if p==.17 else [.2,.3,.6]:
   moment=block[:,:,1]<=g*span*m/2
   filters=[fit,fit&force,fit&moment,fit&force&moment,fit&force&~moment,fit&moment&~force]
   results.append([np.trapezoid(x.astype(float),dx=.01,axis=1) for x in filters])
 return np.array(results)
with ThreadPoolExecutor(3) as ex:
 R=list(ex.map(compute,[(.1,r) for r in a.itertuples()]))
mask=np.array([x is not None for x in R])
assert mask.sum()==178
F=np.stack([x for x in R if x is not None])
for (p,span),arr in zip([(p,s) for p in pivots for s in ([.2,.3] if p==.17 else [.2,.3,.6])],F.transpose(1,0,2,3)):
 assert np.allclose(arr[:,1]-arr[:,3],arr[:,4]) and np.allclose(arr[:,2]-arr[:,3],arr[:,5])
 print('RESULT380',json.dumps(dict(p=p,span=span,means=arr.mean(axis=(0,2)).round(7).tolist(),by_species=dict(zip(length.index,arr.mean(axis=0).T.round(6).tolist())))))

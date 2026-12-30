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
db=json.loads(Path('data/381/landmarks.json').read_text())
length=length.loc[[d['taxon'] for d in db]]
mm=length.to_numpy(float)
def stations(d):
 xy=np.array(d['line'])
 t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
 v,w=t[[d['v'],d['vii']]]/t[-1]
 return [1-(v+w)/2,w-v]
traits=np.array([stations(d) for d in db])
print('TRAIT381',json.dumps(dict(zip(length.index,traits.round(5).tolist()))))
n=len(mm)
lib=ct.CDLL('./loads.so')
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
lib.body.argtypes=[ptr,ptr,ct.c_int,ct.c_int,ptr]
lib.body.restype=None
rear=traits[:,0]-traits[:,1]/2
pairs=np.stack([traits,np.column_stack([(rear+.85)/2,.85-rear])])
P=np.array([[m,p,1.,0.,.15] for pair in pairs for m,(pos,span) in zip(mm,pair) for p in (pos,1-pos)])
span=np.repeat(pairs[:,:,1].ravel(),2)[:,None]
grid=[(b,g) for b in [0,1,1.5,2,2.5,3] for g in [.025,.05,.1]]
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
 lib.body(k,P,len(P),1,o)
 s=np.arange(101)*10*r.L
 m=P[:,0,None]
 p=P[:,1,None]
 ok=(s>=p*m)&(1000*r.L-s>=(1-p)*m)
 req=np.maximum(o[:,:,0],2*o[:,:,1]/(span*m))
 def area(x):
  return np.trapezoid(x.astype(float),dx=.01,axis=1).reshape(2,n,2).mean(-1)
 return np.stack([area(ok)]+[area(ok&(req<=g*(m/10)**b)) for b,g in grid])
# Effective drag-area sensitivity. Wet mass in g per sample, no conversion to area.
D=a.d*a.L*a.b
M=a.m/(1+a.m)
# ratio of incident excursion amplitude to nominal shoot spacing
X=.05*a.prehs*np.sqrt(a.d)
drag=(D+M)*X/(1+X)
scales={'fixed':D*0+1,'orbital':(1+drag)**-.5}
R={}
with ThreadPoolExecutor(3) as ex:
 for key,v in scales.items():
  assert v.between(0,1).all()
  R[key]=list(ex.map(compute,[(.1*u,r) for u,r in zip(v,a.itertuples())]))
  print('DONE394',key,sum(x is not None for x in R[key]),flush=True)
valid=pd.DataFrame({k:[x is not None for x in r] for k,r in R.items()},index=a.index)
mask=valid.all(axis=1)
print('COVER395',mask.groupby(a.region).sum().to_dict())
F={k:np.stack([v for v,b in zip(R[k],mask) if b]) for k in R}
aa=a[mask].copy()
aa['ratio']=X[mask];aa['scale']=scales['orbital'][mask]
print('FLOW395',aa.groupby('region')[['ratio','scale','L','b','area']].median().to_json(orient='index'))
if True:
 frames=[]
 for i,sp in enumerate(length.index):
  x=a[mask].copy()
  y=V.loc[x.index,sp]
  x['seen']=y.gt(0).astype(float)
  x['share']=y/tot.replace(0,np.nan)
  x['taxon']=sp
  x['ii']=i
  x['jj']=np.arange(len(x))
  frames.append(x)
 f=pd.concat(frames,ignore_index=True)
 f=f[~f.taxon.str.startswith('Caprella ')].copy()
 rows=[]
 for target in ['seen','share']:
  z=f.dropna(subset=[target]).copy()
  y=z[target].values
  cat=pd.get_dummies(z[['taxon']],dtype=float)
  base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
  raw=np.log1p(z.area.values)
  models={'raw':[raw[:,None]]}
  blocks=[]
  for level in z.region.unique():
   hold=z.region.eq(level).values
   eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
   test=hold&z.taxon.isin(eligible).values
   train=(~hold)&z.taxon.isin(eligible).values
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
   def pred(col):
    return predict(np.column_stack([base,raw,col]),y,train,test,5)
   w['raw']=predict(np.column_stack([base,raw]),y,train,test,5)
   model={}
   def add(name,col):model.setdefault(name,[]).append(pred(col))
   def centered(col):
    means=pd.Series(col[train]).groupby(z.taxon.values[train]).mean()
    return col-z.taxon.map(means).to_numpy()
   for key in F:
    for k in range(2):
     vals=F[key][z.jj.values,:,k,z.ii.values]
     fit=np.log1p(z.area.values*vals[:,0])
     geom=fit-raw
     if key=='fixed':
      add('fit',geom)
      add('fit_center',centered(geom))
      if level=='WA' and target=='seen' and k==0:
       for sp in eligible:
        i=train&(z.taxon==sp).values;j=test&(z.taxon==sp).values
        if j.any():print('RANGE395',json.dumps([sp,int(i.sum()),int(j.sum()),*np.quantile(geom[i],[0,.5,1]),*np.quantile(geom[j],[0,.5,1]),float(((geom[j]<geom[i].min())|(geom[j]>geom[i].max())).mean())]))
     for h in range(1,len(grid)+1):
      val=np.log1p(z.area.values*vals[:,h])
      diff=val-raw
      add(key,diff)
      add(key+'_center',centered(diff))
      add(key+'_load',val-fit)
      # test-time substitution only, no refitting on held-out observations
      add(key+'_fitonly',np.where(test,geom,diff))
      add(key+'_neutral',np.where(test,diff[train].mean(),diff))
   for name,v in model.items():w[name]=np.mean(v,axis=0)
   blocks.append(w)
  w=pd.concat(blocks)
  w.to_csv('pred395_'+target+'.csv',index=False)
  e=w[['raw',*model]].sub(w.observed,axis=0).pow(2)
  loss=e.groupby([w.region,w.site]).mean()
  reg=loss.groupby(level=0).mean()
  print('STAT395',json.dumps([target,len(w),reg.to_dict('index'),reg.mean().to_dict()]))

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
P=np.array([[m,.17,1.,0.,.15] for m in mm])
blade=pd.read_csv('data/365/paired.csv')
import sys
scale=float(sys.argv[1])
def compute(r):
 u=scale*np.pi*r.prehs/r.predpd
 inp=f'{u} {r.predpd} {r.L} {r.b} {blade.thickness.median()/1000} {blade.EI.median()} 1000 2 1 .02 7 600 12\n'
 run=subprocess.run(['./motion'],input=inp.encode(),capture_output=True)
 if run.returncode==2:return None
 run.check_returncode()
 k=np.frombuffer(run.stdout,dtype=float).reshape(600,101,4)
 assert np.isfinite(k).all()
 o=np.zeros((len(mm),101,2))
 lib.body(k,P,len(mm),1,o)
 s=np.arange(101)*10*r.L
 m=mm[:,None]
 ok=(s>=.17*m)&(1000*r.L-s>=.83*m)
 req=np.maximum(o[:,:,0],o[:,:,1]/(.1*m))
 return np.array([np.trapezoid((ok&(req<=.05*(m/10)**alpha)).astype(float),dx=.01,axis=1) for alpha in range(4)])
with ThreadPoolExecutor(3) as ex: R=list(ex.map(compute,a.itertuples()))
a['valid']=[x is not None for x in R]
a[['site','region','date','area','L','b','prehs','predpd','valid']].to_csv('coverage378_'+str(scale)+'.csv')
print(a.groupby('region').valid.agg(['sum','size']),flush=True)
F=np.stack([x for x in R if x is not None])
a=a[a.valid].copy()
frames=[]
for i,sp in enumerate(length.index):
 x=a.copy()
 y=V.loc[x.index,sp]
 x['seen']=y.gt(0).astype(float)
 x['share']=y/tot.replace(0,np.nan)
 x['taxon']=sp
 x['mm']=mm[i]
 for j in range(4):x['f'+str(j)]=F[:,j,i]
 frames.append(x)
f=pd.concat(frames,ignore_index=True)
f=f.copy()
f.to_csv('panel378_'+str(scale)+'.csv',index=False)
rows=[]
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 for axis in ['site','region']:
  cat=pd.get_dummies(z[['taxon','region'] if axis=='site' else ['taxon']],dtype=float)
  base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
  raw=np.log1p(z.area.values)
  models={'none':base,'raw':np.column_stack([base,raw])}
  for j in range(4):
   frac=z['f'+str(j)].values
   models['A'+str(j)]=np.column_stack([base,np.log1p(z.area.values*frac)])
   models['plus'+str(j)]=np.column_stack([base,raw,frac])
  for level in z[axis].unique():
   test=z[axis].eq(level).values
   eligible=z.loc[(~test)&z.seen.gt(0),'taxon'].unique()
   test&=z.taxon.isin(eligible).values
   train=z[axis].ne(level).values & z.taxon.isin(eligible).values
   if not test.any():continue
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'})
   w['axis']=axis
   w['target']=target
   for name,X in models.items(): w[name]=predict(X,y,train,test,5)
   rows.append(w)
p=pd.concat(rows)
p.to_csv('pred378_'+str(scale)+'.csv',index=False)
print('RESULT378',json.dumps(dict(scale=scale,valid=len(a),sites=a.site.nunique(),regions=a.region.nunique(),lengths=f.groupby('taxon').mm.first().to_dict(),mean_fraction=f.groupby('taxon')[['f0','f1','f2','f3']].mean().round(4).values.tolist())))
for (axis,target),w in p.groupby(['axis','target']):
 for label,t in [('all',w),('other',w[~w.taxon.str.startswith('Caprella ')])]:
  loss=t[list(models)].sub(t.observed,axis=0).pow(2).groupby([t.region,t.site]).mean()
  reg=loss.groupby(level=0).mean()
  print('RESULT378',json.dumps(dict(scale=scale,axis=axis,target=target,subset=label,n=len(t),taxa=t.taxon.nunique(),sites=len(loss),wins=loss.lt(loss.raw,axis=0).sum().to_dict(),mse=reg.mean().round(9).to_dict(),by_region=reg[['raw','A0','A1','A2','plus0']].round(8).to_dict('index'))))

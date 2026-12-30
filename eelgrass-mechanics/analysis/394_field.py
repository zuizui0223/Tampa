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
scales={'fixed':D*0+1,'full':(1+D+M)**-.5,'grass':(1+D)**-.5,'algae':(1+M)**-.5,'weak':(1+.25*(D+M))**-.5,'strong':(1+4*(D+M))**-.5,'uniform':D*0+.8}
R={}
with ThreadPoolExecutor(3) as ex:
 for key,v in scales.items():
  assert v.between(0,1).all()
  R[key]=list(ex.map(compute,[(.1*u,r) for u,r in zip(v,a.itertuples())]))
  print('DONE394',key,sum(x is not None for x in R[key]),flush=True)
valid=pd.DataFrame({k:[x is not None for x in r] for k,r in R.items()},index=a.index)
assert valid.fixed.sum()==178
valid.to_csv('valid394_table.csv')
for label,keys,mask in [('original',['fixed'],valid.fixed),('main',['fixed','full'],valid.fixed&valid.full),('common',list(R),valid.all(axis=1)),('expanded',['full'],valid.full)]:
 print('COVER394',label,mask.groupby(a.region).sum().to_dict(),flush=True)
 F={k:np.stack([v for v,b in zip(R[k],mask) if b]) for k in keys}
 for v in F.values():
  assert (v[:,1:]<=v[:,:1]).all()
 aa=a.loc[mask].copy()
 if label=='main':
  for k in keys:
   aa[k+'_flow']=scales[k][mask]
   aa[k+'_access']=F[k][:,1:,:,[0,1,2,3,6,7]].mean(axis=(1,2,3))
  aa['D']=D[mask];aa['M']=M[mask]
  cols=['d','L','b','m','D','M','fixed_access','full_access','full_flow']
  print('ENV394',aa.groupby('region')[cols].median().round(5).to_json(orient='index'))
  aa.to_csv('env394_physics.csv')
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
  for key in keys:
   for k in range(2):
    vals=F[key][z.jj.values,:,k,z.ii.values]
    fit=np.log1p(z.area.values*vals[:,0])
    if key==keys[0]:models.setdefault('fit',[]).append(np.column_stack([raw,fit-raw]))
    for j in range(1,len(grid)+1):
     val=np.log1p(z.area.values*vals[:,j])
     models.setdefault(key,[]).append(np.column_stack([raw,val-raw]))
     models.setdefault(key+'_replace',[]).append(val[:,None])
     models.setdefault(key+'_load',[]).append(np.column_stack([raw,val-fit]))
  blocks=[]
  for level in z.region.unique():
   hold=z.region.eq(level).values
   eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
   test=hold&z.taxon.isin(eligible).values
   train=(~hold)&z.taxon.isin(eligible).values
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
   for name,cols in models.items():
    w[name]=np.mean([predict(np.column_stack([base,col]),y,train,test,5) for col in cols],axis=0)
   blocks.append(w)
  w=pd.concat(blocks)
  w.to_csv(f'pred394_{label}_{target}.csv',index=False)
  e=w[list(models)].sub(w.observed,axis=0).pow(2)
  loss=e.groupby([w.region,w.site]).mean()
  reg=loss.groupby(level=0).mean()
  if label=='original':
   old=next(t for t in json.loads(Path('results/field393.json').read_text())['records'] if t['axis']=='region' and t['target']==target and t['group']=='six')
   for r in reg.index:
    for new,prev in [('raw','raw'),('fixed','add_ensemble'),('fit','control'),('fixed_replace','ensemble')]:
     assert abs(reg.loc[r,new]-old['regions'][r][prev])<1e-7
  print('STAT394',json.dumps([label,target,len(w),len(loss),reg.to_dict('index'),reg.mean().to_dict(),(loss.lt(loss.raw,axis=0)).sum().to_dict()]),flush=True)
  if label=='main':
   wa=w[w.region=='WA']
   for g in ['site','taxon']:
    t=e.loc[wa.index].groupby([wa.site,wa.taxon]).mean().groupby(level=g).mean()
    print('WA394',json.dumps([target,g,t.to_dict('index')]))
   print('BIAS394',json.dumps([target,wa.groupby(['site','taxon'])[['observed','raw','fit','fixed','full','full_load']].mean().groupby(level=1).mean().to_dict('index')]))

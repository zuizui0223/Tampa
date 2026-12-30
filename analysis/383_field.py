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
from scipy.stats import fisher_exact
btab=pd.read_csv('data/383/gibraltar.csv')
assert (btab.iloc[:,2:].sum(axis=1)==100).all()
for subset in [btab,btab[btab.taxon.str.startswith('Caprella ')]]:
 tab=pd.crosstab(subset.exposure=='high',subset.parallel>50)
 print('OBS383',json.dumps([len(subset),tab.values.tolist(),fisher_exact(tab).pvalue]))
names=['rear','front75','front85','front95','rear45','rear90']
params=[];spans=[]
for m,(p,h) in zip(mm,traits):
 rear=p-h/2
 for scenario in names:
  front=float(scenario[-2:])/100 if scenario.startswith('front') else None
  angle=np.deg2rad({'rear45':45,'rear90':90}.get(scenario,0))
  q,s=((rear+front)/2,front-rear) if front else (p,h)
  assert 0<q<1 and s>0
  for pos in (q,1-q):
   for sign in (-1,1):
    params.append([m,pos,np.cos(angle),sign*np.sin(angle),.15])
    spans.append(s)
P=np.array(params)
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
 span=np.array(spans)[:,None]
 # Equal footprint convention across angles for comparison, not projected area
 ok=(s>=p*m)&(1000*r.L-s>=(1-p)*m)
 g=.05*m/10
 def integ(x):
  return np.trapezoid(x.astype(float),dx=.01,axis=1).reshape(n,len(names),4).mean(-1)
 force=o[:,:,0]/g
 moment=o[:,:,1]/(.5*span*g*m)
 def demand(x):
  return np.mean(x,axis=1).reshape(n,len(names),4).mean(-1)
 return np.stack([integ(ok),integ(ok&(force<=1)&(moment<=1)),integ(ok&(force<=1)),integ(ok&(moment<=1)),demand(moment),demand(force),integ(ok&(force<=1)&(moment<=.5))])
with ThreadPoolExecutor(3) as ex:R=list(ex.map(compute,[(.1,r) for r in a.itertuples()]))
mask=np.array([x is not None for x in R])
assert mask.sum()==178
sim=np.stack([v for v in R if v is not None])
for i in [4,5]:
 print('MECH383',json.dumps([length.index[i],dict(zip(names,sim[:,:,i,:].mean(0).T.round(7).tolist()))]))
print('OCC383',json.dumps(V.loc[a.index[mask],length.index[4:6]].gt(0).groupby(a.loc[mask,'region']).sum().to_dict()))
f=[]
for i,sp in enumerate(length.index):
 x=a[mask].copy()
 y=V.loc[x.index,sp]
 x['seen']=y.gt(0).astype(float)
 x['share']=y/tot.replace(0,np.nan)
 x['taxon']=sp
 x['raw']=1.
 x['rear']=sim[:,1,i,0]
 for j in [1,2,3]:
  x[names[j]]=sim[:,1,i,j] if i==5 else x.rear
 x['both_species']=sim[:,1,i,2] if i in [4,5] else x.rear
 f.append(x)
f=pd.concat(f,ignore_index=True)
cols=['raw','rear','front75','front85','front95','both_species']
rows=[]
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 for axis in ['site','region']:
  cat=pd.get_dummies(z[['taxon','region'] if axis=='site' else ['taxon']],dtype=float)
  base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
  blocks=[]
  for level in z[axis].unique():
   test=z[axis].eq(level).values
   eligible=z.loc[(~test)&z.seen.gt(0),'taxon'].unique()
   test&=z.taxon.isin(eligible).values
   train=z[axis].ne(level).values & z.taxon.isin(eligible).values
   if not test.any():continue
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'})
   for name in cols:w[name]=predict(np.column_stack([base,np.log1p(z.area*z[name])]),y,train,test,5)
   blocks.append(w)
  w=pd.concat(blocks)
  rows.append(w.assign(axis=axis,target=target))
  for group,t in [('all',w),('penantis',w[w.taxon=='Caprella penantis'])]:
   if t.empty:continue
   loss=t[cols].sub(t.observed,axis=0).pow(2).groupby([t.region,t.site]).mean()
   reg=loss.groupby(level=0).mean()
   print('CV383',json.dumps(dict(axis=axis,target=target,group=group,n=len(t),positive=int(t.observed.gt(0).sum()),mse=reg.mean().round(10).to_dict(),regions=reg.round(10).to_dict('index'))))
pd.concat(rows).to_csv('pred383.csv',index=False)

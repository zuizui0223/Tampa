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
print('TRAIT382',json.dumps(dict(zip(length.index,traits.round(5).tolist()))))
n=len(mm)
lib=ct.CDLL('./loads.so')
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
lib.body.argtypes=[ptr,ptr,ct.c_int,ct.c_int,ptr]
lib.body.restype=None
shifts=[(0,0),(-.03,-.03),(.03,.03),(-.03,.03),(.03,-.03)]
pairs=np.vstack([traits+[(l+r)/2,r-l] for l,r in shifts])
assert (pairs[:,1]>0).all()
P=np.array([[m,p,1.,0.,.15] for m in mm for pos,span in pairs for p in (pos,1-pos)])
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
 span=np.tile(np.repeat(pairs[:,1],2),n)[:,None]
 ok=(s>=p*m)&(1000*r.L-s>=(1-p)*m)
 g=.05*m/10
 force=o[:,:,0]<=g
 moment=o[:,:,1]<=g*span*m/2
 def integrate(f):
  return np.trapezoid(f.astype(float),dx=.01,axis=1).reshape(n,len(pairs),2)
 return np.stack([integrate(ok),integrate(ok&force&moment),integrate(ok&force),integrate(ok&moment)])
with ThreadPoolExecutor(3) as ex:R=list(ex.map(compute,[(.1,r) for r in a.itertuples()]))
mask=np.array([x is not None for x in R])
assert mask.sum()==178
sim=np.stack([v for v in R if v is not None])
table=sim.mean(axis=-1)
i=np.arange(n)
diag=table[:,:,i,i]
assert diag.shape==(178,4,n)
def analyse(c,mask,label):
 i=np.arange(n)
 names=['geometry','both','toward_tail','toward_head','wider','narrower']
 F=np.stack([diag[:,0]]+[table[:,1,i,i+j*n] for j in range(5)],axis=1)
 use=np.arange(n) if label=='all' else np.where(~length.index.str.startswith('Caprella '))[0]
 print('AREA382',json.dumps({sp:(table[:,0,j,j+np.arange(5)*n]-F[:,1:,j]).mean(0).round(6).tolist() for j,sp in enumerate(length.index)})) if label=='all' else None
 frames=[]
 for i,sp in enumerate(length.index):
  if i not in use:continue
  x=a[mask].copy()
  y=V.loc[x.index,sp]
  x['seen']=y.gt(0).astype(float)
  x['share']=y/tot.replace(0,np.nan)
  x['taxon']=sp
  x['ii']=i
  x['jj']=np.arange(len(x))
  frames.append(x)
 f=pd.concat(frames,ignore_index=True)
 rows=[]
 for target in ['seen','share']:
  z=f.dropna(subset=[target]).copy()
  y=z[target].values
  for axis in ['site','region']:
   cat=pd.get_dummies(z[['taxon','region'] if axis=='site' else ['taxon']],dtype=float)
   base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
   area=z.area.values
   models={'raw':np.log1p(area)}
   for j,name in enumerate(names):models[name]=np.log1p(area*F[z.jj.values,j,z.ii.values])
   if label=='other' and axis=='region':
    rng=np.random.default_rng(382)
    for h in range(199):
     order=np.arange(n);order[use]=rng.permutation(use)
     models['perm'+str(h)]=np.log1p(area*table[z.jj.values,1,z.ii.values,order[z.ii.values]])
   blocks=[]
   for level in z[axis].unique():
    test=z[axis].eq(level).values
    eligible=z.loc[(~test)&z.seen.gt(0),'taxon'].unique()
    test&=z.taxon.isin(eligible).values
    train=z[axis].ne(level).values & z.taxon.isin(eligible).values
    if not test.any():continue
    w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'})
    pred=pd.DataFrame({name:predict(np.column_stack([base,col]),y,train,test,5) for name,col in models.items()},index=w.index)
    w=pd.concat([w,pred],axis=1)
    rows.append(w[['site','region','taxon','id','observed','raw']+names].assign(axis=axis,target=target))
    blocks.append(w)
   w=pd.concat(blocks)
   del blocks
   for group,t in [(label,w)]:
    loss=t[list(models)].sub(t.observed,axis=0).pow(2).groupby([t.region,t.site]).mean()
    reg=loss.groupby(level=0).mean()
    avg=reg.mean()
    rand=avg.filter(regex='^perm')
    rec=dict(panel=label,c=c,transects=int(mask.sum()),axis=axis,target=target,group=group,n=len(t),sites=len(loss),taxa=t.taxon.nunique(),mse=avg[['raw']+names].round(10).to_dict(),regions=reg[['raw','geometry','both']].round(9).to_dict('index'),wins=int((loss.both<loss.geometry).sum()))
    if len(rand):rec.update(permutation_p=float((1+(rand<=avg.both).sum())/200),null_median=float(rand.median()))
    print('RESULT382',json.dumps(rec),flush=True)
 pd.concat(rows).to_csv(f'pred382_{label}{c}.csv',index=False)
analyse(.1,mask,'all')
analyse(.1,mask,'other')

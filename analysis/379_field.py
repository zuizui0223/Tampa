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
def compute(args):
 scale,r=args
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
 g=.05*m/10
 force=o[:,:,0]<=g
 moment=o[:,:,1]<=g*.1*m
 filters=[ok,ok&force,ok&moment,ok&(req<=g),ok&(req<=g*m/10)]
 assert np.array_equal(filters[3],ok&force&moment)
 return np.array([np.trapezoid(x.astype(float),dx=.01,axis=1) for x in filters])
scales=[.1,.25]
with ThreadPoolExecutor(3) as ex:
 sims={c:list(ex.map(compute,[(c,r) for r in a.itertuples()])) for c in scales}
good={c:np.array([v is not None for v in vals]) for c,vals in sims.items()}
common=good[.1]&good[.25]
print('support',common.sum(),a[common].groupby('region').size())
def analyse(c,mask,label):
 F=np.stack([x for x,keep in zip(sims[c],mask) if keep])
 names=['geometry','force','moment','both','square']
 assert np.all(F[:,3]<=F[:,1]) and np.all(F[:,3]<=F[:,2])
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
   if label=='full' and axis=='region':
    rng=np.random.default_rng(379)
    for h in range(199):
     order=rng.permutation(len(mm))
     models['perm'+str(h)]=np.log1p(area*F[z.jj.values,3,order[z.ii.values]])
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
   for group,t in [('all',w),('other',w[~w.taxon.str.startswith('Caprella ')])]:
    loss=t[list(models)].sub(t.observed,axis=0).pow(2).groupby([t.region,t.site]).mean()
    reg=loss.groupby(level=0).mean()
    avg=reg.mean()
    rand=avg.filter(regex='^perm')
    rec=dict(panel=label,c=c,transects=int(mask.sum()),axis=axis,target=target,group=group,n=len(t),sites=len(loss),taxa=t.taxon.nunique(),mse=avg[['raw']+names].round(10).to_dict(),regions=reg[['raw','geometry','both']].round(9).to_dict('index'),wins=int((loss.both<loss.geometry).sum()))
    if len(rand):rec.update(permutation_p=float((1+(rand<=avg.both).sum())/200),null_median=float(rand.median()))
    print('RESULT379',json.dumps(rec),flush=True)
 pd.concat(rows).to_csv(f'pred379_{label}{c}.csv',index=False)
analyse(.1,good[.1],'full')
for c in scales:analyse(c,common,'matched')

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
with ThreadPoolExecutor(3) as ex:R=list(ex.map(compute,[(.1,r) for r in a.itertuples()]))
mask=np.array([x is not None for x in R])
assert mask.sum()==178
F=np.stack([v for v in R if v is not None])
assert (F[:,1:]<=F[:,:1]).all()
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
  for axis in ['site','region']:
   cat=pd.get_dummies(z[['taxon','region'] if axis=='site' else ['taxon']],dtype=float)
   base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
   area=z.area.values
   raw=np.log1p(area)
   models={'raw':raw[:,None]}
   for k,posture in enumerate(['rear','front']):
    vals=F[z.jj.values,:,k,z.ii.values]
    models[posture+'_fit']=np.log1p(area*vals[:,0])[:,None]
    models[posture+'control']=np.column_stack([raw,np.log1p(area*vals[:,0])-raw])
    for j,(b,g) in enumerate(grid,1):
     val=np.log1p(area*vals[:,j])
     key=f'{posture}_{b}_{g}'
     models[key]=val[:,None]
     models['add_'+key]=np.column_stack([raw,val-raw])
   blocks=[]
   for level in z[axis].unique():
    test=z[axis].eq(level).values
    eligible=z.loc[(~test)&z.seen.gt(0),'taxon'].unique()
    test&=z.taxon.isin(eligible).values
    train=z[axis].ne(level).values & z.taxon.isin(eligible).values
    if not test.any():continue
    w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'})
    pred=pd.DataFrame({name:predict(np.column_stack([base,col]),y,train,test,5) for name,col in models.items()},index=w.index)
    for pref in ['','add_']:
     cols=[c for c in models if c.startswith('add_')==bool(pref) and c!='raw' and not c.endswith(('_fit','control'))]
     assert len(cols)==36
     pred[pref+'ensemble']=pred[cols].mean(axis=1)
    pred['control']=(pred.rearcontrol+pred.frontcontrol)/2
    blocks.append(pd.concat([w,pred],axis=1))
   w=pd.concat(blocks)
   rows.append(w.assign(axis=axis,target=target))
   for group,t in [('six',w)]+list(w.groupby('taxon')):
    cols=['raw','control','ensemble','add_ensemble']
    loss=t[pred.columns].sub(t.observed,axis=0).pow(2).groupby([t.region,t.site]).mean()
    reg=loss.groupby(level=0).mean()
    avg=reg.mean()
    scenarios=avg.filter(regex='^add_(front|rear)_')
    assert len(scenarios)==36
    rec=dict(axis=axis,target=target,group=group,n=len(t),sites=len(loss),mse=avg[cols].to_dict(),regions=reg[cols].to_dict('index'),wins=int((loss.add_ensemble<loss.control).sum()),scenario_wins=int((scenarios<avg.control).sum()))
    print('FIELD393',json.dumps(rec),flush=True)
 pd.concat(rows).to_csv('pred393_field.csv',index=False)

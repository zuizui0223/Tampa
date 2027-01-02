from pathlib import Path
import numpy as np,pandas as pd,requests,io,gzip,concurrent.futures as cf
p=Path('inputs');out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
e=pd.read_csv(next(p.glob('*epifaunal*')),encoding_errors='replace')
m=pd.read_csv(next(p.glob('*macroph*')),encoding_errors='replace')
key=['location','date','replicate','sample.id']
m['sample.id']=m['sample.id'].str.replace('[a-zA-Z]$','',regex=True)
m['replicate']=m['location.replicate']
m=m.pivot_table(index=key,columns='species.name.revised',values='difference',aggfunc='sum').reset_index()
e['N']=e.iloc[:,8:16].apply(pd.to_numeric,errors='coerce').sum(axis=1,min_count=1)
e['sample.id']=e['sample.id'].str.replace(' ','',regex=False)
e=e.merge(m[key+['Zostera marina','epiphytes']],on=key,validate='m:1')
amph='Ampithoe|Caprella|Paracaprella|Gammarus|Elasmopus|Cymadusa|Microprotopus|Erichthonius|Dulichiella|Ampelisca|Corophium|Lysianopsis|Batea|unknown amphipod|unknown caprellid'
a=e[e['species.name.revised'].str.match(amph,na=False)]

log('data',e.groupby('location').agg({'date':'first','sample.id':'nunique','Zostera marina':'median'}).round(3).to_dict('index'))
log('coord',pd.read_csv(next(p.glob('*coordinates*'))).to_numpy().tolist())
log('mass',m['Zostera marina'].describe().to_dict())
log('notes',e.notes.value_counts().head(15).to_dict())
log('meta',repr(next(p.glob('*metadata*')).read_text(errors='ignore')[0:2300]))
f=pd.read_csv('panel475.csv');log('training',f[['area','prehs','predpd','d']].describe().to_dict(),f.groupby('taxon')[['seen','share']].mean().to_dict())
def wave(id):
 try:
  r=requests.get(f'https://www.ndbc.noaa.gov/data/historical/stdmet/{id}h2018.txt.gz',timeout=25);r.raise_for_status()
  x=pd.read_csv(io.BytesIO(gzip.decompress(r.content)),sep=r'\s+',skiprows=[1])
  x=x[x.MM.isin([5,6,7,8])&(x.WVHT<90)&(x.DPD<90)&(x.DPD>0)]
  log('wave',id,len(x),x.WVHT.median(),x.DPD.median())
  if len(x):x.to_csv(out/f'{id}.csv',index=False)
 except Exception as e:log(id,str(e)[:70])
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(wave,[44072,44058,44064,44062,44042,44063,44041,44099,44014,44009,44087,44088]))
import ctypes as ct,json,sys
from concurrent.futures import ThreadPoolExecutor
from scipy.optimize import minimize
from scipy.special import expit
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
load=Path('analysis/sim405.py').read_text()
exec(load[load.index('fn='):load.index('mot=')])
db=json.loads(Path('data/381/landmarks.json').read_text())

def stations(d):
 xy=np.array(d['line'])
 t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
 v,w=t[[d['v'],d['vii']]]/t[-1]
 return [1-(v+w)/2,w-v]

sp='Ampithoe valida'
mm=float(pd.read_csv('results/amphipods356.csv',index_col=0).loc[sp,'length_mm'])
pos,width=stations(next(x for x in db if x['taxon']==sp))
rear=pos-width/2
params=np.array([[mm,p,1.,0.,.15] for q in (pos,(rear+.85)/2) for p in (q,1-q)])
lever=np.repeat([width,.85-rear],2)[:,None]
pivot=params[:,1,None];m0=params[:,0,None]
grid=[(b,g) for b in [0,1,1.5,2,2.5,3] for g in [.025,.05,.1]]
strength=np.stack([g*(m0/10)**alpha for alpha,g in grid])
blade=pd.read_csv('data/365/paired.csv')
ei=blade.EI.median();thick=blade.thickness.median()/1000
def run(task):
 l,w,u,t=task;base=[u,t,l,w,thick,ei]
 s=np.arange(101)*l*10
 feasible=(s>=pivot*m0)&(l*1000-s>=(1-pivot)*m0)
 def integrate(x):
  return np.trapezoid(x.astype(float),dx=.01,axis=-1).reshape(-1,2,1,2).mean(-1)
 G=integrate(feasible)
 def solve(N,cycles,modes,save):
  stats=np.zeros(5)
  o=np.zeros((save,len(params),101,2))
  status=fn(*base,modes,N,cycles,save,1,params,len(params),o,stats)
  if status or not np.isfinite(o).all() or not np.isfinite(stats).all() or stats[0]<-1.1e-9 or stats[4]>.35:
   return None
  req=np.maximum(o[:,:,:,0],2*o[:,:,:,1]/(lever*m0))
  ret=np.stack([integrate((x<=strength)&feasible)/G for x in req])
  return ret,stats
 N=600;res=solve(N,12,7,3)
 while res is None and N<4800:
  N*=2;res=solve(N,12,7,3)
 assert res is not None,task
 ret,stats=res

 return ret.mean(0)[:,:,0],G[0,:,0],stats
def predict(y,A,B):
 a=A.mean(0);s=np.maximum(A.std(0),1.e-8)
 def norm(X):return np.column_stack([np.ones(len(X)),(X.clip(A.min(0),A.max(0))-a)/s])
 Z=norm(A);pen=np.full(Z.shape[1],5.);pen[0]=.001
 def loss(t):
  v=Z@t
  return np.sum(np.logaddexp(0,v)-y*v)+.5*t@(pen*t),Z.T@(expit(v)-y)+pen*t
 fit=minimize(loss,np.zeros(len(pen)),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'maxiter':500})
 assert fit.success
 return expit(norm(B)@fit.x)

f=pd.read_csv('panel475.csv').query('taxon==@sp').copy()
assert len(f)==178
url='https://raw.githubusercontent.com/lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_transect_survey_metrics.csv'
b=pd.read_csv(url)
b['id']=b.Region+'.'+b.SiteCode+'.'+b.TidalHeight+b.Transect.astype(str)+'.'+b.Year.astype(str)
L=b.set_index('id').loc[f.id,'LongestBladeLengthMean'].values[:,None,None]
x=L*.01*np.arange(101)
geo=np.trapezoid(((x>=pivot*m0)&(L-x>=(1-pivot)*m0)).astype(float),dx=.01,axis=2).reshape(len(f),2,2).mean(-1)
A=f.area.values[:,None];H=f.filter(regex='^a_').values
E=H+np.tile(np.log1p(A*geo),(1,18))
assert E.min()>-1e-6
q=e.groupby(key)['Zostera marina'].first().rename('mass').to_frame()
q['num']=a[a['species.name.revised']==sp].groupby(key).N.sum().reindex(q.index,fill_value=0)
q['den']=a.groupby(key).N.sum().reindex(q.index,fill_value=0)
q['seen']=(q.num>0).astype(float);q['share']=q.num/q.den.replace(0,np.nan)
q=q[q.mass.gt(0)].reset_index()
coord=pd.read_csv(next(p.glob('*coordinates*'))).set_index('TransectID')
waves={}
for id,lat,lon in [(44072,37.201,-76.266),(44058,37.567,-76.257),(44064,36.998,-76.087),(44042,38.033,-76.335),(44099,36.915,-75.722)]:
 w=pd.read_csv(f'waves/{id}.csv')
 w.index=pd.to_datetime(dict(year=2018,month=w.MM,day=w.DD,hour=w.hh))
 waves[id]=(lat,lon,w[['WVHT','DPD']].groupby(level=0).mean())
tasks=[];info=[]
geoms=[(.33,.0029,560),(.51,.0041,390),(.34,.0026,150)]
for loc,sub in q.groupby('location'):
 assert sub.date.nunique()==1,loc
 time=pd.to_datetime(sub.date.iloc[0],format='%m/%d/%y')
 la,lo=coord.loc[loc].values[-2:]
 options=[]
 for id,(lat,lon,w) in waves.items():
  if (id==44099)!=(loc in ['South Bay','Cobb Bay','Goose Island']):continue
  z=w.reindex(pd.date_range(time-pd.Timedelta(days=7),periods=168,freq='h')).dropna()
  if len(z)>=140:options.append((111*np.hypot(la-lat,.8*(lo-lon)),id,z))
 if not options:log('missing',loc);continue
 dist,id,z=min(options);hs,per=z.tail(140).values.T
 info.append([loc,id,dist,len(z),hs.mean(),per.mean()])
 for l,b,d in geoms:
  X=.05*hs*np.sqrt(d)
  u=.1*np.pi*hs/per/(1+d*b*l*X/(1+X))**.5
  for inds in np.split(u.argsort(),[70,126,138]):
   k=inds[np.argmin(abs(u[inds]-np.median(u[inds])))]
   tasks.append((l,b,u[k],per[k]))
log('stations',info)
with ThreadPoolExecutor(3) as pool:res=list(pool.map(run,tasks))
R,G,stats=map(np.stack,zip(*res))
log('solves',len(R),sum(stats[:,3]>0),sum(stats[:,2]>=.01))
R=R.reshape(len(info),3,4,18,2)
hold=np.prod(R**np.array([70,56,12,2])[:,None,None],axis=2)
G=G.reshape(len(info),3,4,2)[:,:,0]
sites=pd.DataFrame(info,columns=['location','buoy','km','hours','hs','period'])
q=q.merge(sites,on='location',validate='m:1')
log('panel',len(q),q.location.nunique(),q.seen.sum(),q.num.sum(),q.den.sum(),q.share.count(),q.groupby('location').num.sum().to_dict())
pred=[]
for j,(l,b,d) in enumerate(geoms):
 ix=pd.Index(sites.location).get_indexer(q.location)
 for label,fac in [('fixed',np.ones(len(q))),('mass',q.mass.values/q.mass.median())]:
  area=(l*b*1e4*fac)[:,None]
  feasible=np.tile(area*G[ix,j],(1,18))
  eff=np.log1p(feasible*hold[ix,j].reshape(len(q),36))
  h=eff-np.log1p(feasible)
  for target in ['seen','share']:
   sel=f[target].notna().values;y=f[target].values[sel]
   raw=np.log1p(A[sel]);test=np.log1p(area)
   P=np.column_stack([np.full(len(q),y.mean()),predict(y,raw,test),
     np.mean([predict(y,E[sel,k:k+1],eff[:,k:k+1]) for k in range(36)],0),
     np.mean([predict(y,np.c_[raw,H[sel,k]],np.c_[test,h[:,k]]) for k in range(36)],0)])
   v=q.copy();v[['null','ordinary','effective','added']]=P;v['geometry']=j;v['proxy']=label;v['target']=target;pred.append(v)
   loss=pd.DataFrame((P-q[target].values[:,None])**2).groupby(q.location).mean()
   avg=loss.mean()
   log('score',j,label,target,avg.round(7).tolist(),(100*(1-avg/avg[1])).round(3).tolist(),(loss[3]<loss[1]).sum())
pd.concat(pred).to_csv(out/'predictions.csv',index=False)

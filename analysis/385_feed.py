from pathlib import Path
import numpy as np,pandas as pd,ctypes as ct,json,itertools,subprocess
from scipy.stats import rankdata
from concurrent.futures import ThreadPoolExecutor
d=pd.read_csv('data/383/gibraltar.csv').merge(pd.read_csv('data/385/feeding.csv'),validate='1:1')
assert len(d)==8
d['scrape']=d.scrape_bent+d.scrape_straight
d['alg_dia']=d.algae+d.diatom
print('DIET385',json.dumps(dict(N=int(d.N.sum()),nonempty=int(d.nonempty.sum()),means=d.groupby(d.parallel>50)[['scrape','alg_dia','detritus','copepod']].mean().to_dict())))
for z in [d,d[d.taxon.str.startswith('Caprella ')]]:
 perm=np.array(list(itertools.permutations(range(len(z)))))
 def rank(x):
  y=rankdata(x);return (y-y.mean())/np.linalg.norm(y-y.mean())
 for col in ['alg_dia','detritus','copepod']:
  a=rank(z.scrape);b=rank(z[col]);r=a@b
  print('TEST385',json.dumps([len(z),col,r,float((abs(a[perm]@b)>=abs(r)-1e-10).mean())]))
db=json.loads(Path('data/381/landmarks.json').read_text())[4:6]
assert db[1]['taxon']=='Caprella penantis'
mm=np.array([30.,13.])
def stations(d):
 xy=np.array(d['line'])
 t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
 v,w=t[[d['v'],d['vii']]]/t[-1]
 return [1-(v+w)/2,w-v]
traits=np.array([stations(d) for d in db])
n=len(mm)
lib=ct.CDLL('./loads.so')
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
lib.body.argtypes=[ptr,ptr,ct.c_int,ct.c_int,ptr]
lib.body.restype=None
blade=pd.read_csv('data/365/paired.csv')
params=[];spans=[]
# rear upright, 45 deg, rear parallel and front parallel
for m,(p,h) in zip(mm,traits):
 rear=p-h/2
 for q,s,deg in [(p,h,90),(p,h,45),(p,h,0),((rear+.85)/2,.85-rear,0)]:
  for pos in (q,1-q):
   for ang in np.deg2rad([deg,-deg]):
    params.append([m,pos,np.cos(ang),np.sin(ang),.15])
    spans.append(s)
P=np.array(params)
m=P[:,0,None]
p=P[:,1,None]
s=np.arange(101)*1.5
fit=(s>=p*m)&(150-s>=(1-p)*m)
span=np.array(spans)[:,None]
def calc(job):
 key,u,t=job
 b=blade.iloc[key]
 data=f'{u} {t} .15 {b.width/1000} {b.thickness/1000} {b.EI} 1000 2 1 .02 7 600 12\n'
 run=subprocess.run(['./motion'],input=data.encode(),capture_output=True)
 if run.returncode==2:return []
 run.check_returncode()
 k=np.frombuffer(run.stdout,dtype=float).reshape(600,101,4)
 assert np.isfinite(k).all()
 o=np.zeros((len(P),101,2))
 lib.body(k,P,len(P),1,o)
 # Gross exchange at support, not net food intake
 speed=np.hypot(k[:,:,0],k[:,:,1]).mean(0)
 def avg(x):return np.trapezoid(x.astype(float),dx=.01,axis=1).reshape(2,4,4).mean(-1)
 rows=[]
 for grip in [.025,.05,.1]:
  g=grip*m/10
  ok=fit&(o[:,:,0]<=g)&(o[:,:,1]<=g*span*m/2)
  A=avg(ok);J=avg(ok*speed)
  for i in range(2):
   rows.append([key,b.plant,b.EI,u,t,mm[i],grip,*A[i],*J[i],avg(fit*speed)[i,0]])
 return rows
U=[.025,.05,.075,.1,.15,.2]
jobs=list(itertools.product(range(len(blade)),U,[1.1,2.]))
with ThreadPoolExecutor(3) as pool:rows=[r for block in pool.map(calc,jobs) for r in block]
a=pd.DataFrame(rows,columns='key plant EI U T mm grip up tilt rear front Jup Jtilt Jrear Jfront free'.split())
a.to_csv('runs385.csv',index=False)
print('COVER385',json.dumps([len(jobs),len(a)//6,a[a.mm.eq(13)&a.grip.eq(.05)].groupby('T').U.value_counts().to_string()]))
for t in [1.1,2.]:
 for mm0 in [13,30]:
  for grip in [.025,.05,.1]:
   x=a[(a['T']==t)&(a.mm==mm0)&(a.grip==grip)]
   for lo,hi in zip(U,U[1:]):
    y=x[x.U.isin([lo,hi])]
    y=y[y.groupby('key').U.transform('size')==2]
    if y.empty:continue
    r=y.groupby(['plant','U'])[['up','front','Jup','Jtilt','free','Jfront']].mean().groupby(level=1).mean()
    v=y.pivot(index='key',columns='U',values='Jup')
    result=dict(T=t,mm=mm0,g=grip,u=[lo,hi],leaves=len(v),plants=y.plant.nunique(),fall=int((v[hi]<v[lo]).sum()),**r.round(7).to_dict('list'))
    print('PAIR385',json.dumps(result))
# Full triplets avoid a change of support on opposite sides of a peak
for t in [1.1,2.]:
 for mm0 in [13,30]:
  for grip in [.025,.05,.1]:
   x=a[(a['T']==t)&(a.mm==mm0)&(a.grip==grip)]
   for us in zip(U,U[1:],U[2:]):
    y=x[x.U.isin(us)]
    y=y[y.groupby('key').U.transform('size')==3]
    if y.empty:continue
    r=y.groupby(['plant','U'])[['up','front','Jup','Jtilt','free','Jfront']].mean().groupby(level=1).mean()
    v=y.groupby(['plant','U']).Jup.mean().unstack()
    peak=(v[us[1]]>v[us[0]])&(v[us[1]]>v[us[2]])
    print('TRI385',json.dumps(dict(T=t,mm=mm0,g=grip,u=us,leaves=y.key.nunique(),plants=len(v),peak=int(peak.sum()),**r.round(7).to_dict('list'))))

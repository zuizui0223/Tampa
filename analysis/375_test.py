import pandas as pd,numpy as np,subprocess,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
waves=[(.05,2),(.101,2),(.154,2),(.206,2),(.089,1.4),(.167,1.4),(.066,1.1),(.128,1.1)]
z=pd.read_csv('data/365/paired.csv')
cases=pd.DataFrame([[i,u,t,.15,r.width/1000,r.thickness/1000,r.EI,1000] for i,r in z.iterrows() for u,t in waves],columns='key U T L b d EI rho'.split())
assert len(cases)==688
def batch(a):
 data=''.join(' '.join(map(str,row))+'\n' for row in a)
 return np.fromstring(subprocess.check_output(['./beam375'],input=data.encode()).decode(),sep=' ').reshape(len(a),615)
def calc(c,m,N):
 args=[list(row)+[2,1,.02,m,N,12] for row in c.values[:,1:]]
 with ThreadPoolExecutor(4) as pool:
  A=np.vstack(list(pool.map(batch,np.array_split(np.array(args,dtype=object),16))))
 ok=(A[:,0]>0)&(A[:,1]<np.pi/2)&(A[:,2]<.01)&np.isfinite(A).all(axis=1)
 P=A[:,9:].reshape(-1,6,101)
 assert np.allclose(P[ok,0][:,[25,50,100]],A[ok,3:6]*5*c.U.values[ok,None]**2,atol=1e-8)
 return ok,P
for m,N in [(5,300),(7,600)]:
 valid,P=calc(cases,m,N)
 print(m,valid.sum(),flush=True)
 np.savez_compressed('profiles%d.npz'%m,valid=valid,P=P)
names=['drag','mg3','mg15','mg45','rms15','fourth15']
a,b=[np.load('profiles%d.npz'%m) for m in [5,7]]
ok=a['valid']&b['valid']
assert ok.sum()==296
C=cases[ok].copy()
C['plant']=z.plant.values[C.key]
C['Ca']=1000*C.b*C.U**2*C.L**3/C.EI
C['excursion']=2*np.pi*C.L/(C.U*C['T'])
C['period0']=2*np.pi*C.L**2/1.875104**2*np.sqrt((1000*C.b*C.d+1000*np.pi*C.b**2/4)/C.EI)
C['Tratio']=C['T']/C.period0
R={'n':len(C),'plants':int(C.plant.nunique())}
def interval(x):return np.percentile(x,[10,50,90]).tolist()
def zone(v):
 i=int(v.argmin())
 L=R=i
 while L and v[L-1]<=1.1*v[i]:L-=1
 while R<100 and v[R+1]<=1.1*v[i]:R+=1
 return L,R
for j,key in enumerate(names):
 x,y=a['P'][ok,j],b['P'][ok,j]
 pos=y.argmin(1)
 low,high=np.array([zone(v) for v in y]).T
 C[key]=pos
 C[key+'_min']=y.min(1)
 C[key+'_lo']=low
 C[key+'_hi']=high
 C[key+'_50']=y[:,50]
 C[key+'_tip']=y[:,100]
 R[key]=dict(position=interval(pos),lo=interval(low),hi=interval(high),width=interval(high-low),resolution=interval(abs(x.argmin(1)-pos)),within5=int((abs(x.argmin(1)-pos)<=5).sum()),center10=int(((low<=50)&(high>=50)).sum()),better50=interval(1-y.min(1)/y[:,50]),tip=interval(1-y.min(1)/y[:,100]),plant_medians=interval(C.groupby('plant')[key].median()))
 if j<4:
  R[key]['exceed']={str(t):[int((v>t).sum()) for v in [y[:,25],y[:,50],y[:,100],y.min(1)]] for t in [.025,.05,.1]}
R['waves']={str(u):[len(h),*[float(h[k].median()) for k in names]] for u,h in C.groupby('U')}
R['contrasts']={}
for u,v in [(.05,.101),(.05,.206),(.089,.167),(.066,.128)]:
 x,y=[C[C.U==w].set_index('key')[names] for w in [u,v]]
 diff=(y-x).dropna()
 R['contrasts'][str(v)]=[len(diff),*diff.median().tolist()]
for key in ['mg15','fourth15']:
 R[key]['shift_from_drag']=interval(C[key]-C.drag)
 R[key]['at_drag_min']=interval(1-C[key+'_min']/b['P'][ok,names.index(key)][np.arange(len(C)),C.drag])
R['profile']={key:np.median(b['P'][ok,j]/b['P'][ok,j].min(1)[:,None],axis=0).round(5).tolist() for j,key in enumerate(names)}
C.to_csv('positions375.csv',index=False)
Path('summary375.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
for key,value in R.items():print('REPORT375',key,json.dumps(value,allow_nan=False))

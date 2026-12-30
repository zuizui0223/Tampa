from pathlib import Path
import numpy as np,pandas as pd,ctypes as ct,json
src=Path('analysis/388_spatial.py').read_text()
exec(src.split('for i,r in keys.iterrows():')[0])
L=np.arange(3,41,dtype=float)
# Tail-to-front support positions; parallel, total grip unchanged.
postures={}
for name,(q,h) in zip(['cal','pen'],traits):
 rear=q-h/2
 postures[name]=((rear+.85)/2,.85-rear)
postures.update(mid=(.5,.8),shift=(.35,.6),centre60=(.5,.6),centre20=(.5,.2),rear=(.15,.2))
settings=[(name,1,.05,True) for name in postures]+[('pen',j,.05,True) for j in [0,1.5,2,2.5,3]]+[('pen',1,g,True) for g in [.025,.1]]+[('pen',1,.05,False),('pen',2,.05,False)]
pairs=[(2.,.05,h) for h in [.101,.154,.206]]+[(1.4,.089,.167),(1.1,.066,.128)]
def indices(t,u):
 return {int(r.key):i for i,r in keys.iterrows() if r['T']==t and r.U==u}
matches=[]
for t,lo,hi in pairs:
 x,y=indices(t,lo),indices(t,hi)
 matches.append([(x[k],y[k],int(blade.iloc[k].plant)) for k in sorted(x.keys()&y.keys())])
idx=sorted(set(i for group in matches for pair in group for i in pair[:2]))
P=np.array([[l,pos,1.,0.,.15] for q,h in postures.values() for l in L for pos in [q,1-q]])
m=P[:,0,None];p=P[:,1,None]
fit=(s>=p*m)&(150-s>=(1-p)*m)
out={};diff=[]
for ii,i in enumerate(idx):
 r=keys.iloc[i];k=np.load('kin/%d.npy'%i)
 hit=arrivals(k,r.U,r['T'],blade.iloc[int(r.key)].width/1000,.001,0.)[0]*1e6
 o=np.zeros((len(P),101,2))
 lib.body(k,P,len(P),3,o)
 if ii%10==0:
  check=np.zeros_like(o);lib.body(k,P,len(P),1,check)
  diff.append(np.abs(check-o).max(axis=(0,1))/check.max(axis=(0,1)))
 estimates=[]
 for name,beta,g0,foot in settings:
  j=list(postures).index(name)
  a=slice(j*76,(j+1)*76)
  g=g0*(m[a]/10)**beta
  ok=(o[a,:,0]<=g)&(o[a,:,1]<=g*postures[name][1]*m[a]/2)
  if foot:ok&=fit[a]
  estimates.append(bins(ok.astype(float)).reshape(38,2,10).mean(1)@hit)
 out[i]=np.array(estimates)
print('AUDIT390',len(idx),np.max(diff,axis=0).tolist())
def losses(v):
 return [int(L[j]) for j in np.where((v[1:]<0)&(v[:-1]>=0))[0]+1]
rows=[]
for (t,lo,hi),group in zip(pairs,matches):
 plants=sorted(set(z[2] for z in group))
 A,B=[np.stack([np.mean([out[z[col]] for z in group if z[2]==plant],axis=0) for plant in plants]) for col in [0,1]]
 W=np.random.default_rng(390).multinomial(len(plants),np.ones(len(plants))/len(plants),2000)/len(plants)
 for j,setting in enumerate(settings):
  mat=B[:,j]-A[:,j];v=mat.mean(0)
  boot=W@mat
  unique=(boot[:,0]>0)&(boot[:,-1]<0)&((np.diff((boot<0).astype(int),axis=1)!=0).sum(1)==1)
  ci=np.quantile(L[(boot[unique]<0).argmax(1)],[.025,.975]).tolist() if unique.any() else []
  rec=[t,lo,hi,len(group),len(plants),*setting,losses(v),int(unique.sum()),ci,v[10],v[27],int(((mat[:,10]>0)&(mat[:,27]<0)).sum())]
  print('SIZE390',json.dumps(rec,default=float))
  for l,a,b in zip(L,A[:,j].mean(0),B[:,j].mean(0)):rows.append([*rec[:9],l,a,b,b-a])
pd.DataFrame(rows,columns='T lo hi blades plants form beta grip fit length low_ml high_ml delta'.split()).to_csv('size390.csv',index=False)

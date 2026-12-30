from pathlib import Path
import numpy as np,json,pandas as pd
out={}
def read(v,n):
 files=[np.load(p) for p in sorted(Path('.').glob(f'trace{v}_*.npz'))]
 for name in ['ids','site','region','species']:
  assert all(np.array_equal(z[name],files[0][name]) for z in files)
 meta={k:files[0][k] for k in ['ids','site','region','species']}
 raw=[np.concatenate([z[k] for z in files]) for k in ['X','H','D','Q']]
 x=raw[0]
 ix=np.lexsort((x[:,2],x[:,1],x[:,0]))
 x,h,d,q=[a[ix].reshape(178,n,2,*a.shape[1:]) for a in raw]
 assert np.array_equal(x[:,:,:,:3].reshape(-1,3),np.array([[i,j,k] for i in range(178) for j in range(n) for k in [.5,2]]))
 assert np.all((h>=0)&(h<=1+1e-10)) and np.all(q[:,:,:,1,0]>=-1.1e-9)
 return meta,x[:,:,0],h,d,q
m,x,h,d,q=read(410,4)
reg=m['region'];regions=np.unique(reg)
def avg(a,r=reg):return np.mean([a[r==k].mean(0) for k in np.unique(r)],0)
def diff(a):
 # ... x EI x replay
 g=a[...,0,:]-a[...,1,:]
 return np.stack([g[...,0],g[...,1]-g[...,0],g[...,2]-g[...,1],g[...,5]-g[...,2],g[...,5],g[...,5]-g[...,4],g[...,3],g[...,4]-g[...,3]],-1)
def report(key,a):
 out[key]=a
 print('R412',json.dumps([key,a],default=lambda v:np.round(v,6).tolist(),allow_nan=False))
report('axes',[regions.tolist(),m['species'].tolist()])
def summary(key,a):
 report(key,[avg(a),[a[reg==k].mean(0) for k in regions]])
def diagnostic(v,x,h,d,q):
 report('qc'+v,[int((q[:,:,:,1,3]>0).sum()),int((q[:,:,:,1,2]>=.01).sum()),int((q[...,7]>600).sum()),np.corrcoef(np.log(x[:,:,7:9].reshape(-1,2)).T)[0,1]])
 # one-cycle effects in physical bins, averaging states within transect first
 a=100*diff(h.mean(axis=(-1,-2,-3)))
 bins=np.digitize(x[:,:,7],[10,100,1000,10000])*3+np.digitize(x[:,:,8],[.1,1])
 records=[]
 for k in np.unique(bins):
  mask=(bins==k)&(x[:,:,9]>0)
  ok=mask.any(1)
  if not ok.any():continue
  z=(a*mask[...,None]).sum(1)[ok]/mask.sum(1)[ok,None]
  records.append([int(k),int(ok.sum()),len(np.unique(reg[ok])),avg(z,reg[ok]),[np.round(z[reg[ok]==r,4].mean(),6).item() if (reg[ok]==r).any() else None for r in regions]])
 report('cells'+v,records)
 # absolute force in mN, equal state weighting per transect
 report('force'+v,avg(d.mean(1)))
 report('phase'+v,avg(q[:,:,:,1,5:7].mean(1)))
 return a
a=diagnostic('410',x,h,d,q)
ret=(h**x[:,:,9,None,None,None,None,None]).prod(1)
old=json.load(open('results/deflection409.json'))['409']['MECH']
for i,flex in enumerate([.5,2]):
 ref=np.array(next(r[2] for r in old if r[0]==flex and r[1]=='hold'))[:,2,:]
 val=np.array([ret[reg==k,i,5].mean(axis=(0,1,2)) for k in regions])
 assert np.allclose(ref,val,atol=1e-10,rtol=0),np.max(abs(val-ref))
week=100*diff(ret.mean(axis=(-1,-2,-3)))
summary('weekly',week)
report('taxa',avg(100*diff(ret.mean(axis=(-2,-3)).transpose(0,3,1,2))))
summary('absolute',100*ret.mean(axis=(-1,-2,-3)))
summary('byRank',a)
contact=(q[:,:,:,1,3]>0).any(axis=(1,2))
report('contact',[int(contact.sum()),week[contact].mean(0),week[~contact].mean(0)])
assert np.allclose(week[~contact,3],0)
pd.DataFrame(dict(id=m['ids'],region=reg,site=m['site'],contact=contact,**dict(zip(['pose','motion','phase','bed','total','phaseBed','poseBed','motionBed'],week.T)))).to_csv('results412_week.csv',index=False)
m2,x,h,d,q=read(411,9)
assert all(np.array_equal(m[k],m2[k]) for k in m)
a=diagnostic('411',x,h,d,q)
summary('crossed',a)
grid=a[:,:,4].reshape(178,3,3)
report('switch',[[int(((g.min(2)<-1e-7)&(g.max(2)>1e-7)).any(1).sum()),int(((g.min(2)<-.01)&(g.max(2)>.01)).any(1).sum())] for g in [grid,grid.transpose(0,2,1)]])
report('median',np.median(x[:,4,7:9],0))
rows=[]
for i in range(178):
 for j in range(9):rows.append([m['ids'][i],reg[i],m['site'][i],j,*x[i,j,[3,4,7,8]],*a[i,j]])
pd.DataFrame(rows,columns='id region site scenario U T Ca ratio pose motion phase bed total phaseBed poseBed motionBed'.split()).to_csv('results412_grid.csv',index=False)
json.dump(out,open('results412_summary.json','w'),default=lambda v:v.tolist(),allow_nan=False)
# Within-transect sign changes over adjacent levels. No extrapolated zero crossing.
for axis in [1,3]:
 edges=[(j,j+axis) for j in range(9) if (j%3<2 if axis==1 else j<6)]
 stable=(q[...,2]<.01).all(axis=(2,3))
 flip=[]
 for j,k in edges:
  for i in range(178):
   y,z=a[i,j,4],a[i,k,4]
   if y*z<0 and min(abs(y),abs(z))>.01:
    flip.append([i,j,k,*x[i,j,7:9],*x[i,k,7:9],y,z,stable[i,j] and stable[i,k]])
 f=pd.DataFrame(flip,columns='i start end Ca1 R1 Ca2 R2 gain1 gain2 stable'.split())
 if len(f):
  f['region']=reg[f.i]
  f.to_csv(f'results412_flips{axis}.csv',index=False)
  report('flip'+str(axis),[[str(sign),len(g),int(g.i.nunique()),int(g.stable.sum()),g.region.value_counts().to_dict(),g[['Ca1','R1','Ca2','R2','gain1','gain2']].quantile([.25,.5,.75]).values] for sign,g in f.groupby(f.gain1>0)])
json.dump(out,open('results412_summary.json','w'),default=lambda v:v.tolist(),allow_nan=False)

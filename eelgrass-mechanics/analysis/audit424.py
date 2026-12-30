import numpy as np,pandas as pd,json
from pathlib import Path
out={};raw={};meta={}
def emit(k,v):
 out[k]=v
 print('J424',json.dumps([k,v],default=lambda a:a.tolist(),allow_nan=False))
for tag in [421,422,423]:
 files=sorted(Path('.').glob(f'*{tag}_*.npz'))
 assert len(files)==((12+int(Path("late423_recovery.npz").exists())) if tag==423 else 16)
 for p in files:
  with np.load(p) as a:
   if tag!=423:
    for label in ['ids','species','region','site']:
     assert np.array_equal(meta.setdefault(label,a[label]),a[label])
   elif not len(a['keys']):continue
   for row,(x,h,d,q) in enumerate(zip(a['X'],a['H'],a['D'],a['Q'])):
    key=tuple(map(int,a['keys'][row])) if tag==423 else (tag,int(x[0]),int(x[1]))
    stage=2 if tag==423 else int(x[3]==1200)
    slot=raw.setdefault(key,{})
    assert (stage,x[2]) not in slot and key[1]==x[0]
    slot[stage,x[2]]=(x[4:],h,d,q)
assert len(raw)==178*13
emit('axes',[np.unique(meta['region']),meta['species']])
rows=[];detail=[];states=[]
for (tag,i,j),slot in sorted(raw.items()):
 ss=len(slot)//2
 assert ss in (2,3)
 x,h,d,q=[np.stack(z).reshape(ss,2,*z[0].shape) for z in zip(*(slot[r,f] for r in range(ss) for f in [.5,2]))]
 assert np.allclose(x,x[0,0],rtol=1e-10) and np.isfinite(q).all() and (q[...,0]>=-1.1e-9).all()
 # shape stage, stiffness, cycle, four loads
 y=np.concatenate([h[...,:2],d.mean(-1)],axis=-1)
 assert (y>0).all()
 means=y.mean(2)
 pct=100*(means[:,0]/means[:,1]-1)
 species=100*(d[:,0].mean(1)/d[:,1].mean(1)-1)
 cycles=100*(y[:,0]/y[:,1]-1)
 aux=100*(h[:,0].mean(1)/h[:,1].mean(1)-1)
 assert (ss==3)==bool((pct[1,2:]>1).any())
 closure=q[...,11]/(q[...,7]+q[...,12])
 clean=(q[...,3]==0).all() and (q[...,2]<.01).all() and (closure<.01).all()
 time=np.max(abs(means[0]/means[1]-1))
 space=np.max(abs(means[-1]/means[1]-1))
 def both(p,t=1):return (p[...,:2]<-t).all(-1)&(p[...,2:]>t).all(-1)
 base=both(pct[1]);repeat=base and both(pct).all()
 strict=repeat and clean and time<.05 and space<.05
 allcycles=bool(both(cycles).all())
 spp=(species>1).all((0,1))
 reg=meta['region'][i]
 a,b,c,e=pct[1]
 tr=[tag,i,j,reg,*x[0,0],*pct[1],int(base),int(repeat),int(strict),int(allcycles),int(spp.sum()),*pct[-1],*aux[-1,2:],time,space,q[...,2].max(),q[...,3].max(),closure.max(),int(clean),int(ss==3)]
 rows.append(tr)
 if strict:
  detail.append([tag,i,j,reg,*x[0,0,4:6],*pct[-1],*aux[-1,2:5],int(allcycles),int(spp.sum()),*species[-1].ravel()])
 for r in range(ss):
  for l in range(2):
   states.append([tag,i,j,reg,meta['ids'][i],meta['site'][i],r,[.5,2][l],*x[r,l],*h[r,l].mean(0),*d[r,l].mean(0).ravel(),q[r,l,2],q[r,l,3],closure[r,l]])
cols='tag i j reg U T L b Ca R hours F M f m base repeat strict cycles spp F2 M2 f2 m2 Fx balance damped dragmoment hydro time space drift contact err clean selected'.split()
df=pd.DataFrame(rows,columns=cols)
df.to_csv('joint424_pairs.csv',index=False)
pd.DataFrame(states,columns='tag i j reg id site stage EI U T L b Ca R hours drag root horizontal balance damped dragmoment hydro'.split()+[kind+'_'+s for kind in ['F','M'] for s in meta['species']]+['drift','contact','err']).to_csv('joint424_loads.csv',index=False)
json.dump(detail,open('joint424_strict.json','w'),default=lambda a:a.tolist())
def summary(w):
 return [len(w),w.i.nunique(),*[int((w.reg==r).sum()) for r in np.unique(meta['region'])]]
def describe(w):
 return [summary(w),w[['Ca','R','F2','M2','f2','m2']].quantile([.25,.5,.75]).values if len(w) else []]
for tag,w in df.groupby('tag'):
 s=w[w.strict==1]
 emit('counts'+str(tag),[summary(w[mask]) for mask in [w.selected==1,(w.F< -1)&(w.f>1),(w.M< -1)&(w.m>1),w.base==1,w.repeat==1,w.strict==1,(w.strict==1)&(w.cycles==1),(w.strict==1)&(w.spp==6),(w.strict==1)&(w.balance< -1)&(w.damped< -1)&(w.Fx< -1),(w.strict==1)&(w.F2< -5)&(w.M2< -5)&(w.f2>5)&(w.m2>5)]])
 emit('typical'+str(tag),describe(s))
 emit('states'+str(tag),[[j,int(t.base.sum()),int(t.strict.sum()),int(((t.strict==1)&(t.spp==6)).sum()),*t[['F','M','f','m']].median()] for j,t in w.groupby('j')])
 emit('bins'+str(tag),[[int(k),len(t),int(t.base.sum()),int(t.strict.sum()),int(t[t.strict==1].i.nunique())] for k,t in w.groupby(np.digitize(w.Ca,[10,100,1000,10000])*3+np.digitize(w.R,[.1,1]))])
 emit('regions'+str(tag),[[r,summary(t),*t[['F2','M2','f2','m2']].median()] for r,t in s.groupby('reg')])
 emit('taxa'+str(tag),[sum(min(row[15+k],row[21+k])>1 for row in detail if row[0]==tag) for k in range(6)])
 # Four strict signs must hold on an individual transect before pooling.
 emit('class'+str(tag),[[i,j,int(((i*w.F>1)&(i*w.M>1)&(j*w.f>1)&(j*w.m>1)).sum())] for i in [-1,1] for j in [-1,1]])
emit('intersection',[int(df[df.strict==1].i.nunique()),len(set(df[(df.strict==1)&(df.tag==421)].i)&set(df[(df.strict==1)&(df.tag==422)].i))])
for row in detail:print('P424',json.dumps(row,default=lambda a:a.tolist()))
json.dump(out,open('joint424_summary.json','w'),default=lambda a:a.tolist(),allow_nan=False)
# Transitions from joint relief in the adjacent lower forcing to a verified tradeoff.
for step in [1,3]:
 w=df[df.tag==422].set_index(['i','j'])
 pairs=[]
 for (i,j),r in w.iterrows():
  if r.strict!=1 or (j%3==0 if step==1 else j<3):continue
  p=w.loc[(i,j-step)]
  if p.clean and p.time<.05 and max(p.F,p.M,p.f,p.m)<-1:
   pairs.append([i,j-step,j,r.reg,p.Ca,p.R,r.Ca,r.R,p.F,p.M,p.f,p.m,r.F2,r.M2,r.f2,r.m2])
 emit('switch'+str(step),pairs)
# Count transects and site groups, keeping observed history and controlled forcing separate.
for tag in [421,422]:
 a=df[(df.tag==tag)&(df.strict==1)]
 emit('support'+str(tag),[[str(r),t.i.nunique(),len(set(meta['site'][t.i])),int((t.spp==6).sum()),int((t.cycles==1).sum())] for r,t in a.groupby('reg')])
json.dump(out,open('joint424_summary.json','w'),default=lambda a:a.tolist(),allow_nan=False)

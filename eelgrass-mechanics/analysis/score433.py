import numpy as np,pandas as pd,json
from pathlib import Path
D={};meta={};outputs={}
def emit(k,x):
 outputs[k]=x
 print('S433',json.dumps([k,x],default=lambda a:a.tolist(),allow_nan=False))
for tag in [429,430,431,432]:
 files=sorted(Path('.').glob(f'match{tag}_*.npz'))
 assert len(files)==(12 if tag==432 else 16),(tag,len(files))
 for path in files:
  with np.load(path) as z:
   for k in ['ids','region','species','site']:assert np.array_equal(meta.setdefault(k,z[k]),z[k])
   for x,h,d,q in zip(z['X'],z['H'],z['D'],z['Q']):
    key=tuple(map(int,x[:2]))
    slot=D.setdefault(key,{})
    stage=int(x[3]);f=x[2]
    assert (stage,f) not in slot
    slot[stage,f]=(x[4:],h,d,q)
assert set(D)=={(i,j) for i in range(178) for j in range(10)}
emit('axes',[np.unique(meta['region']),meta['species']])
rows=[];detail=[];allloads=[]
for (i,j),slot in sorted(D.items()):
 n=len(slot)//2
 assert n in (2,3) and (j not in [2,3] or n==3)
 x,h,d,q=[np.stack(v).reshape(n,2,*v[0].shape) for v in zip(*(slot[a,b] for a in range(n) for b in [.5,2]))]
 assert np.allclose(x,x[0,0]) and (q[...,0]>=-1.1e-9).all()
 avg=np.concatenate([h[...,:2],d.mean(-1)],axis=-1)
 y=avg.mean(2)
 pct=100*(y[:,0]/y[:,1]-1)
 sp=100*(d[:,0].mean(1)/d[:,1].mean(1)-1)
 cy=100*(avg[:,0]/avg[:,1]-1)
 alt=100*(h[:,0].mean(1)/h[:,1].mean(1)-1)
 err=(q[...,11]/(q[...,7]+q[...,12])).max()
 drift=q[...,2].max();touch=q[...,3].max()
 shift=np.max(abs(y/y[1]-1))
 clean=err<.01 and drift<.01 and touch==0 and shift<.05
 def tr(p,v=1):return (p[...,:2]<-v).all(-1)&(p[...,2:]>v).all(-1)
 base=tr(pct[1]);repeat=n==3 and tr(pct).all()
 strict=repeat and clean
 tax=(sp>1).all((0,1))&((pct[:,:2]<-1).all() and clean and n==3)
 if base:assert n==3
 reg=meta['region'][i]
 rows.append([i,j,reg,meta['site'][i],*x[0,0],*pct[1],*pct[-1],n,int(base),int(repeat),int(strict),int(clean),int(tr(cy).all()),int(tr(pct,5).all()),*alt[-1,2:5],shift,drift,touch,err,int(tax.sum()),*tax.astype(int)])
 if strict:detail.append([i,j,reg,*x[0,0],*pct[-1],*sp[-1].ravel(),int(tax.sum()),shift,drift,err])
 for a in range(n):
  for b in range(2):
   allloads.append([i,j,reg,meta['ids'][i],a,[.5,2][b],*h[a,b].mean(0),*d[a,b].mean(0).ravel()])
cols='i j reg site U T L b d EI cm ma Ca R lam bounds near F M f m F2 M2 f2 m2 n base rep strict clean cycles strong Fx balance damp shift drift touch err ntax'.split()
taxcols=['tax'+str(a) for a in range(6)]
df=pd.DataFrame(rows,columns=cols+taxcols)
df.to_csv('match433_panel.csv',index=False)
pd.DataFrame(allloads,columns='i j reg id stage multiplier drag moment horizontal balance damped dragMoment hydro'.split()+[k+'_'+s for k in ['drag','moment'] for s in meta['species']]).to_csv('match433_loads.csv',index=False)
def counts(t):
 s=t[t.strict==1]
 return [len(t),int(t.base.sum()),int(t.rep.sum()),len(s),s.site.nunique(),int((s.ntax==6).sum()),int(s.cycles.sum()),int(s.strong.sum()),int(((s.Fx<-1)&(s.balance<-1)&(s.damp<-1)).sum()),int(s.bounds.sum()),int((s.near<=.2).sum()),int((t.near<=.2).sum()),int(t.bounds.sum()),int(t.clean.sum()),int((t.ntax>0).sum())]
for j,t in df.groupby('j'):
 s=t[t.strict==1]
 emit('case'+str(j),[t.iloc[0][['Ca','R','d','EI','cm']].values.astype(float),counts(t),[counts(a) for r,a in t.groupby('reg')],s[taxcols].sum().values,t[['U','T','lam']].quantile([0,.5,1]).values])
 emit('support'+str(j),[[int(i),str(r)] for i,r in zip(s.i,s.reg)])
 if len(s):
  emit('med'+str(j),s[['F2','M2','f2','m2','lam','L','b','U','T','near']].quantile([0,.5,1]).values)
 if j in (2,3):
  emit('regional'+str(j),[[r,len(a),a[['F2','M2','f2','m2','lam']].median().values,a[taxcols].sum().values] for r,a in s.groupby('reg')])
  emit('bins'+str(j),[[int(b),len(a),int(a.strict.sum()),a[['F2','M2','f2','m2']].median().values] for b,a in t.groupby(np.digitize(t.lam,[.4,.5,.55,.6,.65,.7]))])
  emit('flags'+str(j),[int((t.drift>=.01).sum()),int((t['shift']>=.05).sum()),int((t.touch>0).sum()),int((t.err>=.01).sum()),int((t.n==3).sum())])
  for _,a in t.iterrows():
   print('Z433',json.dumps([int(a.i),j,a.reg,*a[['L','b','lam','U','T','near','F2','M2','f2','m2','strict','ntax','clean']].astype(float).round(6)]))
base=df[df.j==2].sort_values('i')
for j in [0,1,3,4,5,6,7,8,9]:
 t=df[df.j==j].sort_values('i')
 a=base.strict.values.astype(bool);b=t.strict.values.astype(bool)
 emit('paired'+str(j),[int((a&b).sum()),int((a&~b).sum()),int((b&~a).sum()),np.quantile(np.abs(base[['F','M','f','m']].values-t[['F','M','f','m']].values),[.5,.95,1],axis=0)])
for k in [[2,3],[0,1,2,3],list(range(10))]:
 t=df[df.j.isin(k)&(df.strict==1)]
 emit('union'+str(len(k)),[[r,a.i.nunique(),a.site.nunique(),a[a.ntax==6].i.nunique(),a[a.near<=.2].i.nunique()] for r,a in t.groupby('reg')])
json.dump(detail,open('match433_detail.json','w'),default=lambda a:a.tolist())
json.dump(outputs,open('match433_summary.json','w'),default=lambda a:a.tolist())

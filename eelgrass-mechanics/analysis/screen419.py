import pandas as pd,numpy as np,json
def emit(k,x):print('S419',json.dumps([k,x],default=lambda v:v.tolist(),allow_nan=False))
for tag,n in [(415,4),(416,9)]:
 df=pd.read_csv(f'audit418_{tag}.csv')
 def arr(steps,key):return df[df.steps==steps][key].values.reshape(178,n,2)
 def z(k):return arr(1200,k)
 reg=z('region')[:,0,0]
 c=(z('contact')>0).any(2)
 pos=(z('Wbed')>1e-14).any(2)
 s=(z('closure')<.01).all(2)
 for key in ['force_full','moment_full','required_full']:s&=(abs(arr(600,key)/z(key)-1)<.05).all(2)
 force=z('force_full')
 frac=100*(force[:,:,0]/force[:,:,1]-1)
 good=s&~c
 steady=good&(z('drift')<.01).all(2)
 def score(mask,j):
  b=mask[:,j]
  if not b.any():return []
  def val(y):return np.mean([y[(reg==r)&b,j].mean(0) for r in np.unique(reg[b])],0)
  f=val(force)
  return [int(b.sum()),len(np.unique(reg[b])),100*(f[0]/f[1]-1),np.median(frac[b,j]),int((frac[b,j]>1).sum()),int((frac[b,j]<-1).sum())]
 for label,mask in [('all',np.ones_like(s)),('excludeInjected',~pos),('clean',good),('repeat',steady),('contact',c)]:
  emit(f'{label}{tag}',[score(mask,j) for j in range(n)])
 zc=z('Wbed')/(z('gross')+z('absbed'))
 emit(f'injection{tag}',[int(c.sum()),int(pos.sum()),np.quantile(zc[zc>0],[.5,.95,1])])
 if tag==416:
  for step in [1,3]:
   for lab,mask in [('clean',good),('repeat',steady)]:
    rows=[]
    for j in range(9):
     if not (j%3<2 if step==1 else j<6):continue
     k=j+step
     for i in np.flatnonzero(mask[:,j]&mask[:,k]&(frac[:,j]<-1)&(frac[:,k]>1)):
      rows.append([i,reg[i],j,k,z('Ca')[i,j,0],z('R')[i,j,0],z('Ca')[i,k,0],z('R')[i,k,0],frac[i,j],frac[i,k]])
    emit(f'cross{lab}{step}',rows)

import numpy as np,json,pandas as pd
from pathlib import Path
def log(*x):print('R587',json.dumps(x,default=lambda z:z.item(),allow_nan=False))
arch=np.load('pair566.npz')
raw=sum([json.loads(p.read_text()) for p in sorted(Path('panels').glob('*/sim586.json'))],[])
assert len(raw)==1128
log('runs',len(raw),sum(not q[5] for q in raw),[q[:5] for q in raw if not q[5]][:10])
rows=[]
for q in raw:
 if not q[5]:continue
 i,k,r,ref,j,N,ca,ratio,stats,flex,rigid,peak,t,u=q
 a,b=map(np.array,[flex,rigid])
 assert a.shape==b.shape==(7,4) and np.isfinite(a+b).all()
 assert (a[4]>=a[5]-1e-9).all() and (a[5]>=a[6]-1e-9).all()
 for sp in range(4):
  rows.append([i,arch['region'][i],k,r,ref,j,N,ca,ratio,peak,stats[2],stats[3],sp,*a[:,sp],*b[:,sp]])
cols=['force','moment','load','max','hold','instant','active']
d=pd.DataFrame(rows,columns=['id','reg','wave','rep','ref','sample','N','ca','T','peak','drift','contact','sp']+cols+['r'+k for k in cols])
d.to_csv('traces587.csv.gz',index=False)
d['dl']=np.log(d.load/d.rload);d['da']=100*(d.active-d.ractive)
d['df']=np.log(d.force/d.rforce)
d['dm']=np.log((d.moment+1e-12)/(d.rmoment+1e-12))
d['dh']=100*(d.hold-d.rhold)
d['di']=100*(d.instant-d.rinstant)
d['dp']=np.log(d['max']/d.rmax)
d['clean']=(d.drift<.01)&(d.contact==0)
keys=['id','wave','rep','sp']
main=d[d.ref==0].copy()
m=main.merge(d[d.ref==1],on=keys,suffixes=['','2'])
for mode,idx in [('all',m.N2>m.N),('clean',(m.N2>m.N)&m.clean&m.clean2)]:
 y=m[idx]
 if len(y):log('refine',mode,len(y)//4,np.quantile(abs(y.dl-y.dl2),[.5,.9,.99]).tolist(),np.quantile(abs(y.da-y.da2),[.5,.9,.99]).tolist())
def summary(g,*tag):
 if g.empty:return
 h=g.groupby('id')[['dl','da','df','dm','dh','di','dp','active','ractive']].mean()
 l=h.dl.values;a=h.da.values
 log('contrast',*tag,len(h),len(g),*[round(x,6) for x in h.mean().values],int(((l<0)&(a>1e-7)).sum()),int(((l>0)&(a< -1e-7)).sum()),int(((l<np.log(.95))&(a>.5)).sum()),int(((l>np.log(1.05))&(a<-.5)).sum()))
log('ranges',*[np.quantile(main[k],[0,.25,.5,.75,1]).tolist() for k in ['ca','T','peak']])
log('species',arch['names'][[0,1,3,10]].tolist())
for name,g in main.groupby('wave'):
 log('n',name,g['sample'].nunique(),g.id.nunique(),g.clean.sum()//4,(g.contact>0).sum()//4)
 summary(g,name,'all')
 summary(g[g.clean],name,'clean')
 for dim in ['reg','sp','rep']:
  for key,h in g.groupby(dim):summary(h,name,dim,key)
 for dim in ['T','peak']:
  for (c,r),h in g.groupby([np.digitize(g.ca,[1,10,100,1000]),np.digitize(g[dim],[.5,1,2,4])]):
   if h.id.nunique()>=5:
    summary(h,name,dim,c,r)
    if h[h.clean].id.nunique()>=5:summary(h[h.clean],name,dim+'clean',c,r)
 for c,h in g.groupby(np.digitize(g.ca,[1,10,100,1000])):summary(h,name,'ca',c)

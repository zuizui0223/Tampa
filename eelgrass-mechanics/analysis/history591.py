import pandas as pd,numpy as np,json
from pathlib import Path
def log(*x):print('R591',json.dumps(x,default=lambda z:z.item(),allow_nan=False))
d=pd.read_csv('traces587.csv.gz').query('ref==0').copy()
d['loadratio']=np.log(d.load/d.rload)
d['gain']=100*(d.active-d.ractive)
d['ok']=(d.drift<.01)&(d.contact==0)
d['X']=np.log10(d.ca)
d['Y']=np.log10(d.peak)
d['XY']=d.X*d.Y
d['XX']=d.X**2;d['YY']=d.Y**2
d['retention']=100*(d.hold-d.rhold)
d['window']=d.gain-d.retention
group=['wave','id','rep']
e=d.groupby(group).mean(numeric_only=True).reset_index()
rows=[]
for file in sorted(Path('panels').glob('*/sim589.json')):
 for q in json.loads(file.read_text()):
  if not q[5]:continue
  for zone,p in enumerate(q[9]):
   rows.append([q[1],q[0],q[2],zone,*p[1:]])
a=pd.DataFrame(rows,columns=group+['zone','amp','harm','help','high','opportunity','logrt'])
assert len(a)==5340
m=e.merge(a,on=group,validate='one_to_many')
assert len(m)==5340
m.to_csv('local591.csv.gz',index=False)
for wave,g in m.groupby('wave'):
 for z,sub in g.groupby('zone'):
  for label,h in [('all',sub),('strict',sub[sub.ok==1])]:
   log('local',wave,z,label,len(h),*h[['amp','harm','help','opportunity','logrt']].mean().tolist(),(h.harm>0).sum(),h.harm.max(),(h.harm>.01).sum())
 for label,h in [('all',g[g.zone==0]),('strict',g[(g.zone==0)&(g.ok==1)])]:
  log('parts',wave,label,*h[['gain','retention','window']].mean().tolist(),h.X.corr(h.Y))
  for key,b in h.groupby([np.digitize(h.ca,[100,1000,10000]),np.digitize(h.peak,[.1,.5,2])]):
   if b.id.nunique()>=5:log('cell',wave,label,*key,b.id.nunique(),len(b),*b[['amp','harm','help','gain','loadratio']].mean().tolist(),(b.harm>0).sum())
 for target in ['gain','loadratio']:
  b=d[d.wave==wave].groupby(['reg','id','rep']).mean(numeric_only=True).reset_index()
  for cols in [[],['X','XX'],['Y','YY'],['X','XX','Y','YY'],['X','XX','Y','YY','XY']]:
   errs=[]
   for region in ['BB','OR','SD','WA']:
    train=b.reg!=region
    mat=np.column_stack([np.ones(len(b)),b[cols]])
    beta=np.linalg.lstsq(mat[train],b[target][train],rcond=None)[0]
    errs.append(np.sqrt(np.mean((mat[~train]@beta-b[target][~train])**2)))
   log('transfer',wave,target,cols,np.mean(errs),errs)
common=e.groupby('id').ok.min()
inds=common.index[common==1]
for wave,g in e[e.id.isin(inds)].groupby('wave'):
 log('shared',wave,len(inds),g.gain.mean(),g.loadratio.mean())

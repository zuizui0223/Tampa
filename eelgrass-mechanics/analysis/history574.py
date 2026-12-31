from history571 import *
def log(*x):print('R574',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
sw=pd.read_csv('results/swim572.csv')
assert len(sw)==18 and sw.species.nunique()==6
w=1/sw.groupby('species').speed_cm_s.transform('size').values/6
speeds=sw.speed_cm_s.values/100
common=h['clean'][[1,4,7,10]].all(0)

for s in [1,10]:
 a=animal(s)
 t,L,_=burst(*legs(s),10,.25,speeds)
 _,b,y=paired(a,t)
 held=(n*b[idx]).sum(1)
 Y=y*(L@w)[:,None]
 late=(n*Y[idx]).sum(1)*both
 late[late<1e-8]=0
 t0=cross(flow(s),.1)
 X=np.column_stack([d[['U1','A0','D0','M0','E0','mean0']],np.log1p(N),np.log1p(held),np.where(d.M0>0,t0[idx],0),both*1.,np.log1p(held)*both])
 clean=h['clean'][s][idx]
 for label,mask in [('all',N>=0),('both',both),('clean',clean),('eligible_clean',both&clean)]:
  log('coverage',s,label,mask.sum(),d.site1[mask].nunique(),(late[mask]>0).sum(),d.site1[mask&(late>0)].nunique(),sorted(d.site1[mask&(late>0)].unique()))
  if d.site1[mask].nunique()<3:continue
  for g in ['none',*d.site1[mask].unique()]:
   ix=mask&(d.site1.values!=g)
   log('cv',s,label,g,*cv((d.mean1-d.mean0).values,ix,X,np.log1p(late),d.site1))

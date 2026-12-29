"""Temporal and spatial holdout of transect detections, with distinct donor pools."""
from pathlib import Path
exec(Path('analysis/370_connect.py').read_text().split('rows=[]')[0])
routes=pd.read_csv('data/371/routes.csv')
assert routes.shape[0]==90 and V.index.is_unique
dist={(i.grid,*sorted((i.a,i.b))):i.km for i in routes.itertuples() if max(i.snap_a,i.snap_b)<=250}
sites=sorted(set(b.site)-{'SD.C'})
species=sorted(V.columns)
mov=D.motility.reindex(species).to_dict()
meta=[]
S={}
for (s,y),h in b.groupby(['site','year']):
 S[s,y]=V.loc[h.index,species].to_numpy(float)
for s in sites:
 if s.startswith('AK'):continue
 for yr in [2019,2020]:
  prev=b[(b.site==s)&(b.year==yr)]
  future=b[(b.site==s)&(b.year==yr+1)].set_index('line')
  if not len(future) or len(prev)<2:continue
  others=[g for g in sites if g[:2]==s[:2] and g!=s and (g,yr) in S]
  for idx,r in prev.iterrows():
   if r.line not in future.index:continue
   later=r.line+'.'+str(yr+1)
   age=future.loc[r.line,'age98']
   phase='unknown' if np.isnan(r.age98+age) else ('repeat' if r.age98>=0 else 'event') if age>=0 else ('follow' if r.age98>=0 else 'quiet')
   ids=prev.index.drop(idx)
   cross=ids[B.loc[ids,'TidalHeight']!=B.loc[idx,'TidalHeight']]
   local=V.loc[ids,species].mean()
   opp=V.loc[cross,species].mean()
   for j in species:
    meta.append([s,s[:2],yr+1,r.line,j,phase,mov[j],int(B.loc[idx,'TidalHeight']=='U'),r.d,r.m,r.epiphytes,r.blade,len(ids),V.loc[idx,j],local[j],opp[j],V.loc[later,j]])
p=pd.DataFrame(meta,columns='site region year line species phase motility upper density macro epi blade effort prior local cross after'.split())
assert not p.duplicated(['line','species','year']).any()
# Only previous-year regional detections enter each risk set. Held-out site removed
# from training donors and previous-year regional eligibility as well as outcomes.
means={k:v.mean(axis=0) for k,v in S.items()}
def donors(h,omit=None):
 maps=[]
 for (s,y),g in h.groupby(['site','year']):
  targets=[u for u in sites if u[:2]==s[:2] and u not in (s,omit) and (u,y-1) in means]
  z=np.stack([means[u,y-1] for u in targets])
  m=pd.DataFrame(dict(species=species,regional=z.mean(axis=0),pool=z.sum(axis=0)+means[s,y-1]))
  if not s.startswith('BC'):
   for grid,scale,key in [(50,5,'water'),(50,2,'short'),(50,10,'long'),(100,5,'coarse')]:
    ds=np.array([dist[grid,*sorted([s,u])] for u in targets])
    m[key]=np.exp(-ds/scale)@z
  maps.append(g.merge(m[m.pool>0],on='species',validate='m:1'))
 return pd.concat(maps,ignore_index=True)
def predict(train,test,water=True,pen=5,simple=False):
 h=pd.concat([train,test],ignore_index=True)
 n=len(train)
 base=pd.get_dummies(h[['region','species']],dtype=float)
 base['upper']=h.upper
 if not simple:base['effort']=h.effort
 base['prior']=np.log1p(h.prior)
 base['seen']=h.prior.gt(0).astype(float)
 for c in ([] if simple else ['density','macro','epi','blade']):
  x=h[c]
  base[c]=np.log1p((1000 if c=='epi' else 1)*x.fillna(x.iloc[:n].median()))
  base[c+'missing']=x.isna().astype(float)
 cols={'base':[],'inside':['local'],'outside':['regional'],'both':['regional','local']}
 if water:
  cols.update(water=['water'],joint=['water','local'],short=['short','local'],long=['long','local'],coarse=['coarse','local'],full=['regional','water','local'],cross=['water','cross'])
 Y=np.column_stack([h.after.gt(0),np.log1p(h.after)])[:n]
 out=test.copy()
 out['naive']=Y[:,0].mean()
 out['naive_count']=Y[:,1].mean()
 for key,features in cols.items():
  X=base.copy()
  for f in features:
   X[f]=np.log1p(h[f].fillna(0))
   X[f+'_det']=h[f].gt(0).astype(float)
   if f=='cross':X['no_cross']=h.cross.isna().astype(float)
  X=X.to_numpy(float)
  # Fixed feature scales and ridge. Avoid amplifying rare binary indicators.
  X=(X-X[:n].mean(0))/np.maximum(.5,X[:n].std(0))
  L=X[:n]
  theta=np.linalg.solve(L.T@L+pen*np.eye(X.shape[1]),L.T@(Y-Y.mean(0)))
  pr=X[n:]@theta+Y.mean(0)
  from scipy.special import expit
  A=np.column_stack([np.ones(len(X)),X])
  W=A[:n]
  beta=np.zeros(A.shape[1])
  penalty=np.diag([0]+[pen]*X.shape[1])
  for _ in range(50):
   prob=expit(W@beta)
   Hess=W.T@((prob*(1-prob))[:,None]*W)+penalty
   step=np.linalg.solve(Hess,W.T@(prob-Y[:,0])+penalty@beta)
   beta-=step
   if np.max(abs(step))<1e-8:break
  else:raise RuntimeError('logistic convergence')
  out['p_'+key]=expit(A[n:]@beta)
  out['p_'+key+'_count']=pr[:,1].clip(0)
 return out
def cv(water=True,pen=5,simple=False,region=False):
 h=p[~p.region.eq('BC')] if water else p
 folds=[]
 for site in sorted(h.site.unique()):
  test=h[h.site.eq(site)&h.year.eq(2021)]
  if not len(test):continue
  train=donors(h[h.site.ne(site)&h.year.eq(2020)],site)
  if region:train=train[train.region!=site[:2]]
  folds.append(predict(train,donors(test),water,pen,simple))
 return pd.concat(folds,ignore_index=True)
def summary(h,water=True):
 keys=['base','inside','outside','both']+(['water','joint','short','long','coarse','full','cross'] if water else [])
 out=dict(rows=len(h),sites=h.site.nunique(),lines=h.line.nunique(),taxa=h.species.nunique(),positive=int(h.after.gt(0).sum()))
 for suffix,y in [('',h.after.gt(0).astype(float)),('_count',np.log1p(h.after))]:
  losses=pd.DataFrame({k:(h['p_'+k+suffix]-y)**2 for k in keys}).groupby(h.site).mean()
  losses['naive']=((h['naive'+suffix]-y)**2).groupby(h.site).mean()
  out['mse'+suffix]=losses.mean().to_dict()
  if water:
   for key,alt in [('water','joint'),('inside','joint'),('both','full'),('water','cross')]:
    diff=losses[key]-losses[alt]
    rng=np.random.default_rng(371)
    draws=diff.to_numpy()[rng.integers(len(diff),size=(4999,len(diff)))].mean(axis=1)
    out[key+'_'+alt+suffix]=[float(diff.mean()),int((diff>0).sum()),*np.quantile(draws,[.025,.975]).tolist()]
 return out
q=cv()
q.to_csv('forecast371.csv',index=False,float_format='%.8g')
groups={'all':q,'zero':q[q.prior==0],'present':q[q.prior>0],'cross_available':q[q.cross.notna()]}
groups.update({k:h for k,h in q.groupby('phase')})
groups.update({k:h for k,h in q.groupby('region')})
groups.update({k:h for k,h in q.groupby('motility')})
groups.update({k+'_follow':h for k,h in q[q.phase=='follow'].groupby('motility')})
groups['zero_follow']=q[(q.phase=='follow')&(q.prior==0)]
groups['no_caprella']=q[~q.species.str.startswith('Caprella ')]
R={k:summary(h) for k,h in groups.items()}
R['five']=summary(cv(False),False)
R['ridge20']=summary(cv(pen=20))
simpler=cv(simple=True)
R['simple']=summary(simpler)
R['simple_follow']=summary(simpler[simpler.phase=='follow'])
R['simple_zero']=summary(simpler[simpler.prior==0])
R['region_holdout']=summary(cv(region=True))
R['tests']={}
for k in ['all','follow','Swimmer','Crawler']:
 h=groups[k]
 z=h[h.prior==0].copy()
 def counts(x):
  return [[len(a),int(a.after.gt(0).sum())] for _,a in x.groupby(x.local.gt(0))]
 # Restrict to repeated absences, and check if the species was detected in
 # this meadow in 2019 before it appeared elsewhere in the meadow in 2020.
 z['older']=[V.loc[l+'.2019',j] if l+'.2019' in V.index else np.nan for l,j in zip(z.line,z.species)]
 z['older_local']=[V.loc[b.index[(b.site==u)&(b.year==2019)&(b.line!=l)],j].mean() for l,u,j in zip(z.line,z.site,z.species)]
 t=z[z.older==0]
 R['tests'][k]=dict(zero=counts(z),double_zero=counts(t),prior_meadow_zero=counts(t[t.older_local==0]),prior_meadow_positive=counts(t[t.older_local>0]))

for k,h in groups.items():
 z=R[k];t=z['mse']
 print(k,len(h),z['sites'],z['taxa'],z['positive'],*[round(100*(1-t[j]/t[i]),2) for i,j in [('water','joint'),('inside','joint'),('water','cross'),('both','full')]])
for k in ['all','follow','zero']:
 h=groups[k]
 print(k,h[h.prior==0].groupby([h.local.gt(0),h.water.gt(0)]).after.agg(['size',lambda v:(v>0).sum()]))
# Within-region species and transect adjusted new detections, with equal weight
# per site-species combination. Omission checks avoid treating lines as replicates.
def adjusted(h):
 z=h[h.prior==0].copy()
 z['old']=[V.loc[l+'.2019',j] if l+'.2019' in V.index else np.nan for l,j in zip(z.line,z.species)]
 def estimate(f):
  if not len(f):return None
  wt=1/np.sqrt(f.groupby(['site','species']).prior.transform('size').to_numpy())
  Z=pd.get_dummies(pd.DataFrame(dict(l=f.line,t=f.region+f.species)),dtype=float)
  x=np.column_stack([Z,np.log1p(f.water),f.local.gt(0)])*wt[:,None]
  if np.linalg.norm(x[:,-1]-x[:,:-1]@np.linalg.lstsq(x[:,:-1],x[:,-1],rcond=None)[0])<1e-7:return None
  return float(np.linalg.lstsq(x,f.after.gt(0).to_numpy()*wt,rcond=None)[0][-1])
 return dict(main=estimate(z),double=estimate(z[z.old==0]),omit_region={r:estimate(z[z.region!=r]) for r in sorted(z.region.unique())},omit_site={s:estimate(z[z.site!=s]) for s in sorted(z.site.unique())})
R['adjusted']={k:adjusted(groups[k]) for k in ['all','follow','Swimmer','Crawler']}
Path('sources371.json').write_text(json.dumps(R,indent=2,allow_nan=False,default=int)+'\n')

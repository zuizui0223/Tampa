"""Spatial dispersion and annual detection transitions, nested forward forecasts."""
from pathlib import Path
exec(Path('analysis/371_sources.py').read_text().split('def predict(')[0])
from scipy.special import expit
env=['blade','density','epi','macro']
e=b[['site','year','line','blade','d','epiphytes','m']].rename(columns={'d':'density','epiphytes':'epi','m':'macro'}).copy()
e.year+=1
e.epi*=1000
e[env]=np.log1p(e[env])
for c in env:
 g=e.groupby(['site','year'])[c]
 e['avg_'+c]=g.transform('mean')
 e['sd_'+c]=g.transform('std').where(g.transform('count')>=3)
 # Recompute context using only nonfocal transects for sensitivity.
 e['other_'+c]=g.transform(lambda a:pd.Series([a.drop(i).std() for i in a.index],index=a.index))
e['records']=e.groupby(['site','year']).line.transform('size')
p=p.drop(columns=env).merge(e,on=['site','year','line'],validate='m:1')
p['old']=[V.loc[l+'.2019',j] if y==2021 and l+'.2019' in V.index else np.nan for l,j,y in zip(p.line,p.species,p.year)]
p['state']=np.where(p.prior>0,'loss','gain')
p['outcome']=np.where(p.prior>0,p.after==0,p.after>0).astype(float)
def covs(h,fields,source):
 X=pd.get_dummies(h[['region','species']],dtype=float)
 X['upper']=h.upper
 X['effort']=h.effort
 X['prior']=np.log1p(h.prior)
 for k in ['local',source]:
  X[k]=np.log1p(h[k])
  X[k+'_present']=h[k].gt(0).astype(float)
 for c in fields:
  X[c]=h[c]
  X['avg_'+c]=h['avg_'+c]
 return X
def cv(fields,source='regional',pen=10,context='sd_',external=False):
 req=fields+['avg_'+c for c in fields]+[context+c for c in fields]
 raw=p.dropna(subset=req)
 if source=='water':raw=raw[raw.region!='BC']
 out=[]
 for s in sorted(raw.loc[raw.year==2021,'site'].unique()):
  train=donors(raw[(raw.year==2020)&(raw.site!=s)],s)
  if external:train=train[train.region!=s[:2]]
  test=donors(raw[(raw.year==2021)&(raw.site==s)])
  for st,t in test.groupby('state'):
   fit=train[train.state==st]
   assert len(fit) and set(fit.site).isdisjoint(set(t.site))
   h=pd.concat([fit,t],ignore_index=True)
   n=len(fit)
   y=h.outcome.to_numpy()[:n]
   X=covs(h,fields,source)
   for c in fields:X['sd_'+c]=h[context+c]
   X=X.to_numpy(float)
   X=(X-X[:n].mean(0))/np.maximum(X[:n].std(0),.1)
   a=X[:,:-len(fields)]
   z=X[:,-len(fields):]
   t=t.copy()
   t['constant']=y.mean()
   for k,U in {'base':a,'joint':X,'composite':np.column_stack([a,z.mean(1)]),**{c+'_only':np.column_stack([a,z[:,i]]) for i,c in enumerate(fields)}}.items():
    A=np.column_stack([np.ones(len(h)),U])
    W=A[:n]
    beta=np.zeros(W.shape[1])
    L=np.diag([0]+[pen]*(W.shape[1]-1))
    for _ in range(60):
     pr=expit(W@beta)
     step=np.linalg.solve(W.T@((pr*(1-pr))[:,None]*W)+L,W.T@(pr-y)+L@beta)
     beta-=step
     if abs(step).max()<1e-8:break
    else:raise ValueError('convergence')
    t[k]=expit(A[n:]@beta)
   out.append(t)
 return pd.concat(out,ignore_index=True)
def score(q):
 keys=['base','constant','joint','composite']+[k for k in q if k.endswith('_only')]
 err=q[keys].sub(q.outcome,axis=0).pow(2).groupby(q.site).mean()
 gap=err.base-err.joint
 rng=np.random.default_rng(372)
 ci=np.quantile(rng.choice(gap.to_numpy(),size=(4999,len(gap))).mean(axis=1),[.025,.975])
 return dict(n=len(q),sites=len(err),lines=q.line.nunique(),taxa=q.species.nunique(),events=int(q.outcome.sum()),scores=err.mean().to_dict(),improved=int((gap>0).sum()),ci=ci.tolist())
def both(h):return {st:score(g) for st,g in h.groupby('state')}
q=cv(env)
q.to_csv('forecast372.csv',index=False,float_format='%.9g')
R={'main':both(q),'regions':{k:both(h) for k,h in q.groupby('region')},'return':score(q[(q.state=='gain')&(q.old>0)]),'double_zero':score(q[(q.state=='gain')&(q.old==0)])}
for k,f,kw in [('five',['density','blade','macro'],{}),('routes',env,dict(source='water')),('exclude_focal',env,dict(context='other_')),('region_out',env,dict(external=True)),('ridge30',env,dict(pen=30))]:
 h=cv(f,**kw)
 R[k]=both(h)
 if k=='five':R['post_wave']=both(h[h.phase=='follow'])
# Pooled descriptive partial slopes. Equal weight per meadow-year within endpoint.
# Site-cluster wild sign test under the joint null of no dispersion terms.
def assoc(q,fields,draws=True,within=False):
 q=q.dropna(subset=fields+['sd_'+c for c in fields])
 Z=covs(q,fields,'regional').drop(columns=['region_'+r for r in q.region.unique()])
 Z=pd.concat([Z,pd.get_dummies(q.region+q.year.astype(str)+q.species,dtype=float)],axis=1)
 if within:Z=pd.concat([Z,pd.get_dummies(q.site,dtype=float)],axis=1)
 X=q[['sd_'+c for c in fields]]
 X=(X-X.mean())/X.std()
 w=1/np.sqrt(q.groupby(['site','year']).prior.transform('size').to_numpy())
 Z=Z.to_numpy()*w[:,None]
 y=q.outcome.to_numpy()*w
 x=X.to_numpy()*w[:,None]
 proj=np.linalg.pinv(Z)
 x-=Z@(proj@x)
 y-=Z@(proj@y)
 assert np.linalg.matrix_rank(x)==len(fields)
 est=np.linalg.pinv(x)
 beta=est@y
 if not draws:return beta
 sums=(est*y).T
 grouped=pd.DataFrame(sums).groupby(q.site.to_numpy()).sum().to_numpy()
 null=np.random.default_rng(372).choice([-1,1],size=(9999,len(grouped)))@grouped
 sd=null.std(axis=0)
 p=(1+(abs(null)>=abs(beta)).sum(0))/10000
 adj=(1+((abs(null)/sd).max(1)[:,None]>=abs(beta)/sd).sum(0))/10000
 omit=np.array([assoc(q[q.region!=r],fields,False,within) for r in sorted(q.region.unique())])
 return dict(n=len(q),sites=q.site.nunique(),years=len(q[['site','year']].drop_duplicates()),events=int(q.outcome.sum()),taxa=q.species.nunique(),effects={c:list(map(float,t)) for c,t in zip(fields,zip(beta,p,adj,omit.min(0),omit.max(0)))})
pooled=donors(p)
R['slopes']={st:assoc(h,env) for st,h in pooled.groupby('state')}
R['slopes5']={st:assoc(h,['blade','density','macro']) for st,h in pooled.groupby('state')}
for key,data in [('site_FE',pooled),('early',pooled[pooled.year==2020]),('late',pooled[pooled.year==2021]),('no_caprella',pooled[~pooled.species.str.startswith('Caprella ')]),('balanced',pooled[pooled.effort==5]),('without_focal',pooled.assign(**{'sd_'+c:pooled['other_'+c] for c in env}))]:
 R[key]={st:assoc(h,env,within=key=='site_FE') for st,h in data.groupby('state')}
for st,h in pooled.groupby('state'):
 h=h.dropna(subset=env+['sd_'+c for c in env])
 R['slopes'][st]['omit_site']={s:assoc(h[h.site!=s],env,False).tolist() for s in sorted(h.site.unique())}
 R['slopes'][st]['omit_species']={s:assoc(h[h.species!=s],env,False).tolist() for s in sorted(h.species.unique())}
Path('patch372.json').write_text(json.dumps(R,indent=2,allow_nan=False,default=int)+'\n')
print(R['main'],R['slopes'])

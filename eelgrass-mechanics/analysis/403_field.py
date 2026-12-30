from pathlib import Path
import sys
exec(Path('analysis/402_field.py').read_text().split('# Representative observed pairs')[0])
mode=sys.argv[1]
count=valid.sum(1)
def avg(x):return (x*valid).sum(1)/count
mu=avg(U);sd=np.sqrt(avg((U-mu[:,None])**2));pt=avg(period)
states=[];plans={}
def state(u,t):
 assert np.all(u>0) and np.all(t>0)
 states.append((u,t))
 return len(states)-1
def plan(name,weights):
 assert np.allclose(sum(weights.values()),1)
 assert np.allclose(sum(states[j][0]*w for j,w in weights.items()),mu)
 assert np.allclose(sum(states[j][1]*w for j,w in weights.items()),pt)
 plans[name]=weights
plan('constant',{state(mu,pt):1.})
if mode in ('spread','moderate'):
 for name,q,factor in [('half',.10,.5),('full',.10,1),('frequent',.25,1),('rare',.05,1)]:
  if mode=='moderate':factor*=.5
  lo=mu-factor*sd*np.sqrt(q/(1-q));hi=mu+factor*sd*np.sqrt((1-q)/q)
  assert np.allclose((lo-mu)**2*(1-q)+(hi-mu)**2*q,(factor*sd)**2)
  plan(name,{state(lo,pt):1-q,state(hi,pt):q})
elif mode=='pair':
 # Fractional top quartile membership keeps margins exact with missing hours.
 def upper(x):
  rank=np.where(valid,x,-np.inf).argsort(1,kind='stable').argsort(1,kind='stable')
  return np.clip(rank+1-168+count[:,None]/4,0,1)
 hi=upper(U);long=upper(period)
 uh=avg(hi*U)*4;th=avg(long*period)*4
 ul=(mu-.25*uh)/.75;tl=(pt-.25*th)/.75
 joint=avg(hi*long)
 assert np.allclose(avg(hi),.25) and np.allclose(avg(long),.25)
 plan('speed',{state(ul,pt):.75,state(uh,pt):.25})
 plan('period',{state(mu,tl):.75,state(mu,th):.25})
 ll,lh,hl,hh=[state(u,t) for u in [ul,uh] for t in [tl,th]]
 # First cantilever period in water with added mass, diagnostic only.
 inertia=1000*aa.b.to_numpy()*blade.thickness.median()/1000+1000*np.pi*aa.b.to_numpy()**2/4
 natural=2*np.pi*aa.L.to_numpy()**2*np.sqrt(inertia/blade.EI.median())/1.875104**2
 near=np.abs(np.log(th/natural))<np.abs(np.log(tl/natural))
 for name,jointwt in [('paired',joint),('independent',.0625),('long',.25),('short',0.),('near',near*.25),('far',(~near)*.25)]:
  plan(name,{ll:.5+jointwt,lh:.25-jointwt,hl:.25-jointwt,hh:jointwt})
 print('PAIR403',int(near.sum()),np.quantile(joint,[0,.5,1]),np.quantile(natural,[0,.5,1]))
else:raise ValueError(mode)
def solve(args):
 i,j=args;u,t=states[j]
 r=records[i]._replace(prehs=u[i]*t[i]/np.pi,predpd=t[i])
 return compute((1.,r))
records=list(aa.itertuples())
with ThreadPoolExecutor(3) as ex:sol=list(ex.map(solve,[(i,j) for i in range(len(aa)) for j in range(len(states))]))
K=len(states)
ok=np.array([v is not None for v in sol]).reshape(len(aa),K)
complete=ok.all(1)
print('COVER403',mode,ok.sum(0).tolist(),aa[complete].region.value_counts().to_dict(),flush=True)
# Identical backstop across all treatments for a transect with any failure.
BINS=np.stack([v if complete[i//K] else F['orbital'][i//K] for i,v in enumerate(sol)]).reshape(len(aa),K,19,2,n)
diag=aa[['id','site','region']].copy()
diag['mean_u']=mu;diag['sd_u']=sd;diag['mean_period']=pt;diag['complete']=complete
for j,(u,t) in enumerate(states):
 diag[f'U{j}']=u;diag[f'T{j}']=t;diag[f'ok{j}']=ok[:,j]
if mode=='pair':
 diag['joint']=joint;diag['T0']=natural
def matrices(sp):
 i=list(length.index).index(sp)
 G=BINS[:,:,0,:,i]
 ratio=BINS[:,:,1:,:,i]/G[:,:,None,:]
 assert np.all((ratio>=0)&(ratio<=1))
 r=ratio.transpose(0,1,3,2).reshape(len(aa),K,36)
 mat={}
 for name,weights in plans.items():
  S=np.ones((len(aa),36))
  for j,w in weights.items():S*=r[:,j]**((count*w)[:,None])
  mat[name]=1-S
 mat['static']=1-(F['orbital'][:,1:,:,i]/F['orbital'][:,0:1,:,i]).transpose(0,2,1).reshape(len(aa),36)
 return mat
sim={sp:matrices(sp) for sp in f.taxon.unique()}
for key in next(iter(sim.values())):diag[key]=np.mean([v[key].mean(1) for v in sim.values()],axis=0)
diag.to_csv('physical403_'+mode+'.csv',index=False)
print('MECH403',mode,diag[complete].groupby('region')[['mean_u','sd_u','mean_period',*plans]].mean().to_json(orient='index'))
for target in ['seen','share']:
 for label,include in [('all',np.ones(len(aa),bool)),('complete',complete)]:
  z=f[include[f.jj]].dropna(subset=[target]).copy()
  if z.region.nunique()<3:continue
  y=z[target].values
  cat=pd.get_dummies(z[['taxon']],dtype=float)
  base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
  raw=np.log1p(z.area.values)
  G=np.repeat(F['orbital'][z.jj.values,0,:,z.ii.values],18,axis=1)
  ag=G*z.area.values[:,None]
  models={}
  for key in next(iter(sim.values())):
   # f is stacked in species blocks; preserve actual row order
   mat=np.stack([sim[sp][key][ii] for sp,ii in zip(z.taxon,z.jj)])
   models[key]=np.log1p(ag*(1-mat))-np.log1p(ag)
  reference=F['orbital'][z.jj.values,1:,:,z.ii.values].transpose(0,2,1).reshape(len(z),36)
  direct=np.log1p(z.area.values[:,None]*reference)-np.log1p(ag)
  assert np.allclose(direct,models['static'],atol=1e-12,rtol=0)
  models['static']=direct
  blocks=[]
  for level in z.region.unique():
   hold=z.region.eq(level).values
   eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
   test=hold&z.taxon.isin(eligible).values
   train=(~hold)&z.taxon.isin(eligible).values
   if not test.any():continue
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
   w['raw']=predict(np.column_stack([base,raw]),y,train,test,5)
   assert set(w.columns).isdisjoint(models)
   for name,v in models.items():
    w[name]=np.mean([predict(np.column_stack([base,raw,col]),y,train,test,5) for col in v.T],axis=0)
   blocks.append(w)
  w=pd.concat(blocks)
  w.to_csv(f'pred403_{mode}_{target}_{label}.csv',index=False)
  loss=w[['raw',*models]].sub(w.observed,axis=0).pow(2).groupby([w.region,w.site]).mean()
  reg=loss.groupby(level=0).mean()
  if label=='all':
   old=next(t for t in json.loads(Path('results/transfer395.json').read_text())['stats'] if t[0]==target)
   for r in reg.index:
    delta=reg.loc[r,'static']-old[2][r]['orbital_load']
    print('CHECK403',mode,target,r,delta,flush=True)
    assert abs(reg.loc[r,'raw']-old[2][r]['raw'])<1e-7
    assert abs(delta)<1e-7
  print('STAT403',mode,json.dumps([target,label,len(w),len(loss),reg.to_dict('index'),reg.mean().to_dict(),loss.lt(loss.constant,axis=0).sum().to_dict()]),flush=True)
  if label=='complete':
   for beta in [0,1,1.5,2,2.5,3]:
    select=np.array([v==beta for v,g in grid]*2)
    sub={}
    for key in models:
     if key=='static':continue
     preds=[]
     for level in z.region.unique():
      hold=z.region.eq(level).values
      eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
      test=hold&z.taxon.isin(eligible).values
      train=(~hold)&z.taxon.isin(eligible).values
      if test.any():preds.extend(np.mean([predict(np.column_stack([base,raw,col]),y,train,test,5) for col in models[key][:,select].T],axis=0))
     sub[key]=np.asarray(preds)
    losses=pd.DataFrame(sub,index=w.index).sub(w.observed,axis=0).pow(2).groupby([w.region,w.site]).mean().groupby(level=0).mean().mean()
    print('BETA403',mode,json.dumps([target,beta,losses.to_dict()]))

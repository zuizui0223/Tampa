from sim405 import *
# axes EI, transect, sea state, exponent, reference grip, posture, species
def read(tag):
 out=[]
 for mult in [.5,1.,2.]:
  pieces=[]
  for part in [0,1]:
   with np.load(f'sim405_{mult}_{part}.npz') as dat:
    assert np.array_equal(dat['ids'],aa.id.to_numpy(str))
    tasks=dat['tasks']
    assert np.array_equal(tasks,np.array([(i,j,mult) for i in range(part,178,2) for j in range(13)]))
    pieces.append(dat[tag].reshape(89,13,-1))
  out.append(np.stack(pieces,1).reshape(178,13,-1))
 return np.stack(out)
stats=read('stats')
assert stats.shape==(3,178,13,7) and np.isfinite(stats).all()
arr={k:read(k).reshape(3,178,13,6,3,2,6) for k in ['rr','refine','longer','last']}
def emit(tag,*items):print(tag+'406',json.dumps(items,allow_nan=False),flush=True)
emit('QC',stats.shape,float(stats[...,0].min()),int((stats[...,3]>0).sum()),int((stats[...,2]>=.01).sum()),int((stats[...,5]>600).sum()),float(stats[...,4].max()))
for j in [4,8]:
 for k in ['refine','longer','last']:
  if k=='longer' and j==4:continue
  delta=np.abs(arr['rr'][1,:,j]-arr[k][1,:,j]).mean(axis=(1,2,3,4))
  emit('RES',j,k,np.quantile(delta,[0,.5,.9,.95,1]).tolist(),float(delta.mean()))
def survival(v):
 allp=[]
 for plan in plans:
  S=1.
  for j,wgt in plan:S=S*v[:,:,j]**((count*wgt)[None,:,None,None,None,None])
  allp.append(S)
 return np.stack(allp)
S=survival(arr['rr'])
assert S.shape==(7,3,178,6,3,2,6)
assert (np.diff(S,axis=4)>=-1e-10).all()
def effects(s):
 # EI x grip at common distribution of sites, averaging exponents and postures
 gain=s[0]-s[2]
 diff=gain[:,:,2]-gain[:,:,0]
 return np.stack([gain[:,:,0],gain[:,:,2],diff],axis=-1).mean(axis=(1,2))
def byreg(x):
 return np.stack([x[aa.region.values==r].mean(0) for r in ['BB','OR','SD','WA']])
regions=['BB','OR','SD','WA']
for h,lab in enumerate(names):
 ef=effects(S[h])
 reg=byreg(ef)
 emit('INTER',lab,reg.mean(axis=(0,1)).tolist(),reg.mean(axis=1).tolist(),reg.mean(axis=0).tolist())
 # retain transects as simulation units, region-balanced for descriptive contrasts
 mech=byreg(S[h].transpose(1,0,2,3,4,5)).mean(axis=(0,2,4,5))
 emit('TABLE',lab,mech.tolist())
 for alt in ['last','refine','longer']:
  if alt=='longer' and h!=4:continue
  if alt=='refine' and h not in [2,4]:continue
  if alt=='last' and h not in [2,4]:continue
  v=arr[alt]
  if alt!='last':continue
  emit('LAST',lab,byreg(effects(survival(v)[h])).mean(axis=(0,1)).tolist())
 for alpha in range(6):
  a0=effects(S[h,:,:,alpha:alpha+1])
  emit('EXP',lab,grid[alpha*3][0],byreg(a0).mean(axis=(0,1)).tolist())
# full mechanical archive
np.savez_compressed('mat406_arrays.npz',S=S,stats=stats,states=np.stack(states),pt=pt,mu=mu,sd=sd,count=count,ids=aa.id.to_numpy(str))
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 cat=pd.get_dummies(z[['taxon']],dtype=float)
 base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
 raw=np.log1p(z.area.values)
 jj=z.jj.values;si=np.array([species.index(sp) for sp in z.taxon])
 G=F['orbital'][jj,0,:,z.ii.values]
 ag=G*z.area.values[:,None]
 def contrast(data):
  s=data[jj,:,:,:,si].reshape(len(z),18,2)
  return (np.log1p(ag[:,None,:]*s)-np.log1p(ag[:,None,:])).reshape(len(z),36)
 models={lab:contrast(S[h,1]) for h,lab in enumerate(names)}
 for k in ['last','refine','longer']:
  v=survival(arr[k])
  for h in [2,4]:
   if k=='longer' and h==2:continue
   models[k+names[h]]=contrast(v[h,1])
 for j,lab in [(0,'soft'),(2,'stiff')]:
  for h in [2,4]:models[lab+names[h]]=contrast(S[h,j])
 # isolate direct statistical information in observed SD and its relation to canopy controls
 extra=np.column_stack([np.log(mu[jj]),np.log(pt[jj])])
 # Exceedance frequency at a common standardized threshold
 freq=((U>(mu+1.645*sd)[:,None])&valid).sum(1)/count
 blocks=[]
 for level in z.region.unique():
  hold=z.region.eq(level).values
  eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
  test=hold&z.taxon.isin(eligible).values;train=(~hold)&z.taxon.isin(eligible).values
  w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
  def pred(col):return predict(np.column_stack([base,raw,col]),y,train,test,5)
  w['raw']=pred(np.empty((len(z),0)))
  w['mean']=pred(extra);w['sd']=pred(np.column_stack([extra,sd[jj]]))
  w['tail']=pred(np.column_stack([extra,sd[jj],freq[jj]]))
  for key,x in models.items():
   pp=np.stack([pred(col) for col in x.T])
   w[key]=pp.mean(0)
   if key in ['full','softfull','stifffull','rare','softrare','stiffrare']:
    for j,label in [(0,'Weak'),(2,'Strong')]:
     w[key+label]=pp.reshape(6,3,2,-1)[:,j].mean(axis=(0,1))
  blocks.append(w)
 w=pd.concat(blocks)
 w.to_csv('pred406_'+target+'.csv',index=False)
 cols=list(w.columns[5:])
 assert 'observed' not in cols and 'raw' in cols
 e=w[cols].sub(w.observed,axis=0).pow(2)
 loss=e.groupby([w.region,w.site]).mean()
 reg=loss.groupby(level=0).mean()
 old=next(t for t in json.loads(Path('results/transfer395.json').read_text())['stats'] if t[0]==target)
 for r in reg.index:
  assert abs(reg.loc[r,'raw']-old[2][r]['raw'])<1e-7
 emit('STAT',target,len(w),len(loss),reg.mean().to_dict(),loss.lt(loss.constant,axis=0).sum().to_dict())
 for r in regions:emit('REG',target,r,reg.loc[r].to_dict())
 tax=e.groupby([w.region,w.site,w.taxon]).mean().groupby(level=[0,2]).mean().groupby(level=1).mean()
 emit('TAX',target,tax[['raw',*names]].to_dict('index'))

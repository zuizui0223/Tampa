"""Descriptive storm-window contrasts and coupling-aware diagnostics, never pool endpoint types."""
from pathlib import Path
exec(Path('analysis/368_event.py').read_text().split('# Undamped')[0])
from scipy.stats import rankdata
import itertools
R={}
names=list(groups)[2:]
tr=D.loc[names,['builder','motility','fecundity_max','length_mm']].copy()
tr['swimmer']=tr.motility.map({'Swimmer':1,'Crawler':0})
tr['brood']=tr.fecundity_max.map({'Very low':0,'Low':1,'Medium':2,'High':3,'Very high':4})
tr['documented_clinger']=T.documented.loc[names].astype(int)
traits=['documented_clinger','swimmer','builder','brood']
tr.index.name='species'
tr.to_csv('traits369.csv')
# Use paired transect codes only; every transect has two sampled quadrats.
u=a.loc[a.age98>=0].drop_duplicates('site')
assert len(u)==9
panel=[]
for r in u.itertuples():
 h=a[a.site.eq(r.site)]
 yrs=sorted(h.year.unique())
 y0=max(y for y in yrs if y<r.year)
 common=set(h.line[h.year==y0])&set(h.line[h.year==r.year])
 for j in names:
  def value(y):
   ids=h.index[(h.year==y)&h.line.isin(common)]
   return V.loc[ids,j].mean()
  panel.append([r.site,r.date,r.age98,y0,j,len(common),value(y0),value(r.year)])
panel=pd.DataFrame(panel,columns=['site','date','age_h','ref_year','species','paired_lines','before','after'])
panel.to_csv('paired369.csv',index=False,float_format='%.8g')
R['ref_years']=panel.groupby('site').ref_year.first().to_dict()
R['lines']=int(panel.groupby('site').paired_lines.first().sum())
# Compute annual contrasts only in the meadows with all three years.
bb=sorted(u.site[u.region=='BB'])
def cube(sites):
 block=[]
 for site in sites:
  sub=a[a.site==site]
  common=set.intersection(*[set(sub.line[sub.year==yy]) for yy in [2019,2020,2021]])
  assert common
  d=[]
  for yy in [2019,2020,2021]:
   ids=sub.index[sub.year.eq(yy)&sub.line.isin(common)]
   d.append(V.loc[ids,names].mean().values)
  block.append(d)
 return np.array(block)
def corr(x,y):
 x=rankdata(x,axis=-1);y=rankdata(y,axis=-1)
 x-=x.mean(-1,keepdims=True);y-=y.mean(-1,keepdims=True)
 return (x*y).sum(-1)/np.sqrt((x*x).sum(-1)*(y*y).sum(-1))
X=cube(bb)
ok=X.sum(axis=(0,1))>0
sp=tr.index[ok]
R['bb_species']=list(sp)
# Log change in annual mean per transect. Randomize the order of each species' three summers.
def diagnostic(X,c):
 m=np.log(X[:,:,ok].mean(axis=0)+c)
 delta=np.diff(m,axis=0)
 obs=float(corr(*delta))
 rng=np.random.default_rng(369)
 ids=rng.random((19999,len(sp),3)).argsort(axis=2)
 perm=m[ids,np.arange(len(sp))[None,:,None]]
 null=corr(perm[:,:,1]-perm[:,:,0],perm[:,:,2]-perm[:,:,1])
 split=[]
 for it in itertools.combinations(range(4),2):
  a1=np.log(X[list(it)][:,:,ok].mean(axis=0)+c)
  a2=np.log(X[[i for i in range(4) if i not in it]][:,:,ok].mean(axis=0)+c)
  split.append(float(corr(a1[1]-a1[0],a2[2]-a2[1])))
 return dict(rho=obs,order_null_median=np.median(null),order_null_interval=np.quantile(null,[.025,.975]).tolist(),p_lower=(1+int(sum(null<=obs)))/20000,split=split,split_median=np.median(split))
R['coupling']={str(c):diagnostic(X,c) for c in [.5,.1,1.]}
pd.DataFrame(X[:,:,ok].mean(0).T,index=sp,columns=['2019','2020','2021']).to_csv('bodega369.csv',float_format='%.7g')
# Partial slopes across species (not quadrats) and support after exclusions.
def fit(y):
 t=tr[traits].join(y.rename('y')).dropna()
 def estimate(d):
  A=np.column_stack([np.ones(len(d)),d[traits].values])
  if len(d)<=5 or np.linalg.matrix_rank(A)<5:return None
  return np.linalg.lstsq(A,d.y,rcond=None)[0][1:]
 out={'n':len(t),'clingers':int(t.documented_clinger.sum()),'taxa':t.index.tolist()}
 beta=estimate(t)
 if beta is None:return out
 drops=[estimate(t.drop(i)) for i in t.index]
 vals=np.array([b for b in drops if b is not None])
 out['estimable_drops']=len(vals)
 out['beta']=dict(zip(traits,beta))
 out['omit_range']=dict(zip(traits,np.stack([vals.min(0),vals.max(0)],axis=1).tolist()))
 return out
R['traits']={}
for phase,n in [('annual_to_event',0),('following_year',1)]:
 change=np.diff(np.log(X[:,:,ok].mean(0)+.5),axis=0)[n]
 R['traits'][phase]=fit(pd.Series(change,index=sp))
p=panel[(panel.before+panel.after)>0].copy()
p['change']=np.log((p.after+.5)/(p.before+.5))
R['traits']['multi']=fit(p.groupby('species').change.mean())
R['traits']['prior_present']=fit(p[p.before>0].groupby('species').change.mean())
R['traits']['multi_no_BB']=fit(p[~p.site.str.startswith('BB')].groupby('species').change.mean())
# Atlantic records: no interpolation of censored ranks or substitutions of habitats.
nj=pd.read_csv('data/369/atlantic.csv')
nj=nj[nj.source=='Sandy'].dropna(subset=['before','after','later'])
R['nj']={'n':len(nj),'up_first':int(sum(nj.after>nj.before)),'up_second':int(sum(nj.later>nj.after)),'correlation':float(corr(np.log(nj.after/nj.before),np.log(nj.later/nj.after)))}
c=pd.read_csv('corte369.csv')
R['corte']=c.groupby('month').unidentified.sum().to_dict()
f=pd.read_csv('filosa369.csv')
R['filosa']={'records':len(f),'overlap':int(f.possible_overlap.sum()),'treatments':f.groupby(['test','treatment']).value.agg(['size','mean']).reset_index().to_dict('records')}
assert len(c)==136 and len(f)==94 and len(nj)==6
Path('trade369.json').write_text(json.dumps(R,allow_nan=False,indent=2,default=int)+'\n')

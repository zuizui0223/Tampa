"""Annual count responses conditioned on regional buoy timing. No individual fate inference."""
from pathlib import Path
exec(Path('analysis/369_trade.py').read_text().split('tr.to_csv')[0])
import json,itertools
net=pd.read_csv('data/370/network.csv',index_col=0)
assert net.index.is_unique and len(net)==32 and (net.n==2208).all()
fl=pd.read_csv('data/370/florida.csv')
R=dict(site_hours=int(net.n.sum()),unique_cells=len(net.drop_duplicates(['cell_lat','cell_lon'])),florida_max15=fl.loc[fl.day4_low_to_high_m.str.endswith('|15'),'species'].tolist())
net=net[(net.nearest_m<=250)&(net.snap_m<=250)].copy()
net['reverse_ha']=2*net.reachable_ha-net.aligned_ha
R.update(eligible=list(net.index),offset_m=[float(x) for x in net.offset_m.quantile([0,.5,1])])
b=ne.assign(year=B.Year,date=pd.read_csv('data/365/key.csv',index_col=0).date).join(ev.set_index(['site','date']),on=['site','date'],validate='m:1')
b['line']=b.index.str.rsplit('.',n=1).str[0]
rows=[]
for site in net.index:
 region=site[:2]
 sub=b[b.site==site]
 pool=V.loc[b.index[b.region==region],tr.dropna(subset=traits).index].sum()
 for year in [2020,2021]:
  before,after=[sub[sub.year==y].set_index('line',drop=False).assign(key=lambda f:f.line+'.'+str(y)) for y in [year-1,year]]
  idx=before.index.intersection(after.index)
  if not len(idx):continue
  assert before.age98.nunique(dropna=False)==after.age98.nunique(dropna=False)==1
  a0,a1=before.age98.iloc[0],after.age98.iloc[0]
  if np.isnan(a0+a1):continue
  phase=('repeat' if a0>=0 else 'event') if a1>=0 else ('follow' if a0>=0 else 'quiet')
  for species in pool.index[pool>0]:
   old,newcount=[V.loc[h.loc[idx,'key'],species].mean() for h in [before,after]]
   rows.append([site,region,year,species,phase,len(idx),a0,a1,old,newcount])
P=pd.DataFrame(rows,columns=['site','region','year','species','phase','lines','age0','age1','before','after']).join(tr[traits],on='species')
P.to_csv('panel370.csv',index=False)
def fit(q,metric='reachable_ha',terms=traits,perm=False,occ=False,local=False):
 q=q.sort_values(['site','year','species'])
 sites=sorted(q.site.unique())
 reg=sorted(q.region.unique())
 C=np.log2(1+net.loc[sites,metric].to_numpy())
 rows=pd.Index(sites).get_indexer(q.site)
 H=q[terms].to_numpy(float)
 prev=np.log1p(q.before.to_numpy())
 y=np.log1p(q.after.to_numpy()) if not occ else (q.after.to_numpy()>0).astype(float)
 F=pd.get_dummies(pd.DataFrame(dict(s=q.site+q.year.astype(str),t=q.region+q.year.astype(str)+q.species)),dtype=float)
 Z=np.column_stack([F,prev])
 if local:Z=np.column_stack([Z,H*np.log1p(net.loc[q.site,'local_ha'].to_numpy())[:,None]])
 M=np.eye(len(q))-Z@np.linalg.pinv(Z)
 def solve(x):
  X=M@(H*x[rows,None])
  if np.linalg.matrix_rank(X,tol=1e-8)<len(terms):return None
  return np.linalg.lstsq(X,M@y,rcond=None)[0]
 beta=solve(C)
 out=dict(sites=len(sites),species=int(q.species.nunique()),n=len(q),regions=reg,positive_before=int((q.before>0).sum()),positive_after=int((q.after>0).sum()))
 if beta is None:return dict(out,unidentified=True)
 out['beta']=dict(zip(terms,beta.tolist()))
 if perm:
  rng=np.random.default_rng(370)
  blocks=[C[[s[:2]==r for s in sites]] for r in reg]
  from math import factorial,prod
  full=prod(factorial(len(g)) for g in blocks)<=25000
  draws=itertools.product(*(itertools.permutations(g) for g in blocks)) if full else ([rng.permutation(g) for g in blocks] for i in range(4999))
  null=[solve(np.concatenate(x)) for x in draws]
  vals=np.array([x for x in null if x is not None])
  p=((np.abs(vals)>=np.abs(beta)-1e-10).sum(axis=0)+int(not full))/(len(vals)+int(not full))
  out.update(exact=full,draws=len(vals),p=dict(zip(terms,p.tolist())))
 return out
for phase in ['event','follow','quiet','all']:
 q=P if phase=='all' else P[P.phase==phase]
 res=R[phase]=dict(sites=sorted(q.site.unique()),main=fit(q,perm=True),presence=fit(q,occ=True),local=fit(q,local=True))
 for metric in ['aligned_ha','reverse_ha','inner_ha','separate_ha','raw_ha']:
  res[metric]=fit(q,metric,perm=True)
 res['omit']={r:fit(q[q.region!=r]) for r in sorted(q.region.unique())}
 res['single']={r:{t:fit(h,terms=[t])['beta'][t] if h[t].nunique()>1 and h.site.nunique()>1 else None for t in traits} for r,h in q.groupby('region')}
 res['prior_presence']=fit(q[q.before>0])
 res['first_detection']=fit(q[q.before==0],occ=True)
 res['omit_site']={s:fit(q[q.site!=s]).get('beta') for s in res['sites']}
 print(phase,res['main'],res['single'])
print(R['eligible'])
# Paired phase test. Reuse a single landscape permutation across both phases.
paired=sorted(set(R['follow']['sites'])&set(R['event']['sites']))
assert len(paired)==8
common=[]
for site in paired:
 h=b[b.site==site]
 lines=set.intersection(*[set(g.line) for _,g in h.groupby('year')])
 ids=h[h.line.isin(lines)]
 for j in P.species[P.site==site].unique():
  vals=[np.log1p(V.loc[g.index,j].mean()) for _,g in ids.groupby('year',sort=True)]
  common.append([site,site[:2],j,len(lines),*vals])
paired_data=pd.DataFrame(common,columns=['site','region','species','lines','pre','middle','last']).join(tr[traits],on='species')
paired_data.to_csv('matched370.csv',index=False)
def phase_test(metric):
 h=paired_data
 H=h[traits].to_numpy()
 F=pd.get_dummies(pd.DataFrame(dict(s=h.site,t=h.region+h.species)),dtype=float)
 def adj(prev):
  Z=np.column_stack([F,prev])
  return np.eye(len(h))-Z@np.linalg.pinv(Z)
 A,B2=adj(h.pre),adj(h.middle)
 x=np.log2(1+net.loc[paired,metric].to_numpy())
 def est(c):
  X=H*c[pd.Index(paired).get_indexer(h.site),None]
  first=np.linalg.lstsq(A@X,A@h.middle,rcond=None)[0]
  nextyear=np.linalg.lstsq(B2@X,B2@h['last'],rcond=None)[0]
  return np.array([first,nextyear,nextyear-first])
 obs=est(x)
 null=np.array([est(np.r_[i,j]) for i in itertools.permutations(x[:4]) for j in itertools.permutations(x[4:])])
 out={}
 for k,lab in enumerate(['event','follow','difference']):
  p=(abs(null[:,k])>=abs(obs[k])-1e-10).mean(axis=0)
  out[lab]={t:[float(e),float(f)] for t,e,f in zip(traits,obs[k],p)}
 # Joint permutation reference for the four trait differences.
 z=np.abs(null[:,2])/null[:,2].std(axis=0)
 out['maxT']=dict(zip(traits,((z.max(axis=1)[:,None]>=abs(obs[2])/null[:,2].std(axis=0)-1e-10).mean(axis=0)).tolist()))
 return out
def losscheck(h):
 F=pd.get_dummies(pd.DataFrame(dict(s=h.site,t=h.region+h.species)),dtype=float)
 X=h[traits].to_numpy()*np.log2(1+net.loc[h.site,'reachable_ha'].to_numpy())[:,None]
 def slope(prev,y):
  Z=np.column_stack([F,prev])
  M=np.eye(len(h))-Z@np.linalg.pinv(Z)
  if np.linalg.matrix_rank(M@X,tol=1e-8)<4:return np.nan
  return np.linalg.lstsq(M@X,M@y,rcond=None)[0][1]
 value=slope(h.middle,h['last'])-slope(h.pre,h.middle)
 return None if not np.isfinite(value) else float(value)
R['swim_omit']={col:{s:losscheck(paired_data[paired_data[col]!=s]) for s in sorted(paired_data[col].unique())} for col in ['region','site','species']}
R['matched']={m:phase_test(m) for m in ['reachable_ha','aligned_ha','reverse_ha','separate_ha','inner_ha']}
print(R['matched']['reachable_ha'])
Path('connect370.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')

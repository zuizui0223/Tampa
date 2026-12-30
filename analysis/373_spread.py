"""Equal observed totals, equal matched effort, and conditional spatial dispersion."""
from pathlib import Path
exec(Path('analysis/370_connect.py').read_text().split('rows=[]')[0])
from scipy.special import expit
rows=[]
for site,h in b.groupby('site'):
 for yr in (2019,2020):
  nxt=yr+(2 if site.startswith('AK') else 1)
  idx=sorted(set(h.line[h.year==yr])&set(h.line[h.year==nxt]))
  if len(idx)<3:continue
  ids=lambda y:[l+'.'+str(y) for l in idx]
  older=V.reindex(ids(2019))
  a0,a1=[h.loc[ids(y),'age98'].iloc[0] for y in [yr,nxt]]
  phase='unknown' if np.isnan(a0+a1) else ('repeat' if a0>=0 else 'event') if a1>=0 else ('follow' if a0>=0 else 'quiet')
  for species in V.columns:
   x,y=[V.loc[ids(z),species].to_numpy(dtype=float) for z in (yr,nxt)]
   assert (x>=0).all() and np.allclose(x,np.round(x))
   if x.sum()<2:continue
   for i in range(-1,len(x)):
    u=x if i<0 else np.delete(x,i)
    n=int(u.sum())
    if n<2:continue
    own=0 if i<0 else int(x[i])
    mode='meadow' if i<0 else 'persist' if own else 'gain'
    seen=int(y.sum()>0 if i<0 else y[i]>0)
    spread=1-u@(u-1)/(n*(n-1))
    rows.append([site,site[:2],yr,nxt,phase,species,mode,'all' if i<0 else idx[i],len(x),own,n,int((u>0).sum()),spread,seen,int((y>0).sum()),int(y.sum()),older[species].iloc[i] if i>=0 and yr==2020 else np.nan])
f=pd.DataFrame(rows,columns='site region yr end phase species mode line effort own other occupied spread seen next_lines next_total older'.split())
assert f.spread.between(0,1).all()
f['upper']=f.line.str.contains('.U',regex=False).astype(float)
f['block']=f.site+f.yr.astype(str)+f.species
f['same']=f.species+f.region+f.yr.astype(str)
f['key']=f[['own','other','effort']].astype(str).agg('_'.join,axis=1)
f['annual']=f.end-f.yr==1
f.to_csv('panel373.csv',index=False)
def match(q,by='key',metric='spread',control=False):
 h=q[q.groupby(by)[metric].transform('std').gt(1e-9)].copy()
 if not len(h):return None
 # Equal weight to each meadow-species interval in the overlap sample.
 w=1/np.sqrt(h.groupby('block').seen.transform('size').to_numpy())
 x=h[metric].to_numpy()
 y=h.seen.to_numpy(float)
 Z=pd.get_dummies(h[by],dtype=float).to_numpy()
 if control:Z=np.column_stack([Z,pd.get_dummies(h.same,dtype=float),h.upper])
 P=np.linalg.pinv(w[:,None]*Z)
 def resid(v):return w*(v-Z@(P@(w*v)))
 t=resid(x)
 if t@t<1e-9:return None
 e=resid(y)
 beta=float(t@e/(t@t))
 G=pd.Series(t*e/(t@t)).groupby(h.site.to_numpy()).sum().to_numpy()
 null=np.random.default_rng(373).choice([-1,1],size=(9999,len(G)))@G
 return [len(h),h.block.nunique(),h.site.nunique(),h.species.nunique(),h[by].nunique(),int(h.seen.sum()),beta,float((1+(abs(null)>=abs(beta)-1e-11).sum())/10000)]
def general(h,metric='spread'):
 if len(h)<5:return None
 n=np.log1p(h.other.to_numpy())
 z=np.log1p(h.own.to_numpy())
 Z=np.column_stack([pd.get_dummies(h.same,dtype=float),h.effort,h.upper,n,n*n,z,z*z])
 w=1/np.sqrt(h.groupby('block').seen.transform('size').to_numpy())
 P=np.linalg.pinv(w[:,None]*Z)
 def resid(v):return w*(v-Z@(P@(w*v)))
 t=resid(h[metric].to_numpy())
 if t@t<1e-9:return None
 return float(t@resid(h.seen.to_numpy(float))/(t@t))
def forecast(q):
 scores=[]
 for site in q.site[q.yr==2020].unique():
  train=q[(q.site!=site)&(q.yr==2019)]
  test=q[(q.site==site)&(q.yr==2020)]
  h=pd.concat([train,test])
  n=len(train)
  y=train.seen.to_numpy(float)
  X=pd.get_dummies(h[['species','region']],dtype=float)
  for c in ['own','other']:
   X[c]=np.log1p(h[c])
   X[c+'2']=X[c]**2
  X['effort']=h.effort
  X['upper']=h.upper
  scoresite=[site,float(((test.seen-y.mean())**2).mean())]
  for k in ['base','spread','occupied']:
   A=X.copy()
   if k!='base':A[k]=h[k]
   U=A.to_numpy(float)
   U=(U-U[:n].mean(0))/np.maximum(.25,U[:n].std(0))
   U=np.column_stack([np.ones(len(U)),U])
   W=U[:n]
   L=np.diag([0]+[10]*(W.shape[1]-1))
   beta=np.zeros(W.shape[1])
   for _ in range(60):
    prob=expit(W@beta)
    step=np.linalg.solve(W.T@((prob*(1-prob))[:,None]*W)+L,W.T@(prob-y)+L@beta)
    beta-=step
    if abs(step).max()<1e-8:break
   else:raise ValueError('convergence')
   scoresite.append(float(((test.seen-expit(U[n:]@beta))**2).mean()))
  scores.append(scoresite)
 z=pd.DataFrame(scores,columns=['site','constant','base','spread','occupied']).set_index('site')
 gap=z.base-z.spread
 ci=np.quantile(np.random.default_rng(373).choice(gap.to_numpy(),size=(4999,len(gap))).mean(axis=1),[.025,.975])
 return dict(sites=len(z),scores=z.mean().to_dict(),better=int((gap>0).sum()),ci=ci.tolist())
R={}
for mode,d in f.groupby('mode'):
 q=d[d.annual].copy()
 q['within']=q.key+'_'+q.species
 out=R[mode]=dict(n=len(q),blocks=q.block.nunique(),sites=q.site.nunique(),taxa=q.species.nunique(),events=int(q.seen.sum()),exact=match(q),adjusted=match(q,control=True),within=match(q,'within'),occupied=match(q,metric='occupied'),general=general(q),forecast=forecast(q))
 out['sensitivity']={}
 for key,h in [('early',q[q.yr==2019]),('late',q[q.yr==2020]),('follow',q[q.phase=='follow']),('quiet',q[q.phase=='quiet']),('six_lines',q[q.effort==6]),('without_caprella',q[~q.species.str.startswith('Caprella ')]),('alaska_two_years',d[~d.annual]),('true_return',q[q.older>0])]:
  out['sensitivity'][key]=[len(h),int(h.seen.sum()),match(h),general(h)]
 out['omit']={r:match(q[q.region!=r]) for r in sorted(q.region.unique())}
 out['low']={str(n):{str(k):[len(g),int(g.seen.sum())] for k,g in h.groupby('occupied')} for n,h in q[(q.other<=5)&(q.effort==6)&(q.own==0)].groupby('other')}
 print('MAIN373',mode,{k:v for k,v in out.items() if k not in ('sensitivity','omit','low')})
for mode,o in R.items():print('RESULT373',mode,json.dumps(o,allow_nan=False,default=int))
Path('spread373.json').write_text(json.dumps(R,indent=2,allow_nan=False,default=int)+'\n')

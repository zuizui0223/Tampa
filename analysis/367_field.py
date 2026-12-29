"""Prediction under temporal and spatial holdouts. No grip ranking is inferred."""
from pathlib import Path
exec(Path('analysis/363_grip.py').read_text().split('def calculate')[0])
src=Path('analysis/366_modes.py').read_text()
exec('import ctypes as ct'+src.split('import ctypes as ct')[1].split('for rec in lab:')[0])
a=ne.copy()
a['date']=pd.read_csv('data/365/key.csv',index_col=0).date
a['year']=B.Year
a['tide']=B.TidalHeight
a['L']=B.LongestBladeLengthMean/1000
a['b']=B.LongestBladeWidthMean/1000
a['pred']=shr.gt(0).astype(float)
a=a[a.L.gt(0)&a.b.gt(0)&a.d.gt(0)&a.m.ge(0)&a.epiphytes.ge(0)].copy()
a['id']=a.index
a['line']=a.id.str.rsplit('.',n=1).str[0]
per=pd.read_csv('data/367/period.csv')
for lag,label in [(0,'day'),(7,'pre'),(-7,'post')]:
 q=per[per.lag==lag].set_index(['site','date'])
 a=a.join(q[['hs','dpd','apd','n']].add_prefix(label),on=['site','date'],how='inner',validate='m:1')
a=a.set_index('id',drop=False).sort_index()
assert a.index.is_unique
h=V.columns.intersection(high)
pool=V.columns.intersection(T.index[T.builder.notna()])
tot=V.loc[a.index,pool].sum(axis=1)
groups={'cling':h,'swim':V.columns.intersection(swim),'cal':['Caprella californica'],'lae':['Caprella laeviuscula']}
for j,c in groups.items():
 num=V.loc[a.index,c].sum(axis=1)
 a[j+'Seen']=num.gt(0).astype(float)
 a[j+'Share']=num/tot.replace(0,np.nan)
a['upper']=a.tide.eq('U').astype(float)
for c in ['d','L','b']:a[c]=np.log(a[c])
for c in ['epiphytes','m']:a[c]=np.log1p(1000*a[c])
ei=pd.read_csv('data/365/paired.csv').EI
options={'pre':('pre','dpd',.25,.5),'day':('day','dpd',.25,.5),'post':('post','dpd',.25,.5),'weak':('pre','dpd',.1,.5),'exposed':('pre','dpd',.5,.5),'apd':('pre','apd',.25,.5),'stiff':('pre','dpd',.25,.9),'soft':('pre','dpd',.25,.1)}
for j,(window,period,s,q) in options.items():
 u=s*np.pi*a[window+'hs']/a[window+period]
 t=rod(u.to_numpy(),a[window+period].to_numpy(),ei.quantile(q),b=np.exp(a.b.values),L=np.exp(a.L.values))
 a[j+'U']=u
 a[j+'ok']=t.ok.to_numpy()
 a[j+'ratio']=t.tip.to_numpy()
 a[j+'middle']=t.middle.to_numpy()
 print(j,len(a),t.ok.sum(),t.tip.median(),ei.quantile(q))
print(a.groupby(['region','year']).agg({'site':'nunique','line':'size','clingSeen':'sum','swimSeen':'sum','preok':'sum'}))
print(h.tolist(),a.line.nunique(),a.preU.describe())
from scipy.special import expit
from scipy.optimize import minimize
# Bounded predictions by penalized fractional logit. Same penalty across all specifications.
def predict(X,y,train,test,ridge):
 x=X[train]; mu=x.mean(0);sd=x.std(0);sd[sd<1e-8]=1
 Z=np.column_stack([np.ones(len(y)),(X-mu)/sd])
 z=Z[train];r=y[train]
 pen=np.full(Z.shape[1],float(ridge));pen[0]=.001
 def score(b):
  v=z@b
  return (np.logaddexp(0,v)-v*r).sum()+.5*b@(pen*b),z.T@(expit(v)-r)+pen*b
 res=minimize(score,np.zeros(len(pen)),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'maxiter':500})
 assert res.success or np.max(abs(res.jac))<.001,res.message
 return expit(Z[test]@res.x)
def cv(df,y,axis,j='pre',ridge=5,mode='ratio'):
 window,pername,_,_=options[j]
 f=df.dropna(subset=[y]).copy()
 # A held-out year only counts if another year at that site is available.
 if axis=='year':f=f[f.groupby('site').year.transform('nunique')>=2].copy()
 cat=pd.get_dummies(f['site' if axis=='year' else 'region'],dtype=float).values
 if axis=='region':cat=np.empty((len(f),0))
 base=np.column_stack([cat,f[['L','b','d','epiphytes','m','pred','upper']].values])
 hs=np.log(f[window+'hs'].values);p=np.log(f[window+pername].values)
 ok=f[j+'ok'].values
 ratio=np.where(ok,f[j+mode],1.)
 rigid=np.column_stack([base,hs,p])
 mech=np.log(ratio)
 designs={'habitat':base,'wave':rigid,'screen':np.column_stack([rigid,ok]),'moving':np.column_stack([rigid,ok,mech]),'empirical':np.column_stack([rigid,ok,(hs-p)*f.L,p*f.L])}
 obs=f[y].values
 scores=pd.DataFrame(index=f.index)
 for key,X in designs.items():
  v=np.zeros(len(f))
  for fold in f[axis].unique():
   test=f[axis].values==fold
   v[test]=predict(X,obs,~test,test,ridge)
  scores[key]=(obs-v)**2
 by=scores.groupby(f.site).mean()
 delta=by.screen-by.moving
 jack=[delta.drop(i).mean() for i in delta.index]
 return dict(n=len(f),sites=len(by),events=len(f.drop_duplicates(['site','date'])),valid=int(ok.sum()),errors=by.mean().to_dict(),improved=int((delta>0).sum()),delta=delta.mean(),wave_deltas=(by.habitat-by.wave).groupby(delta.index.str[:2]).mean().to_dict(),omit=[min(jack),max(jack)],regions=delta.groupby(delta.index.str[:2]).mean().to_dict())
R={'date_counts':a.drop_duplicates(['site','date']).groupby('region').size().to_dict(),'species':{k:V.loc[a.index,v0].gt(0).sum().to_dict() for k,v0 in groups.items() if k in ('cling','swim')},'main':{},'sensitivity':{}}
common=a[a.preok&a.postok&a.dayok]
for axis in ['year','site']:
 for group in groups:
  for metric in ['Seen','Share']:
   y=group+metric
   key=axis+'_'+y
   R['main'][key]=cv(a,y,axis)
   if group!='cling':continue
   r=R['sensitivity'][key]={}
   for j in options:r[j]=cv(a,y,axis,j)
   for j in ['pre','day','post']:r['common_'+j]=cv(common,y,axis,j)
   r['valid_only']=cv(a[a.preok],y,axis)
   r['middle']=cv(a,y,axis,mode='middle')
   for pen in [1,20]:r['ridge'+str(pen)]=cv(a,y,axis,ridge=pen)
a['season']=a.region+a.year.astype(str)
R['blocks']={}
for y in ['clingSeen','clingShare']:
 for axis in ['season','region']:
  R['blocks'][axis+y]=cv(a,y,axis)
# Reassign paired period/height among site dates in the same region-year.
# This checks for site-specific information beyond region-year level signals.
rng=np.random.default_rng(367)
events=a.drop_duplicates(['site','date']).reset_index(drop=True)
idx=events.reset_index().set_index(['site','date'])['index'].reindex(pd.MultiIndex.from_frame(a[['site','date']])).to_numpy()
shuffled=np.arange(len(events))
null={'clingSeen':[],'clingShare':[]}
for i in range(199):
 for _,block in events.groupby('season'):
  shuffled[block.index]=rng.permutation(block.index)
 X=np.log(events[['prehs','predpd']].values[shuffled[idx]])
 for y in null:
  keep=a[y].notna().values
  f=a[keep]
  base=np.column_stack([pd.get_dummies(f.region,dtype=float).values,f[['L','b','d','epiphytes','m','pred','upper']].values,X[keep]])
  obs=f[y].values
  losses=[]
  for site in f.site.unique():
   test=f.site.values==site
   losses.append(np.mean((obs[test]-predict(base,obs,~test,test,5))**2))
  null[y].append(np.mean(losses))
R['shuffle']={}
for y,values in null.items():
 obs=R['main']['site_'+y]['errors']['wave']
 R['shuffle'][y]=dict(observed=obs,median=np.median(values),p=(1+int(np.sum(np.array(values)<=obs)))/200)
Path('field367.json').write_text(json.dumps(R,separators=(',',':'),allow_nan=False,default=int)+'\n')
a[['id','site','date','preU','preok','preratio','premiddle','clingSeen','clingShare']].to_csv('audit367.csv',index=False,float_format='%.8g')

import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import t
out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
a=pd.read_csv('pred/rows.csv').rename(columns={'species.name.revised':'sp','Zostera marina':'grass','epiphytes':'epi'})
bins=['5.6','4','2.8','2','1.4','1','0.71','0.5']
sal=pd.read_csv('pred/sal.csv')
def date(x):return pd.to_datetime(x,format='%m/%d/%y',errors='coerce')
sal['lag']=(date(sal['sample.date'])-date(sal['wq.date'])).dt.days
log('lag',sal.lag.describe().to_dict(),sal.lag.isna().sum(),sal[~sal.lag.between(0,30)].location.unique().tolist())
log('salproblem',sal.loc[~sal.lag.between(0,30),['location','sample.date','wq.date','salinity']].drop_duplicates(['location','sample.date','wq.date']).values.tolist())
sal=sal[sal.lag.between(0,30)]
S=sal.groupby(['location','wq.date']).salinity.mean().groupby('location').mean()
a['sal']=a.location.map(S).fillna(-99)
a['day']=date(a.date).dt.dayofyear
a['event']=a.buoy.astype(str)+'_'+a.date
T=pd.read_csv('results/amphipods356.csv',index_col=0)
a=a[a.sp.isin(T.index[T.builder.notna()])].copy()
a=a[a.sp.map(a.groupby('sp').N.sum())>=50].copy()
log('missing',a[a[bins].isna().any(axis=1)|a.epi.lt(0)][['sp','sample.id','N','epi']].values.tolist())
a=a.dropna(subset=bins+['sal','epi']).query('epi>=0').copy()
a=a.groupby(['location','event','day','sample.id','sp','hs','period','grass','epi','sal','buoy'],as_index=False)[bins].sum()
a['N']=a[bins].sum(1)
a=a[a.N>0].reset_index(drop=True)
for h in [1,1.4,2]:
 a['p'+str(h)]=100*a[bins[:bins.index(str(h))+1]].sum(1)/a.N
a['rank']=0.;a['upper']=0.
for sp,g in a.groupby('sp'):
 c=g[bins].values.sum(0);F=(c.cumsum()-c/2)/c.sum()
 a.loc[g.index,'rank']=100*(g[bins].values@(1-F))/g.N
 a.loc[g.index,'upper']=100*(g[bins].values@(F<=.5))/g.N
 log('species',sp,int(c.sum()),len(g),g.location.nunique(),g.event.nunique(),np.array(bins)[F<=.5][-1],int(T.loc[sp,'builder']))
log('coverage',a.location.nunique(),a.event.nunique(),a['sample.id'].nunique(),a.N.sum(),S.min(),S.max(),a.sal.isna().sum())
a['x']=np.log2(a.grass);a['y']=np.log2(a.epi+.001)
b=a.drop_duplicates('sample.id').groupby('location')[['x','y','sal','hs','day','period']].mean()
for x in ['x','y']:
 a[x+'w']=a[x]-a.location.map(b[x]);a[x+'b']=a.location.map(b[x])-b[x].mean()
a['salt']=(a.sal-17)/5;a['time']=(a.day-b.day.mean())/10
a['wave']=(a.hs-.4)/.2
a['tube']=a.sp.map(T.builder)
a['animal']=a.sp.map(T.animal)
a['algae']=a.sp.map(T.macroalgae)
log('traits',a.groupby('sp')[['tube','animal','algae','sal']].mean().round(2).to_dict('index'))
log('corr',b.corr().hs.round(2).to_dict())
a.to_csv(out/'sizes.csv',index=False)
def fit(g,y,mode='main',trait='',wave='wave'):
 w=g[wave].values;X=g.xw.values;Y=g.yw.values;B=g.xb.values
 n=g.N.values; wt=n if mode=='N' else (np.ones(len(g)) if mode=='equal' else np.sqrt(n))
 if mode!='N':wt=wt/pd.Series(wt,index=g.index).groupby(g.sp).transform('sum').values
 fe=pd.get_dummies(g.sp,dtype=float).values
 if mode in ['within','FE','FEsal','base','traitsFE']:
  D=np.column_stack([X,Y,w*X,w*Y,g.salt*X,g.time*X])
  if mode=='FE':D=np.column_stack([X,Y,w*X,w*Y,g.time*X])
  if mode=='traitsFE':
   D=np.column_stack([X,Y,w*X,w*Y,g.time*X,X*g.tube,X*g.animal,X*g.algae,w*X*g.tube,w*X*g.animal,w*X*g.algae])
  if mode=='base':D=np.column_stack([X,Y,w*X])
  Z=np.c_[g[y].values,D];codes=pd.factorize(g.sp+'|'+g.location)[0]
  den=np.bincount(codes,weights=wt)
  Z-=np.column_stack([np.bincount(codes,weights=wt*v)[codes]/den[codes] for v in Z.T])
  v=Z[:,0];D=Z[:,1:]
 elif trait:
  h=g[trait].values
  D=np.column_stack([w,X,w*X,B,w*B,Y,g.yb,g.salt,g.time,w*h,X*h,w*X*h,fe])
  v=g[y].values
 else:
  D=np.column_stack([w,X,w*X,B,w*B,Y,g.yb,g.salt,g.time,fe])
  if mode=='joint':
   D=np.column_stack([D[:,:9],*[v for h in (g.tube,g.animal) for v in (w*h,X*h,w*X*h)],fe])
  if mode=='simple':D=np.column_stack([w,X,w*X,B,Y,g.yb,g.salt,g.time,fe])
  if mode=='nosal':D=np.delete(D,7,axis=1)
  if mode=='extra':D=np.column_stack([D,w*Y,g.salt*X,g.time*X])
  v=g[y].values
 wt=np.sqrt(wt)
 beta,_,r,_=np.linalg.lstsq(D*wt[:,None],v*wt,rcond=1e-9)
 if r<D.shape[1]:return None
 if mode in ['within','FE','base','FEsal']:return beta[[0,1,2]]
 if mode=='traitsFE':return beta[5:]
 if mode=='joint':return beta[9:15]
 if trait:return beta[[9,10,11]]
 return beta[:5] if mode!='simple' else beta[:3]
def report(g,y,mode='main',trait='',tag='all',wave='wave'):
 fun=lambda z:fit(z,y,mode,trait,wave)
 beta=fun(g)
 if beta is None:log('singular',tag,y,mode,trait);return
 jk=[fun(g[g.event!=e]) for e in g.event.unique()]
 if any(x is None for x in jk):log('partial',tag,y,mode,trait,beta.round(2).tolist());return
 m=len(jk);margin=t.ppf(.975,m-1)*np.std(jk,axis=0)*np.sqrt(m-1)
 log('fit',tag,y,mode,trait or '-',np.stack([beta,beta-margin,beta+margin,np.min(jk,0),np.max(jk,0)],axis=1).round(2).tolist())
for station,u in a.groupby('buoy'):
 w=pd.read_csv('waves/'+str(int(station))+'.csv')
 w.index=pd.to_datetime(dict(year=2018,month=w.MM,day=w.DD,hour=w.hh))
 w=w[['WVHT','DPD']].groupby(level=0).mean()
 for day,g in u.groupby('day'):
  time=pd.Timestamp(2018,1,1)+pd.Timedelta(days=int(day)-1)
  obs=w.reindex(pd.date_range(time-pd.Timedelta(days=7),periods=168,freq='h')).dropna().tail(140)
  assert abs(obs.WVHT.mean()-g.hs.mean())<1e-6
  a.loc[g.index,'peak']=(obs.WVHT.quantile(.95)-.65)/.3
  a.loc[g.index,'speed']=((np.pi*obs.WVHT/obs.DPD).mean()-.4)/.15
  a.loc[g.index,'recent']=(obs.WVHT.tail(48).mean()-.4)/.2
  a.loc[g.index,'flash']=(obs.WVHT.max()-1)/.4

g=a[a.sal>0]
log('strict',g.location.unique().tolist(),g.event.nunique(),g.N.sum(),g['sample.id'].nunique())
for y in ['p1.4','rank','upper','p1','p2']:
 report(a,y,'nosal')
 report(g,y,'main',tag='strict')
 report(a,y,'FE')
 report(a,y,'base')
 report(g,y,'FEsal',tag='strict')
 if y in ['p1.4','rank']:
  report(g,y,'joint',tag='strict')
  for wave in ['speed','peak','recent','flash']:
   report(a,y,'FE',tag=wave,wave=wave)
   report(g,y,'main',tag='s'+wave,wave=wave)
  for tag,d in [('common',a[a.sp.map(a.groupby('sp').N.sum())>=500]),('bay',a[a.buoy!=44099]),('noCap',a[~a.sp.str.contains('aprella')]),('tube',a[a.tube==1]),('free',a[a.tube==0])]:
   report(d,y,'FE',tag=tag)
  for sp,d in a.groupby('sp'):
   if d.location.nunique()>=10:report(d,y,'FE',tag=sp.replace(' ','_'))
for y in ['p1.4','rank']:
 report(a,y,'traitsFE')
 for tag,sub in [('bay',a[a.buoy!=44099]),('common',a[a.sp.map(a.groupby('sp').N.sum())>=500])]:
  report(sub,y,'nosal',tag=tag)
 for h,x in a.groupby('sp'):
  log('raw',h,x.location.nunique(),int(x.N.sum()),round(np.average(x[y],weights=x.N),3),y)
 for tag,sub in [('all',a),('bay',a[a.buoy!=44099])]:
  for code in ['tube','animal','algae']:
   for k in [0,1]:report(sub[sub[code]==k],y,'FE',tag=tag+code+str(k))
a['sal']=a.sal.replace(-99,np.nan)
a.to_csv(out/'checked.csv',index=False)

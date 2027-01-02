import numpy as np,pandas as pd,json
from scipy.stats import t
def emit(*x): print('R539',json.dumps(x,allow_nan=False,default=int))
p=pd.read_csv('paired524.csv')
sp=[x for x in pd.read_csv('results/amphipods356.csv',index_col=0).index if x+'1' in p]
base=['U1','A1','D1','M1','E1','M0','E0']
d=p[p.lag==2].dropna(subset=base+['mean1']).reset_index(drop=True)
assert len(d)==164 and len(sp)==23
def fit(a,cols,y='mean1',targets=['M0'],w=True):
 a=a.dropna(subset=cols+[y])
 x=a[cols];x=(x-x.mean())/x.std(ddof=0)
 x["M0"]=x.M0*(a.M0.std(ddof=0)/d.M0.std(ddof=0))
 X=np.column_stack([x,pd.get_dummies(a.Region1,dtype=float)])
 Y=a[y].values
 wt=np.sqrt(a.n.to_numpy()) if w else np.ones(len(a))
 X=X*wt[:,None];Y=Y*wt
 if np.linalg.matrix_rank(X)<X.shape[1]:return None
 pi=np.linalg.pinv(X)
 b=pi@Y
 h=(X*pi.T).sum(1)
 if h.max()>.999999:return None
 se=np.linalg.norm(pi*((Y-X@b)/(1-h)),axis=1)
 vals=[]
 for v in targets:
  i=cols.index(v);vals.append([round(float(k),6) for k in (b[i],se[i],2*t.sf(abs(b[i]/se[i]),len(a)-len(b)))])
 return [len(a),len(b),*vals]
g=d.groupby('site1')
a=g.mean(numeric_only=True);a['Region1']=g.Region1.first();a['n']=g.size()
def counts(i):
 return g[[j+i for j in sp]].sum().values
C,D=counts('0'),counts('1')
P,Q=[x/np.maximum(1,x.sum(1,keepdims=True)) for x in [C,D]]
a['turn']=abs(P-Q).sum(1)/2
a['loss']=((C>0)&(D==0)).sum(1)
a['gain']=((C==0)&(D>0)).sum(1)
a['jacc']=(a.loss+a.gain)/((C+D)>0).sum(1)
a['N0']=np.log1p(a.amp0);a['N1']=np.log1p(a.amp1)
tr=pd.read_csv('results/amphipods356.csv',index_col=0).loc[sp]
f=tr.best_eel.fillna(0).values>0
for i,X in enumerate([P,Q]):
 a['leaf'+str(i)]=X[:,f].sum(1)
 a['known'+str(i)]=X[:,tr.best_eel.notna()].sum(1)
a['shift']=a.leaf1-a.leaf0
a['drop']=g.apply(lambda v:(v.M0-v.M1).clip(lower=0).mean(),include_groups=False)
a['switch']=a['drop']*a.leaf1
B=np.sqrt(Q)-np.sqrt(P)
u,z,v=np.linalg.svd(B-B.mean(0),full_matrices=False)
for i in range(3):a['pc'+str(i)]=u[:,i]*z[i]
url='https://raw.githubusercontent.com/lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/'
meta=pd.read_csv(url+'combined_site_metadata.csv',encoding='latin1')
temp=pd.read_csv(url+'monthly_mean_temps_mur_g1sst_9y_sites.csv')
meta['id']=meta.Region+'.'+meta.SiteCode
for c in ['TransectBeginDecimalLatitude','TransectBeginDecimalLongitude','Salinity']:meta[c]=pd.to_numeric(meta[c],errors='coerce')
coords=meta.groupby('id')[['TransectBeginDecimalLatitude','TransectBeginDecimalLongitude']].median().reindex(a.index)
emit('coord',coords.fillna(-999).values.tolist())
lat,lon=np.radians(coords.values.T)
assert np.all((lat>0)&(lon<0))
dist=12742*np.arcsin(np.sqrt(np.sin((lat[:,None]-lat)/2)**2+np.outer(np.cos(lat),np.cos(lat))*np.sin((lon[:,None]-lon)/2)**2))
reg=a.Region1.values
dist[(reg[:,None]!=reg)|np.eye(len(a),dtype=bool)]=np.inf
emit('km',np.quantile(dist.min(1),[0,.25,.5,.75,1]).tolist())
temp['id']=temp.Region+'.'+temp.Site
temp['year']=temp.Month.str[:4].astype(int)
a['sal']=meta.groupby('id').Salinity.median()
a['sst']=temp.groupby('id').MonthlyMeanTemp.mean()
a['season']=temp.groupby('id').MonthlyMeanTemp.std()
for yr in [2019,2021]:
 a['sst'+str(yr)]=temp[temp.year==yr].groupby('id').MonthlyMeanTemp.mean()
 a['sal'+str(yr)]=meta[meta.Year==yr].groupby('id').Salinity.median()
for j in ['A','D','PercentSeagrassMean','LongestBladeWidthMean','PrevalenceMean','E','M','mean','sst','sal']:
 k,l=('2019','2021') if j in ['sst','sal'] else ('0','1')
 a[j+'avg']=(a[j+k]+a[j+l])/2
 x=a[[j+k,j+l]].dropna()
 emit('repeat',j,len(x),x.corr().iloc[0,1],(x-x.groupby(a.Region1).transform('mean')).corr().iloc[0,1])
def flow(dist,L):
 w=np.exp(-(dist-dist.min(1)[:,None])/L);w/=w.sum(1,keepdims=True)
 return w
def source(w):
 return w@(C/a.n.values[:,None])
R=(reg[:,None]==reg)&(~np.eye(len(a),dtype=bool))
pool=(R@C)>0
emit('pool',[(int(((C==0)&m).sum()),int(((C==0)&m&(D>0)).sum())) for m in [pool,~pool]])
for j in np.unique(reg):
 k=(reg==j)[:,None]
 emit('region',j,[(int(((C==0)&m&k).sum()),int(((C==0)&m&(D>0)&k).sum())) for m in [pool,~pool]])
a['possible']=(pool&(C==0)).sum(1)
a['frompool']=((C==0)&pool&(D>0)).sum(1)
a['novel']=a.gain-a.frompool
a['newleaf']=np.log1p((D[:,f]*(C[:,f]==0)).sum(1)/a.n)
a['oldleaf']=np.log1p((D[:,f]*(C[:,f]>0)).sum(1)/a.n)
for cols in [['possible'],['frompool','novel'],['newleaf','oldleaf'],['sst2019'],['sal2019'],['LongestBladeWidthMeanavg','sal','PrevalenceMeanavg'],['gain','loss','sal','LongestBladeWidthMeanavg','mean0']]:
 b=a.dropna(subset=cols)
 emit('path',cols,len(b),fit(b,base),fit(b,base+cols,targets=['M0']+cols))
pp=p[(p.lag==1)&(p.Year==2020)&p.line.isin(d.line)]
for key in ['M','E','A','D']:
 a[key+'mid']=pp.groupby('site1')[key+'1'].mean()
 b=a.dropna(subset=[key+'mid'])
 emit('middle',key,len(b),b.Region1.value_counts().to_dict(),fit(b,base),fit(b,base+[key+'mid'],targets=['M0',key+'mid']))

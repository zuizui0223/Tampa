exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R554'))
h=np.load('time507.npz')
ra=pd.read_csv('results/raft545.csv')
R=np.isin(sp,ra.taxon)
T=np.isin(sp,ra[ra.grade.isin(['field','review'])].taxon)
H=np.full(C.shape,np.nan);H1=H.copy();H0=H.copy()
for k in [1,10]:
 hh=h['t'][k].mean((1,2))/140
 for i,key in enumerate(a.index):
  for vec,years in [(H,['2019','2020','2021']),(H1,['2021']),(H0,['2019','2020'])]:
   mask=np.array([x.startswith(key+'.') and x[-4:] in years for x in h['ids']])
   if mask.any():vec[i,[sp.index(j) for j in h['names']]]=hh[mask].mean(0)
 if k==1:Href=H.copy();Hearly=H0.copy();Hlate=H1.copy()
W=a.LongestBladeWidthMean1.to_numpy()*1e-3
L=a.LongestBladeLengthMean1.to_numpy()*1e-3
density=a.D1.apply(np.expm1).to_numpy()
cap=1-np.exp(-W*L*density)
emit('capture',float(cap.min()),float(cap.max()))
F=C/a.n.values[:,None]
P0=np.isfinite(dist).astype(float)
def transport(U,V,life=2,L0=20):
 east=(lon[:,None]-lon)*np.cos((lat[:,None]+lat)/2)
 north=lat[:,None]-lat
 scale=np.maximum(1e-8,np.hypot(east,north))
 speed=np.hypot(U,V)
 cos=(east[:,:,None]*U+north[:,:,None]*V)/scale[:,:,None]/np.maximum(speed,1e-8)
 wt=np.exp(-dist/L0)
 dur=dist[:,:,None]/(86.4*np.maximum(speed,.001))
 out=[P0,wt,wt*np.nanmean(np.exp(-dur/life),2)]
 for sign in [1,-1]:
  out.append(wt*np.nanmean(np.exp(2*(sign*cos-1)-dur/life),2))
 return out
from scipy.stats import rankdata
def auc(x,y):
 n=y.sum();return float((rankdata(x)[y].sum()-n*(n+1)/2)/n/(len(y)-n))
def scores(x,mask):
 y=D[mask]>0
 if y.sum()==0 or (~y).sum()==0:return [len(y),int(y.sum()),None,None,0]
 means=[]
 for r in set(reg):
  for j in range(len(sp)):
   ok=mask[:,j]&(reg==r);z=D[ok,j]>0
   if z.any() and not z.all():means.append(auc(x[ok,j],z))
 return [len(y),int(y.sum()),round(auc(x[mask],y),4),round(np.mean(means),4) if means else None,len(means)]
b=pd.read_csv('local553.csv',parse_dates=['date'])
cap=1-np.exp(-a.LongestBladeWidthMean0.values*a.LongestBladeLengthMean0.values*1e-6*np.expm1(a.D0.values))
# Use all 30 baseline sources, compare only lines with intermediate counts.
m=p[(p.lag==1)&(p.Year==2020)&p.line.isin(d.line)].set_index('line')
old=d.set_index('line')
for j in np.where(f)[0]:
 for i in np.where((C[:,j]==0)&(D[:,j]>0))[0]:
  m0=m[m.site1==a.index[i]][sp[j]+'1'].dropna()
  emit('middle',a.index[i],sp[j],len(m0),m0.sum(),int(D[i,j]),float(a.mean0.iloc[i]),float(a.mean1.iloc[i]))
k=[j+'1' for j in sp]
m=m.dropna(subset=k);e=old.loc[m.index].copy()
for i,j in enumerate(sp):e['m'+str(i)]=m[j+'1']
e=e.groupby('site1')
B=e[['m'+str(i) for i in range(len(sp))]].sum().values
A=e[[j+'0' for j in sp]].sum().values
Y=e.mean1.mean()-e.mean0.mean()
new=np.log1p(np.sum((A[:,f]==0)*B[:,f],1)/e.size())
emit('ordered',len(new),new[new>0].to_dict(),Y.groupby(new>0).mean().to_dict(),float(Y.corr(new)))

new=new.reindex(a.index)
a['nov']=new
a['end']=np.log1p((D[:,f]*(C[:,f]==0)).sum(1)/a.n)
a['midscar']=Y.reindex(a.index)

end=e[[j+'1' for j in sp]].sum().values
obs=np.log1p(np.sum((A[:,f]==0)*end[:,f],1)/e.size())
ctrl=a.loc[Y.index].copy()
emit('balancedN',int(e.size().sum()),ctrl.Region1.nunique())
ctrl['prior']=e.mean0.mean()
ctrl['mid']=new
ctrl['current']=obs
ctrl['change']=Y

ids=a.index.get_indexer(ctrl.index)
I=np.where((A==0)&(B>0))
emit('events',[(str(ctrl.index[i]),sp[j],int(B[i,j]),int(end[i,j])) for i,j in zip(*I) if f[j]])
for start,stop in [('2019-09-01','2020-05-01'),('2019-07-01','2020-06-01')]:
 q=b[(b.date>=start)&(b.date<stop)].dropna()
 U,V=[q.pivot(index='site',columns='date',values=j).reindex(a.index).values for j in ['u','v']]
 W=transport(U,V)
 sel=(A==0)&(C[ids]==0)&f
 mask=np.zeros_like(C,dtype=bool);mask[ids]=sel
 D[:]=0;D[ids]=B
 for flag,hold in [('full',np.ones_like(H)),('earlier',Hearly)]:
  mask2=mask&np.isfinite(hold)
  loads=[w@F for w in W]+[(W[3]@F)*cap[:,None]*hold]
  emit('lead',start,flag,*[scores(x,mask2) for x in loads])
  for k in [1,3,5]:
   use=np.isfinite(hold[ids][:,f]).all(1)
   y=ctrl.change.values[use]
   z=np.log1p(np.nansum(loads[k]*mask2,axis=1))[ids][use]
   X=pd.get_dummies(ctrl.Region1[use],dtype=float).values
   M=np.eye(len(X))-X@np.linalg.pinv(X)
   if np.std(M@z)>0:emit('scar',start,flag,k,len(y),float(np.corrcoef(M@z,M@y)[0,1]))

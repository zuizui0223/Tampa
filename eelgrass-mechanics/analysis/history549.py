exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R549'))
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
def cv(x,mask,y):
 losses=[[],[],[]]
 for i in np.where(mask)[0]:
  k=mask.copy();k[i]=False
  cov=np.column_stack([a[base+['mean0']].values,np.log1p(x),np.log1p((C[:,f]==0).astype(int)*D[:,f]).sum(1)])
  sd=cov[k].std(0)
  Z=np.clip((cov-cov[k].mean(0))/np.maximum(sd,1e-7),-3,3)
  for j in range(3):
   X=np.column_stack([np.ones(len(a)),pd.get_dummies(reg,dtype=float),Z[:,:8+j]])
   regu=5*np.eye(X.shape[1]);regu[0,0]=0
   beta=np.linalg.solve(X[k].T@X[k]+regu,X[k].T@y[k])
   losses[j].append((np.clip(X[i]@beta,0,1)-y[i])**2)
 return np.mean(losses,axis=1).round(6).tolist()
def evaluate(label,mats):
 for group,sel in [('all',np.ones(len(sp),bool)),('raft',R),('strict',T),('leaf',f)]:
  ok=(C==0)&sel
  emit('scores',label,group,*[scores(mat@F,ok) for mat in mats])
  if group=='leaf':
   for name,hold in [('all',np.ones_like(H)),('proxy',Href),('early',Hearly),('end',Hlate),('strong',H)]:
    m=ok&np.isfinite(hold)
    vals=[x@F for x in mats]
    vals+=[vals[3]*cap[:,None],vals[3]*cap[:,None]*hold,vals[1]*cap[:,None]*hold]
    good=np.isfinite(hold[:,f]).all(1)
    emit('phys',label,name,*[scores(x,m) for x in vals])
    if good.sum()>=10:
     for k in [1,3,5,6]:
      load=np.nansum(vals[k]*ok,axis=1)
      emit('cv',label,name,k,int(good.sum()),cv(load,good,a.mean1.values))
   for i,j in zip(*np.where(ok&(D>0))):
    emit('case',label,a.index[i],sp[j],*[float((w@F)[i,j]) for w in mats],float(cap[i]),float(Href[i,j]) if np.isfinite(Href[i,j]) else None)
b=pd.read_csv('drift544.csv',parse_dates=['time']).dropna()
q=b[(b.time>='2019-07-01')&(b.time<'2021-05-01')]
for radius in [200,300]:
 U=np.full((len(a),len(q)),np.nan);V=U.copy()
 for i,(yy,xx) in enumerate(coords.values):
  km=np.hypot((q.lat-yy)*111,(q.lon-xx)*111*np.cos(np.radians(yy)))
  near=km<=radius
  U[i,near]=q.u[near];V[i,near]=q.v[near]
  emit('coverage',radius,a.index[i],near.sum(),q[near].id.nunique(),float(km.min()))
 keep=np.isfinite(U).any(0)
 if np.isfinite(U).any(1).all():evaluate('gdp'+str(radius),transport(U[:,keep],V[:,keep]))

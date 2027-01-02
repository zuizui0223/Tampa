exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R556'))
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
q=b[(b.date>='2019-07-01')&(b.date<'2021-05-01')].dropna()
U,V=[q.pivot(index='site',columns='date',values=j).reindex(a.index).values for j in ['u','v']]
c0=1-np.exp(-a.LongestBladeWidthMean0.values*a.LongestBladeLengthMean0.values*1e-6*np.expm1(a.D0.values))
T=transport(U,V)
y=a.mean1.values
for name,h0 in [('all',np.ones_like(H)),('proxy',Href),('early',Hearly),('late',Hlate)]:
 mask=np.isfinite(h0[:,f]).all(1)
 for group in ['all','withoutBBC']:
  ix=mask&(True if group=='all' else a.index!='BB.C')
  base0=a[base+['mean0']].values
  def score(val,by,pen=5):
   x=np.column_stack([base0,val])
   loss=[];betas=[]
   for i in np.unique(by[ix]):
    trn=ix&(by!=i);test=ix&(by==i)
    z=np.clip((x-x[trn].mean(0))/np.maximum(x[trn].std(0),1e-8),-3,3)
    X=np.column_stack([np.ones(len(a)),pd.get_dummies(reg,dtype=float),z])
    P=np.eye(X.shape[1])*pen;P[0,0]=0
    b1=np.linalg.solve(X[trn].T@X[trn]+P,X[trn].T@y[trn])
    betas.append(b1[-1])
    loss.append(np.mean((np.clip(X[test]@b1,0,1)-y[test])**2))
   return [round(float(np.mean(loss)),6),round(float(np.median(betas)),5),int((np.array(betas)>0).sum()),len(loss)]
  def load(m,w,src=F):
   return np.log1p(np.nansum((m@src)*w*(C==0)*f,axis=1))
  actual=np.log1p(np.sum(D*(C==0)*f,1)/a.n.values)
  macro=F*np.expm1(a.M0.values[:,None])
  x=load(T[3],cap[:,None]*h0,macro)
  if group=='all':emit('support',name,int((x[ix]>0).sum()),[(a.index[i],round(float(x[i]),4),round(float(actual[i]),3)) for i in np.where(ix&(x>0))[0]])
  for tag,w in [('base',np.zeros(len(a))),('actual',actual),('macro',x),('distance',load(T[1],cap[:,None]*h0,macro)),('reverse',load(T[4],cap[:,None]*h0,macro)),('flow',load(T[3],1,macro)),('prior',load(T[3],c0[:,None]*h0,macro)),('joint',np.column_stack([actual,x])),('other',np.column_stack([x,actual]))]:
   for pen in [1,5,20]:
    emit('fit',name,group,tag,pen,score(w,a.index.values,pen),score(w,reg,pen))
  if name=='proxy' and group=='all':
   for j in a.index[ix]:
    ix=mask&(a.index!=j)
    emit('omit',j,score(np.zeros(len(a)),a.index.values),score(x,a.index.values),score(actual,a.index.values))

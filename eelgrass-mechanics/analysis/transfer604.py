from pathlib import Path
import pandas as pd
out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
p=Path('inputs')
z=pd.read_csv(p/'ZEN.csv',na_values=['nd'])
log('ZEN',z.shape,z.groupby('Ocean').size().to_dict(),z.Site.nunique(),z[['Sheath_Width_cm','Longest_Leaf_Length_cm','Mean_Shoots_Zmarina_per_m2']].dropna().shape if 'Mean_Shoots_Zmarina_per_m2' in z else list(z.columns)[:34])
j=pd.read_excel(p/'JP.xlsx')
log('JP',j.groupby('Lagoon').size().to_dict(),j.Site.nunique(),j.dropna(subset=['Shoot_density','Shoot_height','Epi']).shape)
dk=pd.read_excel(p/'DK.xlsx',header=None)
for i,row in dk.fillna('').iterrows():
 if i<8 or any(x in str(row.tolist()).lower() for x in ['gammar','amphi','caprel','coroph','jassa']):log('DK',i,row.tolist())
sw=next(p.glob('10689*'))
for k in ['Fauna identity','Eelgrass leaf length','Shoot density']:
 t=pd.read_excel(sw,sheet_name=k)
 log(k,t.shape,t.iloc[:,:3].groupby(list(t.columns[:2])).size().to_dict() if k=='Fauna identity' else t.iloc[:,:2].values.tolist()[:11])
e=pd.read_csv(next(p.glob('*epifaunal*')),encoding_errors='replace')
log('US',e.shape,e.columns.tolist(),e.nunique().to_dict())
log('US taxa',e['species.name.revised'].value_counts().head(33).to_dict())
import numpy as np,pandas as pd,json,sys
from scipy.special import expit
from scipy.optimize import minimize
f=pd.read_csv('panel475.csv')
assert len(f)==1068 and f.id.nunique()==178 and f.taxon.nunique()==6
f['epi']=np.log1p(f.epiphytes*1000)
f['macro']=np.log1p(f.m*1000)
f['blade']=np.log1p(f.area)
f['density']=np.log(f.d)
f['upper']=f.tide.eq('U').astype(float)
f['H']=f.filter(regex='^a_').mean(axis=1)
f['logN']=np.log1p(f.num)
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 base=np.column_stack([pd.get_dummies(z.taxon,dtype=float),z[['density','epi','macro','pred','upper','blade']],np.log(z[['prehs','predpd']])])
 bio=z[['epi','macro','pred']].values
 hold=z.filter(regex='^a_').values
 for axis in ['region','pair']:
  z['pair']=np.where(z.region.isin(['OR','WA']),'north','south')
  P=np.zeros((len(z),5))
  for key in z[axis].unique():
   test=z[axis].eq(key).values;train=~test
   def scale(X):
    a=X[train];return (np.clip(X,a.min(0),a.max(0))-a.mean(0))/np.maximum(a.std(0),1e-8)
   def fit(X):
    X=np.column_stack([np.ones(len(y)),scale(X)])
    A=X[train];b=y[train];pen=np.full(X.shape[1],5.);pen[0]=.001
    def loss(t):
     v=A@t
     return (np.logaddexp(0,v)-v*b).sum()+.5*t@(pen*t),A.T@(expit(v)-b)+pen*t
    res=minimize(loss,np.zeros(len(pen)),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'maxiter':500})
    assert res.success or max(abs(res.jac))<.001
    return expit(X[test]@res.x)
   P[test,0]=fit(base)
   P[test,1]=fit(base[:,:6])
   for h in hold.T:
    P[test,2]+=fit(np.column_stack([base,h]))/36
    P[test,3]+=fit(np.column_stack([base[:,:11],z.blade+h,base[:,12:]]))/36
    P[test,4]+=fit(np.column_stack([base[:,:11],z.blade+h]))/36
  e=pd.DataFrame((P-y[:,None])**2,index=z.index)
  site=e.groupby([z.region,z.site]).mean()
  R=site.groupby(level=0).mean()
  for name,row in [('mean',R.mean()),*R.iterrows()]:log(target,axis,name,row.round(8).tolist(),(100*(1-row/row[0])).round(2).tolist())
  pd.DataFrame(P,index=z.index).join(z[['id','region','site','taxon',target]]).to_csv('out/'+axis+target+'.csv')

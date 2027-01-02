from pathlib import Path
import pandas as pd,numpy as np
def log(*x):print('AUD '+' '.join(map(str,x)))
out=Path('out');out.mkdir(exist_ok=True)
p=Path('inputs')
sw=next(p.glob('10689*'))
t=pd.read_excel(sw,sheet_name='Fauna identity').query('Method=="Netbag"').copy()
t['key']=t.Sample.str.replace('Epi','',regex=False)
g=pd.read_excel(sw,sheet_name='Eelgrass leaf length').iloc[1:]
g['total_length']=g.iloc[:,2:].apply(pd.to_numeric,errors='coerce').sum(1,min_count=1)
g['key']=g.iloc[:,1]
s=t.merge(g[['Site','key','total_length']],validate='1:1')
log('sweden',s.shape,s[['Ericthonius difformis','Gammarus locusta','Microdeutopus gryllotalpa','Monocorophium insidiosum']].astype(str).values.tolist())
s.to_csv(out/'Gaso_candidate_pairs.csv',index=False)
e=pd.read_csv(next(p.glob('*epifaunal*')),encoding_errors='replace')
m=pd.read_csv(next(p.glob('*macroph*')),encoding_errors='replace')
key=['location','date','replicate','sample.id']
m['sample.id']=m['sample.id'].str.replace('[a-zA-Z]$','',regex=True)
m['replicate']=m['location.replicate']
m=m.pivot_table(index=key,columns='species.name.revised',values='difference',aggfunc='sum').reset_index()
e['N']=e.iloc[:,8:16].apply(pd.to_numeric,errors='coerce').sum(axis=1,min_count=1)
e=e.merge(m[key+['Zostera marina','epiphytes']],on=key,validate='m:1')
amph='Ampithoe|Caprella|Paracaprella|Gammarus|Elasmopus|Cymadusa|Microprotopus|Erichthonius|Dulichiella|Ampelisca|Corophium|Lysianopsis|Batea|unknown amphipod|unknown caprellid'
a=e[e['species.name.revised'].str.match(amph,na=False)]
log('Chesapeake',len(e),e['sample.id'].nunique(),e.location.nunique(),len(a),a['sample.id'].nunique(),a['N'].isna().sum(),a.groupby('species.name.revised')['N'].sum().to_dict())
log('valida',a[a['species.name.revised']=='Ampithoe valida']['sample.id'].nunique())
a.to_csv(out/'Chesapeake_observed.csv',index=False)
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
   P[test,0]=fit(base[:,:12][:,[0,1,2,3,4,5,11]])
   P[test,1]=fit(base[:,:6])
  t=pd.read_csv('pred/'+axis+target+'.csv')
  assert list(t.id)==list(z.id) and list(t.taxon)==list(z.taxon) and np.allclose(t[target],y)
  P[:,2:]=t[['4','0','2']].values
  err=pd.DataFrame((P-y[:,None])**2,index=z.index)
  site=err.groupby([z.region,z.site]).mean()
  R=site.groupby(level=0).mean()
  for name,row in [('mean',R.mean()),*R.iterrows()]:
   log('basic',target,axis,name,row.round(8).tolist(),round(100*(1-row[2]/row[0]),3))
  rng=np.random.default_rng(607)
  draws=np.mean([v.values[rng.integers(len(v),size=(3000,len(v)))].mean(1) for _,v in site.groupby(level=0)],axis=0)
  log('CI',target,axis,np.percentile(100*(1-draws[:,2]/draws[:,0]),[2.5,97.5]).round(3).tolist())
  t['species_area']=P[:,0]
  t.to_csv('out/'+axis+target+'.csv',index=False)

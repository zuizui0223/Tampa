import numpy as np,pandas as pd,json
from scipy.stats import spearmanr
def emit(*x):print('R561',json.dumps(x,default=lambda x:x.item(),allow_nan=False))
c=pd.read_excel('obs559.xlsx',sheet_name='Data C')
b=pd.read_excel('obs559.xlsx',sheet_name='Data B')
a=pd.read_csv('obs559herbivory.nochoice.csv')
r=a['mg.wm'].clip(lower=0).values
m=a['No.Choice_Initial_Weight_mg'].values
emit('rate',len(r),np.median(r),np.mean(r),int((r==0).sum()),int((r>m).sum()),float(spearmanr(r,a['No.Choice_Amphipod_Size_mm']).statistic))
for sp,d in c.groupby('Species'):
 k=-d.k.to_numpy()
 emit('loss',sp,len(k),*[np.quantile(1-np.exp(-k*t),[.25,.5,.75]).tolist() for t in [1,4,30]])
for name,v in [('artificial_C_mutica',.96),('artificial_J_marmorata',.69),('natural_C_mutica_20',.979),('natural_C_mutica_50',.962),('natural_C_mutica_100',.906)]:
 emit('panel',name,v,-2/np.log(v),v**12,v**48)
for l,j,z in [('40-50',.567,1.69),('50-100',.917,1.62),('100-150',1.252,1.64),('150-200',1.623,1.54),('>200',3.352,1.31)]:
 emit('drag',l,j,z,*[j*u**z for u in [.5,1,2,4]])
for k in [0,*(-c.groupby('Species').k.median()).tolist(),.05]:
 for x in [m,np.repeat(5.,len(r)),np.repeat(25.,len(r)),np.repeat(100.,len(r))]:
  div=x/np.maximum(r,1e-12)
  dep=np.where(r>0,np.log1p(div*k)/k if k else div,np.inf)
  emit('t',float(k),float(np.median(x)),np.quantile(dep,[.25,.5,.75]).tolist(),*[np.mean(dep<=j) for j in [1,2,4]])
  for loss in [1.,4.,30.]:
   for tau in [1.,2.,4.,6.]:
    exposure=np.exp(-np.minimum(loss,dep)/tau)
    emit('switch',float(k),float(np.median(x)),loss,tau,float(exposure.mean()),*[float(np.mean(exposure>hb/(1+hb))) for hb in [.25,1,4]])

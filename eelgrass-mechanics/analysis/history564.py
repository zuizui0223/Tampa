import numpy as np,pandas as pd,json
from scipy.stats import spearmanr
def emit(*x):print('R564',json.dumps(x,default=lambda x:x.item(),allow_nan=False))
c=pd.read_excel('obs559.xlsx',sheet_name='Data C')
b=pd.read_excel('obs559.xlsx',sheet_name='Data B')
a=pd.read_csv('obs559herbivory.nochoice.csv')
r=a['mg.wm'].clip(lower=0).values
m=a['No.Choice_Initial_Weight_mg'].values
# Ensemble of initially co-retained consumers, per initial consumer.
# dM/dt=-kM-r exp(-t/tau). Algal export terminates availability at day L.
for name,idx in [('all',r>=0),('positive',r>0),('admissible',(r>0)&(r<=m))]:
 for k in [0,.00666873771662923,.05]:
  for tau in [1.,2.,4.,6.]:
   delta=k-1/tau
   cross=1+delta*m/np.maximum(r,1e-12)
   dep=np.where((cross>0)&(r>0),np.log(np.maximum(1e-20,cross))/delta,np.inf)
   for loss in [1.,4.,30.]:
    gap=np.exp(-np.minimum(loss,dep)/tau)
    for pre in [0,.25]:
     # loss during availability = pre * post-depletion damage
     ratio=gap/np.maximum(1-gap,1e-12)+pre
     emit('sim',name,k,tau,loss,pre,int(idx.sum()),float(np.mean(dep[idx]<=loss)),float(gap[idx].mean()),*[float(np.mean(ratio[idx]>b)) for b in [.25,1,4]])
# Control-corrected rate/stock summaries under empirical day-1 exposure
for name,idx in [('all',r>=0),('admissible',(r>0)&(r<=m))]:
 emit('day',name,int(idx.sum()),np.quantile(r[idx]/m[idx],[.25,.5,.75]).tolist())

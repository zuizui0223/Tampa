from sim405 import *
def score(w):
 e=w.iloc[:,5:].sub(w.observed,axis=0).pow(2)
 loss=e.groupby([w.region,w.site]).mean()
 reg=loss.groupby(level=0).mean()
 return reg,loss
# Frequency computed separately in each pre-survey week, not fixed at 5%.
for cut in (1.645,1.28,2.0):
 freq=((U>mu[:,None]+cut*sd[:,None])&valid).sum(1)/count
 print('DIST408',json.dumps([cut,np.quantile(freq,[0,.25,.5,.75,1]).tolist(),np.corrcoef([mu,sd,freq]).tolist()]))
 for target in ['seen','share']:
  z=f.dropna(subset=[target]).copy();y=z[target].values
  jj=z.jj.to_numpy()
  cat=pd.get_dummies(z[['taxon']],dtype=float)
  x=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U'),np.log1p(z.area),np.log(pt[jj])]).astype(float)
  obs=np.column_stack([np.log(mu[jj]),sd[jj]**2,freq[jj]])
  designs={'control':[],'all':[0,1,2],'withoutMean':[1,2],'withoutVariance':[0,2],'withoutFrequency':[0,1]}
  blocks=[]
  for level in z.region.unique():
   hold=z.region.eq(level).values
   eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
   test=hold&z.taxon.isin(eligible).values;train=(~hold)&z.taxon.isin(eligible).values
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
   for name,cols in designs.items():w[name]=predict(np.column_stack([x,obs[:,cols]]),y,train,test,5)
   blocks.append(w)
  w=pd.concat(blocks)
  reg,loss=score(w)
  assert len(w)==(905 if target=='seen' else 872)
  print('DROP408',json.dumps([cut,target,reg.mean().to_dict(),reg.to_dict('index'),loss.gt(loss['all'],axis=0).sum().to_dict()]))
  if cut==1.645:w.to_csv('obs408_'+target+'.csv',index=False)

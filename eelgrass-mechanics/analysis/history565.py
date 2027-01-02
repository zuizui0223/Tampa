exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R565'))
h=np.load('time507.npz')
q=pd.read_csv('local553.csv',parse_dates=['date'])
q=q[(q.date>='2019-07-01')&(q.date<'2021-05-01')].copy()
q['speed']=np.hypot(q.u,q.v)
w=1-np.exp(-d.DensityShootsMean0*d.LongestBladeWidthMean0*d.LongestBladeLengthMean0*1e-6)
ns=list(h['names'])
feed=tr.loc[ns].best_eel.to_numpy()>0
counts=d[[j+'0' for j in ns]].values
M=np.expm1(d.M0.values)*2000
def cv(y,ix,X,z,grp):
 losses=[]
 for j in grp[ix].unique():
  train=ix&(grp!=j);test=ix&(grp==j)
  vals=[]
  for matrix in [X,np.column_stack([X,z])]:
   sd=matrix[train].std(0)
   xx=np.clip((matrix-matrix[train].mean(0))/np.maximum(sd,1e-8),-3,3)
   Z=np.column_stack([np.ones(len(d)),pd.get_dummies(d.Region1,dtype=float),xx])
   P=np.eye(Z.shape[1])*5;P[0,0]=0
   bb=np.linalg.solve(Z[train].T@Z[train]+P,Z[train].T@y[train])
   vals.extend([np.mean((Z[test]@bb-y[test])**2),bb[-1]])
  losses.append(vals)
 l=np.array(losses)
 return [float(l[:,0].mean()),float(l[:,2].mean()),int((l[:,2]<l[:,0]).sum()),float(np.median(l[:,3])),int((l[:,3]>0).sum())]
for scen in [1,10]:
 hold=h['t'][scen].mean((1,2))
 for level in ['line','early']:
  ref=np.full(counts.shape,np.nan)
  for i,row in d.iterrows():
   ix=h['ids']==row.transect_unique_code0 if level=='line' else np.array([v.startswith(row.site1+'.') and v.endswith('2019') for v in h['ids']])
   if ix.any():ref[i]=hold[ix].mean(0)
  ix=np.isfinite(ref[:,0])
  N=counts[:,feed].sum(1)
  fq=d.site1.map(q.assign(moving=q.speed>=.1).groupby('site').moving.mean()).values
  stay=1+3*w.values*(1-fq)
  for sc in [.25,1.]:
   tau=ref[:,feed]*sc/24
   n=counts[:,feed]
   tmean=(tau*n).sum(1)/np.maximum(1,N)
   per=M/np.maximum(1,N)
   delta=.00666874-1/np.maximum(tmean,1e-6)
   z=1+delta*per/5.387
   dep=np.where(z>0,np.log(np.maximum(1e-12,z))/delta,np.inf)
   gap=np.exp(-np.minimum(stay,dep)[:,None]/np.maximum(1e-8,tau))
   risk=np.log1p(np.sum(tau*gap*n,1))
   held=np.log1p(np.sum(tau*n,1))
   X=np.column_stack([d[['U1','A0','D0','M0','E0','mean0']],np.log1p(N),held,stay])
   eligible=ix&(N>0)&(M>0)
   emit('eligible',scen,level,sc,ix.sum(),d.site1[ix].nunique(),d.Region1[ix].nunique(),eligible.sum(),int((eligible&(dep<stay)).sum()),int((eligible&(np.minimum(dep,stay)<np.log(2)*tmean)).sum()),np.quantile(stay[eligible],[.25,.5,.75]).tolist())
   for out,y in [('scar',d.mean1-d.mean0),('area',d.A1-d.A0),('shoot',d.D1-d.D0)]:
    for axis in ['site1','Region1']:
     emit('cv',scen,level,sc,out,axis,*cv(y.values,ix,X,risk,d[axis]))

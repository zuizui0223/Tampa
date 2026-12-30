from pathlib import Path
import numpy as np,pandas as pd,json,itertools
from scipy.linalg import expm
from scipy.optimize import least_squares,brentq
# Rates in h^-1. Source reservoir unit pulse, no new arrivals.
# W suspended, L leaf, B bed, F filtered, S scraped. Bed absorbing.
def run(b,a,r,f=0,s=0):
 A=np.array([[-(b+a+f),r],[a,-(r+s)]])
 start=np.array([1.,0.])
 w,l=expm(A)@start
 iw,il=np.linalg.solve(A,np.array([w-1,l])) if np.linalg.det(A)!=0 else (None,None)
 if iw is None: # leaf irreversible
  iw=(1-w)/(b+a+f);il=1-iw
 z=np.array([w,l,b*iw,f*iw,s*il])
 assert z.min()>-1e-9 and abs(z.sum()-1)<1e-9,z
 return z
z=pd.read_csv('factor386.csv')
# Use all successfully simulated blades in factorial design. Compare within each series.
rates=[];out=[]
for r0 in [0.,.5,2.]:
 b,low=least_squares(lambda x:run(*x,r0)[:2]-[.059,.006],[2.8,.03],bounds=(1e-7,np.inf),gtol=1e-13).x
 assert np.max(abs(run(b,low,r0)[:2]-[.059,.006]))<1e-6
 for epi,target in [('bare',.006),('dense',.06)]:
  a=brentq(lambda h:run(b,h,r0)[1]-target,1e-7,10)
  rates.append([r0,epi,b,a,*run(b,a,r0)[:3]])
  for row in z.itertuples(index=False,name=None):
   x=dict(zip(z.columns,row))
   # Reference bulk speed for resuspension is a scenario, not a measured shear threshold
   for settle in [.1,1.,2.]:
    for f0,exponent in itertools.product([.025,.1,.25,1.,4.],[0,1]):
     f=f0*x['Jup']/.03
     s=x['front']
     r=r0*(x['U']/.10)**2
     # One shared cohort, removal either by filtration or scraping
     attach=a*(x['U']/.1)**exponent
     w,l,bed,F,S=run(b*settle,attach,r,f,s)
     sepF=run(b*settle,attach,r,f,0)[3]
     sepS=run(b*settle,attach,r,0,s)[4]
     out.append([x['key'],x['T'],x['mm'],x['grip'],x['U'],epi,r0,settle,f0,w,l,bed,F,S,x['Jup'],exponent,sepF,sepS])
d=pd.DataFrame(out,columns='key T mm g U epi r0 settle f0 W L B F S J exponent sepF sepS'.split())
d.to_csv('pools387.csv',index=False)
print('RATE387',json.dumps(rates))
print('ERR387',len(d),float((d[['W','L','B','F','S']].sum(axis=1)-1).abs().max()))
for tag,x in d.groupby(['epi','r0','settle','f0','exponent']):
 k=['key','T','mm','g']
 pk=x.loc[x.groupby(k).F.idxmax()].set_index(k)
 prev=x.loc[x.groupby(k).J.idxmax()].set_index(k)
 def peaks(v):return v.U.unstack('mm')
 u=peaks(pk)
 cycles=0;inside=0;alt=0;reverse=0
 for _,q in x.groupby(k):
  assert q.U.is_monotonic_increasing
  y=(q.F>q.S).to_numpy()
  cycles+=int(not y[0] and y.any() and not y[-1])
  yy=(q.sepF>q.sepS).to_numpy()
  alt+=int(not yy[0] and yy.any() and not yy[-1])
  reverse+=int(yy[0] and not yy[-1])
  inside+=int(0<q.F.argmax()<len(q)-1)
 print('STAT387',json.dumps([*tag,int((u[13]>u[30]).sum()),int((pk.U!=prev.U).sum()),cycles,inside,alt,reverse],default=float))
for tag,x in d[(d.key==1)&(d['T']==1.1)&(d.g==.05)&(d.r0==.5)&(d.settle==1)&(d.f0.isin([.25,1]))].groupby(['mm','epi','exponent','f0']):
 print('REF387',json.dumps([*tag,x[['U','W','L','B','F','S','sepF','sepS']].round(7).values.tolist()],default=float))

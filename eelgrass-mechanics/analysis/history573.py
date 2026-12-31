from history571 import *
def log(*x):print('R573',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
sw=pd.read_csv('results/swim572.csv')
assert len(sw)==18 and sw.species.nunique()==6
w=1/sw.groupby('species').speed_cm_s.transform('size').values/6
speeds=sw.speed_cm_s.values/100
common=h['clean'][[1,4,7,10]].all(0)

for s in [1,4,7,10]:
 a=animal(s)
 for c in [.03,.1,.2]:
  v=flow(s,2048)
  for mode in ['gate','excess','smooth']:
   def travel(z):
    if mode=='gate':u=np.where(z>=c,z,0)
    elif mode=='smooth':u=np.sqrt(np.maximum(0,np.maximum(z,0)**2-c*c))
    else:u=np.maximum(z-c,0)
    return .585*u.mean(2)*h['p']/gap[:,None]
   F,R=travel(v),travel(-v)
   for K in [1,3,10,30]:
    for rev in [False,True]:
     t,L,back=burst(*((R,F) if rev else (F,R)),K,.25,speeds)
     _,b,y=paired(a,t)
     Y=y*(L@w)[:,None]
     log('sensitivity',s,c,mode,K,rev,(t<140).sum(),(t[reg=='WA']<140).sum(),*[Y[m].sum()/b[m].sum() for m in [i>=0,common,reg=='BB',reg=='OR',reg=='SD',reg=='WA']])

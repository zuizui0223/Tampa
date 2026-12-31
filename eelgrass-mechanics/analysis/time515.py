import numpy as np,pandas as pd,json
rows=[]
def emit(*x):rows.append(x)
f=pd.read_csv('panel475.csv')
f['year']=pd.to_datetime(f.date).dt.year
f['E']=np.log1p(f.epiphytes*1000);f['M']=np.log1p(f.m)
f['A']=np.log1p(f.area);f['D']=np.log(f.d)
by=['region','site','tide','year']

v=np.load('panels/time507.npz')
for sp in ['Ampithoe lacertosa','Ampithoe valida']:
 t=f[f.taxon==sp].copy()
 t['P']=(t.m>0).astype(float)
 for k in range(12):t['H'+str(k)]=t.id.map(dict(zip(v['ids'],v['t'][k,:,:,:,list(v['names']).index(sp)].mean((1,2)))))
 z=t.groupby(by)[['A','D','E','M','P','num']+['H'+str(k) for k in range(12)]].mean().reset_index()
 z['N']=np.log1p(z.num)
 z['P']=(z.P>0).astype(float)
 w=z.copy();w.year+=1
 p=w.merge(z,on=by,suffixes=('0','1'),validate='1:1')
 assert len(p)==30 and not p.isna().any().any()
 y=(p[['A1','D1','E1']].values-p[['A0','D0','E0']].values)
 occ=p.N0.values>0
 emit('support',sp,int(occ.sum()),int((occ&(p.P0==0)).sum()),int((occ&(y[:,2]<0)).sum()))
 for food in ['M0','P0']:
  for k in [1,4,7,10]:
   base=p[['A0','D0','E0',food,'H'+str(k)+'0','N0']].values
   for axis in ['site','region']:
    mem=[];effects={}
    for j in sorted(p[axis].unique()):
     train=(p[axis]!=j).values
     def scale(x):return np.clip((x-x[train].mean(0))/np.maximum(x[train].std(0),1e-7),-3,3)*(x[train].std(0)>1e-7)
     def design(h,n):
      b=base.copy();b[~train,4]=h[~train];b[~train,5]=n[~train]
      X=scale(b);r=X[:,2:4];t=X[:,4:5];u=X[:,5:]
      return np.column_stack([np.ones(len(p)),X,scale(t*r),scale(u*r),scale(u*t),scale(u*t*r)])
     X=design(base[:,4],base[:,5])
     hh=[p['H'+str(i)+'0'].values for i in [k-1,k+1]]
     pairs=[(design(h,base[:,5])-design(h,base[:,5]*0)) for h in hh]
     def fit(x,lam):
      P=np.eye(x.shape[1])*lam;P[0,0]=0
      return np.linalg.solve(x[train].T@x[train]+P,x[train].T@y[train])
     for lam in [1,5,20]:
      b=fit(X,lam)
      a=[((x[~train]@fit(x,lam)-y[~train])**2).mean(0) for x in (X[:,:9],X[:,:-2],X)]
      mem.append([lam,*np.array(a).ravel()])

      for i in np.flatnonzero(~train&occ):
       key=(i,food,k,lam)
       effects[key]=[float(hh[0][i]-hh[1][i]),*[(x[i]@b)[0] for x in pairs]]
    for i in np.flatnonzero(occ):
     emit('scenario',sp,axis,int(i),p.site[i],int(p.P0[i]),int(y[i,2]<0),k,food,[[float(x) for x in effects[i,food,k,l]] for l in [1,5,20]])

def report(*x):print('R515',json.dumps(x))
pairs={}
for _,sp,ax,i,site,m,decr,k,food,vals in [r for r in rows if r[0]=='scenario']:
 for lam,(gain,soft,stiff) in zip([1,5,20],vals):
  key=(sp,i,site,m,decr,k,food,lam)
  pairs.setdefault(key,{})[ax]=(gain,soft,stiff)
for sp in sorted(set(k[0] for k in pairs)):
 for focus in ['all','macro_absent_and_epi_down','strong']:
  for eps in [0,.01,.05]:
   out=[]
   for (name,i,site,m,decr,k,food,lam),z in pairs.items():
    if name!=sp or (focus=='strong' and k!=10) or (focus.startswith('macro') and (m or not decr)):continue
    (g,a,b),(h,c,d)=z['site'],z['region']
    assert abs(g-h)<1e-9
    if g<=0:continue
    out.append([a< -eps and b>eps,c< -eps and d>eps,a< -eps and b>eps and c< -eps and d>eps,a>b and c>d,a<b and c<d])
   report('sign',sp,focus,eps,len(out),np.sum(out,0).tolist())
for k,g,c in [('Chesapeake_2',349,364),('Chesapeake_4',363.5,311.5),('Chesapeake_6',414,340)]:report(k,float((464-g)/(464-c)-1))
for k,z,one,y in [('SF_mass',1093,949,989.5),('SF_shoot_length',1422,1278,1320),('SF_epi',1005,816,904)]:report(k,(z-y)/(z-one)-1)

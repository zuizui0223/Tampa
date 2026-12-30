from pathlib import Path
src390=Path('analysis/390_size.py').read_text().split('idx=sorted')[0]
exec(src390.replace('388_spatial','389_spatial'))
group=matches[1]
assert pairs[1]==(2.,.05,.154) and len(group)==29
q,h=postures['pen']
P=np.array([[l,pos,1.,0.,.15] for l in L for pos in [q,1-q]])
m=P[:,0,None];p=P[:,1,None]
fit=(s>=p*m)&(150-s>=(1-p)*m)
H={};A={}
scenarios=[(.001,0.),(0.,0.),(0.,.015),(0.,.05)]
for i in sorted(set(i for z in group for i in z[:2])):
 r=keys.iloc[i];k=np.load('kin/%d.npy'%i)
 H[i]=np.stack([arrivals(k,r.U,r['T'],blade.iloc[int(r.key)].width/1000,ws,0.,delta)[0]*1e6 for ws,delta in scenarios])
 o=np.zeros((len(P),101,2))
 lib.body(k,P,len(P),1,o)
 for beta in (1,2):
  g=.05*(m/10)**beta
  ok=(o[:,:,0]<=g)&(o[:,:,1]<=g*h*m/2)&fit
  A[i,beta]=bins(ok.astype(float)).reshape(38,2,10).mean(1)
rows=[]
for beta in (1,2):
 def parts(i,j):
  a,b=A[i,beta],A[j,beta]
  x,y=H[i].T,H[j].T
  return np.stack([a@x,b@y,(a+b)@(y-x)/2,(b-a)@(x+y)/2],axis=-1)
 M=np.stack([np.mean([parts(i,j) for i,j,k in group if k==plant],axis=0) for plant in sorted(set(z[2] for z in group))])
 assert len(M)==17 and np.allclose(M[...,1]-M[...,0],M[...,2]+M[...,3])
 for c,(ws,d) in enumerate(scenarios):
  R=M[:,:,c,1]-M[:,:,c,0]
  v=R.mean(0)
  cross=L[1:][(v[:-1]>=0)&(v[1:]<0)].tolist()
  for j,l in enumerate(L):
   row=[beta,ws,d,l,*M[:,j,c].mean(0),v[j],int((R[:,j]<0).sum())]
   rows.append(row)
   if l in (13,30):print('BAL391',json.dumps(row+[cross]))
pd.DataFrame(rows,columns='beta settling_m_s attenuation_m length_mm low_ml high_ml encounter_ml access_ml net_ml negative_plants'.split()).to_csv('balance391.csv',index=False)

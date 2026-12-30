from pathlib import Path
from itertools import combinations
exec(Path('analysis/397_field.py').read_text().split(' specs=')[0])
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 cat=pd.get_dummies(z[['taxon']],dtype=float)
 base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
 raw=np.log1p(z.area.values)
 area=z.area.values
 T=z.predpd.to_numpy()
 U=.1*np.pi*z.prehs.to_numpy()/T*aa["scale"].to_numpy()[z.jj.values]
 L=z.L.to_numpy();d=z.d.to_numpy();b=z.b.to_numpy()
 names=sorted(z.taxon.unique())
 pairs=list(combinations(names,2))
 actual=pairs.index(tuple(s for s in names if mot.loc[s]=='Swimmer'))
 print('PAIRS398',actual,pairs,flush=True)
 for phase in [0,.25]:
  def rate(speed):
   for frac in (np.arange(12)+.5)/12:
    dur=np.minimum((.5-phase)*T,frac*L/.02)
    vel=U[:,None]*np.sin(2*np.pi*(phase+dur[:,None]/T[:,None]*(np.arange(32)+.5)/32))
    yield d*b*dur*np.hypot(vel,speed).mean(1)
  rates=[np.stack(list(rate(s))) for s in [.005,.03,0]]
  cols={}
  for k in range(2):
   vals=F['orbital'][z.jj.values,:,k,z.ii.values]
   G=vals[:,0]
   for h in range(1,len(grid)+1):
    H=vals[:,h]
    load=np.log1p(area*H)-np.log1p(area*G)
    p0,p1,p2=[-np.expm1(-v*H).mean(0) for v in rates]
    for i,pair in enumerate(pairs+[()]):
     p=np.where(z.taxon.isin(pair),p1,p0) if pair else p2
     gain=np.log1p(area*(H+(G-H)*p))-np.log1p(area*H)
     for lab,col in [('united',(load+gain)[:,None]),('split',np.column_stack([load,gain])),('prob',np.column_stack([load,p]))]:
      cols.setdefault(lab+str(i),[]).append(col)
  blocks=[]
  for level in z.region.unique():
   hold=z.region.eq(level).values
   eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
   test=hold&z.taxon.isin(eligible).values
   train=(~hold)&z.taxon.isin(eligible).values
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
   for name,mats in cols.items():
    w[name]=np.mean([predict(np.column_stack([base,raw,col]),y,train,test,5) for col in mats],axis=0)
   blocks.append(w)
  w=pd.concat(blocks)
  w.to_csv(f'pred398_{target}_{phase}.csv',index=False)
  loss=w[list(cols)].sub(w.observed,axis=0).pow(2).groupby([w.region,w.site]).mean()
  reg=loss.groupby(level=0).mean()
  for lab in ['united','split','prob']:
   avg=reg[[lab+str(i) for i in range(16)]].mean().to_numpy()
   print('STAT398',json.dumps([target,phase,lab,actual,int((avg[:15]<=avg[actual]+1e-12).sum()),avg.tolist(),reg[lab+str(actual)].to_dict(),reg[lab+'15'].to_dict()]),flush=True)

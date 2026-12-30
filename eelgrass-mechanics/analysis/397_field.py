from pathlib import Path
exec(Path('analysis/395_field.py').read_text().split('  blocks=[]')[0])
assert mask.sum()==178
mot=pd.read_csv('results/amphipods356.csv',index_col=0).motility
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
 swimmer=z.taxon.map(mot).eq('Swimmer').values
 assert z.taxon[swimmer].nunique()==2
 # Other shoots as Poisson points. One effective vertical target per shoot.
 # Start at reversal, swim across orbital motion until bed or half-cycle.
 def sweep(speed,sink=.02):
  for frac in (np.arange(12)+.5)/12:
   dur=np.minimum(.5*T,frac*L/sink)
   vel=U[:,None]*np.sin(2*np.pi*dur[:,None]/T[:,None]*(np.arange(32)+.5)/32)
   path=dur*np.hypot(vel,np.broadcast_to(speed,len(z))[:,None]).mean(1)
   yield d*b*path
 specs={'passive':(0,.02,1),'active':(np.where(swimmer,.03,.005),.02,1),'same':(.013333333333333,.02,1),'slow':(np.where(swimmer,.01,.002),.02,1),'fast':(np.where(swimmer,.07,.01),.02,1),'sink':(np.where(swimmer,.03,.005),.05,1),'lowstick':(np.where(swimmer,.03,.005),.02,.25),'triple':(np.where(swimmer,.03,.005),.02,3)}
 lam={k:np.stack(list(sweep(v,w)))*q0 for k,(v,w,q0) in specs.items()}
 models={}
 def add(name,*x):models.setdefault(name,[]).append(np.column_stack(x))
 probs={k:[] for k in specs}
 resist=[]
 for k in range(2):
  vals=F['orbital'][z.jj.values,:,k,z.ii.values]
  G=vals[:,0]
  for h in range(1,len(grid)+1):
   H=vals[:,h]
   load=np.log1p(area*H)-np.log1p(area*G)
   add('resist',load)
   resist.append(H/G)
   for key,rate in lam.items():
    # Poisson thinning by accessible share on the receiving shoot
    p=-np.expm1(-rate*H).mean(0)
    assert np.all((p>=0)&(p<=1))
    probs[key].append(p)
    recovered=H+(G-H)*p
    assert np.all((recovered>=H)&(recovered<=G+1e-12))
    gain=np.log1p(area*recovered)-np.log1p(area*H)
    add(key,load+gain)
    if key in ('active','passive','same'):
     add(key+'_split',load,gain)
     add(key+'_prob',load,p)
 if target=='seen':
  tab=z[['id','region','site','taxon','L','b','d']].copy()
  tab['spacing']=d**-.5;tab['U']=U;tab['speed']=specs['active'][0]
  tab['R']=np.mean(resist,axis=0)
  for key,p in probs.items():tab[key]=np.mean(p,axis=0)
  tab['rescue']=np.mean((1-np.array(resist))*np.array(probs['active']),axis=0)
  assert (tab.active>=tab.passive-1e-9).all()
  tab.to_csv('mech397_rates.csv',index=False)
  print('MECH397',tab.groupby('region')[['spacing','U','L','R',*specs,'rescue']].mean().to_json(orient='index'))
  print('TAX397',tab.groupby('taxon')[['R','speed','passive','active','rescue']].mean().to_json(orient='index'))
 blocks=[]
 for level in z.region.unique():
  hold=z.region.eq(level).values
  eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
  test=hold&z.taxon.isin(eligible).values
  train=(~hold)&z.taxon.isin(eligible).values
  w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
  w['raw']=predict(np.column_stack([base,raw]),y,train,test,5)
  for name,mats in models.items():
   w[name]=np.mean([predict(np.column_stack([base,raw,col]),y,train,test,5) for col in mats],axis=0)
  blocks.append(w)
 w=pd.concat(blocks)
 w.to_csv('pred397_'+target+'.csv',index=False)
 e=w[['raw',*models]].sub(w.observed,axis=0).pow(2)
 loss=e.groupby([w.region,w.site]).mean()
 reg=loss.groupby(level=0).mean()
 old=next(t for t in json.loads(Path('results/transfer395.json').read_text())['stats'] if t[0]==target)
 for r in reg.index:
  assert abs(reg.loc[r,'resist']-old[2][r]['orbital_load'])<1e-7 and abs(reg.loc[r,'raw']-old[2][r]['raw'])<1e-7
 print('STAT397',json.dumps([target,len(w),reg.to_dict('index'),reg.mean().to_dict(),loss.lt(loss.resist,axis=0).sum().to_dict()]))
 for sub in ['WA','all']:
  ix=w.region.eq(sub) if sub=='WA' else np.ones(len(w),bool)
  t=e.loc[ix].groupby([w.site,w.taxon]).mean().groupby(level=1).mean()
  print('SP397',json.dumps([target,sub,t[['raw','resist','active','active_split','active_prob']].to_dict('index')]))

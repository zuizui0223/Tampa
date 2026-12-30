from pathlib import Path
import base64,zlib
exec(Path('analysis/395_field.py').read_text().split('  blocks=[]')[0])
assert len(aa)==178
srcdata=json.loads(zlib.decompress(base64.b64decode(Path('data/399/waves.b64').read_text())))
obs={}
for station,yr,start,digest,rows in srcdata:
 w=pd.DataFrame(rows,columns=['minutes','hs','period'])
 w.index=pd.Timestamp(start)+pd.to_timedelta(w.minutes,unit='min')
 obs[int(station),yr]=w[['hs','period']].resample('h').mean()/100
st=pd.read_csv('data/367/period.csv').query('lag==7').set_index(['site','date']).station
def wave(r):
 t=pd.Timestamp(r.date);u=obs[st.loc[(r.site,r.date)],t.year]
 w=u.reindex(pd.date_range(t-pd.Timedelta(days=7),periods=168,freq='h'))
 assert w.hs.count()>=120
 return w
waves=[wave(r) for r in aa.itertuples()]
A=np.stack([w.to_numpy() for w in waves])
valid=np.isfinite(A[:,:,0])
print('SUP402',int(valid.sum(1).min()),int(valid.sum(1).max()),len(aa[['site','date']].drop_duplicates()),flush=True)
A=np.stack([w.interpolate(limit_direction='both').to_numpy() for w in waves])
hs=A[:,:,0];period=A[:,:,1]
d=aa.d.to_numpy()[:,None];b=aa.b.to_numpy()[:,None];L=aa.L.to_numpy()[:,None]
X=.05*hs*np.sqrt(d)
Q=d*b*L+(aa.m/(1+aa.m)).to_numpy()[:,None]
atten=(1+Q*X/(1+X))**-.5
U=.1*np.pi*hs/period*atten
# Representative observed pairs in four ordered speed bins per record.
rank=U.argsort(1).argsort(1)
bins=np.digitize(rank,[84,151,165])
anchors=[]
for i,r in enumerate(aa.itertuples()):
 for j in range(4):
  ids=np.flatnonzero((bins[i]==j)&valid[i])
  if not len(ids):ids=np.flatnonzero(bins[i]==j)
  h=ids[np.argmin(abs(U[i,ids]-np.median(U[i,ids])))]
  anchors.append((.1*atten[i,h],r._replace(prehs=hs[i,h],predpd=period[i,h])))
with ThreadPoolExecutor(3) as ex:answers=list(ex.map(compute,anchors))
ok=np.array([v is not None for v in answers]).reshape(len(aa),4)
print('ANCHOR402',ok.sum(0).tolist(),int(ok.all(1).sum()),flush=True)
# failed bins use the 395 reference solution; audit complete cases separately
BINS=np.stack([v if v is not None else F['orbital'][i//4] for i,v in enumerate(answers)]).reshape(len(aa),4,19,2,n)
mot=pd.read_csv('results/amphipods356.csv',index_col=0).motility
rate=[]
for speed in (0,.005,.03):
 paths=[]
 for frac in (np.arange(12)+.5)/12:
  dur=np.minimum(.25*period,frac*L/.02)
  v=U[:,:,None]*np.cos(2*np.pi*dur[:,:,None]/period[:,:,None]*(np.arange(24)+.5)/24)
  paths.append(d*b*dur*np.hypot(v,speed).mean(2))
 rate.append(np.stack(paths))
# Conditional loss per effective independent encounter. Recruitment restores deficits.
def deficit(loss,N,half,reverse=False):
 surv=np.power(np.clip(1-loss,0,1),N)
 if reverse:surv=surv[:,::-1]
 if half==0:return 1-surv.prod(1)
 r=2**(-1/(24*half))
 after=np.cumprod((r*surv)[:,::-1],axis=1)[:,::-1]
 return 1-(after[:,0]+(1-r)*(1+after[:,1:].sum(1)))
assert abs(deficit(np.zeros((1,168)),1,2)[0])<1e-10
def matrices(sp):
 i=list(length.index).index(sp)
 s=2 if mot.loc[sp]=='Swimmer' else 1
 rec={}
 def put(key,x):rec.setdefault(key,[]).append(x)
 area=aa.area.to_numpy()
 for k in range(2):
  ref=F['orbital'][:,:,k,i]
  G=ref[:,0]
  for j in range(1,19):
   H=BINS[np.arange(len(aa))[:,None],bins,j,k,i]
   assert np.all(H<=G[:,None])
   lost=1-H/G[:,None]
   p=-np.expm1(-rate[s]*H).mean(0)
   p0=-np.expm1(-rate[0]*H).mean(0)
   C=lost*(1-p)
   cycles=3600/period
   keep=valid.astype(float)
   put('static',1-ref[:,j]/G)
   # A stationary seven-day counterfactual, identical duration and scenario
   # Recompute peak-phase paths for the 395 representative sea state.
   P0=aa.predpd.to_numpy()
   U0=.1*np.pi*aa.prehs.to_numpy()/P0*aa.scale.to_numpy()
   if j==1 and k==0:
    swept=[]
    for frac in (np.arange(12)+.5)/12:
     dt=np.minimum(.25*P0,frac*L[:,0]/.02)
     vs=U0[:,None]*np.cos(2*np.pi*dt[:,None]/P0[:,None]*(np.arange(24)+.5)/24)
     swept.append(d[:,0]*b[:,0]*dt*np.hypot(vs,[0,.005,.03][s]).mean(1))
    swept=np.stack(swept)
   pstat=-np.expm1(-swept*ref[:,j]).mean(0)
   cstat=(1-ref[:,j]/G)*(1-pstat)
   put('repeat',deficit(cstat[:,None],keep,0))
   put('repeat2',deficit(cstat[:,None],keep,2))
   put('hour',deficit(C,keep,0))
   put('recover',deficit(C,keep,2))
   put('noCapture',deficit(lost,keep,0))
   put('hour168',deficit(C,1,0))
   put('meanLoss',deficit(((C*keep).sum(1)/keep.sum(1))[:,None],keep,0))
 data={name:np.stack(vals,axis=1) for name,vals in rec.items()}
 assert all(np.all((v>=-1e-8)&(v<=1+1e-8)) for v in data.values())
 return data
sim={sp:matrices(sp) for sp in f.taxon.unique()}
means=pd.DataFrame({k:np.mean([o[k].mean(1) for o in sim.values()],axis=0) for k in next(iter(sim.values()))})
means['region']=aa.region.values;means['id']=aa.id.values;means['complete']=ok.all(1)
means['hours']=valid.sum(1);means['Umax']=np.where(valid,U,0).max(1);means['Tmean']=period.mean(1)
means.to_csv('audit402_mechanics.csv',index=False)
print('MECH402',means.groupby('region').mean(numeric_only=True).to_json(orient='index'))
for target in ['seen','share']:
 for label,include in [('all',np.ones(len(aa),bool)),('complete',ok.all(1))]:
  z=f[include[f.jj]].dropna(subset=[target]).copy()
  if z.region.nunique()<4:continue
  y=z[target].values
  cat=pd.get_dummies(z[['taxon']],dtype=float)
  base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
  raw=np.log1p(z.area.values)
  G=np.repeat(F['orbital'][z.jj.values,0,:,z.ii.values],18,axis=1)
  ag=G*z.area.values[:,None]
  models={}
  for key in next(iter(sim.values())):
   # f is stacked in species blocks; preserve actual row order
   mat=np.stack([sim[sp][key][ii] for sp,ii in zip(z.taxon,z.jj)])
   models[key]=np.log1p(ag*(1-mat))-np.log1p(ag)
  blocks=[]
  for level in z.region.unique():
   hold=z.region.eq(level).values
   eligible=z.loc[(~hold)&z.seen.gt(0),'taxon'].unique()
   test=hold&z.taxon.isin(eligible).values
   train=(~hold)&z.taxon.isin(eligible).values
   if not test.any():continue
   w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
   w['raw']=predict(np.column_stack([base,raw]),y,train,test,5)
   for name,v in models.items():
    w[name]=np.mean([predict(np.column_stack([base,raw,col]),y,train,test,5) for col in v.T],axis=0)
   blocks.append(w)
  w=pd.concat(blocks)
  w.to_csv(f'pred402_{target}_{label}.csv',index=False)
  loss=w[['raw',*models]].sub(w.observed,axis=0).pow(2).groupby([w.region,w.site]).mean()
  reg=loss.groupby(level=0).mean()
  if label=='all':
   old=next(t for t in json.loads(Path('results/transfer395.json').read_text())['stats'] if t[0]==target)
   for r in reg.index:
    assert abs(reg.loc[r,'static']-old[2][r]['orbital_load'])<1e-7
  bytax=e0=w[['raw',*models]].sub(w.observed,axis=0).pow(2)
  for subset,ix in [('all',w.region.notna()),('WA',w.region.eq('WA'))]:
   sp=bytax.loc[ix].groupby([w.region,w.site,w.taxon]).mean().groupby(level=[0,2]).mean().groupby(level=1).mean()
   print('SENS402',json.dumps([target,label,subset,sp.to_dict('index')]))
  print('STAT402' ,json.dumps([target,label,len(w),len(loss),reg.to_dict('index'),reg.mean().to_dict(),loss.lt(loss.static,axis=0).sum().to_dict()]),flush=True)

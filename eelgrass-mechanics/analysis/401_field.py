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
print('SUP400',int(valid.sum(1).min()),int(valid.sum(1).max()),len(aa[['site','date']].drop_duplicates()),flush=True)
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
print('ANCHOR400',ok.sum(0).tolist(),int(ok.all(1).sum()),flush=True)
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
def historical(r):
 t=pd.Timestamp(r.date)
 u=obs[st.loc[(r.site,r.date)],t.year]
 return u.reindex(pd.date_range(t-pd.Timedelta(days=14),periods=168,freq='h')).to_numpy()
prior=np.stack([historical(r) for r in aa.itertuples()])
x0=.05*prior[:,:,0]*np.sqrt(d)
u0=.1*np.pi*prior[:,:,0]/prior[:,:,1]/np.sqrt(1+Q*x0/(1+x0))
threshold=np.nanquantile(u0,.9,axis=1)
exceed=(U>threshold[:,None])&valid
well=np.isfinite(u0).sum(1)>=120
audit=pd.DataFrame(dict(region=aa.region.values,prior=np.isfinite(u0).sum(1),event=exceed.sum(1),max_run=[max((len(v) for v in ''.join(map(str,row.astype(int))).split('0')),default=0) for row in exceed],stable=well,complete=ok.all(1)))
print('DAYS401',audit.groupby('region').agg(dict(prior='min',event=['min','median','max'],max_run='max',stable='sum',complete='sum')).to_json(orient='index'))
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
   for days in range(7):
    put('shift'+str(days),deficit(np.roll(C*keep,days*24,axis=1),1,2))
   put('event',deficit(C,exceed.astype(float),2))
   put('background',deficit(C,keep-exceed,2))
   put('eventNoReturn',deficit(C,exceed.astype(float),0))
   put('eventNoCapture',deficit(lost,exceed.astype(float),2))
   put('event100',deficit(C,exceed*cycles/100,2))
 data={name:np.stack(vals,axis=1) for name,vals in rec.items()}
 assert all(np.all((v>=-1e-8)&(v<=1+1e-8)) for v in data.values())
 return data
sim={sp:matrices(sp) for sp in f.taxon.unique()}
means=pd.DataFrame({k:np.mean([o[k].mean(1) for o in sim.values()],axis=0) for k in next(iter(sim.values()))})
means['region']=aa.region.values;means['id']=aa.id.values;means['complete']=ok.all(1)
means['hours']=valid.sum(1);means['Umax']=np.where(valid,U,0).max(1);means['Tmean']=period.mean(1)
means.to_csv('audit401_mechanics.csv',index=False)
print('MECH401',means.groupby('region').mean(numeric_only=True).to_json(orient='index'))
for target in ['seen','share']:
 for label,include in [('all',np.ones(len(aa),bool)),('prior120',well),('complete',ok.all(1))]:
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
  w.to_csv(f'pred401_{target}_{label}.csv',index=False)
  loss=w[['raw',*models]].sub(w.observed,axis=0).pow(2).groupby([w.region,w.site]).mean()
  reg=loss.groupby(level=0).mean()
  if label=='all':
   old=next(t for t in json.loads(Path('results/transfer395.json').read_text())['stats'] if t[0]==target)
   for r in reg.index:
    assert abs(reg.loc[r,'static']-old[2][r]['orbital_load'])<1e-7
  print('STAT401',json.dumps([target,label,len(w),len(loss),reg.to_dict('index'),reg.mean().to_dict(),loss.lt(loss.static,axis=0).sum().to_dict()]),flush=True)

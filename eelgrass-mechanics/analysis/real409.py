import sim405 as core
from sim405 import *
flex=float(sys.argv[1])
# Preserve exactly the v402 rank bins and representative hourly sea states.
rank=U.argsort(1).argsort(1)
bins=np.digitize(rank,[84,151,165])
record=np.empty((178,4),int)
for i,r in enumerate(aa.itertuples()):
 for j in range(4):
  ids=np.flatnonzero((bins[i]==j)&valid[i])
  if not len(ids):ids=np.flatnonzero(bins[i]==j)
  record[i,j]=ids[np.argmin(abs(U[i,ids]-np.median(U[i,ids])))]
prefix=Path('analysis/sim405.py').read_text().split('def run(task):')[1].split('if __name__')[0]
# Run at the actual paired period. Save the window mean and the final cycle.
exec('def real(task):'+prefix.replace('u=states[j][i];t=pt[i]','u=U[i,record[i,j]];t=period[i,record[i,j]]').replace(' and flex==1',' and False'))
with ThreadPoolExecutor(3) as ex:values=list(ex.map(real,[(i,j,flex) for i in range(178) for j in range(4)]))
rr,last,_,_,stat=map(np.stack,zip(*values))
print('VALID409',json.dumps([flex,len(rr),float(stat[:,0].min()),int((stat[:,3]>0).sum()),int((stat[:,2]>=.01).sum())]))
G=F['orbital'][:,0,:,:][:,:,ix]
assert G.shape==(178,2,6)
rate=[]
for speed in [.005,.03]:
 paths=[]
 for frac in (np.arange(12)+.5)/12:
  dur=np.minimum(.25*period,frac*L/.02)
  vel=U[:,:,None]*np.cos(2*np.pi*dur[:,:,None]/period[:,:,None]*(np.arange(24)+.5)/24)
  paths.append(d*b*dur*np.hypot(vel,speed).mean(2))
 rate.append(np.stack(paths))
freq=np.stack([((bins==j)&valid).sum(1) for j in range(4)],axis=1)
assert np.array_equal(freq.sum(1),count)
def aggregate(rr):
 ratio=rr.reshape(178,4,18,2,6)
 hold=(ratio**freq[:,:,None,None,None]).prod(1)
 capture=np.zeros_like(hold)
 for si,sp in enumerate(species):
  for h in range(18):
   for k in range(2):
    R=ratio[np.arange(178)[:,None],bins,h,k,si]
    p=-np.expm1(-rate[int(mot.loc[sp]=='Swimmer')]*R*G[:,k,si,None]).mean(0)
    capture[:,h,k,si]=np.where(valid,R+(1-R)*p,1).prod(1)
 assert (capture>=hold-1e-9).all()
 return hold,capture
hold,capture=aggregate(rr)
end=(last.reshape(178,4,18,2,6)**freq[:,:,None,None,None]).prod(1)
np.savez_compressed(f'actual409_{flex}.npz',hold=hold,capture=capture,end=end,ids=aa.id.to_numpy(str))
def means(v):
 return np.stack([v[aa.region.values==r].reshape(-1,6,3,2,6).mean(axis=(0,1,3)) for r in ['BB','OR','SD','WA']])
for lab,values in [('hold',hold),('capture',capture),('end',end)]:print('MECH409',json.dumps([flex,lab,means(values).tolist()]))
for target in ['seen','share']:
 z=f.dropna(subset=[target]).copy()
 y=z[target].values
 cat=pd.get_dummies(z[['taxon']],dtype=float)
 base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U')]).astype(float)
 raw=np.log1p(z.area.values)
 jj=z.jj.values;si=np.array([species.index(sp) for sp in z.taxon])
 ag=G[jj,:,si]*z.area.values[:,None]
 models={key:(np.log1p(ag[:,None,:]*arr[jj,:,:,si])-np.log1p(ag[:,None,:])).reshape(len(z),36) for key,arr in [('hold',hold),('capture',capture),('end',end)]}
 blocks=[]
 for level in z.region.unique():
  test=z.region.eq(level).values
  eligible=z.loc[(~test)&z.seen.gt(0),'taxon'].unique()
  train=(~test)&z.taxon.isin(eligible).values
  test&=z.taxon.isin(eligible).values
  w=z.loc[test,['site','region','taxon','id',target]].rename(columns={target:'observed'}).copy()
  w['raw']=predict(np.column_stack([base,raw]),y,train,test,5)
  for key,x in models.items():w[key]=np.mean([predict(np.column_stack([base,raw,col]),y,train,test,5) for col in x.T],axis=0)
  blocks.append(w)
 w=pd.concat(blocks)
 w.to_csv(f'pred409_{flex}_{target}.csv',index=False)
 e=w[['raw',*models]].sub(w.observed,axis=0).pow(2)
 loss=e.groupby([w.region,w.site]).mean()
 reg=loss.groupby(level=0).mean()
 old=next(x for x in json.loads(Path('results/history402.json').read_text())['stats'] if x[0]==target and x[1]=='all')
 assert len(w)==old[2] and abs(reg.raw.mean()-old[5]['raw'])<1e-7
 print('STAT409',json.dumps([flex,target,len(w),reg.mean().to_dict(),reg.to_dict('index'),loss.lt(loss.raw,axis=0).sum().to_dict()]))
 tax=e.groupby([w.region,w.site,w.taxon]).mean().groupby(level=[0,2]).mean().groupby(level=1).mean()
 print('TAX409',json.dumps([flex,target,tax.to_dict('index')]))

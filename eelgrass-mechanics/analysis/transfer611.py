from pathlib import Path
import numpy as np,pandas as pd,requests,io,gzip,concurrent.futures as cf
p=Path('inputs');out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
e=pd.read_csv(next(p.glob('*epifaunal*')),encoding_errors='replace')
m=pd.read_csv(next(p.glob('*macroph*')),encoding_errors='replace')
key=['location','date','replicate','sample.id']
m['sample.id']=m['sample.id'].str.replace('[a-zA-Z]$','',regex=True)
m['replicate']=m['location.replicate']
m=m.pivot_table(index=key,columns='species.name.revised',values='difference',aggfunc='sum').reset_index()
e['N']=e.iloc[:,8:16].apply(pd.to_numeric,errors='coerce').sum(axis=1,min_count=1)
e['sample.id']=e['sample.id'].str.replace(' ','',regex=False)
e=e.merge(m[key+['Zostera marina','epiphytes']],on=key,validate='m:1')
amph='Ampithoe|Caprella|Paracaprella|Gammarus|Elasmopus|Cymadusa|Microprotopus|Erichthonius|Dulichiella|Ampelisca|Corophium|Lysianopsis|Batea|unknown amphipod|unknown caprellid'
a=e[e['species.name.revised'].str.match(amph,na=False)]


from scipy.stats import spearmanr
T=pd.read_csv('results/amphipods356.csv',index_col=0)
pool=T.index[T.builder.notna()]
counts=a[a['species.name.revised'].isin(pool)].groupby(key).N.sum().rename('classified')
data=pd.read_csv('pred/predictions.csv').join(counts,on=key)
data['matched']=data.num/data.classified.where(data.classified>0)
base=data.drop_duplicates(key)
log('summary',len(base),base.matched.count(),base.classified.sum(),base.km.min(),base.km.max(),base.hours.min(),base.buoy.value_counts().to_dict())
log('den',sorted(set(a['species.name.revised'])&set(pool)))
assert base.matched.max()<=1
data.to_csv(out/'transfer_checked.csv',index=False)
for target in ['seen','share']:
 d=data.query('target==@target')
 for j in [0,1,2,3]:
  r=d[d.geometry==j] if j<3 else d
  for proxy in ['fixed','mass']:
   z=r[r.proxy==proxy].groupby(key).mean(numeric_only=True).reset_index()
   for y in (['seen'] if target=='seen' else ['matched','share']):
    v=z.dropna(subset=[y])
    P=v[['null','ordinary','effective','added']]
    risk=P.sub(v[y],axis=0).pow(2).groupby(v.location).mean()
    def gain(x):return (100*(1-x/x.ordinary)).round(3).tolist()
    rng=np.random.default_rng(611)
    b=risk.values[rng.integers(0,len(risk),(5000,len(risk)))].mean(1)
    ci=np.percentile(100*(1-b[:,3]/b[:,1]),[2.5,97.5]).round(3)
    site=v.groupby('location')[[y,'ordinary','added','effective']].mean()
    omit=risk.drop(index=['Dameron Marsh','Horn Harbor'])
    log('test',j,proxy,y,len(site),gain(risk.mean()),gain(omit.mean()),ci.tolist())
    if proxy=='fixed':
     # shuffle site predictions with identical geometry and area across locations
     u=site[y].values;p0=site.added.values
     mse=((u-p0)**2).mean()
     sims=((u-np.array([rng.permutation(p0) for _ in range(4999)]))**2).mean(1)
     log('order',j,y,round(spearmanr(u,p0).statistic,3),round((1+(sims<=mse).sum())/5000,4))

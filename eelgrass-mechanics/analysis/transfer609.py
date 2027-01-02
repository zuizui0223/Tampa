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
log("missing",e[key].drop_duplicates().merge(m[key],how="left",indicator=True).query('_merge=="left_only"').values.tolist())
log("missingM",m[key].merge(e[key].drop_duplicates(),how="left",indicator=True).query('_merge=="left_only"').values.tolist())
e=e.merge(m[key+['Zostera marina','epiphytes']],on=key,validate='m:1')
amph='Ampithoe|Caprella|Paracaprella|Gammarus|Elasmopus|Cymadusa|Microprotopus|Erichthonius|Dulichiella|Ampelisca|Corophium|Lysianopsis|Batea|unknown amphipod|unknown caprellid'
a=e[e['species.name.revised'].str.match(amph,na=False)]

log('data',e.groupby('location').agg({'date':'first','sample.id':'nunique','Zostera marina':'median'}).round(3).to_dict('index'))
log('coord',pd.read_csv(next(p.glob('*coordinates*'))).to_numpy().tolist())
log('mass',m['Zostera marina'].describe().to_dict())
log('notes',e.notes.value_counts().head(15).to_dict())
log('classes',e[['species.name.revised','species.name.field']].drop_duplicates().query('`species.name.revised`=="Ampithoe valida"').values.tolist())
log('ids',e.groupby('location')['sample.id'].count().to_dict())
f=pd.read_csv('panel475.csv');log('training',f[['area','prehs','predpd','d']].describe().to_dict(),f.groupby('taxon')[['seen','share']].mean().to_dict())
def wave(id):
 try:
  r=requests.get(f'https://www.ndbc.noaa.gov/data/historical/stdmet/{id}h2018.txt.gz',timeout=25);r.raise_for_status()
  x=pd.read_csv(io.BytesIO(gzip.decompress(r.content)),sep=r'\s+',skiprows=[1])
  x=x[x.MM.isin([5,6,7,8])&(x.WVHT<90)&(x.DPD<90)&(x.DPD>0)]
  log('wave',id,len(x),x.WVHT.median(),x.DPD.median())
  if len(x):x.to_csv(out/f'{id}.csv',index=False)
 except Exception as e:log(id,str(e)[:70])
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(wave,[44072,44058,44064,44062,44042,44063,44041,44099,44014,44009,44087,44088]))

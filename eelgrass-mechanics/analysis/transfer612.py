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


sal=pd.read_csv(next(p.glob('*salinity*')),encoding_errors='replace')
log('sal',sal.shape,sal.columns.tolist(),sal.head(3).values.tolist())
log('salsites',sal.groupby('location').size().to_dict())
log('meta',[x for x in next(p.glob('*metadata*')).read_text(errors='replace').splitlines() if 'sal' in x.lower() or 'epiph' in x.lower() or 'difference' in x][:14])
d=pd.read_csv('pred/predictions.csv').drop_duplicates(key)
log('sites',d.groupby('location')[['hs','period','buoy']].first().round(3).to_dict('index'))
bins=['5.6','4','2.8','2','1.4','1','0.71','0.5']
a=a.merge(d[key+['hs','buoy','period','km']],on=key,validate='m:1')
log('bins',a[bins].isna().sum().tolist(),a[bins].min().tolist(),a.epiphytes.describe().to_dict(),a.epiphytes.isna().sum())
for sp,u in a.groupby('species.name.revised'):
 log('tax',sp,len(u),u.location.nunique(),u[bins].sum().values.tolist())
log('wave overlap',d.groupby(['buoy','date']).location.nunique().to_dict())
a.to_csv(out/'rows.csv',index=False)
sal.to_csv(out/'sal.csv',index=False)

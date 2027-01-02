from pathlib import Path
import requests,numpy as np,pandas as pd,xml.etree.ElementTree as ET,hashlib
p=Path('inputs');out=Path('out');out.mkdir(exist_ok=True)
def log(*x):print('AUD '+' '.join(map(str,x)))
for code,num in [('0197753',3),('0146479',1)]:
 try:
  b=requests.get('https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.'+code+'&type=manuscript',timeout=35);b.raise_for_status()
  tables=ET.fromstring(b.content).findall('.//table-wrap')
  for i,t in enumerate(tables,1):
   rows=[[' '.join(''.join(c.itertext()).split()) for c in tr] for tr in t.findall('.//tr')]
   if i==num or any('leaf width' in str(row).lower() for row in rows):
    pd.DataFrame(rows).to_csv(out/(code+'_'+str(i)+'.csv'),index=False)
    log(code,i,len(rows),rows[:2])
    for row in rows:
     if any(x in str(row).lower() for x in ['amphip','gammar','leaf width','leaf length','ampith','caprell','jassa','total']):log(code,row)
 except Exception as e:log(code,str(e))
z=pd.read_csv(p/'ZEN.csv',na_values=['nd']);log('zen',z.groupby(['Ocean','Coast']).size().to_dict(),z.Site_Code.nunique())
z.to_csv(out/'ZEN_sites.csv',index=False)
j=pd.read_excel(p/'JP.xlsx')
j.to_csv(out/'Japan_biomass.csv',index=False)
dk=pd.read_excel(p/'DK.xlsx',header=None).iloc[6:,[2,8,10,18,20]]
dk.columns=['name','DB_density','KN_density','DB_biomass','KN_biomass'];dk.to_csv(out/'Denmark_summary.csv',index=False)
sw=next(p.glob('10689*'))
t=pd.read_excel(sw,sheet_name='Fauna identity').query('Method=="Netbag"')
g=pd.read_excel(sw,sheet_name='Eelgrass leaf length').iloc[1:]
log('SW',t.iloc[:,:3].values.tolist(),t.columns.tolist(),g.iloc[:,:3].values.tolist())
e=pd.read_csv(next(p.glob('*epifaunal*')),encoding_errors='replace')
m=pd.read_csv(next(p.glob('*macroph*')),encoding_errors='replace')
log('meta',[x[:180] for x in next(p.glob('*metadata*')).read_text(errors='ignore').splitlines() if any(k in x.lower() for k in ['sample.id','sieve','5.6','dry weight','replicate'])])
log('id',e.iloc[:3,:].values.tolist(),m.iloc[:3,:].values.tolist())
log('taxa',e['species.name.revised'].unique().tolist())
log('plants',m['species.name.revised'].value_counts().to_dict(),m['sample.id'].nunique(),len(set(e['sample.id'])&set(m['sample.id'])))
e.to_csv(out/'Chesapeake_species.csv',index=False)

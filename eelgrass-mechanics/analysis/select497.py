import requests,json,hashlib,concurrent.futures as cf
from pathlib import Path
root=Path('archive497');root.mkdir(exist_ok=True)
def emit(*x):print('R497',json.dumps(x))
def get(key,url):
 try:
  r=requests.get(url,timeout=35)
  emit(key,r.status_code,len(r.content),r.text[:125],hashlib.sha256(r.content).hexdigest())
  if not r.ok:return
  (root/key).write_bytes(r.content)
  if key.startswith('cat'):
   for d in r.json()['data']:
    a=d['attributes'];t=a['titles'][0]['title']
    if any(k in t.lower() for k in ['grazer','feed','choice','grazing','herbiv','ampithoe','preferen','diet','consum','wasting']):emit('doi',d['id'],t[:135])
 except Exception as e:emit(key,str(e)[:100])

import pandas as pd,numpy as np
from scipy.stats import spearmanr
for p in sorted(Path('archive496').glob('*.csv')):
 a=pd.read_csv(p,skiprows=[1])
 emit(p.name,a.to_json(orient='split'))
 if p.stem=='714942':
  for c in a.columns[1:6]:
   t=a[[c,'Amphipod_feeding_rate_mg_day']].dropna()
   if len(t)>2:emit('rho',c,len(t),*spearmanr(*t.values.T))
for p in Path('archive496').glob('cat*.json'):
 for d in json.load(open(p))['data']:
  a=d['attributes']
  if p.stem=='cat3':emit('url',a['url'],a['identifiers'])
  if p.stem=='cat1':emit('other',d['id'],a['titles'][0]['title'][:125])
urls={}
for i,q in enumerate(['"Ampithoe valida"','"Ampithoe lacertosa"','"Ampithoe" AND "feeding"','"amphipod" AND "choice" AND "algae"','"mesograzers" AND "seagrass"','"Ampithoe" AND "Zostera"']):
 urls['cat'+str(i)+'.json']='https://api.datacite.org/dois?page[size]=75&resource-type-id=dataset&query='+requests.utils.quote(q)
urls['corn.json']='https://ecommons.cornell.edu/server/api/discover/search/objects?query=pmx7-x816'
urls['dry.json']='https://datadryad.org/api/v2/search?q=Ampithoe'
with cf.ThreadPoolExecutor(8) as pool:list(pool.map(lambda x:get(*x),urls.items()))
for p in root.glob('cat*.json'):
 a=json.load(open(p))
 emit('total',p.name,a['meta']['total'])
 for d in a['data']:
  if d['id'].startswith(('10.15468','10.5281/zenodo')):continue
  emit('paper',d['id'],d['attributes']['titles'][0]['title'][:110])

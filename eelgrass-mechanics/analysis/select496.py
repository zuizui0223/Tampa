import requests,json,hashlib,concurrent.futures as cf
from pathlib import Path
root=Path('archive496');root.mkdir(exist_ok=True)
def emit(*x):print('R496',json.dumps(x))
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
urls={f'{i}.csv':f'https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_{i}.csv' for i in [714942,715422,715405]}
for i,q in enumerate(['"Ampithoe"','"amphipod" AND "feeding preference"','"seagrass" AND "amphipods" AND "feeding"','"Invertebrate herbivores influence seagrass"','"amphipods" AND "food choice"']):
 urls['cat'+str(i)+'.json']='https://api.datacite.org/dois?page[size]=350&resource-type-id=dataset&query='+requests.utils.quote(q)
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(lambda x:get(*x),urls.items()))

import requests,re,hashlib,json,concurrent.futures as cf
from pathlib import Path
p=Path('out');p.mkdir(exist_ok=True)
def log(*a):print('R482',json.dumps(a))
for x in Path('.').rglob('*'):
 if x.is_file() and ('zen' in x.name.lower() or '659737' in x.name):log(str(x),x.stat().st_size)
def grab(z):
 k,url=z
 try:
  r=requests.get(url,timeout=22)
  log(k,r.status_code,r.url[:140],len(r.content),r.text[:220])
  if r.ok:
   (p/k).write_bytes(r.content)
   if k=='corn':
    log(r.json()['data']['attributes']['url'])
 except Exception as e:log(str(e)[:160])
with cf.ThreadPoolExecutor(7) as pool:list(pool.map(grab,dict(corn='https://api.datacite.org/dois/10.7298/pmx7-x816',link='https://doi.org/10.7298/pmx7-x816',zen='https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_659737.csv',meta='https://www.bco-dmo.org/dataset/659737/description',p1='https://doi.pangaea.de/10.1594/PANGAEA.931118?format=textfile',p2='https://doi.pangaea.de/10.1594/PANGAEA.930967?format=textfile',e='https://ecommons.cornell.edu/server/api/discover/search/objects?query=pmx7-x816').items()))
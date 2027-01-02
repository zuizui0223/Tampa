import requests,re,hashlib,json,concurrent.futures as cf
from pathlib import Path
p=Path('out');p.mkdir(exist_ok=True)
def log(*a):print('R483',json.dumps(a))
for k in ['p1','p2']:
 log(k,(p/k).read_text().split('*/')[-1][:850])
log([l.strip()[:380] for l in (p/'meta').read_text().splitlines() if 'ZEN.csv' in l or 'erddap' in l or 'download' in l][:10])
def fetch(k,url):
 try:
  r=requests.get(url,timeout=16);log(k,r.status_code,len(r.content),r.content[:120].decode(errors='replace'))
  if r.ok:(p/k).write_bytes(r.content)
  return r
 except Exception as e:log(str(e)[:120])
def dry():
 r=fetch('dry','https://datadryad.org/api/v2/datasets/doi%3A10.25338%2FB8805V')
 if r.ok:
  x=r.json()['_links']['stash:version']['href'];a=fetch('files','https://datadryad.org'+x+'/files').json()
  for f in a['_embedded']['stash:files']:
   log(f['path'],f['_links']['stash:download']['href'])
   if f['path'].endswith('.csv'):fetch(f['path'],'https://datadryad.org'+f['_links']['stash:download']['href'])
def zen():
 urls=re.findall('href="([^"]+)"',(p/'meta').read_text())
 for url in urls:
  if ('ZEN.csv' in url or 'download' in url) and url.startswith('https'):fetch('zen',url)
 fetch('table','https://erddap.bco-dmo.org/erddap/search/index.csv?page=1&itemsPerPage=100&searchFor=659737')
with cf.ThreadPoolExecutor(4) as pool:
 fs=[pool.submit(fn) for fn in [dry,zen]]
 for f in fs:
  try:f.result()
  except Exception as e:log(str(e)[:200])

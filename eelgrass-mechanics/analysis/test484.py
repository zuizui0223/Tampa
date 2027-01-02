import requests,re,hashlib,json,concurrent.futures as cf
from pathlib import Path
p=Path('out');p.mkdir(exist_ok=True)
def log(*a):print('R484',json.dumps(a))
for k in ['p1','p2']:
 log(k,(p/k).read_text().split('*/')[-1][:850])
log([l.strip()[:380] for l in (p/'meta').read_text().splitlines() if 'ZEN.csv' in l or 'erddap' in l or 'download' in l][:10])
def fetch(k,url):
 try:
  r=requests.get(url,timeout=16);log(k,r.status_code,len(r.content),r.content[:120].decode(errors='replace'))
  if r.ok:(p/k).write_bytes(r.content)
  return r
 except Exception as e:log(str(e)[:120])
urls=dict(zen1='https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_659737_v1.csv',zen2='https://erddap.bco-dmo.org/erddap/files/bcodmo_dataset_659737_v1/ZEN.csv',zen3='https://www.bco-dmo.org/dataset/659737/data',zen4='https://api.bco-dmo.org/dataset/659737',zen5='https://www.bco-dmo.org/dataset/659737',p3='https://doi.pangaea.de/10.1594/PANGAEA.931114?format=textfile',p4='https://doi.pangaea.de/10.1594/PANGAEA.931119?format=textfile',dryPage='https://datadryad.org/dataset/doi:10.25338/B8805V')
with cf.ThreadPoolExecutor(8) as pool:list(pool.map(lambda t:fetch(*t),urls.items()))
for k in urls:
 if not (p/k).exists():continue
 s=(p/k).read_text(errors='replace')
 if k.startswith('p'):log(k,s.split('*/')[-1][:430])
 elif 'site_code,' in s:log(k,s[:620])
 else:log(k,[x[:240] for x in s.splitlines() if 'download' in x or 'ZEN.csv' in x or '3040922' in x][:8])

import requests,io,json,hashlib,pandas as pd,concurrent.futures as cf
from pathlib import Path
def emit(*x):print('R518',json.dumps(x))
root=Path('raw518');root.mkdir(exist_ok=True)
def go(i):
 try:
  u=f'https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_{i}.csv' if i!=857951 else 'https://doi.pangaea.de/10.1594/PANGAEA.857951?format=textfile'
  r=requests.get(u,timeout=35)
  emit(i,r.status_code,len(r.content),hashlib.sha256(r.content).hexdigest())
  if not r.ok:return
  (root/str(i)).write_bytes(r.content)
  a=pd.read_csv(io.StringIO(r.content.decode('utf-8-sig').split('*/')[-1].strip()),sep='\t' if i==857951 else ',',skiprows=[] if i==857951 else [1])
  emit(i,'head',len(a),a.head(1).to_csv(index=False)[:1250])
  for k in a.columns:
   if any(z in k.lower() for z in ['year','date','graz','scar','bite','region']):emit('v',i,k,a[k].value_counts().head(12).to_json())
 except Exception as e:emit('error',i,str(e)[:120])
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(go,[878857,879780,857951]))

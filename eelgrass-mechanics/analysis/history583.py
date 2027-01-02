import requests,json,numpy as np,hashlib,zipfile
from concurrent.futures import ThreadPoolExecutor
def log(*x):print('R583',json.dumps(x))
def get(id):
 try:
  res=requests.get(f'https://zenodo.org/api/records/{id}',timeout=40)
  files=res.json()['files']
  log(id,len(files),[[f['key'],f['size']] for f in files[:7]])
 except Exception as e:log(id,str(e)[:150])
with ThreadPoolExecutor(6) as pool:list(pool.map(get,[8286253,8278434,14723304,14457084,4665770,1256218]))

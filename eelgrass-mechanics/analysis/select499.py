import requests,concurrent.futures as cf,json,pandas as pd,io,hashlib
from pathlib import Path
root=Path('archive499');root.mkdir(exist_ok=True)
def emit(*x):print('R499',json.dumps(x))
def go(key):
 try:
  if key=='fig':
   fs=[(x['name'],x['downloadUrl']) for x in requests.get('https://api.figshare.com/v2/articles/5809323',timeout=18).json()['files']]
  else:
   host='https://datadryad.org'
   a=requests.get(host+'/api/v2/datasets/doi%3A10.5061%2Fdryad.'+key,timeout=15).json()
   link=a['_links']['stash:version']['href']
   files=requests.get(host+link+'/files',timeout=15).json()['_embedded']['stash:files']
   fs=[(x['path'],host+x['_links']['stash:download']['href']) for x in files if x['size']<8000000]
  for name,url in fs[:12]:
   emit('file',key,name,url)
   if not name.lower().endswith(('.csv','.txt','.xlsx','.xls','.tab')):continue
   r=requests.get(url,timeout=16)
   emit('status',name,r.status_code,len(r.content),hashlib.sha256(r.content).hexdigest())
   if not r.ok:continue
   (root/(key+'_'+Path(name).name)).write_bytes(r.content)
   if '.xl' in name.lower():
    for k,d in pd.read_excel(io.BytesIO(r.content),sheet_name=None).items():emit('head',name,k,len(d),d.head(2).to_csv(index=False)[:350])
   else:emit('head',name,r.text[:360])
 except Exception as e:emit('exception',key,str(e)[:170])
with cf.ThreadPoolExecutor(6) as ex:list(ex.map(go,['fig','0000000bx','8dk80','8c86rf2','58p0t','931zcrjt0']))

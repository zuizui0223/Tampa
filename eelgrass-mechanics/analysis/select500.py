import requests,concurrent.futures as cf,json,pandas as pd,io,hashlib
from pathlib import Path
root=Path('archive500');root.mkdir(exist_ok=True)
def emit(*x):print('R500',json.dumps(x))
def go(key):
 try:
  if key=='fig':
   fs=[(x['name'],'https://ndownloader.figshare.com/files/'+str(x['id'])) for x in requests.get('https://api.figshare.com/v2/articles/5809323',timeout=18).json()['files']]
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

go('fig')
for q in ['"Ampithoe"','"seagrass" AND "mesograzer"','"amphipod" AND "feeding"']:
 try:
  r=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':q,'limit':200},timeout=15)
  emit('query',q,r.status_code,len(r.content))
  for a in r.json():
   if any(x in a['title'].lower() for x in ['feed','graz','choice','preference','consum','diet','food','herbiv','ampithoe']):emit('hit',a['id'],a['title'][:110])
 except Exception as e:emit('error',str(e)[:80])

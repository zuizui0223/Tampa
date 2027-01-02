import requests,json,concurrent.futures as cf,hashlib
from pathlib import Path
root=Path('data508');root.mkdir(exist_ok=True)
def emit(*x):print('R508',json.dumps(x))
def get(i):
 try:
  if i=='ubc':
   u='https://borealisdata.ca/api/datasets/:persistentId/?persistentId=doi:10.5683/SP2/AVIUYO'
   fs=requests.get(u,timeout=25).json()['data']['latestVersion']['files']
   for f in fs:
    a=f['dataFile'];emit('ubc',a['id'],a['filename'])
    if a['filesize']<3e6:
     r=requests.get('https://borealisdata.ca/api/access/datafile/'+str(a['id']),timeout=20)
     if r.ok:(root/str(a['id'])).write_bytes(r.content);emit('file',a['id'],len(r.content),r.content[:165].decode(errors='ignore'))
   return
  if i=='otter':
   u='https://cn.dataone.org/cn/v2/query/solr/'
   a=requests.get(u,params={'q':'title:*otter* AND title:*seagrass*','fl':'id,title,documents','wt':'json'},timeout=25).json()['response']['docs']
   for d in a[:6]:emit('otter',str(d)[:580])
   return
  u=f'https://doi.pangaea.de/10.1594/PANGAEA.{i}?format=textfile'
  r=requests.get(u,timeout=35)
  lines=r.content.decode('utf-8-sig',errors='replace').split('*/')[-1].strip().splitlines()
  emit(i,r.status_code,len(lines),lines[0][:600],lines[1][:255],hashlib.sha256(r.content).hexdigest())
  if r.ok:(root/str(i)).write_bytes(r.content)
 except Exception as e:emit('err',i,str(e)[:120])
with cf.ThreadPoolExecutor(5) as ex:list(ex.map(get,[877809,966180,834082,830714,931118,930967,931114,931119,'ubc','otter']))

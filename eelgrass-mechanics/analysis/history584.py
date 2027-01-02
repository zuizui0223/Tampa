import requests,zipfile,hashlib,json,time,numpy as np
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def log(*x):print("R584",json.dumps(x),flush=True)
def retrieve(f):
 dest=Path('sources')/f['key']
 for url in [f['links']['self'], 'https://zenodo.org/records/'+str(f['id0'])+'/files/'+f['key']+'?download=1']:
  try:
   with requests.get(url,timeout=70,stream=True) as r:
    r.raise_for_status()
    m=hashlib.md5()
    with dest.open('wb') as file:
     for b in r.iter_content(1024*512):
      m.update(b);file.write(b)
   if 'md5:'+m.hexdigest()==f['checksum']:return True
  except Exception as e:err=str(e)
  dest.unlink(missing_ok=True)
 return False
Path('sources').mkdir(exist_ok=True)
def fetch(id0):
 files=requests.get('https://zenodo.org/api/records/'+str(id0),timeout=60).json()['files']
 if id0==8278434:
  files=sorted([x for x in files if x['key'].endswith('.dat')],key=lambda x:x['key'])
  log('dat',len(files))
  files=[files[j] for j in np.linspace(0,len(files)-1,48,dtype=int)]
 else:files=[f for f in files if f['key'] in ['u.zip','README.txt']]
 for f in files:f['id0']=id0
 with ThreadPoolExecutor(3) as ex:status=list(ex.map(retrieve,files))
 log('status',id0,sum(status),len(files))
 Path('sources/'+str(id0)+'.json').write_text(json.dumps([(f['key'],f['checksum'],ok) for f,ok in zip(files,status)]))
with ThreadPoolExecutor(2) as ex:list(ex.map(fetch,[14457084,8278434]))
for p in list(Path('sources').glob('*.dat'))[:1]+list(Path('sources').glob('*.txt')):log(p.name,p.read_text(errors='ignore')[:2300])
if Path('sources/u.zip').exists():
 z=zipfile.ZipFile('sources/u.zip')
 names=[k for k in z.namelist() if not k.endswith('/') and '__MACOSX' not in k]
 log('u',len(names),names[:4],z.open(names[0]).read(250).decode(errors='ignore'))

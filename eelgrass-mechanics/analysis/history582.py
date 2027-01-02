import requests,json,numpy as np,hashlib,zipfile
from concurrent.futures import ThreadPoolExecutor
def log(*x):print('R582',json.dumps(x))
def get(id):
 try:
  res=requests.get(f'https://zenodo.org/api/records/{id}',timeout=40)
  files=res.json()['files']
  log(id,len(files),[[f['key'],f['size']] for f in files[:7]])
  for f in files[:4]:
   if f['size']>350e6 or f['size']>2e6 and f!=files[0] and len(files)>5:continue
   r=requests.get(f['links']['self'],timeout=100)
   if 'md5:'+hashlib.md5(r.content).hexdigest()!=f['checksum']:log(id,r.status_code);continue
   path=str(id)+f['key'].split('/')[-1]
   open(path,'wb').write(r.content)
   if zipfile.is_zipfile(path):
    z=zipfile.ZipFile(path);log(id,path,len(z.namelist()),z.namelist()[:6]);key=next((k for k in z.namelist() if k.endswith(('.dat','.csv','.txt'))),None)
    if key:log(id,key,z.open(key).read(380).decode(errors='ignore'))
   else:log(id,path,r.content[:380].decode(errors='ignore'))
 except Exception as e:log(id,str(e)[:150])
q=np.load('reduced471.npz')
keys=[k for k in q.files if k.endswith('_u_phi')]
log('reg',len(keys),keys[:4],q[keys[0]].shape)
with ThreadPoolExecutor(5) as pool:list(pool.map(get,[8286253,8278434,14723304,14457084,4665770]))

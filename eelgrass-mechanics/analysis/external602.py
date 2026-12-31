import requests,io,zipfile,json,hashlib,concurrent.futures
from openpyxl import load_workbook
from scipy.io import loadmat
def log(*x):print('D602 '+json.dumps(x,default=str))
def req(url):
 r=requests.get(url,timeout=35)
 r.raise_for_status()
 return r
def inspect(name,b):
 log(name,len(b),hashlib.sha256(b).hexdigest())
 if name.endswith('xlsx'):
  for ws in load_workbook(io.BytesIO(b),read_only=True):
   log(name,ws.title,ws.max_row,ws.max_column,str(list(ws.iter_rows(max_row=3,values_only=True)))[:410])
 elif name.lower().endswith('mat'):
  log(name,[(k,v.shape,str(v.dtype.names)[:95]) for k,v in loadmat(io.BytesIO(b)).items() if not k.startswith('_')][:20])
 elif zipfile.is_zipfile(io.BytesIO(b)):
  z=zipfile.ZipFile(io.BytesIO(b))
  log(name,len(z.namelist()),z.namelist()[:5])
  for p in z.namelist():
   if p.lower().endswith('.csv') and z.getinfo(p).file_size<20e6:inspect(p,z.read(p))
 else:log(name,len(b.splitlines()),b[:340].decode(errors='replace'))
def run(id):
 try:
  if id=='ZEN2':
   import csv
   b=req('https://datadocs.bco-dmo.org/dataset/724015/file/l880lRkF2gvLEO/crustacean_survival.csv').content
   inspect('ZEN2.csv',b)
   rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
   assert rows and len(rows[0])>3
   for taxon in ['Amphipod','Isopod']:
    z=[x for x in rows if x['Taxon']==taxon]
    log('coverage',taxon,len(z),len(set(x['Site'] for x in z)),{k:sum(x['Basin']==k for x in z) for k in ['A','P']},len(set((x['Site'],x['Patch_location'],x['Shoot_reduction']) for x in z)),sum(all(x[k].replace('.','',1).isdigit() for k in ['Size_mm','Calc_shoot_dens','Epiphyte_biomass','Status']) for x in z))
   for k in rows[0]:
    vals=sorted(set(str(x[k]) for x in rows))
    log('ZEN2',k,len(vals),vals[:4])
  elif id=='RV':
   j=req('https://data.uni-hannover.de/api/3/action/package_show?id=seagrasswavedynamics_rv').json()['result']['resources']
   log(id,len(j),[(a['name'],a.get('size')) for a in j[:5]])
   for a in j:
    if 20e6<int(a.get('size') or 0)<30e6:
     b=req(a['url']).content
     z=zipfile.ZipFile(io.BytesIO(b))
     keys=[p for p in z.namelist() if p.lower().endswith('.mat') and not p.startswith('__')]
     log('time series',len(keys),keys[:4],hashlib.sha256(b).hexdigest())
     for p in keys[:2]:inspect(p,z.read(p))
    if int(a.get('size') or 0)<2e6 and '.mat' in a['url'].lower():
     try:inspect(a['name']+'.mat',req(a['url']).content)
     except Exception as e:log('RV',str(e)[:100])
  elif id.isdigit():
   fs=req('https://zenodo.org/api/records/'+id).json()['files']
   log(id,[(x['key'],x['size']) for x in fs[:12]])
   for a in fs[:4]:
    if a['size']>80e6:continue
    b=req(a['links']['self']).content
    assert 'md5:'+hashlib.md5(b).hexdigest()==a['checksum']
    inspect(a['key'],b)
  else:
   base='https://datadryad.org'
   u=base+'/api/v2/datasets/doi%3A10.5061%2Fdryad.'+id
   j=req(u).json()
   log(id,list(j['_links']))
   version=j['_links']['stash:version']['href']
   files=req(base+version+'/files').json()
   fs=files['_embedded']['stash:files']
   log(id,fs[0]['_links'])
   log(id,[x['path'] for x in fs][:22])
   for a in fs:
    if not any(k in a['path'].lower() for k in ['grass_plot','plot_data','mobileepifauna','vegetation','infauna','zip','site_data']):continue
    try:inspect(a['path'],req(base+a['_links']['stash:download']['href']).content)
    except Exception as e:log(id,str(e)[:165]);break
 except Exception as e:log(id,str(e)[:200])
with concurrent.futures.ThreadPoolExecutor(6) as pool:list(pool.map(run,['ZEN2','RV','10366932','4jr00','j86rt6b','np5hqc00p']))

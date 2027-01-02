from pathlib import Path
import pandas as pd, requests,hashlib,zipfile,io,concurrent.futures as cf
out=Path('out');out.mkdir(exist_ok=True)
def log(*a):print('AUD '+' '.join(map(str,a)))
def get(u):
 r=requests.get(u,timeout=50);r.raise_for_status();return r
def read(k,b):
 log(k,len(b),hashlib.sha256(b).hexdigest())
 if k.lower().endswith(('.xls','.xlsx')):
  for n,d in pd.read_excel(io.BytesIO(b),sheet_name=None,header=None).items():
   log(k,n,d.shape,' '.join(d.head(4).fillna('').to_string(index=False,header=False).split())[:490])
 elif zipfile.is_zipfile(io.BytesIO(b)):
  z=zipfile.ZipFile(io.BytesIO(b));log(k,z.namelist()[:25])
  for n in z.namelist():
   if n.lower().endswith(('.csv','.xlsx','.txt')) and '__MAC' not in n:read(n,z.read(n))
 else:log(k,len(b.splitlines()),repr(b[:305]))
def run(k):
 try:
  if k.isdigit():
   fs=get('https://zenodo.org/api/records/'+k).json()['files'];log(k,[(x['key'],x['size']) for x in fs][:22])
   for f in fs[:22]:
    if f['size']>70e6 or not f['key'].lower().endswith(('.zip','.xlsx','.csv','.txt','.xls')):continue
    b=get(f['links']['self']).content
    assert 'md5:'+hashlib.md5(b).hexdigest()==f['checksum']
    p=out/(k+'_'+Path(f['key']).name);p.write_bytes(b);read(p.name,b)
  else:
   b=get(urls[k]).content
   p=out/k;p.write_bytes(b);read(k,b)
 except Exception as e:log(k,'FAIL',repr(e)[:180])
urls={'ZEN.csv':'https://datadocs.bco-dmo.org/dataset/712069/file/1VVMOrXtMO4KM1/ZEN2_survey_sorted.csv','JP.xlsx':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0201791.s001&type=supplementary','DK.xlsx':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0146479.s001&type=supplementary','Peer':'https://peerj.com/articles/2952/supp-1/'}
with cf.ThreadPoolExecutor(7) as pool:list(pool.map(run,[*urls,'4287639','10689724','3755315']))

import requests,re,hashlib,json,concurrent.futures as cf
from pathlib import Path
p=Path('out');p.mkdir(exist_ok=True)
def log(*a):print('R485',json.dumps(a,default=str))
def fetch(k,url):
 try:
  r=requests.get(url,timeout=16);log(k,r.status_code,len(r.content),r.content[:120].decode(errors='replace'))
  if r.ok:(p/k).write_bytes(r.content)
  return r
 except Exception as e:log(str(e)[:120])

import pandas as pd,io
for k in ['p1','p2','p3','p4']:
 df=pd.read_csv(io.StringIO((p/k).read_text().split('*/')[-1]),sep='\t')
 log(k,df.shape,df.Period.value_counts().to_dict(),df.isna().sum().sum(),df.iloc[:,-3:].dtypes.astype(str).to_dict())
 if k=='p2':log(df.iloc[:,12:20].sum().to_dict())
s=(p/'zen5').read_text().replace('\\"','"')
log(re.findall('.{0,210}ZEN.csv.{0,260}',s)[:4])
urls=list(set(re.findall('https://[^"<> ]+ZEN.csv',s)))
urls+=['https://datadryad.org'+a for a in re.findall('href="(/downloads/file_stream/[0-9]+)"',(p/'dryPage').read_text())[:9]]
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(lambda t:fetch('file'+str(t[0]),t[1]),enumerate(urls)))
for i,u in enumerate(urls):
 a=p/('file'+str(i))
 if a.exists():log(i,u[:155],hashlib.md5(a.read_bytes()).hexdigest(),a.read_bytes()[:250].decode(errors='replace'))

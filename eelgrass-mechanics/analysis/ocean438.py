import csv,datetime as dt,gzip,hashlib,urllib.request,json,concurrent.futures,time,numpy as np
stations=sorted(set(r['station'] for r in csv.DictReader(open('data/367/period.csv'))))
years=range(2019,2025)
def fetch(pair):
 s,y=pair
 url=f'https://www.ndbc.noaa.gov/data/historical/stdmet/{s}h{y}.txt.gz'
 for i in range(3):
  try:
   data=gzip.decompress(urllib.request.urlopen(url,timeout=30).read());break
  except Exception as e:
   reason=str(e)
   if '404' in reason:break
   time.sleep(2)
 else:pass
 if 'data' not in locals():return [s,y,0,reason]
 rows=data.decode().splitlines();hdr=rows[0].split()
 first=dt.datetime(y,1,1)
 x=np.zeros(((dt.datetime(y+1,1,1)-first).days*24,3))
 for r in rows[2:]:
  a=r.split()
  if len(a)<len(hdr):continue
  t=dt.datetime(*map(int,a[:5]))
  H,P=[float(a[hdr.index(k)]) for k in ['WVHT','DPD']]
  k=int((t-first).total_seconds()//3600)
  if 0<=k<len(x) and 0<H<30 and 0<P<50:x[k]+=[H,P,1]
 valid=x[:,2]>0
 x[valid,:2]/=x[valid,2,None];x[~valid,:2]=np.nan
 np.save(f'buoy438/{s}_{y}.npy',x[:,:2])
 return [s,y,int(valid.sum()),hashlib.sha256(data).hexdigest()]
def adcp(pair):
 s,y=pair
 url=f'https://www.ndbc.noaa.gov/data/historical/adcp/{s}a{y}.txt.gz'
 try:
  with urllib.request.urlopen(url,timeout=12) as h:return [s,y,h.status,h.read(2).hex()]
 except Exception as e:return [s,y,str(e)]
import os
os.makedirs('buoy438',exist_ok=True)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
 jobs=[(s,y) for s in stations for y in years]
 results=list(pool.map(fetch,jobs))
 for z in results:print('W438',json.dumps(z))
 currents=list(pool.map(adcp,jobs))
 for z in currents:print('C438',json.dumps(z))
json.dump([results,currents],open('buoy438/manifest.json','w'))

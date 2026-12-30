from pathlib import Path
import csv,datetime as dt,gzip,hashlib,urllib.request,base64,zlib,json,concurrent.futures,time
dates={}
for r in csv.DictReader(open('data/367/period.csv')):
 t=dt.datetime.fromisoformat(r['date'])
 dates.setdefault((r['station'],t.year),set()).add(t)
def fetch(pair):
 s,y=pair
 url=f'https://www.ndbc.noaa.gov/data/historical/stdmet/{s}h{y}.txt.gz'
 for i in range(3):
  try:
   data=gzip.decompress(urllib.request.urlopen(url,timeout=40).read())
   break
  except Exception as e:
   print('retry',s,y,str(e));time.sleep(2)
 else:raise ValueError(url)
 rows=data.decode().splitlines()
 hdr=rows[0].split()
 first=min(dates[pair])-dt.timedelta(days=14)
 last=max(dates[pair])
 out=[]
 for r in rows[2:]:
  a=r.split()
  if len(a)<len(hdr):continue
  t=dt.datetime(*map(int,a[:5]))
  if first<=t<last:
   H,P=[float(a[hdr.index(k)]) for k in ['WVHT','DPD']]
   if 0<H<30 and 0<P<50:out.append([int((t-first).total_seconds()/60),round(100*H),round(100*P)])
 assert out
 return [s,y,first.isoformat(),hashlib.sha256(data).hexdigest(),out]
with concurrent.futures.ThreadPoolExecutor(3) as pool:
 result=list(pool.map(fetch,sorted(dates)))
for r in result:
 print('SOURCE399',r[:4],len(r[-1]))
encoded=base64.b64encode(zlib.compress(json.dumps(result,separators=(',',':')).encode(),9)).decode()
for i in range(0,len(encoded),3000):print('WAVE399',encoded[i:i+3000])
Path('waves399.b64').write_text(encoded)

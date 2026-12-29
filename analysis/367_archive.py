"""NDBC hourly or subhourly significant height and paired periods in Pacific local time."""
import urllib.request,gzip,datetime as dt,csv,statistics as st,concurrent.futures as cf,collections
from zoneinfo import ZoneInfo
groups=collections.defaultdict(list)
for r in csv.DictReader(open('data/365/buoys.csv')):
 if r['date'][:4]>'2014':groups[r['station'],int(r['date'][:4])].append(r)
def collect(key):
 s,y=key
 url=f'https://www.ndbc.noaa.gov/data/historical/stdmet/{s}h{y}.txt.gz'
 raw=urllib.request.urlopen(url,timeout=90).read()
 lines=(gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw).decode().splitlines()
 k=[lines[0].split().index(v) for v in ['WVHT','DPD','APD']]
 dates=collections.defaultdict(list)
 for l in lines[2:]:
  a=l.split()
  date=dt.datetime(*map(int,a[:5]),tzinfo=dt.timezone.utc).astimezone(ZoneInfo('America/Los_Angeles')).date()
  h,d,p=[float(a[i]) for i in k]
  if 0<h<90 and 0<d<90:dates[date].append((h,d,p))
 out=[]
 for r in groups[key]:
  D=dt.date.fromisoformat(r['date'])
  for lag in [0,7,-7]:
   w=[x for i in ([0] if not lag else range(1,8)) for x in dates[D+dt.timedelta(days=i*(1 if lag<0 else -1))]]
   if not w:continue
   h,d,p=zip(*w)
   out.append([r['site'],r['date'],s,lag,len(w),round(st.mean(h),5),round(st.median(d),4),round(st.median([x for x in p if 0<x<90] or [-1]),4)])
 return out
with cf.ThreadPoolExecutor(3) as ex,open('period367.csv','w') as f:
 for row in [['site','date','station','lag','n','hs','dpd','apd']]+sorted(sum(ex.map(collect,groups),[])):
  line=','.join(map(str,row));print('P367',line);print(line,file=f)

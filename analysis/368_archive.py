"""NDBC hourly or subhourly significant height and paired periods in Pacific local time."""
import urllib.request,gzip,datetime as dt,csv,statistics as st,concurrent.futures as cf,collections
from zoneinfo import ZoneInfo
groups=collections.defaultdict(list)
for r in csv.DictReader(open('data/365/buoys.csv')):
 if r['date'][:4]>'2014':groups[r['station'],int(r['date'][:4])].append(r)
# Additional regional references where the v365 stations had missing years.
for (s,y),rows in list(groups.items()):
 alt={'46013':'46026','46015':'46050','46088':'46087'}.get(s)
 if alt:groups[alt,y].extend(rows)
def collect(key):
 s,y=key
 url=f'https://www.ndbc.noaa.gov/data/historical/stdmet/{s}h{y}.txt.gz'
 try:raw=urllib.request.urlopen(url,timeout=60).read()
 except urllib.error.HTTPError as error:
  if error.code==404 and s in ("46026","46050","46087"):
   print("UNAVAILABLE",s,y);return []
  raise
 lines=(gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw).decode().splitlines()
 k=[lines[0].split().index(v) for v in ['WVHT','DPD']]
 hours=collections.defaultdict(list)
 for l in lines[2:]:
  a=l.split()
  date=dt.datetime(*map(int,a[:5]),tzinfo=dt.timezone.utc).astimezone(ZoneInfo('America/Los_Angeles'))
  h,d=[float(a[i]) for i in k]
  if 0<h<90 and 0<d<90:hours[date.date().toordinal()*24+date.hour].append((h,d))
 z={t:(st.mean(x[0] for x in v),st.median(x[1] for x in v)) for t,v in hours.items()}
 out=[]
 for r in groups[key]:
  D=dt.date.fromisoformat(r['date']).toordinal()*24
  bg=[z[i][0] for i in range(D-74*24,D-14*24) if i in z]
  if len(bg)<720:continue
  q=st.quantiles(bg,n=100,method='inclusive')
  for label,start in [('pre',D-336),('future',D+24)]:
   w=[(i-start,*z[i]) for i in range(start,start+336) if i in z]
   if len(w)<269:continue
   peak=max(w,key=lambda a:a[1]);strong=[i for i,h,d in w if h>=q[89]]
   row=[r['site'],r['date'],s,int(s==r['station']),label,len(bg),len(w),q[89],q[97],len(strong),sum(h>=q[97] for i,h,d in w),peak[1],peak[2],st.median([d for i,h,d in w if h>=q[89]] or [d for i,h,d in w]),st.mean(h for i,h,d in w),st.median(d for i,h,d in w)]
   for pct in [94,97,98]:
    runs=[]
    for i,h,d in w:
     if h<q[pct]:continue
     if not runs or i>runs[-1][-1]+1:runs.append([])
     runs[-1].append(i)
    ev=[a for a in runs if len(a)>=3]
    row.extend([len(ev),335-ev[-1][-1] if ev else -1])
   out.append([round(x,5) if type(x)==float else x for x in row])
 return out
with cf.ThreadPoolExecutor(4) as ex,open('event368.csv','w') as f:
 for row in [['site','date','station','primary','window','bg','n','q90','q98','hours','extreme','peak','peakT','strongT','hs','period','n95','age95','n98','age98','n99','age99']]+sorted(sum(ex.map(collect,groups),[])):
  line=','.join(map(str,row));print('E368',line);print(line,file=f)

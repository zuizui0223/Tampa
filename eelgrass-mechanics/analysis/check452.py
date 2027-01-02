import numpy as np,pandas as pd,sys,json
from concurrent.futures import ThreadPoolExecutor
import netCDF4 as nc,hashlib,urllib.request as u,re,time as tm
import datetime
base='https://www.ncei.noaa.gov/data/oceans/ioos/hfradar/rtv/'
coords={'BB':(38.235,-123.317),'OR':(42.754,-124.839)}
hours=[pd.Timestamp(t) for t in ['2019-07-01','2020-06-30','2021-06-21','2024-03-01']]
requests={t:['BB','OR'] for t in hours}
def get(t):
 url=base+t.strftime('%Y/%Y%m/USWC/%Y%m%d%H00_hfr_uswc_6km_rtv_uwls_SIO.nc')
 for delay in [0,1,3]:
  try:
   tm.sleep(delay)
   with u.urlopen(url,timeout=30) as f:return f.read()
  except Exception as e:
   if '404' in str(e):break
 return None
def extract(t,data):
 if data is None:return [str(t),'missing']
 with nc.Dataset('radar.nc',memory=data) as f:
  if t==hours[0]:print('META',list(f.variables),str(f.variables['time']),flush=True)
  lat,lon=[np.asarray(f[v][:]) for v in ['lat','lon']]
  lon=(lon+180)%360-180
  assert lat.ndim==lon.ndim==1
  a,b=[np.ma.filled(f[v][:].astype(float),np.nan).squeeze() for v in ['u','v']]
  assert a.shape==(len(lat),len(lon))
  ti=f['time'];stamp=nc.num2date(ti[0],ti.units)
  assert stamp.strftime('%Y%m%d%H')==t.strftime('%Y%m%d%H')
  assert f['u'].units in ['m s-1','m/s','m s^-1','meters per second'],f['u'].units
  out=[str(t),hashlib.sha256(data).hexdigest()]
  for r in sorted(requests[t]):
   y,x=coords[r]
   dist=111*np.hypot(lat[:,None]-y,(lon[None,:]-x)*np.cos(np.deg2rad(y)))
   dist[~(np.hypot(a,b)<3)]=np.inf
   i,j=np.unravel_index(np.argmin(dist),dist.shape)
   if dist[i,j]<=30:out.append([r,float(lat[i]),float(lon[j]),dist[i,j],a[i,j],b[i,j]])
  return out
for t in hours:
 a=get(t)
 if a:
  with nc.Dataset('radar.nc',memory=a) as d:
   print('M452',json.dumps([str(t),len(a),[(k,str(v.shape),str(getattr(v,'units',''))) for k,v in d.variables.items()][:12]]))
 try:print('V452',json.dumps(extract(t,a)))
 except Exception as e:print('X452',json.dumps([str(e)]))

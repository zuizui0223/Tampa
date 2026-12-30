import numpy as np,datetime as dt,urllib.request,hashlib,json,gzip,os
os.makedirs('currents440',exist_ok=True)
for s in [46088,46266]:
 for y in range(2019,2025 if s==46088 else 2023):
  url=f'https://www.ndbc.noaa.gov/data/historical/adcp/{s}a{y}.txt.gz'
  raw=gzip.decompress(urllib.request.urlopen(url,timeout=40).read())
  rows=raw.decode().splitlines()
  print('HEAD440',json.dumps([s,y,rows[0][:95],rows[2][:95]]))
  hdr=rows[0].split()
  if 'SPD01' not in hdr:continue
  start=dt.datetime(y,1,1)
  data=np.zeros(((dt.datetime(y+1,1,1)-start).days*24,3))
  for row in rows[2:]:
   a=row.split()
   if len(a)<=hdr.index('SPD01'):continue
   h=int((dt.datetime(*map(int,a[:5]))-start).total_seconds()//3600)
   try:v,d=[float(a[hdr.index(c)]) for c in ('SPD01','DEP01')]
   except ValueError:continue
   if 0<=h<len(data) and 0<=v<400 and 0<d<100:data[h]+=[v/100,d,1]
  keep=data[:,2]>0
  if not keep.any():continue
  data[keep,:2]/=data[keep,2,None];data[~keep,:2]=np.nan
  np.save(f'currents440/{s}_{y}.npy',data[:,:2])
  w=np.load(f'buoy438/{s}_{y}.npy')
  good=keep&np.isfinite(w[:,0])
  print('CUR440',json.dumps([s,y,int(keep.sum()),int(good.sum()),np.nanmedian(data[:,1]),np.nanquantile(data[:,0],[.5,.95]).tolist(),hashlib.sha256(raw).hexdigest()]))

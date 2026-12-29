from pathlib import Path
import requests,pandas as pd,numpy as np,concurrent.futures,json
cache=Path('v370')
cache.mkdir(exist_ok=True)
points=pd.read_csv('results/marine341.csv').iloc[:32]
services={'AK':'https://services9.arcgis.com/ayzk2J4kDK5FpHqs/arcgis/rest/services/Eelgrass_Polygons/FeatureServer/4','US':'https://gis.psmfc.org/server/rest/services/PMEP/PMEP_West_Coast_USA_Eelgrass_Maximum_Observed_Extent/MapServer/0','BC':'https://services7.arcgis.com/yHbO69mL1QTGCPQG/arcgis/rest/services/VascPlants_Eelgrass_Polygons/FeatureServer/0'}
def get(r):
 s=r.site
 x,y=r.lon,r.lat
 for kind in ['map','flow']:
  if kind=='map':
   url=services.get(s[:2],services['US'])+'/query'
   args=dict(geometry=f'{x-.048:.6f},{y-.028:.6f},{x+.048:.6f},{y+.028:.6f}',geometryType='esriGeometryEnvelope',inSR=4326,spatialRel='esriSpatialRelIntersects',outSR=4326,outFields='*',f='geojson',geometryPrecision=6)
  else:
   url='https://marine-api.open-meteo.com/v1/marine'
   args=dict(latitude=y,longitude=x,hourly='ocean_current_velocity,ocean_current_direction',start_date='2026-06-01',end_date='2026-08-31',cell_selection='sea')
  f=cache/(s+kind)
  if f.exists():continue
  try:
   resp=requests.get(url,params=args,timeout=70)
   j=resp.json()
   assert ('features' in j or 'hourly' in j),str(j)[:160]
   print(s,kind,len(j.get('features',[])),len(resp.content),flush=True)
   f.write_bytes(resp.content)
  except Exception as e: print('fail',s,kind,str(e),flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(6) as ex:list(ex.map(get,points.itertuples()))

import shapely as sh, shapefile
from shapely.geometry import shape
from rasterio.features import rasterize
from affine import Affine
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.ndimage import label
import hashlib
def shore():
 for i in ['06041','06097','06073','41011','41041','53055','53057','53073']:
  z=cache/(i+'.zip')
  if not z.exists():
   resp=requests.get(f'https://www2.census.gov/geo/tiger/TIGER2020/AREAWATER/tl_2020_{i}_areawater.zip',timeout=120)
   resp.raise_for_status()
   z.write_bytes(resp.content)
  with shapefile.Reader(str(z)) as src:
   for rec in src.iterShapes():
    yield shape(rec.__geo_interface__)
def extract():
 hydro=sh.STRtree(list(shore()))
 rows=[]
 for r in points.itertuples():
  s=r.site
  mp,fl=[(cache/(s+kind)).read_bytes() for kind in ['map','flow']]
  j=json.loads(fl)
  assert j['hourly_units']['ocean_current_velocity']=='km/h'
  q=pd.DataFrame(j['hourly']).dropna()
  ang=np.deg2rad(q.ocean_current_direction)
  speed=q.ocean_current_velocity/3.6
  u,v=(np.sin(ang)*speed).mean()/speed.mean(),(np.cos(ang)*speed).mean()/speed.mean()
  scale=111320*np.cos(np.deg2rad(r.lat))
  offset=np.hypot((r.lon-j['longitude'])*scale,(r.lat-j['latitude'])*111120)
  m=json.loads(mp)
  assert 'exceededTransferLimit":true' not in mp.decode().replace(' ','')
  row=dict(site=s,lat=r.lat,lon=r.lon,cell_lat=j['latitude'],cell_lon=j['longitude'],offset_m=offset,n=len(q),speed_ms=speed.mean(),east=u,north=v,features=len(m['features']),sha_map=hashlib.sha256(mp).hexdigest(),sha_hours=hashlib.sha256(q.to_csv(index=False).encode()).hexdigest())
  rows.append(row)
  if not row['features']: continue
  Y,X=np.mgrid[-2500:2501:25,-2500:2501:25]
  x,y=r.lon+X/scale,r.lat+Y/111120
  box=(x.min()-.001,y.min()-.001,x.max()+.001,y.max()+.001)
  transform=Affine.translation(x.min()-12.5/scale,y.min()-12.5/111120)*Affine.scale(25/scale,25/111120)
  def raster(polys):
   tree=sh.STRtree(sh.get_parts(polys))
   parts=tree.geometries.take(tree.query(sh.box(*box)))
   if not len(parts):return np.zeros(x.shape,bool)
   return rasterize(list(parts),out_shape=x.shape,transform=transform).astype(bool)
  grass=raster(sh.get_parts(sh.from_geojson(mp.decode())))
  d=np.hypot(X,Y)
  row['nearest_m']=d[grass].min() if grass.any() else np.nan
  row['raw_ha']=np.sum(grass&(d>=250)&(d<=2000))*.0625
  if s.startswith(('BC','AK')):continue
  water=raster(hydro.geometries.take(hydro.query(sh.box(*box))))
  assert water.any()
  start=np.where(water,d,np.inf).argmin()
  row['snap_m']=d.flat[start]
  row['nearest_m']=d[grass].min() if grass.any() else np.nan
  idx=np.arange(d.size).reshape(d.shape)
  edges=[]
  for dy,dx in [(0,1),(1,0),(1,1),(1,-1)]:
   i,k=np.where(water[1:-1,1:-1])
   i+=1;k+=1
   valid=water[i+dy,k+dx]&water[i+dy,k]&water[i,k+dx]
   edges.append((idx[i,k][valid],idx[i+dy,k+dx][valid],np.full(valid.sum(),25*np.hypot(dx,dy))))
  i,k,c=map(np.concatenate,zip(*edges))
  path=dijkstra(csr_matrix((c,(i,k)),shape=(d.size,d.size)),directed=False,indices=start).reshape(d.shape)
  components,_=label(grass&water)
  nearest=np.argmin(np.where(grass&water,path,np.inf))
  other=(components!=components.flat[nearest])
  ring=(d>=250)&(path<=2000)&grass
  row['local_ha']=np.sum(grass&(d<250))*.0625
  row['reachable_ha']=ring.sum()*.0625
  row['separate_ha']=(ring&other).sum()*.0625
  row['raw_ha']=np.sum(grass&(d>=250)&(d<=2000))*.0625
  row['inner_ha']=np.sum(ring&(path<=1000))*.0625
  row['aligned_ha']=np.sum(1-(X[ring]*u+Y[ring]*v)/d[ring])*.0625
  print(s,row['nearest_m'],row['snap_m'],row['reachable_ha'],row['raw_ha'],flush=True)
 pd.DataFrame(rows).to_csv('data/370/network.csv',index=False,float_format='%.9g')
if __name__=='__main__':extract()

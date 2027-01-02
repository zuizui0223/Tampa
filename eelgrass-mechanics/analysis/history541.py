exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R541'))
import copernicusmarine as cm,concurrent.futures as cf,requests
def get(r):
 c=coords[a.Region1==r]
 y,x=c.mean()
 try:
  ds=cm.open_dataset(dataset_id='cmems_mod_glo_phy_my_0.083deg_P1M-m',variables=['uo','vo'],minimum_longitude=x-1,maximum_longitude=x+1,minimum_latitude=y-1,maximum_latitude=y+1,minimum_depth=0,maximum_depth=1,start_datetime='2019-01-01',end_datetime='2021-12-31')
  ds.load().to_netcdf('uv541'+r+'.nc')
  emit(r,str(ds.sizes),int(ds.uo.count()))
 except Exception as e:emit('err',r,str(e)[:300])
get('BB')
if __import__('os').path.exists('uv541BB.nc'):
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(get,sorted(set(reg)-{'BB'})))

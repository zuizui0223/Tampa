import netCDF4 as nc,json,urllib.request as u,hashlib
meta=json.load(u.urlopen('https://api.figshare.com/v2/articles/24117144'))
item=next(x for x in meta['files'] if x['name']=='SMCW.nc')
u.urlretrieve(item['download_url'],'SMCW.nc')
with open('SMCW.nc','rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==item['computed_md5']
def show(g):
 print('R467',json.dumps([g.path,len(g.groups),list(g.groups)[:8],len(g.variables),[(k,v.shape,str(getattr(v,'units',''))) for k,v in list(g.variables.items())[:65]]]))
 for r in list(g.groups.values())[:2]:show(r)
show(nc.Dataset('SMCW.nc'))

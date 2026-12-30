import re,urllib.request as u,json,concurrent.futures as cf
base='https://www.ncei.noaa.gov/data/oceans/ioos/hfradar/rtv/'
def ls(x):
 a=u.urlopen(base+x,timeout=35).read().decode()
 return [v for v in re.findall('href="([^"]*)"',a) if v[0].isalnum() and not v.startswith('http')]
def visit(x):
 try:
  z=ls(x)
  print('H449',json.dumps([x,len(z),z[:8],z[-2:]]),flush=True)
  if len(x)<65 and z and z[0].endswith('/'):
   nxt=next((v for v in z if v in ['2020/','06/','2019/'] or 'west' in v.lower() or 'USWC' in v),z[0])
   visit(x+nxt)
 except Exception as e:print('X449',json.dumps([x,str(e)]))
with cf.ThreadPoolExecutor(3) as p:list(p.map(visit,['','2020/06/','2020/']))
